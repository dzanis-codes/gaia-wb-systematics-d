"""Follow-up to the systematic-(d)/(e) budget: is Banik et al.'s v~-uncertainty cut a noise CORRECTION or a SELECTION?

In the bridge (bridge.py), the cut sigma(v~) <= 0.1 max(1, v~/2) was the only single step that moved the common contrast
delta_med(low-mid) by more than 2 sigma (-0.019 +- 0.008). Gaia proper-motion noise adds in quadrature to the true
Delta-mu (a Rice-type bias), which inflates v~ most where v_c is smallest, i.e. at low g_N. If the cut acts only by
removing that inflation, then noise-corrected statistics should agree with and without it.

Method: SIMEX (simulation-extrapolation; Cook & Stefanski 1994), per pair and end to end.
  * Each selected pair keeps its identity; its measured Delta-mu vector gets extra Gaussian noise with covariance
    lam * f^2 * (Sigma_1 + Sigma_2), from the Gaia per-star pmra/pmdec errors and correlation. Its mean parallax gets
    extra noise lam * f^2 * sigma_plx_bar^2.
  * d, v_p, s, M_G, masses, v_c, v~ and log g_N are re-derived, so bin and window membership follow the noise.
  * Statistic(lam) is averaged over R realisations at lam = 0, 0.5, 1, 1.5, 2. A quadratic (also linear) in lam is
    extrapolated to lam = -1, the noise-free limit if the true noise equals f^2 x the catalogued one (f = 1 nominal;
    f = 1.3 as a sensitivity case for underestimated Gaia errors).
  * Uncertainties: paired Poisson bootstrap over pairs (B = 150), with the same weights for every lam, realisation and
    sample.
  * Validation on mocks with known truth: each pair's measured Delta-mu and parallax are taken as TRUE, and one noise
    draw with the pair's own covariance (x f_true) makes a mock observation. SIMEX is then run on the mock and compared
    with the true statistic.
Samples (fixed pair sets, selected on observed quantities):
  A  Chae-like, R < 0.01;   B  A + sigma(v~) cut;   A-B  the pairs the cut removes;   C  Banik-like.
"""
import json, os, time
import numpy as np, pandas as pd
from common import load, select_chae, select_banik, mass_from_MG, BINS, VT_MAX, MTOT_MAX, GM_SUN, AU, K_PM

RNG = np.random.default_rng(20261206)
LAMS = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
R = 40          # realisations per lambda (validation)
R_BOOT = 20     # realisations per lambda (data, with bootstrap)
B = 150


class Pairs:
    """Raw per-pair inputs needed to re-derive everything under extra noise."""
    def __init__(self, df, keep):
        cols = [c + k for c in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax", "parallax_error",
                                "phot_g_mean_mag") for k in ("1", "2")] + ["pairdistance"]
        # FITS columns are big-endian; copy the needed ones to native float64 before row selection
        d = pd.DataFrame({c: np.asarray(df[c].values, dtype=np.float64)[keep] for c in cols})
        self.n = len(d)
        self.dpm = np.stack([(d.pmra1 - d.pmra2).values, (d.pmdec1 - d.pmdec2).values], 1)
        sa = np.hypot(d.pmra_error1, d.pmra_error2).values
        sd = np.hypot(d.pmdec_error1, d.pmdec_error2).values
        cov = (d.pmra_pmdec_corr1 * d.pmra_error1 * d.pmdec_error1 + d.pmra_pmdec_corr2 * d.pmra_error2 * d.pmdec_error2).values
        # 2x2 Cholesky of [[sa^2, cov], [cov, sd^2]]
        self.L11 = sa; self.L21 = cov / sa; self.L22 = np.sqrt(np.maximum(sd ** 2 - self.L21 ** 2, 0))
        w1, w2 = 1 / d.parallax_error1.values ** 2, 1 / d.parallax_error2.values ** 2
        self.plx = (w1 * d.parallax1.values + w2 * d.parallax2.values) / (w1 + w2)
        self.splx = 1 / np.sqrt(w1 + w2)
        self.G1, self.G2 = d.phot_g_mean_mag1.values, d.phot_g_mean_mag2.values
        self.theta = d.pairdistance.values * 3600.0
        self.tags = {}

    def derive(self, dpm, plx):
        dist = 1000.0 / plx
        vp = K_PM * np.hypot(dpm[:, 0], dpm[:, 1]) * dist
        s = self.theta * dist
        M = mass_from_MG(self.G1 + 5 * np.log10(plx / 100)) + mass_from_MG(self.G2 + 5 * np.log10(plx / 100))
        vt = vp / (np.sqrt(GM_SUN * M / (s * AU)) / 1e3)
        lg = np.log10(GM_SUN * M / (s * AU) ** 2)
        return vt, lg, M

    def noisy(self, lam, f, rng, dpm=None, plx=None):
        dpm = self.dpm if dpm is None else dpm
        plx = self.plx if plx is None else plx
        if lam == 0:
            return dpm, plx
        z1, z2, z3 = rng.standard_normal((3, self.n))
        a = np.sqrt(lam) * f
        e = np.stack([self.L11 * z1, self.L21 * z1 + self.L22 * z2], 1) * a
        return dpm + e, np.maximum(plx + a * self.splx * z3, 0.5)


def weighted_median(x, w):
    o = np.argsort(x); cw = np.cumsum(w[o])
    return x[o][np.searchsorted(cw, 0.5 * cw[-1])]


def simex(P, masks, f, rng, dpm=None, plx=None, weights=None, reps_per_lam=None):
    """Return {sample: {stat: array[len(LAMS), nboot+1]}} of statistics averaged over realisations.
    Column 0 is the point estimate (unit weights); columns 1.. are the bootstrap replicates."""
    W = np.ones((1, P.n)) if weights is None else np.vstack([np.ones(P.n), weights])
    out = {s: {k: np.zeros((len(LAMS), len(W))) for k in ("med_low", "med_mid", "delta_med")} for s in masks}
    for i, lam in enumerate(LAMS):
        reps = 1 if lam == 0 else (reps_per_lam or R)
        for _ in range(reps):
            vt, lg, M = P.derive(*P.noisy(lam, f, rng, dpm, plx))
            win = (vt < VT_MAX) & (M < MTOT_MAX)
            inb = {b: win & (lg > lo) & (lg < hi) for b, (lo, hi) in BINS.items() if b != "high"}
            for sname, sm in masks.items():
                kl, km = sm & inb["low"], sm & inb["mid"]
                xl, xm = vt[kl], vt[km]
                ol, om = np.argsort(xl), np.argsort(xm)
                xl, xm = xl[ol], xm[om]
                Wl, Wm = W[:, kl][:, ol], W[:, km][:, om]
                cl, cm = np.cumsum(Wl, 1), np.cumsum(Wm, 1)
                il = np.array([np.searchsorted(c, 0.5 * c[-1]) for c in cl])
                im = np.array([np.searchsorted(c, 0.5 * c[-1]) for c in cm])
                ml, mm = xl[il], xm[im]
                out[sname]["med_low"][i] += ml / reps
                out[sname]["med_mid"][i] += mm / reps
                out[sname]["delta_med"][i] += (np.log10(ml) - np.log10(mm)) / reps
    return out


def extrapolate(y):
    """y[len(LAMS), ...] -> (linear, quadratic) extrapolations to lam = -1."""
    Xl = np.vstack([np.ones_like(LAMS), LAMS]).T
    Xq = np.vstack([np.ones_like(LAMS), LAMS, LAMS ** 2]).T
    cl = np.linalg.lstsq(Xl, y.reshape(len(LAMS), -1), rcond=None)[0]
    cq = np.linalg.lstsq(Xq, y.reshape(len(LAMS), -1), rcond=None)[0]
    return (cl[0] - cl[1]).reshape(y.shape[1:]), (cq[0] - cq[1] + cq[2]).reshape(y.shape[1:])


def summarise(res):
    s = {}
    for sname, st in res.items():
        s[sname] = {}
        for k, y in st.items():
            lin, quad = extrapolate(y)
            s[sname][k] = dict(by_lambda=[float(v) for v in y[:, 0]],
                               observed=float(y[0, 0]), observed_err=float(np.std(y[0, 1:])) if y.shape[1] > 1 else None,
                               simex_linear=float(lin[0]), simex_quadratic=float(quad[0]),
                               simex_quadratic_err=float(np.std(quad[1:])) if y.shape[1] > 1 else None)
    return s


def main():
    t0 = time.time()
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    C = select_banik(df)
    cut = (df.sig_vt <= 0.1 * np.maximum(1, df.vt / 2)).values
    keep = (A | C) & (df.M_tot.values < 2.6)          # all pairs that could enter the window under noise
    P = Pairs(df, keep)
    masks = {"A_chae": A[keep], "B_chae+sigcut": (A & cut)[keep], "A-B_removed_by_cut": (A & ~cut)[keep], "C_banik": C[keep]}
    print({k: int(v.sum()) for k, v in masks.items()}, f"{time.time()-t0:.0f}s")
    out = {"settings": dict(lams=LAMS.tolist(), R=R, B=B, seed=20261206)}

    # 1. validation on mocks: truth = measured values, mock observation = truth + one noise draw (x f_true)
    val = {}
    truth = summarise(simex(P, masks, 1.0, RNG))      # "observed" (lam = 0) of the real data is the mock truth
    for f_true, f_assumed in ((1.0, 1.0), (1.3, 1.0), (1.3, 1.3)):
        dpm_m, plx_m = P.noisy(1.0, f_true, RNG)
        sm = summarise(simex(P, masks, f_assumed, RNG, dpm_m, plx_m))
        val[f"f_true={f_true}, f_assumed={f_assumed}"] = {
            s: {k: dict(truth=truth[s][k]["observed"], mock_observed=sm[s][k]["observed"],
                        simex_linear=sm[s][k]["simex_linear"], simex_quadratic=sm[s][k]["simex_quadratic"]) for k in sm[s]}
            for s in sm}
        print("validation", f_true, f_assumed, f"{time.time()-t0:.0f}s")
    out["validation"] = val

    # 2. the real data, with paired bootstrap errors, for f = 1.0 and 1.3
    wts = RNG.poisson(1.0, (B, P.n)).astype(float)
    for f in (1.0, 1.3):
        res = simex(P, masks, f, RNG, weights=wts, reps_per_lam=R_BOOT)
        out[f"data_f={f}"] = summarise(res)
        diffs = {}
        for a_, b_ in (("B_chae+sigcut", "A_chae"), ("C_banik", "A_chae"), ("A-B_removed_by_cut", "B_chae+sigcut")):
            for k in ("delta_med", "med_low"):
                y = res[a_][k] - res[b_][k]
                lin, quad = extrapolate(y)
                diffs[f"{k}: {a_} minus {b_}"] = dict(observed=float(y[0, 0]), observed_err=float(np.std(y[0, 1:])),
                                                     simex_quadratic=float(quad[0]), simex_quadratic_err=float(np.std(quad[1:])),
                                                     simex_linear=float(lin[0]))
        out[f"diffs_f={f}"] = diffs
        print("data", f, f"{time.time()-t0:.0f}s")
    # paired differences of the corrected contrast between samples
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/vt_noise.json", "w"), indent=1)
    report(out)


def report(out):
    for key, val in out["validation"].items():
        print(f"\n== validation {key}: delta_med(low-mid) / med_low")
        for s, d in val.items():
            a, b = d["delta_med"], d["med_low"]
            print(f"  {s:20s} truth {a['truth']:+.4f}  mock obs {a['mock_observed']:+.4f}  SIMEX lin {a['simex_linear']:+.4f} quad {a['simex_quadratic']:+.4f}"
                  f"   | med_low truth {b['truth']:.4f} obs {b['mock_observed']:.4f} quad {b['simex_quadratic']:.4f}")
    for f in (1.0, 1.3):
        print(f"\n== data, f = {f}")
        for s, d in out[f"data_f={f}"].items():
            a, b = d["delta_med"], d["med_low"]
            print(f"  {s:20s} delta_med observed {a['observed']:+.4f}+-{a['observed_err']:.4f}  SIMEX quad {a['simex_quadratic']:+.4f}+-{a['simex_quadratic_err']:.4f} (lin {a['simex_linear']:+.4f})"
                  f"   | med_low obs {b['observed']:.4f} quad {b['simex_quadratic']:.4f}+-{b['simex_quadratic_err']:.4f}")
        for k, d in out[f"diffs_f={f}"].items():
            print(f"  {k:52s} observed {d['observed']:+.4f}+-{d['observed_err']:.4f}  SIMEX quad {d['simex_quadratic']:+.4f}+-{d['simex_quadratic_err']:.4f} (lin {d['simex_linear']:+.4f})")


if __name__ == "__main__":
    main()
