"""Two checks on the sigma(v~) cut, complementing vt_noise.py.

1. SIMEX calibration on many mocks (the single-mock validation in vt_noise.py is dominated by one noise draw):
   N_MOCK mock observations (truth = measured values, plus one draw of each pair's own noise x f_true), each run through
   SIMEX with f_assumed = f_true. The output is the mean bias and scatter of the corrected delta_med and med_low.

2. Noise-matched forward test (no extrapolation). Within each acceleration bin, each pair REMOVED by the cut is paired
   with a random KEPT pair from the same bin. The kept pair's 2-D v~ vector (measured Delta-mu direction, length v~)
   is treated as true and receives Gaussian noise with covariance S_removed - S_kept, both in v~^2 units (eigenvalues
   clipped at 0). Comparing the simulated distribution with the removed pairs' observed one gives two outcomes:
     - consistent: the removed pairs are kept-like pairs seen through larger noise (the cut is a noise correction);
     - removed pairs still higher: they differ intrinsically (the cut also selects).
   The predicted full-sample contrast, kept + simulated(removed), is then compared with the observed one. A variant
   matches each removed pair to a kept pair that is also similar in M_tot and log g_N (nearest-neighbour), to
   absorb intrinsic differences correlated with mass and acceleration.
   Uncertainties: bootstrap (B = 200) over both pair sets, with fresh noise draws each time.
"""
import json
import numpy as np
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX, GM_SUN, AU, K_PM
import vt_noise as V

RNG = np.random.default_rng(20261207)
N_MOCK = 20
B = 200
N_DRAW = 30
VARIANTS = ("random", "matched_M_g_k5", "matched_M_g_k20", "matched_M_g_d_k10")


def simex_calibration(P, masks):
    res = {}
    for f in (1.0, 1.3):
        truth = V.simex(P, masks, 1.0, RNG, reps_per_lam=1)
        tr = {s: {k: float(v[0, 0]) for k, v in d.items()} for s, d in truth.items()}
        acc = {s: {k: {"obs": [], "lin": [], "quad": []} for k in ("delta_med", "med_low")} for s in masks}
        for _ in range(N_MOCK):
            dpm, plx = P.noisy(1.0, f, RNG)
            r = V.simex(P, masks, f, RNG, dpm, plx, reps_per_lam=20)
            for s in masks:
                for k in ("delta_med", "med_low"):
                    lin, quad = V.extrapolate(r[s][k])
                    acc[s][k]["obs"].append(r[s][k][0, 0]); acc[s][k]["lin"].append(lin[0]); acc[s][k]["quad"].append(quad[0])
        res[f"f={f}"] = {s: {k: {m: dict(mean_bias=float(np.mean(v) - tr[s][k]), scatter=float(np.std(v))) for m, v in d.items()}
                             for k, d in dd.items()} for s, dd in acc.items()}
    return res


def vt_vectors(df):
    """2-D v~ vector per pair and its 2x2 noise covariance in v~^2 units (PM noise only; parallax noise is negligible)."""
    dpm = np.stack([(df.pmra1 - df.pmra2).values, (df.pmdec1 - df.pmdec2).values], 1).astype(float)
    scale = (K_PM * df.d_bar.values / df.v_c.values).astype(float)          # v~ per (mas/yr)
    sa2 = (df.pmra_error1 ** 2 + df.pmra_error2 ** 2).values.astype(float)
    sd2 = (df.pmdec_error1 ** 2 + df.pmdec_error2 ** 2).values.astype(float)
    c = (df.pmra_pmdec_corr1 * df.pmra_error1 * df.pmdec_error1 + df.pmra_pmdec_corr2 * df.pmra_error2 * df.pmdec_error2).values.astype(float)
    S = np.stack([np.stack([sa2, c], -1), np.stack([c, sd2], -1)], -2) * scale[:, None, None] ** 2
    return dpm * scale[:, None], S


def draw(Sdiff, rng):
    w, U = np.linalg.eigh(Sdiff)
    w = np.maximum(w, 0)
    z = rng.standard_normal((len(w), 2)) * np.sqrt(w)
    return np.einsum("nij,nj->ni", U, z)


def stats(v):
    v = v[v < VT_MAX]
    return np.median(v), np.mean(v >= 1.0), len(v)


def noise_matched(df, A, cut):
    vec, S = vt_vectors(df)
    vt, lg, M = df.vt.values, df.log_gN.values, df.M_tot.values
    out = {}
    idx = {}
    for bn in ("low", "mid"):
        lo, hi = BINS[bn]
        inb = A & (lg > lo) & (lg < hi) & (M < MTOT_MAX)
        idx[bn] = (np.flatnonzero(inb & cut), np.flatnonzero(inb & ~cut))   # kept / removed: any observed v~
    def one(ki, ri, variant):
        if variant == "random":
            partner = RNG.choice(ki, len(ri))
        else:
            # nearest kept pairs in (log M_tot, log g_N [, log d]), scaled by their spreads; one of the k nearest at random
            k = int(variant.split("_k")[1])
            feats = [np.log10(M) / 0.15, lg / 0.4] + ([np.log10(df.d_bar.values) / 0.1] if "_d_" in variant else [])
            F = np.stack(feats, 1)
            X, Y = F[ki], F[ri]
            order = np.argsort(X[:, 1]); Xs = X[order]
            pos = np.searchsorted(Xs[:, 1], Y[:, 1])
            cand = np.clip(pos[:, None] + np.arange(-150, 150)[None, :], 0, len(Xs) - 1)
            d2 = ((Xs[cand] - Y[:, None, :]) ** 2).sum(-1)
            nn = np.argsort(d2, 1)[:, :k]
            pick = nn[np.arange(len(ri)), RNG.integers(0, k, len(ri))]
            partner = ki[order[cand[np.arange(len(ri)), pick]]]
        sim = np.hypot(*(vec[partner] + draw(S[ri] - S[partner], RNG)).T)
        m_sim, t_sim, n_sim = stats(sim)
        m_rem, t_rem, n_rem = stats(vt[ri])
        m_kep, t_kep, n_kep = stats(vt[ki])
        both = np.concatenate([vt[ki], vt[ri]]); alt = np.concatenate([vt[ki], sim])
        return (m_rem, m_sim, t_rem, t_sim, m_kep, t_kep, n_rem, n_sim, n_kep),                (m_kep, np.median(both[both < VT_MAX]), np.median(alt[alt < VT_MAX]))

    for variant in VARIANTS:
        res = {}
        rows = {bn: [] for bn in idx}
        dec = []
        for b in range(B + 1):
            meds = {}
            for bn, (keep_i, rem_i) in idx.items():
                if b == 0:      # point estimate: average over N_DRAW partner/noise draws
                    rr = [one(keep_i, rem_i, variant) for _ in range(N_DRAW)]
                    rows[bn].append(tuple(np.mean([r[0] for r in rr], 0)))
                    meds[bn] = tuple(np.mean([r[1] for r in rr], 0))
                else:
                    r0, r1 = one(RNG.choice(keep_i, len(keep_i)), RNG.choice(rem_i, len(rem_i)), variant)
                    rows[bn].append(r0); meds[bn] = r1
            d = [np.log10(meds["low"][j]) - np.log10(meds["mid"][j]) for j in range(3)]
            dec.append((d[1] - d[0], d[2] - d[0], d[1] - d[2]))      # total cut effect (A-B), noise part (A'-B), intrinsic (A-A')
        dec = np.array(dec)
        res["delta_med_decomposition"] = {k: dict(value=float(dec[0, j]), err=float(np.std(dec[1:, j])))
                                          for j, k in enumerate(("total: A minus B", "noise part: A' minus B", "intrinsic part: A minus A'"))}
        for bn in idx:
            r_ = np.array(rows[bn]); pt, bs = r_[0], r_[1:]
            res[bn] = dict(n_removed_in_window=int(pt[6]), n_sim_in_window=int(pt[7]), n_kept_in_window=int(pt[8]),
                           median_removed=float(pt[0]), median_simulated=float(pt[1]), median_kept=float(pt[4]),
                           median_removed_minus_sim=float(pt[0] - pt[1]), err=float(np.std(bs[:, 0] - bs[:, 1])),
                           tail_removed=float(pt[2]), tail_simulated=float(pt[3]), tail_kept=float(pt[5]),
                           tail_removed_minus_sim=float(pt[2] - pt[3]), tail_err=float(np.std(bs[:, 2] - bs[:, 3])))
        out[variant] = res
    return out


def main():
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    cut = (df.sig_vt <= 0.1 * np.maximum(1, df.vt / 2)).values
    out = {"noise_matched": noise_matched(df, A, cut)}
    for variant, res in out["noise_matched"].items():
        print(f"== noise-matched ({variant})")
        for k, v in res["delta_med_decomposition"].items():
            print(f"  delta_med(low-mid) {k:28s} {v['value']:+.4f} +- {v['err']:.4f}")
        for bn, r in res.items():
            if bn == "delta_med_decomposition":
                continue
            print(f"  {bn}: removed med {r['median_removed']:.4f}  kept+their noise {r['median_simulated']:.4f}  kept {r['median_kept']:.4f}"
                  f"  -> removed - sim {r['median_removed_minus_sim']:+.4f}+-{r['err']:.4f};  tail {r['tail_removed']:.3f} vs {r['tail_simulated']:.3f}"
                  f" ({r['tail_removed_minus_sim']:+.3f}+-{r['tail_err']:.3f})  N {r['n_removed_in_window']}/{r['n_sim_in_window']}/{r['n_kept_in_window']}")
    keep = (A | False) & (df.M_tot.values < 2.6)
    P = V.Pairs(df, keep)
    masks = {"A_chae": A[keep], "B_chae+sigcut": (A & cut)[keep], "A-B_removed_by_cut": (A & ~cut)[keep]}
    out["simex_calibration"] = simex_calibration(P, masks)
    for f, d in out["simex_calibration"].items():
        print(f"== SIMEX calibration over {N_MOCK} mocks, {f} (mean bias +- scatter vs truth)")
        for s, dd in d.items():
            for k, m in dd.items():
                print(f"  {s:20s} {k:9s} " + "  ".join(f"{n}: {v['mean_bias']:+.4f}+-{v['scatter']:.4f}" for n, v in m.items()))
    json.dump(out, open("results/noise_match.json", "w"), indent=1)


if __name__ == "__main__":
    main()
