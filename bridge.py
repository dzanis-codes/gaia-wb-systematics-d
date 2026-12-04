"""Cut-by-cut bridge from the Chae-like to the Banik-like sample (systematic (e), as a supplement to the (d) budget).

The same common statistic as ca_budget.py (window v~ < 1.5, M_tot < 2.2; low and mid bins of projected g_N) is evaluated
  (a) on the Chae-like sample with each Banik-only cut added on its own, and
  (b) along a cumulative path that turns the Chae-like sample into the Banik-like one, one change at a time.
Uncertainties: paired Poisson bootstrap (B = 1000), one weight per pair shared by all samples, so step-to-step changes
carry only the noise of the pairs that the step adds or removes.
"""
import json, os
import numpy as np
from common import load, select_chae, select_banik, BINS, VT_MAX, MTOT_MAX

RNG = np.random.default_rng(20261205)
B = 1000


def cuts(df):
    c = {}
    both = lambda f: f("1") & f("2")
    c["R<0.01"] = df.R_chance_align < 0.01
    c["|b|>15"] = both(lambda k: np.abs(df["b" + k]) > 15)
    c["G<17"] = both(lambda k: df["phot_g_mean_mag" + k] < 17)
    c["uwe"] = both(lambda k: df["uwe" + k] <= 1.2 * np.maximum(1, np.exp(-0.2 * (df["phot_g_mean_mag" + k] - 19.5))))
    c["ipd<=2"] = both(lambda k: df["ipd_frac_multi_peak" + k] <= 2)
    c["RV"] = np.isfinite(df.dr2_radial_velocity1) | np.isfinite(df.dr2_radial_velocity2)
    c["sig_vt"] = df.sig_vt <= 0.1 * np.maximum(1, df.vt / 2)
    c["M_tot"] = (df.M_tot > 0.464) & (df.M_tot < 4.31)
    c["s>2kau"] = df.s_au > 2000
    # Chae-only cuts (dropped/replaced along the path)
    c["PMrel"] = both(lambda k: (df["pmra_error" + k] / np.abs(df["pmra" + k]) < 0.01) & (df["pmdec_error" + k] / np.abs(df["pmdec" + k]) < 0.01))
    c["dcons"] = np.abs(df.d1 - df.d2) < 3 * np.hypot(df.sig_d1, df.sig_d2)
    c["MG4-14"] = both(lambda k: (df["MG" + k] > 4) & (df["MG" + k] < 14))
    c["d<200"] = df.d_bar < 200
    c["plx>4"] = both(lambda k: df["parallax" + k] > 4)
    c["MSMS"] = df.binary_type == "MSMS"
    c["s200-30k"] = (df.s_au > 200) & (df.s_au < 30000)
    return {k: np.asarray(v, bool) for k, v in c.items()}


CHAE = ["MSMS", "dcons", "PMrel", "MG4-14", "s200-30k", "d<200"]
BANIK_ONLY = ["|b|>15", "G<17", "uwe", "ipd<=2", "RV", "sig_vt", "M_tot", "s>2kau"]
# cumulative path: start at Chae-like (with its R cut), then each change in turn; ends at the Banik-like sample
PATH = [("Chae-like (R<0.01)", +1, "R<0.01")]
PATH += [("drop R<0.01", -1, "R<0.01")]
PATH += [(f"add {k}", +1, k) for k in BANIK_ONLY]
PATH += [("drop PMrel", -1, "PMrel"), ("drop dcons", -1, "dcons"), ("drop MG4-14", -1, "MG4-14"),
         ("replace d<200 by plx>4", 0, ("d<200", "plx>4"))]


def main():
    df = load("real")
    C = cuts(df)
    g, v, M = df.log_gN.values, df.vt.values, df.M_tot.values
    win = (v < VT_MAX) & (M < MTOT_MAX)
    blab = np.full(len(df), "", dtype=object)
    for n, (lo, hi) in BINS.items():
        blab[(g > lo) & (g < hi)] = n
    samples = {}
    base = np.logical_and.reduce([C[k] for k in CHAE])
    assert np.array_equal(base, select_chae(df)), "Chae-like reconstruction"
    samples["Chae-like (no R cut)"] = base
    for k in BANIK_ONLY:
        samples[f"Chae-like + {k}"] = base & C[k]
    active = set(CHAE)
    path_names = []
    for name, op, k in PATH:
        if op == +1: active.add(k)
        elif op == -1: active.discard(k)
        else: active.discard(k[0]); active.add(k[1])
        samples["path: " + name] = np.logical_and.reduce([C[x] for x in sorted(active)])
        path_names.append("path: " + name)
    assert np.array_equal(samples[path_names[-1]], select_banik(df)), "path must end at the Banik-like sample"
    samples["Banik-like"] = select_banik(df)

    anyS = np.logical_or.reduce(list(samples.values())) & win & np.isin(blab, ["low", "mid"])
    idx = np.flatnonzero(anyS)
    vv, bb = v[idx], blab[idx]
    S = {n: m[idx] for n, m in samples.items()}

    def stat(w):
        res = {}
        for n, m in S.items():
            o = {}
            for bn in ("low", "mid"):
                k = m & (bb == bn)
                x, ww = vv[k], w[k]
                srt = np.argsort(x); cw = np.cumsum(ww[srt])
                o[bn] = (x[srt][np.searchsorted(cw, 0.5 * cw[-1])], ww[x >= 1].sum() / ww.sum(), ww.sum())
            res[n] = (np.log10(o["low"][0]) - np.log10(o["mid"][0]), o["low"][1] - o["mid"][1], o["low"][0], o["mid"][0])
        return res
    point = stat(np.ones(len(idx)))
    boots = [stat(RNG.poisson(1.0, len(idx)).astype(float)) for _ in range(B)]
    err = lambda f: float(np.std([f(b) for b in boots]))
    out = {"samples": {}, "path_steps": {}}
    for n, m in samples.items():
        p = point[n]
        out["samples"][n] = dict(N=int(m.sum()), N_low=int((m & win & (blab == "low")).sum()), N_mid=int((m & win & (blab == "mid")).sum()),
                                 med_low=float(p[2]), med_low_err=err(lambda b: b[n][2]), med_mid=float(p[3]), med_mid_err=err(lambda b: b[n][3]),
                                 delta_med=float(p[0]), delta_med_err=err(lambda b: b[n][0]),
                                 delta_tail=float(p[1]), delta_tail_err=err(lambda b: b[n][1]))
    for a, b_ in zip(path_names[:-1], path_names[1:]):
        out["path_steps"][b_] = dict(change_delta_med=float(point[b_][0] - point[a][0]), err=err(lambda x: x[b_][0] - x[a][0]),
                                     change_med_low=float(point[b_][2] - point[a][2]), err_med_low=err(lambda x: x[b_][2] - x[a][2]))
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/bridge.json", "w"), indent=1)
    print(f"{'sample':38s} {'N':>6s} {'Nlow':>5s} {'Nmid':>6s}  {'med_low':>15s} {'delta_med(low-mid)':>20s} {'delta_tail':>16s}")
    for n, o in out["samples"].items():
        print(f"{n:38s} {o['N']:6d} {o['N_low']:5d} {o['N_mid']:6d}  {o['med_low']:.4f}+-{o['med_low_err']:.4f}"
              f"  {o['delta_med']:+.4f}+-{o['delta_med_err']:.4f}  {o['delta_tail']:+.4f}+-{o['delta_tail_err']:.4f}")
    print("\npath steps (paired):")
    for n, o in out["path_steps"].items():
        print(f"{n:38s} d(delta_med) {o['change_delta_med']:+.4f}+-{o['err']:.4f}   d(med_low) {o['change_med_low']:+.4f}+-{o['err_med_low']:.4f}")


if __name__ == "__main__":
    main()
