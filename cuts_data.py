"""Systematic (e), data side: the common statistic delta_med(low-mid) for every sample of cuts_defs.py, with paired
Poisson-bootstrap errors (B = 1000, one weight per pair shared by all samples), so a cut's change carries only the noise
of the pairs it removes. Writes results/cuts_data.json.
"""
import json, os
import numpy as np
from common import load, select_chae, select_banik, BINS, VT_MAX, MTOT_MAX
import cuts_defs as CD

RNG = np.random.default_rng(20261240)
B = 1000


def main():
    df = load("real")
    static = CD.static_cuts(df)
    e = CD.per_star_errors(df)
    dmu = np.stack([(df.pmra1 - df.pmra2).values, (df.pmdec1 - df.pmdec2).values], 1)
    vt = df.vt.values
    sig = CD.sig_vt_of(dmu, vt, e)
    assert np.allclose(sig[np.isfinite(sig)], df.sig_vt.values[np.isfinite(sig)], rtol=1e-6), "sigma(v~) recomputation"
    ruwe = np.stack([df.ruwe1.values, df.ruwe2.values], 1).astype(float)
    uwe = np.stack([df.uwe1.values, df.uwe2.values], 1).astype(float)
    G = np.stack([df.phot_g_mean_mag1.values, df.phot_g_mean_mag2.values], 1).astype(float)
    dyn = CD.dynamic_cuts(vt, sig, ruwe, uwe / ruwe, G, df.M_tot.values)
    S, path = CD.samples()
    M = CD.masks(S, static, dyn)
    assert np.array_equal(M["base"], select_chae(df) & (df.R_chance_align.values < 0.01))
    assert np.array_equal(M[path[-1]], select_banik(df)), "path must end at the Banik-like sample"

    lg, Mt = df.log_gN.values, df.M_tot.values
    win = (vt < VT_MAX) & (Mt < MTOT_MAX)
    blab = np.full(len(df), "", dtype=object)
    for n, (lo, hi) in BINS.items():
        blab[(lg > lo) & (lg < hi)] = n
    keep = np.logical_or.reduce(list(M.values())) & win & np.isin(blab, ["low", "mid"])
    idx = np.flatnonzero(keep)
    vv, bb = vt[idx], blab[idx]
    Mi = {n: m[idx] for n, m in M.items()}

    def stat(w):
        res = {}
        for n, m in Mi.items():
            o = []
            for bn in ("low", "mid"):
                k = m & (bb == bn)
                x, ww = vv[k], w[k]
                srt = np.argsort(x); cw = np.cumsum(ww[srt])
                o.append(x[srt][np.searchsorted(cw, 0.5 * cw[-1])])
            res[n] = np.array([np.log10(o[0] / o[1]), np.log10(o[0]), np.log10(o[1])])
        return res

    pt = stat(np.ones(len(idx)))
    bs = [stat(RNG.poisson(1.0, len(idx)).astype(float)) for _ in range(B)]
    sd = lambda f: float(np.std([f(b) for b in bs]))
    out = {"samples": {}, "scan_changes": {}, "path_steps": {}, "path": path, "scans": CD.SCANS}
    for n in S:
        out["samples"][n] = dict(cuts=S[n], N_low=int((M[n] & win & (blab == "low")).sum()), N_mid=int((M[n] & win & (blab == "mid")).sum()),
                                 dmed_lm=float(pt[n][0]), dmed_lm_err=sd(lambda b: b[n][0]),
                                 logmed_low=float(pt[n][1]), logmed_mid=float(pt[n][2]))
    for n in S:
        if n.startswith("+"):
            out["scan_changes"][n] = dict(change=float(pt[n][0] - pt["base"][0]), err=sd(lambda b: b[n][0] - b["base"][0]),
                                          change_logmed_low=float(pt[n][1] - pt["base"][1]), err_low=sd(lambda b: b[n][1] - b["base"][1]),
                                          change_logmed_mid=float(pt[n][2] - pt["base"][2]), err_mid=sd(lambda b: b[n][2] - b["base"][2]),
                                          kept_low=out["samples"][n]["N_low"] / out["samples"]["base"]["N_low"],
                                          kept_mid=out["samples"][n]["N_mid"] / out["samples"]["base"]["N_mid"])
    for a, b_ in zip(path[:-1], path[1:]):
        out["path_steps"][b_] = dict(change=float(pt[b_][0] - pt[a][0]), err=sd(lambda x: x[b_][0] - x[a][0]))
    out["path_total"] = dict(change=float(pt[path[-1]][0] - pt[path[0]][0]), err=sd(lambda x: x[path[-1]][0] - x[path[0]][0]))
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/cuts_data.json", "w"), indent=1)
    print(f"base dmed {pt['base'][0]:+.4f}  N low/mid {out['samples']['base']['N_low']}/{out['samples']['base']['N_mid']}")
    for n, o in out["scan_changes"].items():
        print(f"{n:16s} change {o['change']:+.4f}+-{o['err']:.4f}  dlog low {o['change_logmed_low']:+.4f} mid {o['change_logmed_mid']:+.4f}"
              f"  kept low/mid {o['kept_low']:.2f}/{o['kept_mid']:.2f}")
    for n, o in out["path_steps"].items():
        print(f"{n:40s} {o['change']:+.4f}+-{o['err']:.4f}")
    print("path total", out["path_total"])


if __name__ == "__main__":
    main()
