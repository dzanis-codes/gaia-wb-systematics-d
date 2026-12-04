"""Systematic (a), data side: how the common statistic moves when pairs flagged by hidden-companion proxies are removed.

Sample: Chae-like (R < 0.01). Statistic: delta_med(low-mid) = log10 med(v~ | low) - log10 med(v~ | mid) in the window
v~ < VT_MAX, M_tot < MTOT_MAX (common.py). Proxies, each applied to BOTH stars of a pair:
  ruwe<X        astrometric wobble (photocentre motion over the 1009-day EDR3 baseline), X = 1.1, 1.2, 1.4
  ipd<=2        ipd_frac_multi_peak <= 2 (partly resolved close companions)
  phot<0.3/0.5  over-luminosity above the main-sequence ridge in (BP-RP, M_G) below 0.3 or 0.5 mag (photometric binaries,
                any period, q >~ 0.5)
  dcons1        component distances consistent within 1 sigma instead of 3 (parallax wobble)
  clean         ruwe<1.2 & ipd<=2 & phot<0.3
Paired Poisson bootstrap (B = 1000): every pair keeps one weight per replicate across all variants, so differences between
variants carry only their own noise. Writes results/companions_data.json.
"""
import json, os
import numpy as np
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX

RNG = np.random.default_rng(20261205)
B = 1000


def ms_ridge(df, sel):
    """Median M_G vs BP-RP of single stars in the selection (both components), on 0.05-mag colour bins, interpolated."""
    c = np.concatenate([df.bp_rp1.values[sel], df.bp_rp2.values[sel]])
    m = np.concatenate([df.MG1.values[sel], df.MG2.values[sel]])
    ok = np.isfinite(c) & np.isfinite(m)
    c, m = c[ok], m[ok]
    edges = np.arange(0.3, 4.0, 0.05)
    cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (c >= lo) & (c < hi)
        if k.sum() >= 30:
            # iterate: the ridge is the single-star sequence, so clip overluminous stars before the median
            mm = m[k]
            r = np.median(mm)
            for _ in range(3):
                r = np.median(mm[mm > r - 0.35])
            cen.append(0.5 * (lo + hi)); med.append(r)
    return np.array(cen), np.array(med)


def main():
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    cen, ridge = ms_ridge(df, A)
    for k in ("1", "2"):
        r = np.interp(df["bp_rp" + k].values, cen, ridge, left=np.nan, right=np.nan)
        df["dMG" + k] = r - df["MG" + k].values          # > 0: brighter than the single-star ridge
    both = lambda f: f("1") & f("2")
    G = lambda k: df["phot_g_mean_mag" + k].values
    flags = {
        "all": np.ones(len(df), bool),
        "ruwe<1.4": both(lambda k: df["ruwe" + k].values < 1.4),
        "ruwe<1.2": both(lambda k: df["ruwe" + k].values < 1.2),
        "ruwe<1.1": both(lambda k: df["ruwe" + k].values < 1.1),
        "ipd<=2": both(lambda k: df["ipd_frac_multi_peak" + k].values <= 2),
        "phot<0.5": both(lambda k: np.nan_to_num(df["dMG" + k].values, nan=0) < 0.5),
        "phot<0.3": both(lambda k: np.nan_to_num(df["dMG" + k].values, nan=0) < 0.3),
        "dcons1": (np.abs(df.d1 - df.d2) < 1 * np.hypot(df.sig_d1, df.sig_d2)).values,
    }
    flags["clean"] = flags["ruwe<1.2"] & flags["ipd<=2"] & flags["phot<0.3"]
    flags["flagged(not clean)"] = ~flags["clean"]

    g, v, M = df.log_gN.values, df.vt.values, df.M_tot.values
    win = A & (v < VT_MAX) & (M < MTOT_MAX)
    bl = np.full(len(df), "", dtype=object)
    for n, (lo, hi) in BINS.items():
        bl[(g > lo) & (g < hi)] = n
    idx = np.flatnonzero(win & np.isin(bl, ["low", "mid", "high"]))
    vv, bb = v[idx], bl[idx]
    F = {n: f[idx] for n, f in flags.items()}

    def wmed(x, w):
        s = np.argsort(x); cw = np.cumsum(w[s])
        return x[s][np.searchsorted(cw, 0.5 * cw[-1])]

    def stat(w):
        res = {}
        for n, f in F.items():
            med = {bn: wmed(vv[f & (bb == bn)], w[f & (bb == bn)]) for bn in ("low", "mid", "high")}
            frac = {bn: w[f & (bb == bn)].sum() / w[bb == bn].sum() for bn in ("low", "mid", "high")}
            res[n] = dict(dmed_lm=np.log10(med["low"] / med["mid"]), dmed_lh=np.log10(med["low"] / med["high"]),
                          med_low=med["low"], med_mid=med["mid"], med_high=med["high"],
                          frac_low=frac["low"], frac_mid=frac["mid"], frac_high=frac["high"])
        return res

    pt = stat(np.ones(len(idx)))
    bs = [stat(RNG.poisson(1.0, len(idx)).astype(float)) for _ in range(B)]
    out = {"ridge": dict(bp_rp=cen.tolist(), MG=ridge.tolist()), "variants": {}}
    for n in F:
        o = {}
        for key in pt[n]:
            o[key] = float(pt[n][key]); o[key + "_err"] = float(np.std([b[n][key] for b in bs]))
        for key in ("dmed_lm", "dmed_lh", "med_low"):
            o["change_" + key] = float(pt[n][key] - pt["all"][key])
            o["change_" + key + "_err"] = float(np.std([b[n][key] - b["all"][key] for b in bs]))
        o["N"] = {bn: int((F[n] & (bb == bn)).sum()) for bn in ("low", "mid", "high")}
        out["variants"][n] = o
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/companions_data.json", "w"), indent=1)
    print(f"{'variant':20s} {'N low/mid/high':>20s} {'kept frac low/mid/high':>24s}  {'dmed(l-m)':>16s} {'change':>16s}  {'med_low':>14s}")
    for n, o in out["variants"].items():
        print(f"{n:20s} {o['N']['low']:6d}/{o['N']['mid']:6d}/{o['N']['high']:6d}  "
              f"{o['frac_low']:.3f}/{o['frac_mid']:.3f}/{o['frac_high']:.3f}  "
              f"{o['dmed_lm']:+.4f}+-{o['dmed_lm_err']:.4f} {o['change_dmed_lm']:+.4f}+-{o['change_dmed_lm_err']:.4f}  "
              f"{o['med_low']:.4f}+-{o['med_low_err']:.4f}")


if __name__ == "__main__":
    main()
