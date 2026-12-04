"""Systematic (d) of SciNet problem c0630402: chance-alignment contamination, end to end, under both camps' conventions.

For each convention (Chae-like, Banik-like) and each acceleration bin it reports:
  * the expected number and fraction of chance alignments, from identical cuts applied to ERH21's 'shifted' catalogue
    (normalisation validated in validate_shift(): shifted/real counts -> 1 where chance alignments dominate);
  * the common statistic under six treatments: no R cut; R < 0.1, 0.01 (Chae), 0.001; no cut with the shifted
    histogram subtracted (the empirical correction); and R < 0.01 with subtraction (residual after Chae's cut);
  * PAIRED Poisson-bootstrap uncertainties (B = 1000): in each replicate every real pair and every shifted pair gets
    one weight, shared by all treatments and bins, so differences between treatments carry only their own noise;
  * an empirical bound on ALL unbound contamination, including co-moving/moving-group pairs the shift method cannot
    see: pairs in 2 < v~ < 2.4 (above any bound-orbit limit, Newtonian v~ <= sqrt(2), even with a MOND-like boost),
    restricted to M_tot < 0.8 Msun so ERH21's bound-orbit selection (truncation ~2.23/sqrt(M_tot) >= 2.49) does not
    censor the window; extrapolated into the analysis window with the dN/dv~ ~ v~ shape of Banik et al. Eq. 27;
  * the contamination fraction that WOULD be needed to move each low-bin statistic by as much as Chae 2023's reported
    low-acceleration boost (g_obs/g_pred = 1.43 -> every v~ scaled by 1.196).

Common statistic (per bin, window v~ < 1.5, M_tot < 2.2 so the window is uncensored):
  med  = median v~;   tail = N(1 < v~ < 1.5) / N(v~ < 1.5);
  delta_med = log10 med(low) - log10 med(ref), delta_tail = tail(low) - tail(ref); ref = 'mid' for both conventions
  (Banik-like has s > 2 kau, which leaves the high bin empty); 'high' is also given for Chae-like.
"""
import json, os
import numpy as np
from scipy.stats import chi2
from common import load, select_chae, select_banik, BINS, VT_MAX, MTOT_MAX

RNG = np.random.default_rng(20261204)
B = 1000
GRID = np.linspace(0, VT_MAX, 751)
CEN = 0.5 * (GRID[1:] + GRID[:-1])
BOOST = np.sqrt(1.43)                  # Chae 2023 Table 2 (d < 200 pc, clean), lowest bin: g_obs/g_pred = 1.43
TAILWIN, MTOT_TAIL = (2.0, 2.4), 0.8
TREAT = {"none": ("none", False), "R<0.1": ("R<0.1", False), "R<0.01": ("R<0.01", False), "R<0.001": ("R<0.001", False),
         "none-shift": ("none", True), "R<0.01-shift": ("R<0.01", True)}
RCUT = {"none": np.inf, "R<0.1": 0.1, "R<0.01": 0.01, "R<0.001": 0.001}


def hstats(h):
    """median and tail fraction from a (possibly signed-weight) histogram on GRID."""
    tot = h.sum()
    if tot <= 0:
        return np.nan, np.nan
    c = np.concatenate([[0], np.cumsum(h)]) / tot
    med = float(np.interp(0.5, np.maximum.accumulate(c), GRID))
    tail = float(h[GRID[:-1] >= 1.0].sum() / tot)
    return med, tail


def validate_shift(r, s):
    out = {}
    for lo, hi in ((56234, 100000), (100000, 177828)):
        nr = int(((r.sep_AU > lo) & (r.sep_AU < hi)).sum()); ns = int(((s.sep_AU > lo) & (s.sep_AU < hi)).sum())
        out[f"sep_{lo}_{hi}_au"] = dict(real=nr, shift=ns, ratio=ns / nr)
    for t in (0.5, 1.0):
        nr = int((r.R_chance_align > t).sum()); ns = int((s.R_chance_align > t).sum())
        out[f"R_gt_{t}"] = dict(real=nr, shift=ns, ratio=ns / nr)
    for t, quoted in ((0.1, 4600), (0.01, 870)):
        out[f"R_lt_{t}"] = dict(n_shift=int((s.R_chance_align < t).sum()), n_real=int((r.R_chance_align < t).sum()), erh21_quoted_chance=quoted)
    return out


def poisson_ul(n, cl=0.95):
    return float(chi2.ppf(cl, 2 * (n + 1)) / 2)


def frac_needed(hb, target_fn):
    """Smallest contaminant fraction f (shape dN/dv~ ~ v~ on the window) for which the mixture reaches the target."""
    hc = CEN / CEN.sum(); p = hb / hb.sum()
    for f in np.linspace(0, 0.9, 1801):
        if target_fn((1 - f) * p + f * hc):
            return float(f)
    return None


def run(conv, r, s, select):
    base_r, base_s = select(r), select(s)
    out = {"convention": conv, "n_selected": int(base_r.sum()), "n_shift_selected": int(base_s.sum()), "bins": {}}
    # pairs that can enter any statistic: selected, in the window, in one of the bins
    def pool(df, base):
        g, v = df.log_gN.values, df.vt.values
        b = np.full(len(df), "", dtype=object)
        for name, (lo, hi) in BINS.items():
            b[(g > lo) & (g < hi)] = name
        keep = base & (df.M_tot.values < MTOT_MAX) & (v < VT_MAX) & (b != "")
        return dict(v=v[keep], R=df.R_chance_align.values[keep], b=b[keep])
    P, S = pool(r, base_r), pool(s, base_s)
    nP, nS = len(P["v"]), len(S["v"])

    def stats_all(wr, ws):
        res = {}
        for t, (rc, sub) in TREAT.items():
            for bn in BINS:
                mr = (P["b"] == bn) & (P["R"] < RCUT[rc]); ms = (S["b"] == bn) & (S["R"] < RCUT[rc])
                h = np.histogram(P["v"][mr], GRID, weights=wr[mr])[0]
                if sub and ms.any():
                    h = h - np.histogram(S["v"][ms], GRID, weights=ws[ms])[0]
                res[(t, bn)] = hstats(h.astype(float))
        return res
    point = stats_all(np.ones(nP), np.ones(nS))
    boots = [stats_all(RNG.poisson(1.0, nP).astype(float), RNG.poisson(1.0, nS).astype(float)) for _ in range(B)]

    def summary(fn):
        p = fn(point); d = np.array([fn(x) for x in boots])
        return dict(value=float(p), err=float(np.nanstd(d)), ci68=[float(np.nanpercentile(d, 16)), float(np.nanpercentile(d, 84))])

    # per-bin counts, contamination, statistics, unbound-tail bound and the fraction needed to fake the boost
    g, v, M = r.log_gN.values, r.vt.values, r.M_tot.values
    gs = s.log_gN.values
    for bn, (lo, hi) in BINS.items():
        inb, inbs = (g > lo) & (g < hi), (gs > lo) & (gs < hi)
        info = {}
        for t, (rc, sub) in TREAT.items():
            nr = int((base_r & inb & (r.R_chance_align.values < RCUT[rc])).sum())
            ns = int((base_s & inbs & (s.R_chance_align.values < RCUT[rc])).sum())
            info[t] = dict(n_real=nr, n_shift=ns, contamination_frac=(ns / nr) if nr else None,
                           contamination_frac_95ul=(poisson_ul(ns) / nr) if nr else None,
                           median=summary(lambda x: x[(t, bn)][0]), tail=summary(lambda x: x[(t, bn)][1]))
        # empirical bound on all unbound contamination (R < 0.01 sample)
        m = base_r & inb & (r.R_chance_align.values < 0.01) & (M < MTOT_TAIL)
        n_all = int(m.sum()); n_win = int((m & (v < VT_MAX)).sum()); n_hi = int((m & (v > TAILWIN[0]) & (v < TAILWIN[1])).sum())
        # Banik Eq. 27 shape dN/dv~ ~ v~: counts in [0, 1.5] = counts in [2, 2.4] * 1.5^2 / (2.4^2 - 2^2)
        extrap = n_hi * VT_MAX ** 2 / (TAILWIN[1] ** 2 - TAILWIN[0] ** 2)
        info["unbound_bound"] = dict(n_Mtot_lt_0p8=n_all, n_in_window=n_win, n_in_2_2p4=n_hi,
                                     implied_max_contaminants_in_window=float(extrap),
                                     implied_max_contamination_frac=float(extrap / n_win) if n_win else None)
        # contamination needed to mimic the reported boost, for each statistic
        hb = np.histogram(P["v"][(P["b"] == bn) & (P["R"] < 0.01)], GRID)[0].astype(float)
        if hb.sum() > 50:
            vb = P["v"][(P["b"] == bn) & (P["R"] < 0.01)] * BOOST
            hboost = np.histogram(vb[vb < VT_MAX], GRID)[0].astype(float)
            med0, tail0 = hstats(hb); medB, tailB = hstats(hboost)
            info["mimic_boost"] = dict(median_now=med0, median_if_boosted=medB, tail_now=tail0, tail_if_boosted=tailB,
                                       frac_needed_median=frac_needed(hb, lambda h: hstats(h)[0] >= medB),
                                       frac_needed_tail=frac_needed(hb, lambda h: hstats(h)[1] >= tailB))
        out["bins"][bn] = info

    eff = {}
    refs = ["mid", "high"] if conv == "chae_like" else ["mid"]
    for ref in refs:
        for t in TREAT:
            eff[f"delta_med[{t}] low-{ref}"] = summary(lambda x: np.log10(x[(t, "low")][0]) - np.log10(x[(t, ref)][0]))
            eff[f"delta_tail[{t}] low-{ref}"] = summary(lambda x: x[(t, "low")][1] - x[(t, ref)][1])
        for i, key in ((0, "delta_med"), (1, "delta_tail")):
            f = (lambda a, b: np.log10(a) - np.log10(b)) if i == 0 else (lambda a, b: a - b)
            D = lambda x, t: f(x[(t, "low")][i], x[(t, ref)][i])
            eff[f"{key} low-{ref}: contamination effect (none minus none-shift)"] = summary(lambda x: D(x, "none") - D(x, "none-shift"))
            eff[f"{key} low-{ref}: R<0.01 cut vs empirical correction (R<0.01 minus none-shift)"] = summary(lambda x: D(x, "R<0.01") - D(x, "none-shift"))
            eff[f"{key} low-{ref}: residual after R<0.01 (R<0.01 minus R<0.01-shift)"] = summary(lambda x: D(x, "R<0.01") - D(x, "R<0.01-shift"))
            eff[f"{key} low-{ref}: R<0.001 vs R<0.1"] = summary(lambda x: D(x, "R<0.001") - D(x, "R<0.1"))
    # worst case for ALL unbound contaminants: assume every pair in 2 < v~ < 2.4 is unbound, remove the implied
    # v~-shaped population from each bin (R < 0.01) and see how far the low-vs-ref statistics move
    hc = CEN / CEN.sum()
    def corrected(bn, remove):
        h = np.histogram(P["v"][(P["b"] == bn) & (P["R"] < 0.01)], GRID)[0].astype(float)
        f = out["bins"][bn]["unbound_bound"]["implied_max_contamination_frac"] or 0.0
        return hstats(h - f * h.sum() * hc) if remove else hstats(h)
    for ref in refs:
        if out["bins"][ref]["unbound_bound"]["n_in_window"] == 0:
            continue
        (m0l, t0l), (m0r, t0r) = corrected("low", False), corrected(ref, False)
        (m1l, t1l), (m1r, t1r) = corrected("low", True), corrected(ref, True)
        eff[f"delta_med low-{ref}: worst-case effect of all unbound pairs (as observed minus with them removed)"] = dict(
            value=float((np.log10(m0l) - np.log10(m0r)) - (np.log10(m1l) - np.log10(m1r))), err=float("nan"), ci68=None)
        eff[f"delta_tail low-{ref}: worst-case effect of all unbound pairs (as observed minus with them removed)"] = dict(
            value=float((t0l - t0r) - (t1l - t1r)), err=float("nan"), ci68=None)
    out["effects"] = eff
    return out


def main():
    r, s = load("real"), load("shift")
    os.makedirs("results", exist_ok=True)
    out = {"validation": validate_shift(r, s), "boost_scale": BOOST, "B": B,
           "chae_like": run("chae_like", r, s, select_chae),
           "banik_like": run("banik_like", r, s, select_banik)}
    json.dump(out, open("results/ca_budget.json", "w"), indent=1, default=float)
    print(json.dumps(out["validation"], indent=0))
    for conv in ("chae_like", "banik_like"):
        o = out[conv]
        print(f"== {conv}: {o['n_selected']} real, {o['n_shift_selected']} shifted pairs selected (no R cut)")
        for bn, info in o["bins"].items():
            n = info["none"]
            print(f"  {bn:4s}: N {n['n_real']:6d} shift {n['n_shift']:3d} f_ca {n['contamination_frac']:.1e} (95%UL {n['contamination_frac_95ul']:.1e})"
                  f" med {n['median']['value']:.4f}+-{n['median']['err']:.4f} tail {n['tail']['value']:.4f}+-{n['tail']['err']:.4f}")
            print(f"        unbound bound: {info['unbound_bound']}")
            if "mimic_boost" in info:
                print(f"        mimic boost: {info['mimic_boost']}")
        for k, val in o["effects"].items():
            print(f"    {k:85s} {val['value']:+.4f} +- {val['err']:.4f}")


if __name__ == "__main__":
    main()
