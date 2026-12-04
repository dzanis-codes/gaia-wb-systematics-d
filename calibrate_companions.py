"""Calibrate the hidden-companion fraction f_pop of each mock variant against the data, then read off the companion effect
on the common statistic at the calibrated f_pop.

Calibrators (none uses the low or mid bin's velocities, so none presumes an answer about gravity there):
  ruwe1.4 / ruwe1.2   fraction of pairs with both RUWE < 1.4 (1.2), per bin, pairs wider than 6" (no blending);
                      fitted jointly over the three bins (least squares in f_pop)
  t2_high             high-bin tail N(1.5 <= v~ < 2.0) / N(v~ < 1.5), M_tot < 1.2 (Newtonian regime for both camps)
Reads results/mock_companions.json; writes results/calibrate_companions.json.
"""
import json
import numpy as np
from common import load, select_chae, BINS

KEYS = ["change_dmed_lm", "change_dmed12_lm", "change_dtail_lm", "change_med_low", "ruwe<1.4:cut_change_dmed_lm",
        "ruwe<1.2:cut_change_dmed_lm", "ruwe<1.4:change_dmed_lm_vs_f0_uncut"]


def data_targets():
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    lg, v, M = df.log_gN.values, df.vt.values, df.M_tot.values
    lo, hi = BINS["high"]
    k = A & (lg > lo) & (lg < hi) & (M < 1.2)
    n_in, n_t = int(np.sum(k & (v < 1.5))), int(np.sum(k & (v >= 1.5) & (v < 2.0)))
    t2 = n_t / n_in
    return dict(t2_high=t2, t2_high_err=float(np.sqrt(n_t) / n_in), n_in=n_in, n_tail=n_t)


def interp_f(fs, y, target):
    """f where y(f) crosses target (y monotonic in f on the grid); NaN if outside."""
    y = np.asarray(y)
    if not (min(y) <= target <= max(y)):
        return np.nan
    order = np.argsort(y)
    return float(np.interp(target, y[order], np.asarray(fs)[order]))


def main():
    mock = json.load(open("results/mock_companions.json"))
    tg = mock["data_targets"]
    dt = data_targets()
    out = dict(data=dict(ruwe=tg, **dt), variants={})
    print(f"data: t2_high {dt['t2_high']:.4f}+-{dt['t2_high_err']:.4f} (N {dt['n_in']}); "
          + " ".join(f"{bn} both<1.4 {tg[bn + ':both<1.4']:.3f}" for bn in BINS))
    for name, V in mock["variants"].items():
        g = V["grid"]
        fs = np.array(sorted(float(f) for f in g))
        key = lambda f: f"{f}" if f"{f}" in g else f"{round(f, 3)}"
        res = {"hidden_frac_at_fpop1": V["hidden_frac_at_fpop1"]}
        cal = {}
        for X in (1.4, 1.2):
            # joint least squares over bins
            chi = [sum((g[key(f)]["keep"][bn][str(X)] - tg[f"{bn}:both<{X}"]) ** 2 for bn in BINS) for f in fs]
            fine = np.linspace(0, 1, 1001)
            cal[f"ruwe{X}"] = float(fine[np.argmin(np.interp(fine, fs, chi))])
            for bn in BINS:
                kp = [g[key(f)]["keep"][bn][str(X)] for f in fs]
                cal[f"ruwe{X}:{bn}"] = interp_f(fs, kp, tg[f"{bn}:both<{X}"])
        t2 = [g[key(f)]["t2_high"][0] for f in fs]
        cal["t2_high"] = interp_f(fs, t2, dt["t2_high"])
        cal["t2_high_lo"] = interp_f(fs, t2, dt["t2_high"] - dt["t2_high_err"])
        cal["t2_high_hi"] = interp_f(fs, t2, dt["t2_high"] + dt["t2_high_err"])
        res["f_cal"] = cal
        res["at_f_cal"] = {}
        for c in ("ruwe1.4", "ruwe1.2", "t2_high"):
            f = cal[c]
            if not np.isfinite(f):
                continue
            res["at_f_cal"][c] = {k: [float(np.interp(f, fs, [g[key(x)][k][0] for x in fs])),
                                      float(np.interp(f, fs, [g[key(x)][k][1] for x in fs]))] for k in KEYS}
            res["at_f_cal"][c]["hidden_frac"] = {bn: float(f * V["hidden_frac_at_fpop1"][bn]) for bn in BINS}
        out["variants"][name] = res
        r = res["at_f_cal"]
        fmt = lambda c: (f"f={cal[c]:.2f} -> d(dmed) {r[c]['change_dmed_lm'][0]:+.4f}+-{r[c]['change_dmed_lm'][1]:.4f}"
                         if c in r else f"f={cal[c]} (out of range)")
        print(f"{name:14s} ruwe1.4 {fmt('ruwe1.4')} | ruwe1.2 {fmt('ruwe1.2')} | t2_high {fmt('t2_high')}"
              f"  [per-bin f(1.4) {cal['ruwe1.4:low']:.2f}/{cal['ruwe1.4:mid']:.2f}/{cal['ruwe1.4:high']:.2f}]")
    json.dump(out, open("results/calibrate_companions.json", "w"), indent=1)


if __name__ == "__main__":
    main()
