"""Systematic (d) as a function of projected separation: chance-alignment fraction (shifted catalogue) and the empirical
upper bound on all unbound pairs (2 < v~ < 2.4, M_tot < 0.8, extrapolated into v~ < 1.5 with dN/dv~ ~ v~), for the
Chae-like and Banik-like cuts with the separation limits widened to 0.2-100 kau (so the trend past 30 kau is visible)."""
import json
import numpy as np
from scipy.stats import chi2
from common import load, select_chae, select_banik, VT_MAX

EDGES = [200, 500, 1000, 2000, 5000, 10000, 20000, 30000, 50000, 100000]


def widen(sel):
    def f(df):
        s = df.s_au.copy()
        df = df.copy()
        df["s_au"] = np.clip(s, 2001, 29999)          # neutralise the convention's own separation cut ...
        m = sel(df)
        return m & (s.values > 200) & (s.values < 100000)   # ... and apply 0.2-100 kau instead
    return f


def main():
    r, s = load("real"), load("shift")
    out = {}
    for conv, sel in (("chae_like", select_chae), ("banik_like", select_banik)):
        mr, ms = widen(sel)(r), widen(sel)(s)
        rows = []
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            br = mr & (r.s_au.values > lo) & (r.s_au.values < hi); bs = ms & (s.s_au.values > lo) & (s.s_au.values < hi)
            row = dict(s_lo=lo, s_hi=hi)
            for tag, rc in (("all", np.inf), ("R<0.01", 0.01)):
                nr = int((br & (r.R_chance_align.values < rc)).sum()); ns = int((bs & (s.R_chance_align.values < rc)).sum())
                row[tag] = dict(n_real=nr, n_shift=ns, f_ca=ns / nr if nr else None,
                                f_ca_95ul=float(chi2.ppf(0.95, 2 * (ns + 1)) / 2 / nr) if nr else None)
            m = br & (r.R_chance_align.values < 0.01) & (r.M_tot.values < 0.8)
            v = r.vt.values
            n_win, n_hi = int((m & (v < VT_MAX)).sum()), int((m & (v > 2) & (v < 2.4)).sum())
            row["unbound_bound"] = dict(n_in_window=n_win, n_in_2_2p4=n_hi,
                                        max_frac=(n_hi * VT_MAX ** 2 / (2.4 ** 2 - 2 ** 2) / n_win) if n_win else None)
            rows.append(row)
        out[conv] = rows
        print(f"== {conv}")
        print(f"{'s [kau]':>12s} {'N':>6s} {'Nshift':>6s} {'f_ca':>9s} {'95%UL':>9s} | {'N(R<.01)':>8s} {'Nsh':>4s} {'95%UL':>9s} | unbound max frac (n_hi/n_win)")
        for w in rows:
            a, b, u = w["all"], w["R<0.01"], w["unbound_bound"]
            fmt = lambda x: f"{x:9.1e}" if x is not None else f"{'-':>9s}"
            print(f"{w['s_lo']/1e3:5.1f}-{w['s_hi']/1e3:5.1f} {a['n_real']:6d} {a['n_shift']:6d} {fmt(a['f_ca'])} {fmt(a['f_ca_95ul'])} | {b['n_real']:8d} {b['n_shift']:4d} {fmt(b['f_ca_95ul'])} |"
                  f" {fmt(u['max_frac'])} ({u['n_in_2_2p4']}/{u['n_in_window']})")
    json.dump(out, open("results/ca_vs_sep.json", "w"), indent=1)


if __name__ == "__main__":
    main()
