"""Claim-1 diagnostic: what the sigma(v~) cut removes on the Chae-like sample (R < 0.01).
Per acceleration bin (v~ < VT_MAX, M_tot < MTOT_MAX): fraction of pairs removed, median PM and parallax terms of
sigma(v~) in v~ units, and the cut's pass rate in bins of observed v~. Writes results/diag_cut.json."""
import json
import numpy as np
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX

df = load("real")
A = select_chae(df) & (df.R_chance_align.values < 0.01)
vt, sig = df.vt.values, df.sig_vt.values
cut = sig <= 0.1 * np.maximum(1, vt / 2)
w1, w2 = 1 / df.parallax_error1.values ** 2, 1 / df.parallax_error2.values ** 2
plx_term = vt * 1.5 * (1 / np.sqrt(w1 + w2)) / df.plx_bar.values
pm_term = np.sqrt(np.maximum(sig ** 2 - plx_term ** 2, 0))
edges = np.linspace(0, VT_MAX, 7)
out = {}
for bn, (lo, hi) in BINS.items():
    m = A & (df.log_gN.values > lo) & (df.log_gN.values < hi) & (df.M_tot.values < MTOT_MAX) & (vt < VT_MAX)
    idx = np.digitize(vt[m], edges) - 1
    out[bn] = dict(n=int(m.sum()), frac_removed=float(1 - cut[m].mean()),
                   median_plx_term=float(np.median(plx_term[m])), median_pm_term=float(np.median(pm_term[m])),
                   vt_edges=edges.tolist(),
                   pass_rate_by_vt=[float(cut[m][idx == i].mean()) for i in range(len(edges) - 1)])
json.dump(out, open("results/diag_cut.json", "w"), indent=1)
for bn, d in out.items():
    print(bn, d["n"], f"removed {d['frac_removed']:.2f}  plx {d['median_plx_term']:.4f}  pm {d['median_pm_term']:.3f}",
          "pass by v~:", " ".join(f"{p:.2f}" for p in d["pass_rate_by_vt"]))
