"""Figure 4: what the sigma(v~) cut removes, low-acceleration bin, Chae-like sample (R < 0.01).
Cumulative v~ distributions of pairs the cut keeps, pairs it removes, and kept pairs given the removed pairs' noise."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX
import noise_match as N

BLUE, ORANGE, GREY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
rng = np.random.default_rng(20261208)
df = load("real")
A = select_chae(df) & (df.R_chance_align.values < 0.01)
cut = (df.sig_vt <= 0.1 * np.maximum(1, df.vt / 2)).values
vec, S = N.vt_vectors(df)
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for ax, bn in zip(axes, ("low", "mid")):
    lo, hi = BINS[bn]
    inb = A & (df.log_gN.values > lo) & (df.log_gN.values < hi) & (df.M_tot.values < MTOT_MAX)
    ki, ri = np.flatnonzero(inb & cut), np.flatnonzero(inb & ~cut)
    sims = []
    for _ in range(30):
        p = rng.choice(ki, len(ri))
        sims.append(np.hypot(*(vec[p] + N.draw(S[ri] - S[p], rng)).T))
    sim = np.concatenate(sims)
    x = np.linspace(0, VT_MAX, 301)
    cdf = lambda v: np.searchsorted(np.sort(v[v < VT_MAX]), x) / (v < VT_MAX).sum()
    vt = df.vt.values
    ax.plot(x, cdf(vt[ki]), color=BLUE, lw=2, label=f"kept by the cut (N={(vt[ki] < VT_MAX).sum()})")
    ax.plot(x, cdf(vt[ri]), color=ORANGE, lw=2, label=f"removed by the cut (N={(vt[ri] < VT_MAX).sum()})")
    ax.plot(x, cdf(sim), color=INK2, lw=1.4, ls="--", label="kept pairs + removed pairs' noise")
    ax.axhline(0.5, color=GREY, lw=0.8)
    ax.set_xlabel("v~"); ax.set_title(f"Chae-like, {bn}-acceleration bin", fontsize=9.5, color=INK, loc="left")
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")
axes[0].set_ylabel("cumulative fraction (window v~ < 1.5)")
fig.tight_layout(); fig.savefig("results/fig4_sigma_cut_noise.png", dpi=150)
