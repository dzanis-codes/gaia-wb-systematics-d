"""Figures for RESULTS.md from results/ca_budget.json, results/bridge.json and the catalogues."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import load, select_chae, BINS

BLUE, ORANGE, GREY, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#191919", "#666666"
SIGNAL = np.log10(np.sqrt(1.43))
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

ca = json.load(open("results/ca_budget.json"))
br = json.load(open("results/bridge.json"))


def fig_budget():
    E = ca["chae_like"]["effects"]
    rows = []
    for ref in ("mid", "high"):
        rows += [(f"Chance alignments, no R cut (low-{ref})", E[f"delta_med low-{ref}: contamination effect (none minus none-shift)"], BLUE),
                 (f"Residual after R<0.01 (low-{ref})", E[f"delta_med low-{ref}: residual after R<0.01 (R<0.01 minus R<0.01-shift)"], BLUE),
                 (f"R threshold 0.1 -> 0.001 (low-{ref})", E[f"delta_med low-{ref}: R<0.001 vs R<0.1"], BLUE),
                 (f"All unbound pairs, worst case (low-{ref})", E[f"delta_med low-{ref}: worst-case effect of all unbound pairs (as observed minus with them removed)"], ORANGE)]
    rows.append(("Chae-like -> Banik-like cuts (low-mid; unpaired err)", dict(value=br["samples"]["Banik-like"]["delta_med"] - br["samples"]["path: Chae-like (R<0.01)"]["delta_med"],
                                                                     err=np.hypot(br["samples"]["Banik-like"]["delta_med_err"], br["samples"]["path: Chae-like (R<0.01)"]["delta_med_err"])), GREY))
    fig, ax = plt.subplots(figsize=(8, 4.2))
    y = np.arange(len(rows))[::-1]
    for yi, (lab, e, c) in zip(y, rows):
        err = e.get("err")
        ax.errorbar(abs(e["value"]), yi, xerr=None if err is None or not np.isfinite(err) else 2 * err, fmt="o", ms=6, color=c, ecolor=c, elinewidth=2, capsize=0)
    ax.axvline(SIGNAL, color=INK, lw=1.2, ls="--")
    ax.text(SIGNAL - 0.001, y.max() + 0.6, "reported low-acceleration boost\n(g_obs/g_pred = 1.43 -> 0.078 dex)", color=INK, fontsize=8, va="bottom", ha="right")
    ax.set_yticks(y, [r[0] for r in rows], fontsize=8.5)
    ax.set_xlim(-0.003, 0.09); ax.set_ylim(-0.7, y.max() + 1.6)
    ax.set_xlabel("|shift in delta_med| (dex); bars: +-2 sigma, paired bootstrap")
    ax.set_title("Systematic (d) on the Chae-like sample, vs the reported effect", fontsize=10, color=INK, loc="left")
    fig.tight_layout(); fig.savefig("results/fig1_budget.png", dpi=150); plt.close(fig)


def fig_hist():
    r, s = load("real"), load("shift")
    mr, ms = select_chae(r), select_chae(s)
    lo, hi = BINS["low"]
    grid = np.linspace(0, 3, 31)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, (mcut, title) in zip(axes, ((99.0, "all M_tot"), (0.8, "M_tot < 0.8 (complete to v~ = 2.49)"))):
        kr = mr & (r.log_gN > lo) & (r.log_gN < hi) & (r.M_tot < mcut)
        ks = ms & (s.log_gN > lo) & (s.log_gN < hi) & (s.M_tot < mcut)
        hr = np.histogram(r.vt[kr], grid)[0]; hs = np.histogram(s.vt[ks], grid)[0]
        c = 0.5 * (grid[1:] + grid[:-1])
        ax.step(grid[:-1], hr, where="post", color=BLUE, lw=2, label=f"candidates (N={kr.sum()})")
        ax.step(grid[:-1], np.maximum(hs, 0.3), where="post", color=ORANGE, lw=2, label=f"shifted catalogue = chance alignments (N={ks.sum()})")
        if mcut < 1:
            n_hi = ((r.vt[kr] > 2) & (r.vt[kr] < 2.4)).sum()
            k = n_hi / (2.4 ** 2 - 2 ** 2) * 2  # dN/dv~ = k v~ normalised on [2, 2.4]
            ax.plot(c, k * c * (grid[1] - grid[0]), color=INK2, lw=1.2, ls="--", label="worst case: all v~>2 pairs unbound, dN/dv~ ~ v~")
        ax.axvspan(0, 1.5, color="#eef4fc", zorder=-1)
        ax.set_yscale("log"); ax.set_ylim(0.5, 2000); ax.set_xlabel("v~ = v_p / sqrt(G M_tot / s)")
        ax.set_title(f"Chae-like, low bin, {title}", fontsize=9, color=INK, loc="left")
        ax.legend(fontsize=7.5, frameon=False, loc="upper right")
    axes[0].set_ylabel("pairs per 0.1 in v~ (shaded: analysis window)")
    fig.tight_layout(); fig.savefig("results/fig2_vtilde_low_bin.png", dpi=150); plt.close(fig)


def fig_bridge():
    keys = [k for k in br["samples"] if k.startswith("path: ")]
    d = np.array([br["samples"][k]["delta_med"] for k in keys]); e = np.array([br["samples"][k]["delta_med_err"] for k in keys])
    fig, ax = plt.subplots(figsize=(8, 4.2))
    x = np.arange(len(keys))
    ax.errorbar(x, d, yerr=e, fmt="o", ms=6, color=BLUE, ecolor=BLUE, elinewidth=2, capsize=0)
    for i, k in enumerate(keys[1:], 1):
        st = br["path_steps"][k]
        if abs(st["change_delta_med"]) > 2 * st["err"] and abs(st["change_delta_med"]) > 0.005:
            ax.annotate(f"{st['change_delta_med']:+.3f}+-{st['err']:.3f}", (i, d[i]), xytext=(8, 4), textcoords="offset points", fontsize=8, color=INK)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xticks(x, [k.replace("path: ", "") for k in keys], rotation=40, ha="right", fontsize=8)
    ax.set_ylabel("delta_med (low - mid), dex  (+-1 sigma)")
    ax.set_title("Systematic (e) bridge: Chae-like -> Banik-like, one cut at a time (cumulative)", fontsize=10, color=INK, loc="left")
    fig.tight_layout(); fig.savefig("results/fig3_bridge.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    fig_budget(); fig_hist(); fig_bridge()
