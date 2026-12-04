"""Figure 6: eccentricity. Left: alpha fitted from |cos psi| per separation bin (this work: all cells and without the
|cos psi| > 0.9 cell; companions at the calibrated rate, catalogued noise) against Hwang et al. 2022 Table 1 and the
priors. Right: data minus best-fit model per |cos psi| cell (pulls), per acceleration bin."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ecc_prior as EP

BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#3a9e5c", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
E = json.load(open("results/ecc_prior.json")); F = json.load(open("results/ecc_fit.json"))
RUN = "comp0.6_noise1.0"
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4))

w = np.linspace(2.0, 4.6, 200)
a1.plot(w, EP.law("hwang_eq29", 10 ** w), color=INK, lw=1.5, label="Hwang+22 Eq. 29 fit")
a1.plot(w, EP.law("saturating_1.2", 10 ** w), color=INK2, lw=1.2, ls=":", label="saturating law (companion mock)")
a1.axhline(2.0, color=GREY, lw=1, ls="--"); a1.text(2.02, 2.03, "Banik+24 flat-prior gamma ~ 2", fontsize=7.5, color=INK2)
hw = [(lo + hi) / 2 for (lo, hi), v in EP.HWANG_T1 if lo >= 2.0]
a1.plot(hw, [v for (lo, hi), v in EP.HWANG_T1 if lo >= 2.0], "s", color=GREY, ms=5, label="Hwang+22 Table 1")
for mk, col, dx in (("all", BLUE, -0.03), ("drop>0.9", ORANGE, 0.03)):
    f = F["runs"][RUN]["masks"][mk]["fits"]
    xs = [(lo + hi) / 2 + dx for sb, (lo, hi) in EP.SBINS.items()]
    a1.errorbar(xs, [f[f"hf_{sb}"]["alpha"] for sb in EP.SBINS], [f[f"hf_{sb}"]["boot_sd"] for sb in EP.SBINS],
                fmt="o", color=col, ms=4, capsize=2, label=f"this work, psi fit ({mk} cells)")
a1.set_xlabel("log10 s [au]"); a1.set_ylabel("alpha  (p(e) ∝ e^alpha)"); a1.set_ylim(0, 2.3)
a1.set_title("eccentricity index vs separation", fontsize=9.5, color=INK, loc="left")
a1.legend(fontsize=7, frameon=False, loc="lower right")

G = E["runs"][RUN]["grid"]; grid = np.array(E["runs"][RUN]["alpha_grid"])
cen = 0.5 * (EP.CB[1:] + EP.CB[:-1])
for bn, col, dx in (("low", BLUE, -0.02), ("mid", ORANGE, 0.0), ("high", GREEN, 0.02)):
    hk = f"hf_{bn}"; n = np.array(E["data"][hk]); N = n.sum(); a = F["runs"][RUN]["masks"]["all"]["fits"][hk]["alpha"]
    P = np.array([np.interp(a, grid, [G[f"{round(x, 2)}"][hk][k] for x in grid]) for k in range(10)]); P /= P.sum()
    a2.plot(cen + dx, (n - N * P) / np.sqrt(N * P), "o-", color=col, ms=4, lw=1, label=f"{bn} bin (alpha = {a:.2f})")
a2.axhline(0, color=GREY, lw=0.8)
a2.set_xlabel("|cos psi|  (1 = motion along the separation)"); a2.set_ylabel("(data - model) / sqrt(model)")
a2.set_title("residuals of the best e^alpha fit (all cells)", fontsize=9.5, color=INK, loc="left")
a2.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig("results/fig6_eccentricity.png", dpi=150)
