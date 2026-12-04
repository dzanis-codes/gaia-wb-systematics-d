"""Figure 7: projection and line-of-sight effects. Left: change of the Newtonian expectation of delta_med(low-mid) as the
terms are added in the mock (tangential, + systemic RV, + line-of-sight separation), next to the data-side correction
(sign flipped, so equal heights mean the correction removes what the mock adds). Right: the data's excess in the
|cos psi| > 0.9 cell over the best e^alpha fit, against what the projection effects add to that cell in the mock."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#3a9e5c", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
D = json.load(open("results/perspective_data.json")); M = json.load(open("results/perspective_mock.json"))
F = json.load(open("results/perspective_fit.json"))
RUN, LAW = "comp0.6_noise1.0", "hwang_eq29"
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4))

labels = ["tangential\nterm", "+ systemic RV\n(correctable)", "+ line-of-sight\nseparation (full)"]
x = np.arange(3)
for j, (rn, col) in enumerate((("comp0.6_noise1.0", BLUE), ("nocomp_noise1.0", ORANGE))):
    L = M["runs"][rn]["laws"]
    v = [L[f"{LAW}|{m}"]["change_dmed_lm"] for m in ("tan", "same", "full")]
    a1.bar(x + (j - 0.5) * 0.27, [y for y, e in v], 0.27, yerr=[e for y, e in v], color=col, capsize=2,
           label=f"mock, {'companions f_pop 0.6' if j == 0 else 'no companions'}")
T = D["treatments"]
dat = [-T["tangential_only (rv=0 for all)"]["change_dmed_lm"], -T["known_rv + drawn (20 draws)"]["change_dmed_lm"][0]]
a1.plot([0 + 0.27, 1 + 0.27], dat, "D", color=INK, ms=6, label="data: minus the correction's change")
a1.errorbar([1 + 0.27], [dat[1]], [T["known_rv + drawn (20 draws)"]["change_dmed_lm"][1]], color=INK, capsize=2)
a1.axhline(0, color=GREY, lw=0.8)
a1.set_xticks(x); a1.set_xticklabels(labels, fontsize=8.5)
a1.set_ylabel("change of delta_med(low-mid) [dex]")
a1.set_title("projection effects on the common contrast (yardstick 0.078)", fontsize=9.5, color=INK, loc="left")
a1.legend(fontsize=7.5, frameon=False, loc="upper left")

bins = ["low", "mid", "high"]; xb = np.arange(3)
for j, (rn, col) in enumerate((("comp0.6_noise1.0", BLUE), ("nocomp_noise1.0", ORANGE))):
    r = F["runs"][rn]
    ex = [r["off"]["all"]["fits"][f"hf_{b}"]["excess_frac_cos>0.9"] * 100 for b in bins]
    ch = [r["mock_change_frac_cos>0.9"][LAW][b] for b in bins]
    a2.bar(xb + (j - 0.5) * 0.3, ex, 0.3, color=col, alpha=0.35, label=f"data excess over best fit ({'comp.' if j == 0 else 'no comp.'})")
    a2.errorbar(xb + (j - 0.5) * 0.3, [c * 100 for c, e in ch], [e * 100 for c, e in ch], fmt="o", color=col, ms=4, capsize=2,
                label=f"added by projection effects ({'comp.' if j == 0 else 'no comp.'})")
a2.axhline(0, color=GREY, lw=0.8)
a2.set_xticks(xb); a2.set_xticklabels([f"{b} bin" for b in bins])
a2.set_ylabel("fraction of pairs with |cos psi| > 0.9  [%]")
a2.set_title("the radial-alignment excess is not a projection effect", fontsize=9.5, color=INK, loc="left")
a2.legend(fontsize=7, frameon=False, loc="upper right")
fig.tight_layout(); fig.savefig("results/fig7_perspective.png", dpi=150)
