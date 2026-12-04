"""Figure 5: hidden companions. Left: RUWE kept fraction vs companion fraction f_pop (mock, base model) per bin, with the
data levels. Right: change of delta_med(low-mid) vs f_pop for the main mock variants, with the RUWE-calibrated range."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#3a9e5c", "#9c9c9c", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
mock = json.load(open("results/mock_companions.json"))
cal = json.load(open("results/calibrate_companions.json"))
V = mock["variants"]
fs = sorted(V["base"]["grid"], key=float)
x = np.array([float(f) for f in fs])

fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
for bn, col in zip(("low", "mid", "high"), (BLUE, ORANGE, GREEN)):
    a1.plot(x, [V["base"]["grid"][f]["keep"][bn]["1.4"] for f in fs], color=col, lw=2, label=f"mock, {bn} bin")
    a1.axhline(mock["data_targets"][f"{bn}:both<1.4"], color=col, lw=1, ls="--")
a1.set_xlabel("f_pop (systems drawing a companion)"); a1.set_ylabel("fraction with both RUWE < 1.4")
a1.set_title("RUWE calibration (dashed: data, pairs > 6\")", fontsize=9.5, color=INK, loc="left")
a1.legend(fontsize=8, frameon=False)

show = [("base", INK, "-"), ("opik_a", BLUE, "-"), ("logP_mu=4.0", ORANGE, "--"), ("logP_mu=6.0", ORANGE, ":"),
        ("outer_banik", GREEN, "-"), ("noise_x1.3", GREY, "-"), ("light_only", INK2, ":")]
for name, col, ls in show:
    if name not in V:
        continue
    g = V[name]["grid"]
    y = np.array([g[f]["change_dmed_lm"][0] for f in fs]); e = np.array([g[f]["change_dmed_lm"][1] for f in fs])
    a2.plot(x, y, color=col, ls=ls, lw=1.6, label=name)
    a2.fill_between(x, y - e, y + e, color=col, alpha=0.12, lw=0)
fc = [cal["variants"][n]["f_cal"]["ruwe1.4"] for n, _, _ in show if n in cal["variants"]]
a2.axvspan(min(fc), max(fc), color=GREY, alpha=0.15, lw=0, label="calibrated f_pop (all variants)")
a2.axhline(0, color=GREY, lw=0.8)
a2.set_xlabel("f_pop"); a2.set_ylabel("change of delta_med(low-mid) [dex]")
a2.set_title("companion effect on delta_med(low-mid)", fontsize=9.5, color=INK, loc="left")
a2.legend(fontsize=7.5, frameon=False, ncol=2)
fig.tight_layout(); fig.savefig("results/fig5_companions.png", dpi=150)
