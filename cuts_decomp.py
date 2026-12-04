"""Systematic (e), decomposition: for each cut, the data's change of delta_med(low-mid) against the change of its
Newtonian expectation in the forward model (selection effect), and the residual = data change - model change, i.e. the
part of the cut's effect that the modelled systematics (PM noise, hidden companions, projection effects) do not account
for. Errors: data paired bootstrap (+) mock standard error. Also the Chae-like -> Banik-like path, step by step.
Reads results/cuts_data.json and results/cuts_mock.json; writes results/cuts_decomp.json and results/fig8_cuts.png.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FULL = "+comp+proj"
LADDER = ["newton", "+comp", "+comp+proj", "full x1.3"]


def main():
    D = json.load(open("results/cuts_data.json")); M = json.load(open("results/cuts_mock.json"))
    out = {"scans": {}, "path_steps": {}}
    print(f"{'cut':14s} {'data':>16s} " + " ".join(f"{c:>9s}" for c in LADDER) + f" {'residual vs full':>18s}")
    for fam, cuts in D["scans"].items():
        for c in cuts:
            nm = "+" + c; d = D["scan_changes"][nm]
            mk = {k: M["runs"][k]["scan_changes"][nm]["change"] for k in M["runs"]}
            res = d["change"] - mk[FULL][0]; err = float(np.hypot(d["err"], mk[FULL][1]))
            out["scans"][nm] = dict(family=fam, data=[d["change"], d["err"]], kept_low=d["kept_low"], kept_mid=d["kept_mid"],
                                    model={k: v[:2] for k, v in mk.items()}, residual=[res, err], pull=res / err if err > 0 else 0.0)
            print(f"{nm:14s} {d['change']:+.4f}+-{d['err']:.4f} " + " ".join(f"{mk[k][0]:+9.4f}" for k in LADDER)
                  + f"  {res:+.4f}+-{err:.4f} ({res/err:+.1f}s)")
    chi = []
    for st in D["path"][1:]:
        d = D["path_steps"][st]; mk = {k: M["runs"][k]["path_steps"][st] for k in M["runs"]}
        res = d["change"] - mk[FULL][0]; err = float(np.hypot(d["err"], mk[FULL][1]))
        out["path_steps"][st] = dict(data=[d["change"], d["err"]], model={k: v[:2] for k, v in mk.items()}, residual=[res, err])
        if err > 0:
            chi.append((res / err) ** 2)
    dt = D["path_total"]; mt = {k: M["runs"][k]["path_total"][:2] for k in M["runs"]}
    out["path_total"] = dict(data=[dt["change"], dt["err"]], model=mt,
                             residual=[dt["change"] - mt[FULL][0], float(np.hypot(dt["err"], mt[FULL][1]))],
                             explained_fraction={k: mt[k][0] / dt["change"] for k in mt})
    out["path_chi2"] = dict(chi2=float(np.sum(chi)), n=len(chi))
    print("path total:", out["path_total"], "\npath residual chi2:", out["path_chi2"])
    json.dump(out, open("results/cuts_decomp.json", "w"), indent=1)

    # figure
    BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#3a9e5c", "#9c9c9c", "#191919", "#666666"
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw=dict(width_ratios=[1.6, 1]))
    names = list(out["scans"]); x = np.arange(len(names))
    dd = np.array([out["scans"][n]["data"] for n in names]); mf = np.array([out["scans"][n]["model"][FULL] for n in names])
    mn = np.array([out["scans"][n]["model"]["newton"] for n in names])
    a1.errorbar(x, dd[:, 0], dd[:, 1], fmt="o", color=INK, ms=4, capsize=2, label="data (paired bootstrap)", zorder=3)
    a1.plot(x, mf[:, 0], "_", color=BLUE, ms=14, mew=2.5, label="full model: noise + companions + projection", zorder=4)
    a1.plot(x, mn[:, 0], "_", color=ORANGE, ms=10, mew=1.5, label="noise only (Newtonian orbits)", zorder=4)
    fam = [out["scans"][n]["family"] for n in names]
    for i in range(1, len(names)):
        if fam[i] != fam[i - 1]:
            a1.axvline(i - 0.5, color=GREY, lw=0.6)
    a1.axhline(0, color=GREY, lw=0.8)
    a1.set_xticks(x); a1.set_xticklabels([n[1:] for n in names], rotation=70, fontsize=7.5)
    a1.set_ylabel("change of delta_med(low-mid) [dex]")
    a1.set_title("one cut at a time on the Chae-like sample: data vs. expected selection effect", fontsize=9.5, color=INK, loc="left")
    a1.legend(fontsize=7.5, frameon=False, loc="upper left")
    steps = D["path"][1:]
    cd = np.concatenate([[0], np.cumsum([out["path_steps"][s]["data"][0] for s in steps])])
    xs = np.arange(len(steps) + 1)
    a2.plot(xs, cd, "o-", color=INK, ms=3.5, lw=1.2, label="data")
    for k, col, ls in (("newton", ORANGE, ":"), (FULL, BLUE, "-"), ("full x1.3", GREEN, "--")):
        cm = np.concatenate([[0], np.cumsum([out["path_steps"][s]["model"][k][0] for s in steps])])
        a2.plot(xs, cm, ls, color=col, lw=1.4, label={"newton": "noise only", FULL: "full model", "full x1.3": "full model, PM errors x1.3"}[k])
    a2.errorbar([xs[-1]], [cd[-1]], [out["path_total"]["data"][1]], color=INK, capsize=3)
    a2.set_xticks(xs); a2.set_xticklabels(["Chae-like"] + [s.replace("path: ", "") for s in steps], rotation=70, fontsize=7)
    a2.set_ylabel("cumulative change of delta_med(low-mid) [dex]"); a2.axhline(0, color=GREY, lw=0.8)
    a2.set_title("Chae-like -> Banik-like, cumulative", fontsize=9.5, color=INK, loc="left")
    a2.legend(fontsize=7.5, frameon=False, loc="lower left")
    fig.tight_layout(); fig.savefig("results/fig8_cuts.png", dpi=150)


if __name__ == "__main__":
    main()
