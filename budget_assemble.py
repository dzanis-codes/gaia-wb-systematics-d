"""Combined budget: assemble the per-systematic entries on delta_med(low-mid) and the offset of the data from the
Newtonian expectation under each sample convention and template choice.

Reads results/cuts_data.json (data contrast per sample, paired bootstrap) and results/budget_mock.json (Newtonian
expectation per sample, template rung and eccentricity law). Writes results/budget.json and results/fig9_budget.png.

Offset O = delta_med(data) - delta_med(Newtonian expectation), same sample, same cuts.
  stat : the data's bootstrap error (the expectation's Monte Carlo error is added in quadrature)
  sys  : uncertainty of the full template, from
         - eccentricity law: half the spread over the four laws (full rung)
         - companions: half the spread of f_pop = 0.4 ... 0.8 (Hwang Eq. 29, full rung)
         - PM-error scale: |full x1.3 - full|
         - chance alignments: 0.001 (9733a059)
  ecc_meas : the one-sided term from 37ad1877 (a psi-measured low-vs-mid eccentricity difference would raise the
         expectation by 0 ... +0.013, i.e. lower O by up to 0.013); reported separately, not folded into sys.
No statement about which gravity law the offsets favour is made or implied.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YARD = 0.078
BASELAW = "hwang_eq29"
LAWS = ["hwang_eq29", "saturating_1.2", "const=1.0", "const=2.0"]
LADDER = ["bare", "noise", "+comp", "full"]
ECC_MEAS = 0.013
CA = 0.001

# per-systematic entries already published on this statistic (Chae-like sample), for the budget table
PUBLISHED = [
    ("(d) chance alignments and unbound pairs", "9733a059", "+0.0003 (worst case all unbound: <= 10% of the yardstick)"),
    ("PM noise inflation of v~", "3f1f883b", "+0.013 (SIMEX on the data); the v~-uncertainty cut removes 55-75% of it"),
    ("(a) hidden inner companions", "7a7f8da5", "-0.009 +- 0.002 (variants -0.004 ... -0.016)"),
    ("(b) eccentricity prior", "37ad1877", "<= 0.005 between published priors; 0 ... +0.013 if the psi-measured difference is real"),
    ("(c) projection and line-of-sight effects", "3f722f84", "+0.0135 ... +0.0140 (+0.005 correctable with RVs)"),
    ("(e) sample conventions", "789c5ef6", "Chae-like -> Banik-like -0.024 +- 0.011 in the data, -0.021 +- 0.003 expected"),
]


def main():
    D = json.load(open("results/cuts_data.json")); B = json.load(open("results/budget_mock.json"))
    path = B["path"]; banik = path[-1]
    E = B["dmed_lm"]
    exp_ = lambda L, rn, nm: E[f"{L}|{rn}"][nm]
    out = {"published_entries": PUBLISHED, "ladder": {}, "offsets": {}, "path_offsets": {}}

    def sysbudget(nm):
        full = [exp_(L, "full", nm)[0] for L in LAWS]
        f = [exp_(BASELAW, r, nm)[0] for r in ("full f0.4", "full", "full f0.8")]
        terms = dict(eccentricity_law=(max(full) - min(full)) / 2, companions_fpop=(max(f) - min(f)) / 2,
                     pm_error_scale=abs(exp_(BASELAW, "full x1.3", nm)[0] - exp_(BASELAW, "full", nm)[0]), chance_alignments=CA)
        terms["total"] = float(np.sqrt(sum(v ** 2 for v in terms.values())))
        return {k: float(v) for k, v in terms.items()}

    for nm, label in (("base", "Chae-like"), ("+sig_vt", "Chae-like + sigma(v~) cut"), (banik, "Banik-like")):
        dd, de = D["samples"][nm]["dmed_lm"], D["samples"][nm]["dmed_lm_err"]
        sy = sysbudget(nm)
        o = {"data": [dd, de], "sys_terms": sy, "by_template": {}}
        for L in LAWS:
            for rn in ["bare", "noise", "+comp", "full", "full x1.3"]:
                m = exp_(L, rn, nm)
                stat = float(np.hypot(de, m[1]))
                o["by_template"][f"{L}|{rn}"] = dict(expectation=m[:2], offset=dd - m[0], stat=stat, z_stat=(dd - m[0]) / stat)
        for rn in ("full f0.4", "full f0.8", "noise+proj"):
            m = exp_(BASELAW, rn, nm); stat = float(np.hypot(de, m[1]))
            o["by_template"][f"{BASELAW}|{rn}"] = dict(expectation=m[:2], offset=dd - m[0], stat=stat, z_stat=(dd - m[0]) / stat)
        h = o["by_template"][f"{BASELAW}|full"]
        tot = float(np.hypot(h["stat"], sy["total"]))
        o["headline"] = dict(offset=h["offset"], stat=h["stat"], sys=sy["total"], ecc_meas_one_sided=-ECC_MEAS, total=tot,
                             z_total=h["offset"] / tot, offset_range=[h["offset"] - sy["total"] - ECC_MEAS, h["offset"] + sy["total"]],
                             offset_over_yardstick=h["offset"] / YARD)
        # ladder (expectation as ingredients are added, Eq. 29), for the waterfall
        out["ladder"][label] = {rn: exp_(BASELAW, rn, nm)[:2] for rn in LADDER + ["noise+proj", "full x1.3"]}
        out["offsets"][label] = o
    for st in path:
        dd, de = D["samples"][st]["dmed_lm"], D["samples"][st]["dmed_lm_err"]
        out["path_offsets"][st] = {rn: dict(offset=dd - exp_(BASELAW, rn, st)[0], stat=float(np.hypot(de, exp_(BASELAW, rn, st)[1])))
                                   for rn in ("bare", "noise", "full")}
        out["path_offsets"][st]["sys_full"] = sysbudget(st)["total"]
    json.dump(out, open("results/budget.json", "w"), indent=1)

    for label, o in out["offsets"].items():
        print(f"== {label}: data {o['data'][0]:+.4f}+-{o['data'][1]:.4f}   sys terms " + ", ".join(f"{k} {v:.4f}" for k, v in o["sys_terms"].items()))
        for kk, v in o["by_template"].items():
            if kk.startswith(BASELAW) or kk.endswith("|full"):
                print(f"   {kk:28s} exp {v['expectation'][0]:+.4f}+-{v['expectation'][1]:.4f}  offset {v['offset']:+.4f}+-{v['stat']:.4f} ({v['z_stat']:+.1f}s stat)")
        hd = o["headline"]
        print(f"   HEADLINE offset {hd['offset']:+.4f} +- {hd['stat']:.4f} stat +- {hd['sys']:.4f} sys (-{ECC_MEAS} one-sided ecc) -> {hd['z_total']:+.1f} sigma; range {hd['offset_range'][0]:+.4f} .. {hd['offset_range'][1]:+.4f}; /yardstick {hd['offset_over_yardstick']:+.2f}")
    print("path offsets (bare / noise / full):")
    for st, v in out["path_offsets"].items():
        print(f"   {st:40s} " + "  ".join(f"{rn} {v[rn]['offset']:+.4f}+-{v[rn]['stat']:.4f}" for rn in ("bare", "noise", "full")) + f"  sys {v['sys_full']:.4f}")

    # figure
    BLUE, ORANGE, GREEN, GREY, INK, INK2 = "#257de0", "#f47230", "#3a9e5c", "#9c9c9c", "#191919", "#666666"
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": GREY, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw=dict(width_ratios=[1.15, 1]))
    steps = ["bare", "noise", "+comp", "full"]
    names = ["Newtonian orbits\n(no noise)", "+ PM noise", "+ hidden\ncompanions", "+ projection\n(full template)"]
    for j, (label, col) in enumerate((("Chae-like", BLUE), ("Banik-like", ORANGE))):
        lad = out["ladder"][label]; xs = np.arange(4) + (j - 0.5) * 0.36
        y = [lad[s][0] for s in steps]
        prev = 0.0
        for i, s in enumerate(steps):
            a1.bar(xs[i], y[i] - prev, 0.34, bottom=prev, color=col, alpha=0.85 if i in (0, 3) else 0.45)
            prev = y[i]
        o = out["offsets"][label]
        sy = o["sys_terms"]["total"]
        a1.add_patch(plt.Rectangle((xs[3] - 0.17, y[3] - sy), 0.34, 2 * sy, fill=False, hatch="///", ec=col, lw=0))
        a1.errorbar([4.0 + (j - 0.5) * 0.36], [o["data"][0]], [o["data"][1]], fmt="D", color=col, ms=6, capsize=3,
                    label=f"{label}: data ± stat; template ± sys (hatched)")
    a1.axhline(0, color=GREY, lw=0.8)
    a1.set_xticks(list(range(4)) + [4]); a1.set_xticklabels(names + ["data"], fontsize=8)
    a1.set_ylabel("delta_med(low-mid) [dex]")
    a1.set_ylim(-0.012, 0.044)
    a1.set_title("Newtonian expectation, ingredient by ingredient, vs the data", fontsize=9.5, color=INK, loc="left")
    a1.legend(fontsize=7.5, frameon=False, loc="upper left")
    xs = np.arange(len(path))
    for rn, col, lab in (("bare", GREY, "vs bare template"), ("noise", ORANGE, "vs noise-only template"), ("full", BLUE, "vs full template")):
        oo = np.array([[out["path_offsets"][st][rn]["offset"], out["path_offsets"][st][rn]["stat"]] for st in path])
        a2.errorbar(xs + {"bare": -0.15, "noise": 0, "full": 0.15}[rn], oo[:, 0], oo[:, 1], fmt="o", ms=3.5, capsize=1.5, color=col, label=lab)
    sysf = np.array([out["path_offsets"][st]["sys_full"] for st in path])
    of = np.array([out["path_offsets"][st]["full"]["offset"] for st in path])
    a2.fill_between(xs + 0.15, of - sysf, of + sysf, color=BLUE, alpha=0.15, lw=0, label="full template ± sys")
    a2.axhline(0, color=GREY, lw=0.8)
    a2.set_xticks(xs); a2.set_xticklabels(["Chae-like"] + [p.replace("path: ", "") for p in path[1:]], rotation=70, fontsize=7)
    a2.set_ylabel("data - Newtonian expectation [dex]")
    a2.set_title("offset along the Chae-like -> Banik-like path", fontsize=9.5, color=INK, loc="left")
    a2.legend(fontsize=7.5, frameon=False, loc="upper right")
    fig.tight_layout(); fig.savefig("results/fig9_budget.png", dpi=150)


if __name__ == "__main__":
    main()
