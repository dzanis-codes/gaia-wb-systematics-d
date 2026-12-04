"""Camp-matched Newtonian templates on the common statistic delta_med(low-mid).

From the papers' text (see RESULTS_camps.md for sections and equations):
  Chae 2023 mock   : hidden companions (f_multi fitted, 0.39-0.65); NO PM noise added to the mock (Sec. III.4 steps 1-7,
                     Sec. IV.1; Sec. III.3's "sampled taking into account the measured uncertainties" may or may not apply
                     to the mock - both cases run); per-binary Hwang et al. eccentricities; the two stars at different
                     distances only in the ORBITAL term (Eq. 19: the systemic PM is one constant for both stars), so no
                     tangential, RV or systemic line-of-sight term; data not RV-corrected.
  Banik et al. 2024: hidden companions (f_CB free, 0.63); NO noise in the model (Sec. 2.3, 2.4.6), controlled by the
                     sigma(v~) cut; systemic-RV perspective term corrected in the data (Sec. 2.3.1) - equivalent here to
                     including it in the template; tangential term: not determinable from the text (run with and
                     without); no line-of-sight x systemic-motion term in the model (Sec. 3.1.1); eccentricity
                     p(e) ~ e^gamma, gamma fitted ~2.0 (Eq. 17, Table 3).
Same machinery, seed and random-number order as budget_mock.py, so the 'full' rung reproduces results/budget_mock.json.
Projection pieces: tan = T; rv = v_r U; sys_los = full - (T + v_r U) (the line-of-sight term on the systemic motion).
Chae calibrates f_multi so that the template matches the data at high acceleration (Sec. III.2, IV.2); to emulate
that, the log median v~ of every bin is recorded for template and data, and camp_assemble.py interpolates in f.
Writes results/camp_mock.json.
"""
import json, os, time
import numpy as np
import mock_companions as MC
import ecc_prior as EP
import perspective as PS
import perspective_mock as PM
import cuts_defs as CD
from common import load, BINS, VT_MAX, MTOT_MAX

LAWS = ["hwang_eq29", "const=2.0"]
# name: (f_pop, projection pieces, noise factor, laws)
TEMPLATES = {
    "chae: comp, no noise, no proj":           (0.6, (), 0.0, ["hwang_eq29"]),
    "chae: comp f0.4, no noise, no proj":      (0.4, (), 0.0, ["hwang_eq29"]),
    "chae: comp f0.8, no noise, no proj":      (0.8, (), 0.0, ["hwang_eq29"]),
    "chae: comp f1.0, no noise, no proj":      (1.0, (), 0.0, ["hwang_eq29"]),
    "chae: comp, noise, no proj":              (0.6, (), 1.0, ["hwang_eq29"]),
    "banik: comp, no noise, tan+rv":           (0.6, ("tan", "rv"), 0.0, LAWS),
    "banik: comp, no noise, rv":               (0.6, ("rv",), 0.0, LAWS),
    "banik: comp, noise, tan+rv":              (0.6, ("tan", "rv"), 1.0, LAWS),
    "banik: comp f0.4, no noise, tan+rv":      (0.4, ("tan", "rv"), 0.0, ["const=2.0"]),
    "banik: comp f0.8, no noise, tan+rv":      (0.8, ("tan", "rv"), 0.0, ["const=2.0"]),
    "reference: full":                         (0.6, ("tan", "rv", "sys_los"), 1.0, LAWS),
}


def main():
    R_REAL = int(os.environ.get("R_REAL", 32))
    t0 = time.time()
    df = load("real")
    static = CD.static_cuts(df)
    S_all, path = CD.samples()
    S = {n: S_all[n] for n in ["base", "+sig_vt"] + path}
    U = np.logical_or.reduce([np.logical_and.reduce([static[c] for c in cs if c in static]) for cs in S.values()])
    MC.load = lambda tag: df
    t, core, sig_curve, tgt = MC.template(sel=U)
    k = U & (df.log_gN.values > MC.BINS_EXT[0]) & (df.log_gN.values < MC.BINS_EXT[1]) & (df.M_tot.values < 3.0)
    idx = np.flatnonzero(k)
    d = PS.subset(df, k)
    assert len(d) == len(t) and np.allclose(d.s_au.values, t.s_au.values)
    T, Uv, sysv = PS.pair_terms(d)
    rv, has = PS.systemic_rv(d)
    sep = PS.sep_vector(d)
    g = dict(d=d, T=T, U=Uv, sysv=sysv, rv=rv, has=has, sep_unit=sep / np.hypot(*sep.T)[:, None])
    e = CD.per_star_errors(d)
    uwe_fac = np.stack([d.uwe1.values / d.ruwe1.values, d.uwe2.values / d.ruwe2.values], 1)
    G = np.stack([d.phot_g_mean_mag1.values, d.phot_g_mean_mag2.values], 1)
    s = t.s_au.values; n = len(t)
    keep = ["base", "+sig_vt", path[-1]]
    # data: log10 median v~ per bin for the kept samples (as cuts_data.py)
    ed = CD.per_star_errors(df)
    dmu_d = np.stack([(df.pmra1 - df.pmra2).values, (df.pmdec1 - df.pmdec2).values], 1)
    sig_d = CD.sig_vt_of(dmu_d, df.vt.values, ed)
    ru_d = np.stack([df.ruwe1.values, df.ruwe2.values], 1).astype(float)
    uw_d = np.stack([df.uwe1.values, df.uwe2.values], 1).astype(float)
    G_d = np.stack([df.phot_g_mean_mag1.values, df.phot_g_mean_mag2.values], 1).astype(float)
    Md = CD.masks({k_: S[k_] for k_ in keep}, static, CD.dynamic_cuts(df.vt.values, sig_d, ru_d, uw_d / ru_d, G_d, df.M_tot.values))
    wd = (df.vt.values < VT_MAX) & (df.M_tot.values < MTOT_MAX); lgd = df.log_gN.values
    data_bins = {sm: {bn: float(np.log10(np.median(df.vt.values[m & wd & (lgd > lo) & (lgd < hi)]))) for bn, (lo, hi) in BINS.items()}
                 for sm, m in Md.items()}

    keys = [(nm, L) for nm, v in TEMPLATES.items() for L in v[3]]
    res = {kk: {nm: [] for nm in keep} for kk in keys}
    binres = {kk: {nm: {bn: [] for bn in BINS} for nm in keep} for kk in keys}
    rng = np.random.default_rng(20261250)              # as budget_mock.py
    for r in range(R_REAL):
        R = MC.realize(t, core, sig_curve, MC.BASE, rng)
        u, Mq, Rm = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n), MC.rot_matrix(rng, n)
        rvd = PS.draw_rv(rv, has, sysv["vtan"], rng)
        orb = {}
        for L in LAWS:
            vtv, upos, zr = PM.orbit3(EP.law(L, s), u, Mq, Rm)
            c_, s_ = (upos * g["sep_unit"]).sum(1), upos[:, 0] * g["sep_unit"][:, 1] - upos[:, 1] * g["sep_unit"][:, 0]
            full = PM.dmu_full(g, rvd, zr * s * PM.AU_PC)
            same = PM.dmu_full(g, rvd, 0.0)
            tan = PM.dmu_full(g, np.zeros(n), 0.0)
            orb[L] = (PM.rotate(vtv, c_, s_), dict(tan=tan, rv=same - tan, sys_los=full - same))
        for (nm, L) in keys:
            f, pieces, nf, _ = TEMPLATES[nm]
            vtv, P = orb[L]
            add = sum((P[p] for p in pieces), 0.0)
            vt, lg, Mi, ru, host, dmu = MC.observe(dict(R, vtv=vtv, dmu_add=add), f, dict(MC.BASE, noise_fac=nf), return_dmu=True)
            sig = CD.sig_vt_of(dmu, vt, e)
            dyn = CD.dynamic_cuts(vt, sig, ru, uwe_fac, G, Mi)
            M = CD.masks({k_: S[k_] for k_ in keep}, static, dyn, idx=idx)
            win = (vt < VT_MAX) & (Mi < MTOT_MAX)
            bl = {bn: win & (lg > lo) & (lg < hi) for bn, (lo, hi) in BINS.items()}
            for sm, m in M.items():
                res[(nm, L)][sm].append(float(np.log10(np.median(vt[m & bl["low"]]) / np.median(vt[m & bl["mid"]]))))
                for bn in BINS:
                    binres[(nm, L)][sm][bn].append(float(np.log10(np.median(vt[m & bl[bn]]))))
        if r % 8 == 7:
            print(f"[{time.time()-t0:.0f}s] realization {r+1}/{R_REAL}", flush=True)
    ms = lambda x: [float(np.mean(x)), float(np.std(x) / np.sqrt(len(x))), float(np.std(x))]
    out = {"R": R_REAL, "samples": {"Chae-like": "base", "Chae-like + sigma(v~) cut": "+sig_vt", "Banik-like": path[-1]},
           "templates": {k_: [v[0], list(v[1]), v[2], v[3]] for k_, v in TEMPLATES.items()},
           "dmed_lm": {f"{nm}|{L}": {sm: ms(v) for sm, v in res[(nm, L)].items()} for (nm, L) in keys},
           "logmed_bins": {f"{nm}|{L}": {sm: {bn: ms(v) for bn, v in bb.items()} for sm, bb in binres[(nm, L)].items()} for (nm, L) in keys},
           "data_logmed_bins": data_bins}
    json.dump(out, open("results/camp_mock.json", "w"), indent=1)
    for kk, o in out["dmed_lm"].items():
        print(f"{kk:48s} " + "  ".join(f"{sm} {o[sm][0]:+.4f}+-{o[sm][1]:.4f}" for sm in keep))


if __name__ == "__main__":
    main()
