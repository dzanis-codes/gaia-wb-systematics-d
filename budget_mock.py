"""Combined budget, forward model: the Newtonian expectation of delta_med(low-mid) for the Chae-like sample, the
Banik-like sample and every step of the path between them, under a ladder of template choices.

Same machinery as cuts_mock.py (real pairs' properties; Newtonian orbits rotated onto the real position angles; hidden
companions with Gaia's photocentre response and RUWE; catalogued PM noise; projection / line-of-sight effects; static and
dynamic cuts as in cuts_defs.py). Template rungs (common random numbers within a realization):
  bare        : Newtonian orbits only - no PM noise, no companions, no projection effects
  noise       : + catalogued PM noise
  +comp       : + hidden companions at the RUWE-calibrated rate f_pop = 0.6
  full        : + projection and line-of-sight effects
  full x1.3   : full, PM errors underestimated by 1.3
for four outer-eccentricity laws (Hwang et al. 2022 Eq. 29, the saturating law, thermal alpha = 1, alpha = 2), plus,
for Eq. 29 only, full with f_pop = 0.4 and 0.8 and projection without companions.
Writes results/budget_mock.json.
"""
import json, os, time
import numpy as np
import mock_companions as MC
import ecc_prior as EP
import perspective as PS
import perspective_mock as PM
import cuts_defs as CD
from common import load, BINS, VT_MAX, MTOT_MAX

LAWS = ["hwang_eq29", "saturating_1.2", "const=1.0", "const=2.0"]
RUNGS = {"bare": (0.0, False, 0.0), "noise": (0.0, False, 1.0), "+comp": (0.6, False, 1.0), "full": (0.6, True, 1.0),
         "full x1.3": (0.6, True, 1.3)}
EXTRA = {"full f0.4": (0.4, True, 1.0), "full f0.8": (0.8, True, 1.0), "noise+proj": (0.0, True, 1.0)}   # Eq. 29 only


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
    print(f"template {n} pairs", flush=True)

    keys = [(L, r) for L in LAWS for r in RUNGS] + [("hwang_eq29", r) for r in EXTRA]
    rung_def = dict(RUNGS, **EXTRA)
    rng = np.random.default_rng(20261250)
    res = {kk: {nm: [] for nm in S} for kk in keys}
    for r in range(R_REAL):
        R = MC.realize(t, core, sig_curve, MC.BASE, rng)
        u, Mq, Rm = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n), MC.rot_matrix(rng, n)
        rvd = PS.draw_rv(rv, has, sysv["vtan"], rng)
        orb = {}
        for L in LAWS:
            vtv, upos, zr = PM.orbit3(EP.law(L, s), u, Mq, Rm)
            c_, s_ = (upos * g["sep_unit"]).sum(1), upos[:, 0] * g["sep_unit"][:, 1] - upos[:, 1] * g["sep_unit"][:, 0]
            orb[L] = (PM.rotate(vtv, c_, s_), PM.dmu_full(g, rvd, zr * s * PM.AU_PC))
        for (L, rn) in keys:
            f, pj, nf = rung_def[rn]
            vtv, proj = orb[L]
            vt, lg, Mi, ru, host, dmu = MC.observe(dict(R, vtv=vtv, dmu_add=proj if pj else 0.0), f, dict(MC.BASE, noise_fac=nf),
                                                   return_dmu=True)
            sig = CD.sig_vt_of(dmu, vt, e)
            dyn = CD.dynamic_cuts(vt, sig, ru, uwe_fac, G, Mi)
            M = CD.masks(S, static, dyn, idx=idx)
            win = (vt < VT_MAX) & (Mi < MTOT_MAX)
            bl = {bn: win & (lg > lo) & (lg < hi) for bn, (lo, hi) in BINS.items()}
            for nm, m in M.items():
                ml, mm = np.median(vt[m & bl["low"]]), np.median(vt[m & bl["mid"]])
                res[(L, rn)][nm].append(float(np.log10(ml / mm)))
        if r % 4 == 3:
            print(f"[{time.time()-t0:.0f}s] realization {r+1}/{R_REAL}", flush=True)
    ms = lambda x: [float(np.mean(x)), float(np.std(x) / np.sqrt(len(x))), float(np.std(x))]
    out = {"R": R_REAL, "template_N": n, "samples": list(S), "path": path, "rungs": {k: list(v) for k, v in rung_def.items()},
           "dmed_lm": {f"{L}|{rn}": {nm: ms(v) for nm, v in res[(L, rn)].items()} for (L, rn) in keys}}
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/budget_mock.json", "w"), indent=1)
    for kk in out["dmed_lm"]:
        o = out["dmed_lm"][kk]
        print(f"{kk:28s} Chae-like {o['base'][0]:+.4f}+-{o['base'][1]:.4f}   Banik-like {o[path[-1]][0]:+.4f}+-{o[path[-1]][1]:.4f}")


if __name__ == "__main__":
    main()
