"""Systematic (e), forward model: how much each sample cut changes the NEWTONIAN EXPECTATION of delta_med(low-mid) through
what it selects, with the systematics modelled so far switched on one at a time.

Template: every pair that enters any sample of cuts_defs.py (not only the Chae-like one), near the three acceleration
bins, keeps its real masses, s, d, G, sky position, PM errors, parallaxes, RV availability and flags. Velocities are
simulated as in perspective_mock.py: Newtonian outer orbit (Hwang et al. 2022 Eq. 29 eccentricity law), rotated onto
the real position angle; hidden companions with Gaia's photocentre response and RUWE (mock_companions.py); catalogued PM
noise; projection and line-of-sight effects (perspective.py). Static cuts select the same real pairs as in the data;
dynamic cuts (RUWE, uwe, sigma(v~), inferred M_tot) are re-evaluated on each realization.

Model ladder (common random numbers within a realization):
  newton     : no companions, no projection effects, catalogued noise
  +comp      : companions at the RUWE-calibrated rate f_pop = 0.6
  +comp+proj : and projection / line-of-sight effects (full)   <- the full model
  +proj      : projection effects without companions
  full x1.3  : full model with PM errors underestimated by 1.3
Writes results/cuts_mock.json.
"""
import json, os, time
import numpy as np
import mock_companions as MC
import ecc_prior as EP
import perspective as PS
import perspective_mock as PM
import cuts_defs as CD
from common import load, BINS, VT_MAX, MTOT_MAX

COMBOS = {"newton": (0.0, False, 1.0), "+comp": (0.6, False, 1.0), "+comp+proj": (0.6, True, 1.0), "+proj": (0.0, True, 1.0),
          "full x1.3": (0.6, True, 1.3)}


def main():
    R_REAL = int(os.environ.get("R_REAL", 32))
    t0 = time.time()
    df = load("real")
    static = CD.static_cuts(df)
    S, path = CD.samples()
    # superset of every sample from its static cuts only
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
    alpha = EP.law("hwang_eq29", s)
    print(f"template {n} pairs (Chae-like base {int(static['R<0.01'][idx].sum())} with R<0.01)", flush=True)

    rng = np.random.default_rng(20261241)
    res = {c: {nm: [] for nm in S} for c in COMBOS}
    for r in range(R_REAL):
        R = MC.realize(t, core, sig_curve, MC.BASE, rng)
        u, Mq, Rm = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n), MC.rot_matrix(rng, n)
        rvd = PS.draw_rv(rv, has, sysv["vtan"], rng)
        vtv, upos, zr = PM.orbit3(alpha, u, Mq, Rm)
        c_, s_ = (upos * g["sep_unit"]).sum(1), upos[:, 0] * g["sep_unit"][:, 1] - upos[:, 1] * g["sep_unit"][:, 0]
        vtv = PM.rotate(vtv, c_, s_)
        proj = PM.dmu_full(g, rvd, zr * s * PM.AU_PC)
        for cname, (f, pj, nf) in COMBOS.items():
            cfg = dict(MC.BASE, noise_fac=nf)
            vt, lg, Mi, ru, host, dmu = MC.observe(dict(R, vtv=vtv, dmu_add=proj if pj else 0.0), f, cfg, return_dmu=True)
            sig = CD.sig_vt_of(dmu, vt, e)
            dyn = CD.dynamic_cuts(vt, sig, ru, uwe_fac, G, Mi)
            M = CD.masks(S, static, dyn, idx=idx)
            win = (vt < VT_MAX) & (Mi < MTOT_MAX)
            bl = {bn: win & (lg > lo) & (lg < hi) for bn, (lo, hi) in BINS.items()}
            for nm, m in M.items():
                ml, mm = np.median(vt[m & bl["low"]]), np.median(vt[m & bl["mid"]])
                res[cname][nm].append([np.log10(ml / mm), np.log10(ml), np.log10(mm)])
        if r % 4 == 3:
            print(f"[{time.time()-t0:.0f}s] realization {r+1}/{R_REAL}", flush=True)

    ms = lambda x: [float(np.mean(x)), float(np.std(x) / np.sqrt(len(x))), float(np.std(x))]
    out = {"R": R_REAL, "template_N": n, "combos": {c: dict(zip(("f_pop", "projection", "noise_fac"), v)) for c, v in COMBOS.items()},
           "path": path, "runs": {}}
    for cname in COMBOS:
        X = {nm: np.array(v) for nm, v in res[cname].items()}
        o = {"dmed_lm": {nm: ms(x[:, 0]) for nm, x in X.items()}, "scan_changes": {}, "path_steps": {}}
        for nm in S:
            if nm.startswith("+"):
                o["scan_changes"][nm] = dict(change=ms(X[nm][:, 0] - X["base"][:, 0]), change_logmed_low=ms(X[nm][:, 1] - X["base"][:, 1]),
                                             change_logmed_mid=ms(X[nm][:, 2] - X["base"][:, 2]))
        for a, b in zip(path[:-1], path[1:]):
            o["path_steps"][b] = ms(X[b][:, 0] - X[a][:, 0])
        o["path_total"] = ms(X[path[-1]][:, 0] - X[path[0]][:, 0])
        out["runs"][cname] = o
    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/cuts_mock.json", "w"), indent=1)
    for nm in [x for x in S if x.startswith("+")]:
        print(f"{nm:16s} " + "  ".join(f"{c} {out['runs'][c]['scan_changes'][nm]['change'][0]:+.4f}" for c in COMBOS))
    for b in path[1:]:
        print(f"{b:40s} " + "  ".join(f"{c} {out['runs'][c]['path_steps'][b][0]:+.4f}" for c in COMBOS))
    print("path total", {c: round(out["runs"][c]["path_total"][0], 4) for c in COMBOS})


if __name__ == "__main__":
    main()
