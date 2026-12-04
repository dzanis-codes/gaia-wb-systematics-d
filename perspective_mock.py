"""Systematic (c), part 2: forward model of projection and line-of-sight effects on the common statistic and on psi.

The mock of mock_companions.py / ecc_prior.py (Chae-like R < 0.01 template; Newtonian outer orbits; RUWE-calibrated hidden
companions; catalogued PM noise; binning and windowing on inferred quantities) is extended so that each mock pair sits at
its real sky position, moves with its real systemic velocity, and has a line-of-sight separation from its own 3-D orbit:

  * the orbit (common random numbers across alpha, as in ecc_prior.py) is rotated about the line of sight so that its
    projected separation lies along the real pair's position angle; the orbital relative PM is then in the real
    (pmra*, pmdec) frame, the frame in which the catalogued PM errors apply;
  * systemic 3-D velocity V: the pair's mean proper motion and distance, and its systemic Gaia DR2 RV (inverse-variance
    mean of the stars' RVs), or, where neither star has one, an RV drawn per realization from pairs with an RV in the same
    systemic tangential-speed quintile;
  * star distances d1 = d + (M2/M) dz, d2 = d - (M1/M) dz, with dz the orbit's line-of-sight separation (Chae 2023
    Eq. 16 does the same in his mock).

Modes, added to the observed relative PM (all with the same random numbers):
  off  : no projection effect (the template used by ecc_prior.py and mock_companions.py, up to the frame rotation);
  tan  : T only (tangential-velocity term, both stars at d);
  same : T + v_r U (both stars at d): the part a Banik et al.-style systemic-RV correction removes;
  full : exact mu(n1, d1, V) - mu(n2, d2, V), i.e. 'same' plus the line-of-sight term.
Laws: Hwang et al. 2022 Eq. 29 and the saturating law of mock_companions.py, in all four modes; the constant-alpha grid
0..2.6 in modes off and full (for refitting alpha from |cos psi|). Setups: companions at f_pop = 0.6 or none, noise x1.0.
Writes results/perspective_mock.json.
"""
import json, os, time
import numpy as np
import mock_companions as MC
import ecc_prior as EP
import perspective as PS
from common import load, select_chae, BINS, K_PM

MODES_LAW = ("off", "tan", "same", "full")
MODES_GRID = ("off", "full")
LAWS = ("hwang_eq29", "saturating_1.2")
AU_PC = 1 / 206264.806


def orbit3(alpha, u, Mq, Rm):
    """As ecc_prior.orbit, plus the line-of-sight component of the relative position in units of the projected one."""
    e = u ** (1 / (alpha + 1)) * 0.999
    E = MC.kepler_E(Mq, e)
    x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    k = 1 / (1 - e * np.cos(E))
    vx, vy = -np.sin(E) * k, np.sqrt(1 - e ** 2) * np.cos(E) * k
    pos = Rm[:, :, 0] * x[:, None] + Rm[:, :, 1] * y[:, None]
    vel = Rm[:, :2, 0] * vx[:, None] + Rm[:, :2, 1] * vy[:, None]
    rsky = np.hypot(pos[:, 0], pos[:, 1])
    return vel * np.sqrt(rsky)[:, None], pos[:, :2] / rsky[:, None], pos[:, 2] / rsky


def rotate(v, c, s):
    return np.stack([c * v[:, 0] - s * v[:, 1], s * v[:, 0] + c * v[:, 1]], 1)


def geometry(df_all):
    """Real-sky geometry for the template rows (same selection and order as mock_companions.template)."""
    A = select_chae(df_all) & (df_all.R_chance_align.values < 0.01)
    k = A & (df_all.log_gN.values > MC.BINS_EXT[0]) & (df_all.log_gN.values < MC.BINS_EXT[1]) & (df_all.M_tot.values < 3.0)
    d = PS.subset(df_all, k)
    T, U, sysv = PS.pair_terms(d)
    rv, has = PS.systemic_rv(d)
    sep = PS.sep_vector(d)
    return dict(d=d, T=T, U=U, sysv=sysv, rv=rv, has=has, sep_unit=sep / np.hypot(*sep.T)[:, None])


def dmu_full(g, rv, dz_pc):
    d = g["d"]; sv = g["sysv"]
    V = PS.systemic_V(sv["ra0"], sv["dec0"], d.d_bar.values, sv["pmra0"], sv["pmdec0"], rv)
    M1, M2 = d.M1.values, d.M2.values; Mt = M1 + M2
    d1, d2 = d.d_bar.values + M2 / Mt * dz_pc, d.d_bar.values - M1 / Mt * dz_pc
    return PS.mu_of(d.ra1.values, d.dec1.values, d1, V) - PS.mu_of(d.ra2.values, d.dec2.values, d2, V)


def run(f_pop, noise_fac, R_REAL, seed, t, core, sig_curve, g):
    cfg = dict(MC.BASE, noise_fac=noise_fac)
    rng = np.random.default_rng(seed)
    n = len(t)
    s = t.s_au.values
    sig = np.sqrt(t.pmra_error1 ** 2 + t.pmra_error2 ** 2 + t.pmdec_error1 ** 2 + t.pmdec_error2 ** 2).values / np.sqrt(2)
    theta = t.pairdistance.values * 3600
    laws = {(L, m): [] for L in LAWS for m in MODES_LAW}
    grid = {(a, m): [] for a in EP.ALPHAS for m in MODES_GRID}
    for r in range(R_REAL):
        R = MC.realize(t, core, sig_curve, cfg, rng)
        u, Mq, Rm = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n), MC.rot_matrix(rng, n)
        rv = PS.draw_rv(g["rv"], g["has"], g["sysv"]["vtan"], rng)
        same = g["T"] + rv[:, None] * g["U"]

        def one(alpha, mode):
            vtv, upos, zr = orbit3(alpha, u, Mq, Rm)
            # rotate the orbit about the line of sight onto the real position angle
            c = upos[:, 0] * g["sep_unit"][:, 0] + upos[:, 1] * g["sep_unit"][:, 1]
            sn = upos[:, 0] * g["sep_unit"][:, 1] - upos[:, 1] * g["sep_unit"][:, 0]
            vtv, upos = rotate(vtv, c, sn), g["sep_unit"]
            add = {"off": 0.0, "tan": g["T"], "same": same}.get(mode)
            if mode == "full":
                add = dmu_full(g, rv, zr * s * AU_PC)
            vt, lg, Mi, ru, host, dmu = MC.observe(dict(R, vtv=vtv, dmu_add=add), f_pop, cfg, return_dmu=True)
            absc = np.abs(np.sum(upos * dmu, 1)) / np.hypot(dmu[:, 0], dmu[:, 1])
            snr = np.hypot(dmu[:, 0], dmu[:, 1]) / (noise_fac * sig)
            bound = EP.erh21_bound(np.hypot(dmu[:, 0], dmu[:, 1]), sig, t.d_bar.values, theta)
            return EP.summarise(vt, lg, Mi, absc, snr, s, bound)
        for L in LAWS:
            al = EP.law(L, s)
            for m in MODES_LAW:
                laws[(L, m)].append(one(al, m))
        for a in EP.ALPHAS:
            for m in MODES_GRID:
                grid[(a, m)].append(one(np.full(n, a), m))
    return laws, grid


def reduce(laws, grid):
    ms = lambda x: [float(np.mean(x)), float(np.std(x) / np.sqrt(len(x)))]
    out = {"laws": {}, "grid": {m: {} for m in MODES_GRID}, "alpha_grid": EP.ALPHAS.tolist()}
    hk = [k for k in laws[(LAWS[0], "off")][0] if k.startswith("h")]
    for L in LAWS:
        ref = laws[(L, "off")]
        for m in MODES_LAW:
            X = laws[(L, m)]
            o = {k: ms([x[k] for x in X]) for k in ("med_low", "med_mid", "med_high", "dmed_lm")}
            o["change_dmed_lm"] = ms([a["dmed_lm"] - b["dmed_lm"] for a, b in zip(X, ref)])
            for bn in BINS:
                o[f"change_dlogmed_{bn}"] = ms([np.log10(a[f"med_{bn}"] / b[f"med_{bn}"]) for a, b in zip(X, ref)])
                # change of the |cos psi| > 0.9 fraction on the full sample (the cell with the excess in the data)
                o[f"change_frac_cos>0.9_{bn}"] = ms([a[f"hf_{bn}"][-1] / a[f"hf_{bn}"].sum() - b[f"hf_{bn}"][-1] / b[f"hf_{bn}"].sum()
                                                     for a, b in zip(X, ref)])
            for k in hk:
                o[k] = np.mean([x[k] / max(x[k].sum(), 1) for x in X], 0).tolist()
            out["laws"][f"{L}|{m}"] = o
    for (a, m), X in grid.items():
        o = {k: ms([x[k] for x in X]) for k in ("med_low", "med_mid", "med_high", "dmed_lm")}
        for k in hk:
            o[k] = np.mean([x[k] / max(x[k].sum(), 1) for x in X], 0).tolist()
        out["grid"][m][f"{a}"] = o
    return out


def main():
    R_REAL = int(os.environ.get("R_REAL", 16))
    t0 = time.time()
    df_all = load("real")
    MC.load = lambda tag: df_all                       # template() reloads otherwise
    t, core, sig_curve, tgt = MC.template()
    g = geometry(df_all)
    assert len(g["d"]) == len(t) and np.allclose(g["d"].s_au.values, t.s_au.values)
    out = {"runs": {}}
    for i, (name, (f, nf)) in enumerate({"comp0.6_noise1.0": (0.6, 1.0), "nocomp_noise1.0": (0.0, 1.0)}.items()):
        L, G = run(f, nf, R_REAL, 20261231 + i, t, core, sig_curve, g)
        out["runs"][name] = dict(f_pop=f, noise_fac=nf, R=R_REAL, **reduce(L, G))
        print(f"[{time.time()-t0:.0f}s] {name} done", flush=True)
        for k, o in out["runs"][name]["laws"].items():
            print(f"   {k:22s} dmed {o['dmed_lm'][0]:+.4f}  change {o['change_dmed_lm'][0]:+.4f}+-{o['change_dmed_lm'][1]:.4f}  dlogmed l/m/h "
                  + "/".join(f"{o[f'change_dlogmed_{b}'][0]:+.4f}" for b in BINS)
                  + "  d frac(cos>0.9) l/m/h " + "/".join(f"{o[f'change_frac_cos>0.9_{b}'][0]:+.4f}" for b in BINS), flush=True)
        os.makedirs("results", exist_ok=True)
        json.dump(out, open("results/perspective_mock.json", "w"), indent=1)


if __name__ == "__main__":
    main()
