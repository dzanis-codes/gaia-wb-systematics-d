"""Systematic (b): the eccentricity prior, on the common statistic.

Three parts, all on the Chae-like (R < 0.01) template of mock_companions.py (observed masses, s, d, G, PM errors kept;
velocities simulated, Newtonian, binned and windowed on inferred quantities exactly like the data):

1. Sensitivity. Constant eccentricity index alpha (p(e) ∝ e^alpha) on a grid 0..2.6: per-bin median v~ (window v~ < 1.5,
   M_tot < 2.2) and the contrast delta_med(low-mid). Common random numbers across alpha: e = u^(1/(alpha+1)) with the
   same u, mean anomaly and orientation for every alpha, so differences between alphas carry little Monte Carlo noise.
2. Measurement. The angle psi between the sky separation vector and the relative proper-motion vector depends on orbit
   shape, not on the velocity scale (Hwang, Ting & Zakamska 2022). Its |cos psi| distribution per bin is fitted with the
   alpha grid, with PM noise and (optionally) the RUWE-calibrated hidden companions forward-modelled.
3. Priors used by the camps or in the literature, applied per pair: the Hwang et al. 2022 Eq. 29 fit, their Table 1
   step function, the saturating form used in mock_companions.py, Banik et al. 2024's flat-prior gamma ~ 2 and their
   Gaussian-prior value, thermal (1) and uniform (0).

Writes results/ecc_prior.json.
"""
import json, os, sys, time
import numpy as np
import mock_companions as MC
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX

ALPHAS = np.round(np.arange(0, 2.61, 0.1), 2)
CB = np.linspace(0, 1, 11)                         # |cos psi| histogram edges
SBINS = {"s2.50-2.75": (2.5, 2.75), "s2.75-3.00": (2.75, 3.0), "s3.00-3.50": (3.0, 3.5), "s3.50-4.00": (3.5, 4.0),
         "s4.00-4.50": (4.0, 4.5)}                 # Hwang et al. 2022 Table 1 bins in log10(s/au)
HWANG_T1 = [((1.5, 2.0), 0.08), ((2.0, 2.25), 0.59), ((2.25, 2.5), 0.82), ((2.5, 2.75), 0.94), ((2.75, 3.0), 1.20),
            ((3.0, 3.5), 1.30), ((3.5, 4.0), 1.32), ((4.0, 4.5), 1.17)]


def law(name, s_au):
    w = np.log10(s_au)
    if name == "hwang_eq29":
        a = 1.25 * np.tanh((w - 1.87) / 0.88) + 0.12
        return np.where(w < 1.78, 0.0, a)
    if name == "hwang_table1":
        a = np.full(len(w), 1.17)
        for (lo, hi), v in HWANG_T1:
            a[(w >= lo) & (w < hi)] = v
        return a
    if name == "saturating_1.2":                   # the form used in mock_companions.py
        return np.clip(-1.26 + 0.85 * w, 0.0, 1.2)
    return np.full(len(w), float(name.split("=")[1]))   # "const=x"


LAWS = ["hwang_eq29", "hwang_table1", "saturating_1.2", "const=0.0", "const=1.0", "const=1.32", "const=1.47", "const=2.0"]


def orbit(alpha, u, Mq, Rm):
    """2-D v~ vector and unit sky-separation vector for per-pair alpha, from shared random numbers."""
    e = u ** (1 / (alpha + 1)) * 0.999
    E = MC.kepler_E(Mq, e)
    x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    k = 1 / (1 - e * np.cos(E))
    vx, vy = -np.sin(E) * k, np.sqrt(1 - e ** 2) * np.cos(E) * k
    pos = Rm[:, :2, 0] * x[:, None] + Rm[:, :2, 1] * y[:, None]
    vel = Rm[:, :2, 0] * vx[:, None] + Rm[:, :2, 1] * vy[:, None]
    rsky = np.hypot(pos[:, 0], pos[:, 1])
    return vel * np.sqrt(rsky)[:, None], pos / rsky[:, None]


def erh21_bound(dmu_mag, sig, d_pc, theta_arcsec):
    """ERH21's bound-orbit pre-selection: Delta mu - 2 sigma <= 0.44 mas/yr (parallax/mas)^1.5 (theta/arcsec)^-0.5
    (v~ <~ 2.2/sqrt(M_tot)). The data already satisfy it; applied identically to data and mock."""
    return dmu_mag - 2 * sig <= 0.44 * (1000.0 / d_pc) ** 1.5 * theta_arcsec ** -0.5


def summarise(vt, lg, Mi, absc, snr, s_au, bound):
    """Per acceleration bin: median v~ in the window; |cos psi| histograms per acceleration bin and per Hwang s-bin.
    'h_' = in the statistic's window (v~ < 1.5, M_tot < 2.2); 'hf_' = full ERH21 sample (bound cut only, M_tot < 2.2),
    where psi barely depends on the velocity scale; 'hsn_' = window and S/N > 3."""
    win = (vt < VT_MAX) & (Mi < MTOT_MAX)
    full = bound & (Mi < MTOT_MAX)
    o = {}
    for bn, (lo, hi) in BINS.items():
        kb = (lg > lo) & (lg < hi)
        k = win & kb
        o[f"med_{bn}"] = float(np.median(vt[k]))
        o[f"h_{bn}"] = np.histogram(absc[k], CB)[0].astype(float)
        o[f"hf_{bn}"] = np.histogram(absc[full & kb], CB)[0].astype(float)
        o[f"hsn_{bn}"] = np.histogram(absc[k & (snr > 3)], CB)[0].astype(float)
    for sb, (lo, hi) in SBINS.items():
        k = full & (np.log10(s_au) >= lo) & (np.log10(s_au) < hi)
        o[f"hf_{sb}"] = np.histogram(absc[k], CB)[0].astype(float)
    o["dmed_lm"] = float(np.log10(o["med_low"] / o["med_mid"]))
    return o


def data_side():
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    dec = np.deg2rad(0.5 * (df.dec1.values + df.dec2.values))
    dx = (df.ra1.values - df.ra2.values) * np.cos(dec); dy = df.dec1.values - df.dec2.values
    mx = (df.pmra1 - df.pmra2).values; my = (df.pmdec1 - df.pmdec2).values
    absc = np.abs(dx * mx + dy * my) / (np.hypot(dx, dy) * np.hypot(mx, my))
    sig = np.sqrt(df.pmra_error1 ** 2 + df.pmra_error2 ** 2 + df.pmdec_error1 ** 2 + df.pmdec_error2 ** 2).values / np.sqrt(2)
    snr = np.hypot(mx, my) / sig
    bound = erh21_bound(np.hypot(mx, my), sig, df.d_bar.values, df.pairdistance.values * 3600)
    k = A
    return summarise(df.vt.values[k], df.log_gN.values[k], df.M_tot.values[k], absc[k], snr[k], df.s_au.values[k], bound[k])


def run(cfg_name, f_pop, noise_fac, R_REAL, seed, t, core, sig_curve):
    cfg = dict(MC.BASE, noise_fac=noise_fac)
    rng = np.random.default_rng(seed)
    n = len(t)
    s = t.s_au.values
    sig = np.sqrt(t.pmra_error1 ** 2 + t.pmra_error2 ** 2 + t.pmdec_error1 ** 2 + t.pmdec_error2 ** 2).values / np.sqrt(2)
    grid = {a: [] for a in ALPHAS}
    laws = {L: [] for L in LAWS}
    for r in range(R_REAL):
        R = MC.realize(t, core, sig_curve, cfg, rng)
        u, Mq, Rm = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n), MC.rot_matrix(rng, n)

        def one(alpha):
            vtv, upos = orbit(alpha, u, Mq, Rm)
            vt, lg, Mi, ru, host, dmu = MC.observe(dict(R, vtv=vtv), f_pop, cfg, return_dmu=True)
            absc = np.abs(np.sum(upos * dmu, 1)) / np.hypot(dmu[:, 0], dmu[:, 1])
            snr = np.hypot(dmu[:, 0], dmu[:, 1]) / (noise_fac * sig)
            bound = erh21_bound(np.hypot(dmu[:, 0], dmu[:, 1]), sig, t.d_bar.values, t.pairdistance.values * 3600)
            return summarise(vt, lg, Mi, absc, snr, s, bound)
        for a in ALPHAS:
            grid[a].append(one(np.full(n, a)))
        for L in LAWS:
            laws[L].append(one(law(L, s)))
    return grid, laws


def reduce(grid, laws):
    keys_h = [k for k in grid[ALPHAS[0]][0] if k.startswith("h")]
    out = {"alpha_grid": ALPHAS.tolist(), "grid": {}, "laws": {}}
    for a in ALPHAS:
        L = grid[a]
        o = {k: [float(np.mean([x[k] for x in L])), float(np.std([x[k] for x in L]) / np.sqrt(len(L)))]
             for k in ("med_low", "med_mid", "med_high", "dmed_lm")}
        for k in keys_h:
            h = np.mean([x[k] / max(x[k].sum(), 1) for x in L], 0)
            o[k] = h.tolist()
        out["grid"][f"{a}"] = o
    # paired differences between laws (and vs the saturating_1.2 baseline used in mock_companions.py)
    ref = laws["saturating_1.2"]
    for name, L in laws.items():
        o = {k: [float(np.mean([x[k] for x in L])), float(np.std([x[k] for x in L]) / np.sqrt(len(L)))]
             for k in ("med_low", "med_mid", "med_high", "dmed_lm")}
        d = [a["dmed_lm"] - b["dmed_lm"] for a, b in zip(L, ref)]
        o["dmed_lm_minus_saturating"] = [float(np.mean(d)), float(np.std(d) / np.sqrt(len(d)))]
        for bn in BINS:
            dl = [np.log10(a[f"med_{bn}"] / b[f"med_{bn}"]) for a, b in zip(L, ref)]
            o[f"dlogmed_{bn}_minus_saturating"] = [float(np.mean(dl)), float(np.std(dl) / np.sqrt(len(dl)))]
        out["laws"][name] = o
    return out


def main():
    R_REAL = int(os.environ.get("R_REAL", 16))
    t0 = time.time()
    t, core, sig_curve, tgt = MC.template()
    data = data_side()
    out = {"data": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in data.items()}, "runs": {}}
    runs = {"nocomp_noise1.0": (0.0, 1.0), "comp0.6_noise1.0": (0.6, 1.0), "comp0.6_noise1.3": (0.6, 1.3),
            "nocomp_noise1.3": (0.0, 1.3)}
    for i, (name, (f, nf)) in enumerate(runs.items()):
        g, L = run(name, f, nf, R_REAL, 20261220 + i, t, core, sig_curve)
        out["runs"][name] = dict(f_pop=f, noise_fac=nf, R=R_REAL, **reduce(g, L))
        print(f"[{time.time()-t0:.0f}s] {name} done", flush=True)
        os.makedirs("results", exist_ok=True)
        json.dump(out, open("results/ecc_prior.json", "w"), indent=1)


if __name__ == "__main__":
    main()
