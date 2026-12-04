"""Systematic (a), forward model: Newtonian mock wide binaries with hidden inner companions, observed the way Gaia EDR3
and the common statistic see them.

Template: every Chae-like (R < 0.01) pair near the three acceleration bins keeps its observed visible-star masses, projected
separation s, distance, G magnitudes and proper-motion errors. Only its velocity is simulated:

1. Outer orbit (Newtonian, true total mass): e ~ p(e) ∝ e^alpha with alpha(s) = clip(-1.26 + 0.85 log10(s/au), 0, 1.2)
   (the separation-dependent form used by Chae 2023, Eq. 6, after Hwang et al. 2022), isotropic orientation, uniform
   mean anomaly. The 2-D sky velocity is v~_vec * sqrt(G M_true / s).
2. Hidden companions: a system draws one with probability f_pop (host: brighter star 40%, fainter 30%, both 30%, as in
   Chae 2023). Period: log-normal in log10 P[d] (5.03, 2.28; Duquennoy & Mayor 1991 / Raghavan et al. 2010) unless the
   variant says otherwise. Mass ratio q = m_c/m_host on [0.1, 1], p(q) ∝ q^0.4 (Banik et al. 2024 Eq. 21). A companion
   whose orbit would be dynamically unstable (a_in > K_STAB s) does not exist; one wider than RHO_RES arcsec would be
   resolved by Gaia and is not hidden. Both are dropped, so the hidden fraction depends on s and d by construction.
   Inner eccentricity: same alpha(a_in) law.
3. What Gaia measures: the photocentre of host + companion moves by (beta - B) r_rel(t), B = m_c/(m_h + m_c),
   beta = L_c/(L_h + L_c). It is sampled at 43 along-scan epochs over the 1009-day EDR3 baseline (Lindegren et al. 2021),
   random times and scan angles, and fitted with a linear (position + proper-motion) model. The fitted slope is the
   proper-motion bias; the residual rms delta raises RUWE as ruwe = ruwe0 * sqrt(1 + delta^2 / sigma_ep^2), where
   sigma_ep(G) = 3.70 * median sigma_mu(G) of low-RUWE stars (4-parameter fit, 43 epochs, T = 2.76 yr) and ruwe0 is
   the single-star RUWE core, measured from the data.
4. The mass is inferred from the combined G light with the same relation as for the data (common.py), so a companion
   adds more mass than its light implies.
5. Proper-motion noise is drawn from each star's catalogued errors.

The mock is then binned and windowed on INFERRED quantities exactly like the data, and the statistic
delta_med(low-mid) is computed. Common random numbers are used across f_pop within a realization, so differences between
f values carry little Monte Carlo noise. Writes results/mock_companions.json.
"""
import json, os, sys, time
import numpy as np, pandas as pd
from common import load, select_chae, mass_from_MG, BINS, VT_MAX, MTOT_MAX, GM_SUN, AU, K_PM

T_YR, N_EP = 1009 / 365.25, 43
SIG_EP_FAC = T_YR * np.sqrt(N_EP / 24)          # sigma_ep = sigma_mu * T * sqrt(N/24) for random scan angles
BINS_EXT = (-11.8, -7.2)
FGRID = np.round(np.arange(0, 1.0001, 0.05), 3)

BASE = dict(period="lognormal", logp_mu=5.03, logp_sig=2.28, q_gamma=0.4, q_min=0.1, k_stab=0.2, rho_res=1.0,
            outer_alpha="chae", kicks=True, light=True, noise_fac=1.0)
VARIANTS = {
    "base": {},
    "opik_a": dict(period="opik"),                  # log-uniform a_in, 0.01 au .. limits (Chae 2023's choice)
    "rho_res=0.5": dict(rho_res=0.5),
    "rho_res=2.0": dict(rho_res=2.0),
    "k_stab=0.3": dict(k_stab=0.3),
    "k_stab=0.1": dict(k_stab=0.1),
    "q_flat": dict(q_gamma=0.0),
    "outer_thermal": dict(outer_alpha=1.0),
    "outer_banik": dict(outer_alpha=1.9),
    "logP_mu=4.0": dict(logp_mu=4.0),             # period distribution shifted 1 dex shorter / longer
    "logP_mu=6.0": dict(logp_mu=6.0),
    "logP_sig=1.5": dict(logp_sig=1.5),
    "noise_x1.3": dict(noise_fac=1.3),             # catalogued PM errors underestimated by 1.3x
    "light_only": dict(kicks=False),               # decomposition: mass/light bias only
    "kicks_only": dict(light=False),               # decomposition: photocentre kicks only (mass inferred correctly)
}


# ---------------------------------------------------------------- orbits
def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def rot_matrix(rng, n):
    """Isotropic orientation: (Omega, i, omega) -> 3x3 matrices taking orbital-plane coords to (sky x, sky y, LOS)."""
    O, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(O), np.sin(O), np.cos(w), np.sin(w)
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = cO * cw - sO * sw * ci; R[:, 0, 1] = -cO * sw - sO * cw * ci
    R[:, 1, 0] = sO * cw + cO * sw * ci; R[:, 1, 1] = -sO * sw + cO * cw * ci
    R[:, 2, 0] = sw * si;                R[:, 2, 1] = cw * si
    return R


def draw_e(alpha, rng):
    return rng.uniform(0, 1, np.shape(alpha)) ** (1 / (alpha + 1)) * 0.999


def alpha_of(sep_au, rule):
    if rule == "chae":
        return np.clip(-1.26 + 0.85 * np.log10(sep_au), 0.0, 1.2)
    return np.full(np.shape(sep_au), float(rule))


def outer_vtilde(sep_au, rule, rng):
    """2-D dimensionless sky velocity v~_vec = v_sky / sqrt(G M / r_sky) for a random Newtonian orbit."""
    n = len(sep_au)
    e = draw_e(alpha_of(sep_au, rule), rng)
    E = kepler_E(rng.uniform(0, 2 * np.pi, n), e)
    x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    k = 1 / (1 - e * np.cos(E))
    vx, vy = -np.sin(E) * k, np.sqrt(1 - e ** 2) * np.cos(E) * k          # a = 1, GM = 1
    R = rot_matrix(rng, n)
    pos = R[:, :2, 0] * x[:, None] + R[:, :2, 1] * y[:, None]
    vel = R[:, :2, 0] * vx[:, None] + R[:, :2, 1] * vy[:, None]
    rsky = np.hypot(pos[:, 0], pos[:, 1])
    return vel * np.sqrt(rsky)[:, None]


# ---------------------------------------------------------------- photometry
def MG_of_mass(m):
    """Inverse of common.mass_from_MG, by monotonic interpolation (masses below 0.075 Msun: no light)."""
    mg_grid = np.linspace(-3, 25, 28001)
    mass_grid = mass_from_MG(mg_grid)                     # decreasing in mg
    out = np.interp(-np.log(m), -np.log(mass_grid), mg_grid)
    return np.where(m < 0.075, 99.0, out)


# ---------------------------------------------------------------- companions and Gaia response
def companions(m_h, MG_h, d_pc, sep_au, G_h, sig_ep, cfg, rng):
    """For every star (whether or not it will be given the companion): draw one candidate hidden companion and return
    exists (bool), m_c, MG_comb, fitted PM bias (n,2) [mas/yr], residual rms [mas]."""
    n = len(m_h)
    q = (rng.uniform(0, 1, n) * (1 - cfg["q_min"] ** (cfg["q_gamma"] + 1)) + cfg["q_min"] ** (cfg["q_gamma"] + 1)) ** (1 / (cfg["q_gamma"] + 1))
    m_c = q * m_h
    M_in = m_h + m_c
    a_max = np.minimum(cfg["k_stab"] * sep_au, cfg["rho_res"] * d_pc)
    if cfg["period"] == "lognormal":
        P_yr = 10 ** rng.normal(cfg["logp_mu"], cfg["logp_sig"], n) / 365.25
        a_in = (M_in * P_yr ** 2) ** (1 / 3)
        exists = (a_in <= a_max) & (P_yr * 365.25 > 1.0)
    else:  # opik: log-uniform a_in from 0.01 au to a_max, always exists (a_max > 0.01)
        a_in = 10 ** rng.uniform(-2, np.log10(np.maximum(a_max, 0.0101)), n)
        P_yr = np.sqrt(a_in ** 3 / M_in)
        exists = a_max > 0.01
    L_h = 10 ** (-0.4 * MG_h); L_c = np.where(m_c < 0.075, 0.0, 10 ** (-0.4 * MG_of_mass(m_c)))
    MG_comb = -2.5 * np.log10(L_h + L_c)
    beta, Bm = L_c / (L_h + L_c), m_c / M_in
    # inner orbit sampled at Gaia epochs
    e = draw_e(alpha_of(a_in, "chae"), rng)
    R = rot_matrix(rng, n)
    t = np.sort(rng.uniform(0, T_YR, (n, N_EP)), axis=1)
    Mq = (2 * np.pi * t / P_yr[:, None] + rng.uniform(0, 2 * np.pi, n)[:, None]) % (2 * np.pi)
    E = kepler_E(Mq, e[:, None])
    x, y = np.cos(E) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(E)
    scale = (beta - Bm) * a_in * 1000.0 / d_pc                            # photocentre semi-major axis in mas
    px = scale[:, None] * (R[:, 0, 0, None] * x + R[:, 0, 1, None] * y)
    py = scale[:, None] * (R[:, 1, 0, None] * x + R[:, 1, 1, None] * y)
    psi = rng.uniform(0, 2 * np.pi, (n, N_EP))
    c, s_ = np.cos(psi), np.sin(psi)
    w = px * c + py * s_
    tc = t - T_YR / 2
    X = np.stack([c, s_, tc * c, tc * s_], axis=2)                       # (n, N_EP, 4)
    XtX = np.einsum("nki,nkj->nij", X, X); Xtw = np.einsum("nki,nk->ni", X, w)
    beta_fit = np.linalg.solve(XtX, Xtw[..., None])[..., 0]
    resid = w - np.einsum("nki,ni->nk", X, beta_fit)
    rms = np.sqrt(np.mean(resid ** 2, axis=1))
    kick = beta_fit[:, 2:4]                                               # mas/yr
    return dict(exists=exists, m_c=m_c, MG_comb=MG_comb, kick=kick, rms=rms, a_in=a_in, P_yr=P_yr)


# ---------------------------------------------------------------- template
def template(sel=None):
    """sel: optional boolean mask over the catalogue replacing the Chae-like (R < 0.01) template sample (used by
    cuts_mock.py); the RUWE core, sigma_mu(G) curve and RUWE targets are always measured on the Chae-like sample."""
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    k = (A if sel is None else sel) & (df.log_gN.values > BINS_EXT[0]) & (df.log_gN.values < BINS_EXT[1]) & (df.M_tot.values < 3.0)
    cols = ["s_au", "d_bar", "M1", "M2", "MG1", "MG2", "phot_g_mean_mag1", "phot_g_mean_mag2", "pmra_error1", "pmra_error2",
            "pmdec_error1", "pmdec_error2", "pairdistance", "log_gN"]
    t = pd.DataFrame({c: np.asarray(df[c].values[k], dtype=np.float64) for c in cols})     # native byte order
    # single-star RUWE core (pairs wider than 6", where blending with the partner is negligible): mode and left-side spread
    wide = A & (df.pairdistance.values * 3600 > 6)
    r = np.log(np.concatenate([df.ruwe1.values[wide], df.ruwe2.values[wide]]))
    h, ed = np.histogram(r, bins=np.linspace(-0.3, 0.5, 321)); mode = 0.5 * (ed[np.argmax(h)] + ed[np.argmax(h) + 1])
    left = r[r < mode] - mode
    core = (float(np.exp(mode)), float(np.sqrt(np.mean(left ** 2))))
    # sigma_mu(G) curve of low-RUWE stars
    G = np.concatenate([df.phot_g_mean_mag1.values[wide], df.phot_g_mean_mag2.values[wide]])
    R_ = np.concatenate([df.ruwe1.values[wide], df.ruwe2.values[wide]])
    S = np.sqrt(np.concatenate([df.pmra_error1.values[wide] * df.pmdec_error1.values[wide], df.pmra_error2.values[wide] * df.pmdec_error2.values[wide]]))
    gc = np.arange(4.5, 20.5, 0.5)
    sm = np.array([np.median(S[(G >= g - 0.25) & (G < g + 0.25) & (R_ < 1.1)]) if ((G >= g - 0.25) & (G < g + 0.25) & (R_ < 1.1)).sum() > 10 else np.nan for g in gc])
    ok = np.isfinite(sm)
    sig_curve = (gc[ok], sm[ok])
    # data targets: fraction of pairs with both RUWE < X, per bin, theta > 6"
    tgt = {}
    th = df.pairdistance.values * 3600
    for bn, (lo, hi) in BINS.items():
        kb = A & (df.log_gN.values > lo) & (df.log_gN.values < hi) & (th > 6)
        for X in (1.2, 1.4):
            tgt[f"{bn}:both<{X}"] = float(np.mean((df.ruwe1.values[kb] < X) & (df.ruwe2.values[kb] < X)))
        tgt[f"{bn}:N"] = int(kb.sum())
    return t, core, sig_curve, tgt


# ---------------------------------------------------------------- one realization
def realize(t, core, sig_curve, cfg, rng):
    n = len(t)
    s, d = t.s_au.values, t.d_bar.values
    m = np.stack([t.M1.values, t.M2.values], 1)
    MG = np.stack([t.MG1.values, t.MG2.values], 1)
    G = np.stack([t.phot_g_mean_mag1.values, t.phot_g_mean_mag2.values], 1)
    sig_ep = SIG_EP_FAC * np.interp(G, *sig_curve)
    vtv = outer_vtilde(s, cfg["outer_alpha"], rng)                    # (n,2)
    comp = [companions(m[:, j], MG[:, j], d, s, G[:, j], sig_ep[:, j], cfg, rng) for j in (0, 1)]
    noise = np.stack([rng.normal(0, 1, n) * t.pmra_error1.values - rng.normal(0, 1, n) * t.pmra_error2.values,
                      rng.normal(0, 1, n) * t.pmdec_error1.values - rng.normal(0, 1, n) * t.pmdec_error2.values], 1)
    ruwe0 = core[0] * np.exp(np.abs(rng.normal(0, core[1], (n, 2))) * np.sign(rng.uniform(-1, 1, (n, 2))))
    u_sys, u_split = rng.uniform(0, 1, n), rng.uniform(0, 1, n)
    bright = (G[:, 0] <= G[:, 1])
    return dict(s=s, d=d, m=m, vtv=vtv, comp=comp, noise=noise, ruwe0=ruwe0, sig_ep=sig_ep, u_sys=u_sys, u_split=u_split,
                bright=bright, theta=t.pairdistance.values * 3600, gbin_tmpl=t.log_gN.values)


def observe(R, f_pop, cfg, return_dmu=False):
    """Observed (v~, log g_N, M_inf, ruwe1, ruwe2) for a per-pair companion probability f_pop (array or scalar).
    With return_dmu, the observed relative proper-motion vector (n, 2) [mas/yr] is appended (used by ecc_prior.py)."""
    has = R["u_sys"] < f_pop
    # host split: 40% brighter only, 30% fainter only, 30% both
    br_only, fa_only = R["u_split"] < 0.4, (R["u_split"] >= 0.4) & (R["u_split"] < 0.7)
    hb = has & ~fa_only; hf = has & ~br_only
    host = np.stack([np.where(R["bright"], hb, hf), np.where(R["bright"], hf, hb)], 1)
    host &= np.stack([R["comp"][0]["exists"], R["comp"][1]["exists"]], 1)
    m_true = R["m"] + host * np.stack([R["comp"][0]["m_c"], R["comp"][1]["m_c"]], 1)
    if cfg["light"]:
        m_inf = np.where(host, mass_from_MG(np.stack([R["comp"][0]["MG_comb"], R["comp"][1]["MG_comb"]], 1)), R["m"])
    else:
        m_inf = m_true
    M_true, M_inf = m_true.sum(1), m_inf.sum(1)
    v_out = R["vtv"] * np.sqrt(GM_SUN * M_true / (R["s"] * AU))[:, None] / 1e3        # km/s
    dmu = v_out / (K_PM * R["d"])[:, None] + cfg["noise_fac"] * R["noise"]
    if "dmu_add" in R:                                    # extra apparent relative PM, e.g. perspective (perspective_mock.py)
        dmu = dmu + R["dmu_add"]
    if cfg["kicks"]:
        dmu = dmu + host[:, 0, None] * R["comp"][0]["kick"] - host[:, 1, None] * R["comp"][1]["kick"]
    vp = K_PM * np.hypot(dmu[:, 0], dmu[:, 1]) * R["d"]
    vt = vp / (np.sqrt(GM_SUN * M_inf / (R["s"] * AU)) / 1e3)
    lg = np.log10(GM_SUN * M_inf / (R["s"] * AU) ** 2)
    rms = np.stack([R["comp"][0]["rms"], R["comp"][1]["rms"]], 1) * host
    ruwe = R["ruwe0"] * np.sqrt(1 + (rms / R["sig_ep"]) ** 2)
    if return_dmu:
        return vt, lg, M_inf, ruwe, host, dmu
    return vt, lg, M_inf, ruwe, host


def stats(vt, lg, M_inf, ruwe, theta, cut=None):
    """Scalar summaries: the common statistic (window v~ < 1.5) and variants of it, plus RUWE kept fractions."""
    sel = M_inf < MTOT_MAX
    if cut is not None:
        sel &= (ruwe[:, 0] < cut) & (ruwe[:, 1] < cut)
    o, keep = {}, {}
    for bn, (lo, hi) in BINS.items():
        k = sel & (lg > lo) & (lg < hi)
        w15, w12 = k & (vt < VT_MAX), k & (vt < 1.2)
        o[f"med_{bn}"] = float(np.median(vt[w15]))
        o[f"med12_{bn}"] = float(np.median(vt[w12]))
        o[f"tail_{bn}"] = float(np.mean(vt[w15] >= 1.0))
        o[f"out_{bn}"] = float(np.mean(vt[k] >= VT_MAX))
        k2 = (M_inf < 1.2) & (lg > lo) & (lg < hi) & (True if cut is None else sel)     # ERH21 complete to v~ ~ 2.03 here
        o[f"t2_{bn}"] = float(np.sum(k2 & (vt >= 1.5) & (vt < 2.0)) / np.sum(k2 & (vt < 1.5)))
        kw = (lg > lo) & (lg < hi) & (theta > 6)
        keep[bn] = {X: float(np.mean((ruwe[kw, 0] < X) & (ruwe[kw, 1] < X))) for X in (1.2, 1.4)}
    o["dmed_lm"] = float(np.log10(o["med_low"] / o["med_mid"]))
    o["dmed_lh"] = float(np.log10(o["med_low"] / o["med_high"]))
    o["dmed12_lm"] = float(np.log10(o["med12_low"] / o["med12_mid"]))
    o["dtail_lm"] = o["tail_low"] - o["tail_mid"]
    o["keep"] = keep
    return o


SCALARS = ["dmed_lm", "dmed_lh", "dmed12_lm", "dtail_lm", "med_low", "med_mid", "med_high", "out_low", "out_mid", "out_high",
           "t2_low", "t2_mid", "t2_high"]


def run_variant(name, t, core, sig_curve, R_REAL, seed):
    cfg = dict(BASE, **VARIANTS[name])
    rng = np.random.default_rng(seed)
    res = {f"{f}": [] for f in FGRID}
    cuts = {"ruwe<1.4": 1.4, "ruwe<1.2": 1.2}
    res_cut = {c: {f"{f}": [] for f in FGRID} for c in cuts}
    hidden = []
    for r in range(R_REAL):
        R = realize(t, core, sig_curve, cfg, rng)
        for f in FGRID:
            vt, lg, Mi, ru, host = observe(R, f, cfg)
            res[f"{f}"].append(stats(vt, lg, Mi, ru, R["theta"]))
            for c, X in cuts.items():
                res_cut[c][f"{f}"].append(stats(vt, lg, Mi, ru, R["theta"], cut=X))
        # hidden-companion fraction per bin at f_pop = 1 (systems with >= 1 hidden companion)
        vt, lg, Mi, ru, host = observe(R, 1.0, cfg)
        hidden.append({bn: float(np.mean(host.any(1)[(lg > lo) & (lg < hi)])) for bn, (lo, hi) in BINS.items()})
    ms = lambda x: (float(np.mean(x)), float(np.std(x) / np.sqrt(len(x))))
    out = dict(config=cfg, R=R_REAL, hidden_frac_at_fpop1={bn: float(np.mean([h[bn] for h in hidden])) for bn in BINS}, grid={})
    base0 = res["0.0"]
    for f in FGRID:
        L = res[f"{f}"]
        o = {k: ms([x[k] for x in L]) for k in SCALARS}
        for k in ("dmed_lm", "dmed_lh", "dmed12_lm", "dtail_lm", "med_low", "med_mid", "med_high"):
            o["change_" + k] = ms([a[k] - b[k] for a, b in zip(L, base0)])
        o["keep"] = {bn: {X: float(np.mean([x["keep"][bn][X] for x in L])) for X in (1.2, 1.4)} for bn in BINS}
        for c in cuts:
            Lc = res_cut[c][f"{f}"]
            o[f"{c}:dmed_lm"] = ms([x["dmed_lm"] for x in Lc])
            o[f"{c}:cut_change_dmed_lm"] = ms([a["dmed_lm"] - b["dmed_lm"] for a, b in zip(Lc, L)])
            o[f"{c}:change_dmed_lm_vs_f0_uncut"] = ms([a["dmed_lm"] - b["dmed_lm"] for a, b in zip(Lc, base0)])
        out["grid"][f"{f}"] = o
    return out


def main():
    names = sys.argv[1:] or list(VARIANTS)
    R_REAL = int(os.environ.get("R_REAL", 16))
    t0 = time.time()
    t, core, sig_curve, tgt = template()
    print(f"template {len(t)} pairs; ruwe0 core median {core[0]:.4f}, log-sd {core[1]:.4f}; data targets {tgt}", flush=True)
    path = "results/mock_companions.json"
    out = json.load(open(path)) if os.path.exists(path) else {}
    out.update(dict(template_N=len(t), ruwe0_core=core, sigma_mu_curve=[sig_curve[0].tolist(), sig_curve[1].tolist()],
                    data_targets=tgt))
    out.setdefault("variants", {})
    for i, name in enumerate(names):
        out["variants"][name] = run_variant(name, t, core, sig_curve, R_REAL, 20261210 + i)
        g = out["variants"][name]["grid"]
        print(f"[{time.time()-t0:.0f}s] {name}: hidden frac at f_pop=1 {out['variants'][name]['hidden_frac_at_fpop1']}", flush=True)
        for f in ("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"):
            o = g[f]
            print(f"   f={f}: dmed_lm {o['dmed_lm'][0]:+.4f}  change {o['change_dmed_lm'][0]:+.4f}+-{o['change_dmed_lm'][1]:.4f}"
                  f"  (w<1.2 {o['change_dmed12_lm'][0]:+.4f}, tail {o['change_dtail_lm'][0]:+.4f}, out l/m {o['out_low'][0]:.3f}/{o['out_mid'][0]:.3f})"
                  f"  keep<1.4 l/m/h {o['keep']['low'][1.4]:.3f}/{o['keep']['mid'][1.4]:.3f}/{o['keep']['high'][1.4]:.3f}"
                  f"  ruwe<1.4 cut changes dmed by {o['ruwe<1.4:cut_change_dmed_lm'][0]:+.4f}", flush=True)
        os.makedirs("results", exist_ok=True)
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
