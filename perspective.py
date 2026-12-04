"""Systematic (c), projection and line-of-sight effects, part 1: exact geometry and the data-side correction.

Two comoving stars with the same 3-D velocity V show different proper motions because they sit at different sky positions
n1, n2 and (in general) different distances d1, d2. The statistic differences the catalogue's (pmra*, pmdec) components,
each in its own star's local frame, so its relative proper motion carries a spurious term

    dmu_p = mu(n1, d1, V) - mu(n2, d2, V),   mu(n, d, V) = (V . e_alpha(n), V . e_delta(n)) / (K d)

(K = 4.74047e-3 km/s per mas/yr per pc). With d1 = d2 = d it splits exactly, since it is linear in V = V_tan + v_r n0
(n0 = pair midpoint), into
  * T  : the tangential-velocity term (projection onto two tangent planes plus the rotation of the local alpha/delta
         basis between the two positions; ~ mu theta, larger near the celestial poles), independent of the RV;
  * v_r U : the radial-velocity ('perspective contraction') term, ~ -v_r theta / (K d) along the separation.
A line-of-sight separation dz = d1 - d2 adds ~ -mu dz / d along the systemic proper motion; it cannot be corrected per
pair (dz is unknown) and is forward-modelled in perspective_mock.py.

This script (data side) computes T and U for every Chae-like (R < 0.01) pair, verifies them against astropy, and recomputes
the common statistic delta_med(low-mid) after subtracting the correctable part (Banik et al. 2024 Sec. 2.3.1 style:
systemic RV = inverse-variance mean of the stars' Gaia DR2 RVs, or the one available), under several treatments of pairs
without an RV. It also records the |cos psi| histograms of the corrected data. Writes results/perspective_data.json.
"""
import json, os
import numpy as np
from common import load, select_chae, BINS, VT_MAX, MTOT_MAX, K_PM

N_DRAW = 20
RNG = np.random.default_rng(20261230)


def subset(df, mask):
    """Rows of df as a native-byte-order DataFrame (pandas cannot index the FITS big-endian buffers directly)."""
    import pandas as pd
    out = {}
    for c in df.columns:
        a = np.asarray(df[c].values)[mask]
        out[c] = a.astype(a.dtype.newbyteorder("=")) if a.dtype.kind in "fiub" else a
    return pd.DataFrame(out)


def unit(ra_deg, dec_deg):
    a, d = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def basis(ra_deg, dec_deg):
    """Local east (alpha) and north (delta) unit vectors, ICRS cartesian, shape (n, 3) each."""
    a, d = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    ea = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    ed = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1)
    return ea, ed


def mu_of(ra, dec, d_pc, V):
    """Proper motion (pmra*, pmdec) [mas/yr] of a star at (ra, dec, d) moving with 3-D velocity V [km/s]."""
    ea, ed = basis(ra, dec)
    return np.stack([np.sum(V * ea, -1), np.sum(V * ed, -1)], -1) / (K_PM * np.asarray(d_pc))[..., None]


def midpoint(ra1, dec1, ra2, dec2):
    n = unit(ra1, dec1) + unit(ra2, dec2)
    n /= np.linalg.norm(n, axis=-1, keepdims=True)
    return np.rad2deg(np.arctan2(n[:, 1], n[:, 0])) % 360, np.rad2deg(np.arcsin(n[:, 2]))


def systemic_V(ra0, dec0, d0, pmra0, pmdec0, rv):
    ea, ed = basis(ra0, dec0)
    return K_PM * d0[:, None] * (pmra0[:, None] * ea + pmdec0[:, None] * ed) + rv[:, None] * unit(ra0, dec0)


def sep_vector(df):
    """Separation star1 - star2 projected on the midpoint's (east, north) tangent plane [rad]; safe across RA = 0/360."""
    ra0, dec0 = midpoint(df.ra1.values, df.dec1.values, df.ra2.values, df.dec2.values)
    ea, ed = basis(ra0, dec0)
    dn = unit(df.ra1.values, df.dec1.values) - unit(df.ra2.values, df.dec2.values)
    return np.stack([np.sum(dn * ea, -1), np.sum(dn * ed, -1)], -1)


def pair_terms(df):
    """T (n,2) and U (n,2) [mas/yr, and mas/yr per km/s] at the common distance d_bar, plus the systemic-velocity pieces."""
    ra0, dec0 = midpoint(df.ra1.values, df.dec1.values, df.ra2.values, df.dec2.values)
    pmra0, pmdec0 = 0.5 * (df.pmra1.values + df.pmra2.values), 0.5 * (df.pmdec1.values + df.pmdec2.values)
    d = df.d_bar.values
    Vt = systemic_V(ra0, dec0, d, pmra0, pmdec0, np.zeros(len(d)))
    n0 = unit(ra0, dec0)
    T = mu_of(df.ra1.values, df.dec1.values, d, Vt) - mu_of(df.ra2.values, df.dec2.values, d, Vt)
    U = mu_of(df.ra1.values, df.dec1.values, d, n0) - mu_of(df.ra2.values, df.dec2.values, d, n0)
    return T, U, dict(ra0=ra0, dec0=dec0, pmra0=pmra0, pmdec0=pmdec0, vtan=K_PM * d * np.hypot(pmra0, pmdec0))


def systemic_rv(df):
    r1, r2 = df.dr2_radial_velocity1.values, df.dr2_radial_velocity2.values
    e1, e2 = df.dr2_radial_velocity_error1.values, df.dr2_radial_velocity_error2.values
    h1, h2 = np.isfinite(r1), np.isfinite(r2)
    w1, w2 = np.where(h1, 1 / e1 ** 2, 0), np.where(h2, 1 / e2 ** 2, 0)
    both = (np.nan_to_num(r1) * w1 + np.nan_to_num(r2) * w2) / np.maximum(w1 + w2, 1e-30)
    return np.where(h1 | h2, both, np.nan), h1 | h2


def draw_rv(rv, has, vtan, rng, nq=5):
    """For pairs without an RV: draw one from pairs with an RV in the same systemic tangential-speed quantile."""
    out = rv.copy()
    edges = np.quantile(vtan[has], np.linspace(0, 1, nq + 1)); edges[0], edges[-1] = -np.inf, np.inf
    q = np.digitize(vtan, edges[1:-1])
    for j in range(nq):
        pool = rv[has & (q == j)]
        miss = ~has & (q == j)
        out[miss] = rng.choice(pool, miss.sum())
    return out


def astropy_check(df, T, U, rv, idx):
    """Independent check of T + v_r U with astropy's spherical <-> cartesian transforms (same V for both stars)."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord, CartesianDifferential, CartesianRepresentation
    from astropy.coordinates import ICRS
    errs = []
    for i in idx:
        ra0, dec0 = midpoint(df.ra1.values[i:i + 1], df.dec1.values[i:i + 1], df.ra2.values[i:i + 1], df.dec2.values[i:i + 1])
        c0 = SkyCoord(ra=ra0[0] * u.deg, dec=dec0[0] * u.deg, distance=df.d_bar.values[i] * u.pc,
                      pm_ra_cosdec=0.5 * (df.pmra1.values[i] + df.pmra2.values[i]) * u.mas / u.yr,
                      pm_dec=0.5 * (df.pmdec1.values[i] + df.pmdec2.values[i]) * u.mas / u.yr,
                      radial_velocity=rv[i] * u.km / u.s, frame="icrs")
        V = c0.velocity
        mus = []
        for k in ("1", "2"):
            ck = SkyCoord(ra=df["ra" + k].values[i] * u.deg, dec=df["dec" + k].values[i] * u.deg, distance=df.d_bar.values[i] * u.pc, frame="icrs")
            pos = ck.cartesian.without_differentials()
            c = ICRS(pos.with_differentials(CartesianDifferential(V.d_x, V.d_y, V.d_z)))
            mus.append([c.pm_ra_cosdec.to_value(u.mas / u.yr), c.pm_dec.to_value(u.mas / u.yr)])
        ref = np.array(mus[0]) - np.array(mus[1])
        errs.append(float(np.max(np.abs(ref - (T[i] + rv[i] * U[i])))))
    return errs


def stat(vt, lg, Mt):
    o = {}
    for bn, (lo, hi) in BINS.items():
        k = (lg > lo) & (lg < hi) & (vt < VT_MAX) & (Mt < MTOT_MAX)
        o[bn] = float(np.median(vt[k]))
    o["dmed_lm"] = float(np.log10(o["low"] / o["mid"]))
    return o


def main():
    df = load("real")
    A = select_chae(df) & (df.R_chance_align.values < 0.01)
    d = subset(df, A)
    T, U, sysv = pair_terms(d)
    rv, has = systemic_rv(d)
    vc = d.v_c.values; Dk = K_PM * d.d_bar.values
    dmu = np.stack([(d.pmra1 - d.pmra2).values, (d.pmdec1 - d.pmdec2).values], 1)
    lg, Mt = d.log_gN.values, d.M_tot.values
    vt_of = lambda m: Dk * np.hypot(m[:, 0], m[:, 1]) / vc
    sel = np.flatnonzero(has)[:: max(1, has.sum() // 6)][:6]
    chk = astropy_check(d, T, U, np.nan_to_num(rv), sel)
    print("astropy check, max |diff| [mas/yr]:", ["%.1e" % e for e in chk])

    out = {"N": int(len(d)), "astropy_check_max_abs_diff_masyr": chk, "rv_fraction": {}, "size": {}, "treatments": {}}
    base = stat(vt_of(dmu), lg, Mt)
    out["treatments"]["none"] = base
    win = (vt_of(dmu) < VT_MAX) & (Mt < MTOT_MAX)
    for bn, (lo, hi) in BINS.items():
        k = (lg > lo) & (lg < hi) & win
        out["rv_fraction"][bn] = dict(N=int(k.sum()), any_rv=float(has[k].mean()))

    def treat(name, rvv, mask=None):
        m = dmu - (T + np.nan_to_num(rvv)[:, None] * U)
        if mask is None:
            o = stat(vt_of(m), lg, Mt)
            o["change_dmed_lm"] = o["dmed_lm"] - base["dmed_lm"]
        else:
            o0 = stat(vt_of(dmu)[mask], lg[mask], Mt[mask]); o = stat(vt_of(m)[mask], lg[mask], Mt[mask])
            o["uncorrected"] = o0; o["change_dmed_lm"] = o["dmed_lm"] - o0["dmed_lm"]
        for bn in BINS:
            ref = base[bn] if mask is None else o["uncorrected"][bn]
            o[f"dlogmed_{bn}"] = float(np.log10(o[bn] / ref))
        out["treatments"][name] = o
        return o

    treat("tangential_only (rv=0 for all)", np.zeros(len(d)))
    treat("known_rv (rv=0 where missing)", np.where(has, rv, 0.0))
    treat("rv_subset (pairs with an RV only)", rv, mask=has)
    draws = []
    for j in range(N_DRAW):
        rvd = draw_rv(rv, has, sysv["vtan"], RNG)
        m = dmu - (T + rvd[:, None] * U)
        o = stat(vt_of(m), lg, Mt)
        draws.append([o["dmed_lm"] - base["dmed_lm"]] + [np.log10(o[bn] / base[bn]) for bn in BINS])
        if j == 0:
            rv_draw0 = rvd
    draws = np.array(draws)
    out["treatments"]["known_rv + drawn (20 draws)"] = dict(change_dmed_lm=[float(draws[:, 0].mean()), float(draws[:, 0].std())],
        **{f"dlogmed_{bn}": [float(draws[:, i + 1].mean()), float(draws[:, i + 1].std())] for i, bn in enumerate(BINS)})

    # size of the spurious term in v~ units, per bin (window), with RV known or drawn (draw 0)
    pT, pR = Dk[:, None] * T / vc[:, None], Dk[:, None] * rv_draw0[:, None] * U / vc[:, None]
    ptot = pT + pR
    vt0 = vt_of(dmu)
    for bn, (lo, hi) in BINS.items():
        k = (lg > lo) & (lg < hi) & win
        nt, nr, na = np.hypot(*pT[k].T), np.hypot(*pR[k].T), np.hypot(*ptot[k].T)
        # component of the spurious term along the separation direction (the |cos psi| ~ 1 direction)
        out["size"][bn] = dict(median_theta_arcsec=float(np.median(d.pairdistance.values[k] * 3600)),
                               median_d_pc=float(np.median(d.d_bar.values[k])),
                               median_vtan_kms=float(np.median(sysv["vtan"][k])),
                               median_abs_rv_kms=float(np.median(np.abs(rv_draw0[k]))),
                               abs_dvt_tan_pct=[float(x) for x in np.percentile(nt, [50, 90, 99])],
                               abs_dvt_rv_pct=[float(x) for x in np.percentile(nr, [50, 90, 99])],
                               abs_dvt_total_pct=[float(x) for x in np.percentile(na, [50, 90, 99])],
                               frac_total_gt_0p03=float(np.mean(na > 0.03)), frac_total_gt_0p1=float(np.mean(na > 0.1)),
                               median_ratio_to_vt=float(np.median(na / vt0[k])))
    # |cos psi| histograms on the full ERH21 sample (as ecc_prior.data_side), uncorrected and corrected (RV known/drawn 0)
    import ecc_prior as EP
    sep = sep_vector(d)
    out["n_ra_wrap_pairs"] = int(np.sum(np.abs(d.ra1.values - d.ra2.values) > 180))   # where ecc_prior's flat-sky psi was wrong
    sig = np.sqrt(d.pmra_error1 ** 2 + d.pmra_error2 ** 2 + d.pmdec_error1 ** 2 + d.pmdec_error2 ** 2).values / np.sqrt(2)
    bound = EP.erh21_bound(np.hypot(*dmu.T), sig, d.d_bar.values, d.pairdistance.values * 3600)
    out["psi_hist"] = {}
    for name, m in (("none", dmu), ("corrected", dmu - (T + rv_draw0[:, None] * U))):
        absc = np.abs(np.sum(sep * m, 1)) / (np.hypot(*sep.T) * np.hypot(*m.T))
        snr = np.hypot(*m.T) / sig
        s = EP.summarise(vt_of(m), lg, Mt, absc, snr, d.s_au.values, bound)
        out["psi_hist"][name] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in s.items() if k.startswith(("hf_", "med_", "dmed"))}

    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/perspective_data.json", "w"), indent=1)
    print("RV fraction:", out["rv_fraction"])
    for k, v in out["treatments"].items():
        print(f"{k:38s}", {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items() if kk != "uncorrected"})
    for bn, v in out["size"].items():
        print(bn, {kk: (np.round(vv, 4).tolist() if isinstance(vv, list) else round(vv, 4)) for kk, vv in v.items()})


if __name__ == "__main__":
    main()
