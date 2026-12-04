"""Derived quantities, the two camps' sample conventions, and the common low-acceleration statistic.

Everything is computed identically for the real candidate catalogue and the 'shifted' chance-alignment catalogue of
El-Badry, Rix & Heintz 2021 (ERH21), so that shifted counts estimate the chance alignments in any selection.

Observable (common to both camps; Chae 2023 Eqs. 3-5, Banik et al. 2024 Eq. 3):
  v_p = 4.7404e-3 km/s * |Delta mu| [mas/yr] * d_bar [pc]   (d_bar from the inverse-variance-weighted mean parallax)
  s   = theta [arcsec] * d_bar [pc]  au
  v~  = v_p / sqrt(G M_tot / s),   g_N = G M_tot / s^2 (projected Newtonian acceleration)
Masses: Banik et al. 2024 Eq. 6 G-band mass-luminosity relation (with its linear extensions), applied to both stars.
No perspective (systemic-RV) correction is applied: that is systematic (c) of the problem, held fixed here.
"""
import numpy as np, pandas as pd

GM_SUN = 1.32712440018e20      # m^3 s^-2
AU = 1.495978707e11            # m
K_PM = 4.740470446e-3          # km/s per (mas/yr * pc)

# --- Banik et al. 2024 Eq. 6: M_G = 4.887 - 5.693 x + 0.4164 x^2 + 0.9611 x^3, x = ln(M/Msun), valid 0.6 < M_G < 11.1,
#     linear extensions with slopes dM_G/dx = -3.3 (faint/low-mass side) and -2.9 (bright/high-mass side).
#     The cubic is monotonic only between its turning points dM_G/dx = 0 (x = -1.557, +1.268); use that branch.
_x = np.linspace(-1.5569, 1.2679, 200001)
_mg = 4.887 - 5.693 * _x + 0.4164 * _x ** 2 + 0.9611 * _x ** 3
_ok = (_mg >= 0.6) & (_mg <= 11.1)
_xc, _mgc = _x[_ok], _mg[_ok]
assert np.all(np.diff(_mgc) < 0), "cubic must be monotonic over its validity range"
X_FAINT, X_BRIGHT = _xc[0], _xc[-1]          # x at M_G = 11.1 (low mass) and at M_G = 0.6 (high mass)


def mass_from_MG(mg):
    mg = np.asarray(mg, float)
    x = np.interp(-mg, -_mgc, _xc)             # inside the cubic's range (interp needs increasing abscissa)
    x = np.where(mg > 11.1, X_FAINT + (mg - 11.1) / -3.3, x)
    x = np.where(mg < 0.6, X_BRIGHT + (mg - 0.6) / -2.9, x)
    return np.exp(x)


def load(tag):
    z = np.load(f"data/{tag}.npz")
    df = pd.DataFrame({k: z[k] for k in z.files})
    # ERH21 stores missing values of these columns as 1e20 (not NaN): convert, so isfinite() means 'measured'
    for c in ("dr2_radial_velocity", "dr2_radial_velocity_error", "bp_rp"):
        for k in ("1", "2"):
            a = df[c + k].values.astype(float)
            df[c + k] = np.where(np.abs(a) > 1e10, np.nan, a)
    return derive(df)


def derive(df):
    w1, w2 = 1 / df.parallax_error1 ** 2, 1 / df.parallax_error2 ** 2
    plx = (w1 * df.parallax1 + w2 * df.parallax2) / (w1 + w2)
    df["plx_bar"] = plx
    df["d_bar"] = 1000.0 / plx
    dpmra, dpmdec = df.pmra1 - df.pmra2, df.pmdec1 - df.pmdec2
    dmu = np.hypot(dpmra, dpmdec)
    df["dmu"] = dmu
    df["v_p"] = K_PM * dmu * df.d_bar
    df["s_au"] = df.pairdistance * 3600.0 * df.d_bar
    for k in ("1", "2"):
        df["MG" + k] = df["phot_g_mean_mag" + k] + 5 * np.log10(plx / 100.0)
        df["M" + k] = mass_from_MG(df["MG" + k])
    df["M_tot"] = df.M1 + df.M2
    vc = np.sqrt(GM_SUN * df.M_tot / (df.s_au * AU)) / 1e3           # km/s
    df["v_c"] = vc
    df["vt"] = df.v_p / vc
    df["log_gN"] = np.log10(GM_SUN * df.M_tot / (df.s_au * AU) ** 2)
    # first-order error on v~ from proper motions (projected on the Delta-mu direction) and the mean parallax
    ux, uy = np.where(dmu > 0, dpmra / dmu, 1.0), np.where(dmu > 0, dpmdec / dmu, 0.0)
    var_dmu = sum(ux ** 2 * df["pmra_error" + k] ** 2 + uy ** 2 * df["pmdec_error" + k] ** 2
                  + 2 * ux * uy * df["pmra_pmdec_corr" + k] * df["pmra_error" + k] * df["pmdec_error" + k] for k in ("1", "2"))
    sig_plx = 1 / np.sqrt(w1 + w2)
    # v~ ~ dmu * d^(3/2) / sqrt(M); M depends on d only weakly (ignored here)
    df["sig_vt"] = df.vt * np.sqrt(var_dmu / np.maximum(dmu, 1e-9) ** 2 + (1.5 * sig_plx / plx) ** 2)
    for k in ("1", "2"):
        nu = np.maximum(df["astrometric_n_good_obs_al" + k] - 5, 1)
        df["uwe" + k] = np.sqrt(df["astrometric_chi2_al" + k] / nu)
        df["d" + k] = 1000.0 / df["parallax" + k]
        df["sig_d" + k] = 1000.0 * df["parallax_error" + k] / df["parallax" + k] ** 2
    return df


def select_chae(df):
    """Chae 2023 Sec. II.1 cuts on ERH21 ('clean', d < 200 pc), without the chance-alignment R cut (varied separately)."""
    m = (df.binary_type == "MSMS")
    m &= np.abs(df.d1 - df.d2) < 3 * np.hypot(df.sig_d1, df.sig_d2)
    for k in ("1", "2"):
        m &= (df["pmra_error" + k] / np.abs(df["pmra" + k]) < 0.01) & (df["pmdec_error" + k] / np.abs(df["pmdec" + k]) < 0.01)
        m &= (df["MG" + k] > 4) & (df["MG" + k] < 14)
    m &= (df.s_au > 200) & (df.s_au < 30000)
    m &= df.d_bar < 200
    return m.values


def select_banik(df):
    """Banik et al. 2024 Sec. 2 cuts, as far as they can be applied to ERH21 (they built their own pair catalogue with
    v_sky < 3 km/s and r_sky < 50 kAU; ERH21's bound-orbit cut truncates v~ near 2.2/sqrt(M_tot/Msun) instead).
    Not reproducible here: A_V < 0.5 (no extinction column), their faint-companion and cluster vetting, the systemic-RV
    perspective correction. Banik et al. apply no R cut."""
    m = (df.binary_type == "MSMS")
    for k in ("1", "2"):
        m &= np.abs(df["b" + k]) > 15
        m &= df["phot_g_mean_mag" + k] < 17
        m &= df["parallax" + k] > 4
        m &= df["uwe" + k] <= 1.2 * np.maximum(1, np.exp(-0.2 * (df["phot_g_mean_mag" + k] - 19.5)))
        m &= df["ipd_frac_multi_peak" + k] <= 2
    m &= np.isfinite(df.dr2_radial_velocity1) | np.isfinite(df.dr2_radial_velocity2)
    m &= (df.M_tot > 0.464) & (df.M_tot < 4.31)
    m &= df.sig_vt <= 0.1 * np.maximum(1, df.vt / 2)
    m &= (df.s_au > 2000) & (df.s_au < 30000)
    return m.values


# Acceleration bins (log10 g_N / m s^-2), edges as Chae 2023's x0 bins but on the projected g_N
BINS = {"low": (-11.5, -9.8), "mid": (-9.8, -8.5), "high": (-8.5, -7.5)}
# common v~ window: ERH21's bound-orbit selection truncates near v~ = 2.229/sqrt(M_tot); restricting to M_tot < 2.2 keeps
# the truncation above 1.5, so the window v~ < 1.5 is complete in both catalogues
VT_MAX, MTOT_MAX = 1.5, 2.2
