"""Systematic (e): definitions of the sample cuts and samples, shared by the data side (cuts_data.py) and the forward
model (cuts_mock.py), so that both apply literally the same selections.

A sample is a list of cut names. A cut is either
  * static: a property of the real pair that the mock keeps (sky position, distance, magnitudes, parallaxes, RV
    availability, ipd flag, chance-alignment R, projected separation, ...), evaluated once on the catalogue; or
  * dynamic: it depends on the simulated velocity or companions and is re-evaluated on every mock realization:
    RUWE thresholds, Banik et al.'s 'uwe' cut (uwe = RUWE x the real star's uwe/RUWE ratio), the v~-uncertainty cut
    sigma(v~) <= f max(1, v~/2), and the M_tot range on the inferred mass.

Samples: the Chae-like (R < 0.01) base; the base plus one cut at a time, scanned over thresholds for the cut families named
in the problem (distance, magnitude, RUWE, RV availability) and Banik et al.'s other cuts; and the cumulative
Chae-like -> Banik-like path of bridge.py.
"""
import numpy as np
import bridge

BASE = bridge.CHAE + ["R<0.01"]


def static_cuts(df):
    C = {k: v for k, v in bridge.cuts(df).items() if k not in ("uwe", "sig_vt", "M_tot")}
    both = lambda f: np.asarray(f("1") & f("2"), bool)
    for dmax in (100, 125, 150, 175):
        C[f"d<{dmax}"] = np.asarray(df.d_bar < dmax, bool)
    for g in (13, 14, 15, 16, 17, 18):
        C[f"G<{g}"] = both(lambda k: df["phot_g_mean_mag" + k] < g)
    C["RV both"] = np.asarray(np.isfinite(df.dr2_radial_velocity1) & np.isfinite(df.dr2_radial_velocity2), bool)
    return C


DYN = ["uwe", "sig_vt", "M_tot"] + [f"ruwe<{x}" for x in (1.1, 1.2, 1.4, 2.0)] + [f"sig_vt<{f}" for f in (0.05, 0.2)]


def dynamic_cuts(vt, sig_vt, ruwe, uwe_fac, G, M_inf):
    """ruwe, uwe_fac, G: (n, 2). Returns the dynamic cut masks."""
    uwe = ruwe * uwe_fac
    lim = 1.2 * np.maximum(1, np.exp(-0.2 * (G - 19.5)))
    D = {"uwe": (uwe[:, 0] <= lim[:, 0]) & (uwe[:, 1] <= lim[:, 1]),
         "sig_vt": sig_vt <= 0.1 * np.maximum(1, vt / 2),
         "M_tot": (M_inf > 0.464) & (M_inf < 4.31)}
    for x in (1.1, 1.2, 1.4, 2.0):
        D[f"ruwe<{x}"] = (ruwe[:, 0] < x) & (ruwe[:, 1] < x)
    for f in (0.05, 0.2):
        D[f"sig_vt<{f}"] = sig_vt <= f * np.maximum(1, vt / 2)
    return D


SCANS = {  # name -> added cut, all on the Chae-like (R < 0.01) base
    "distance": ["d<175", "d<150", "d<125", "d<100"],
    "magnitude": ["G<18", "G<17", "G<16", "G<15", "G<14", "G<13"],
    "RUWE": ["ruwe<2.0", "ruwe<1.4", "ruwe<1.2", "ruwe<1.1", "uwe"],
    "RV availability": ["RV", "RV both"],
    "other Banik cuts": ["|b|>15", "ipd<=2", "s>2kau", "M_tot"],
    "v~ uncertainty": ["sig_vt<0.2", "sig_vt", "sig_vt<0.05"],
}


def samples():
    S = {"base": list(BASE)}
    for fam, cs in SCANS.items():
        for c in cs:
            S[f"+{c}"] = BASE + [c]
    active = set(bridge.CHAE)
    path = []
    for name, op, k in bridge.PATH:
        if op == +1: active.add(k)
        elif op == -1: active.discard(k)
        else: active.discard(k[0]); active.add(k[1])
        S["path: " + name] = sorted(active)
        path.append("path: " + name)
    return S, path


def sig_vt_of(dmu, vt, e):
    """sigma(v~) as common.derive computes it, for relative PM vectors dmu (n, 2) [mas/yr]; e: per-star error arrays."""
    m = np.hypot(dmu[:, 0], dmu[:, 1])
    ux, uy = np.where(m > 0, dmu[:, 0] / np.maximum(m, 1e-12), 1.0), np.where(m > 0, dmu[:, 1] / np.maximum(m, 1e-12), 0.0)
    var = sum(ux ** 2 * e[f"pmra_error{k}"] ** 2 + uy ** 2 * e[f"pmdec_error{k}"] ** 2
              + 2 * ux * uy * e[f"pmra_pmdec_corr{k}"] * e[f"pmra_error{k}"] * e[f"pmdec_error{k}"] for k in ("1", "2"))
    return vt * np.sqrt(var / np.maximum(m, 1e-9) ** 2 + (1.5 * e["sig_plx"] / e["plx"]) ** 2)


def per_star_errors(df):
    w1, w2 = 1 / df.parallax_error1.values ** 2, 1 / df.parallax_error2.values ** 2
    e = {f"{c}{k}": np.asarray(df[f"{c}{k}"].values, float) for c in ("pmra_error", "pmdec_error", "pmra_pmdec_corr") for k in ("1", "2")}
    e["sig_plx"] = 1 / np.sqrt(w1 + w2); e["plx"] = np.asarray(df.plx_bar.values, float)
    return e


def masks(S, static, dyn, idx=None):
    """Boolean mask per sample. static: dict of full-length arrays (indexed by idx if given); dyn: dict of arrays."""
    get = lambda c: dyn[c] if c in dyn else (static[c] if idx is None else static[c][idx])
    return {n: np.logical_and.reduce([get(c) for c in cs]) for n, cs in S.items()}
