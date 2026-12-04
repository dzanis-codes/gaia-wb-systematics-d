"""Fit the eccentricity index alpha per bin from the |cos psi| histograms, and translate the fitted low- and mid-bin
alphas into the change of delta_med(low-mid) relative to each prior.

Reads results/ecc_prior.json; writes results/ecc_fit.json.
  * chi^2(alpha) = sum_k (n_k - N p_k(alpha))^2 / (N p_k(alpha)) over 10 |cos psi| cells, p_k interpolated linearly on
    the 0.1-step alpha grid; best fit and Delta chi^2 = 1 interval; chi^2_min as a goodness of fit (cells - 2 dof).
  * Cell masks (MASKS): all cells, or without the |cos psi| > 0.9 cell (and without both end cells), renormalised.
  * Errors: 1000 multinomial bootstrap replicates of each data histogram, refitted (bins are independent samples).
  * Contrast: delta_med(alpha_low, alpha_mid) = log10 med_low(alpha_low) - log10 med_mid(alpha_mid), with the per-bin
    medians from the constant-alpha grid (same random numbers for every alpha), minus delta_med under each prior.
"""
import json
import numpy as np

RNG = np.random.default_rng(20261221)
# which |cos psi| cells enter the fit: all; without the radially aligned cell (|cos psi| > 0.9), whose excess over any
# e^alpha model drives the poor fits in the mid and high bins; without both end cells
MASKS = {"all": slice(0, 10), "drop>0.9": slice(0, 9), "drop<0.1&>0.9": slice(1, 9)}
B = 1000
FINE = np.round(np.arange(0, 2.6001, 0.01), 2)
YARD = 0.078


def fit(n, P, grid):
    """n: data counts (10), P: (n_alpha, 10) model probabilities on grid -> (alpha_hat, lo, hi, chi2min)."""
    Pf = np.array([np.interp(FINE, grid, P[:, k]) for k in range(P.shape[1])]).T
    Pf = np.clip(Pf, 1e-9, None); Pf /= Pf.sum(1, keepdims=True)
    N = n.sum()
    chi = ((n[None, :] - N * Pf) ** 2 / (N * Pf)).sum(1)
    i = int(np.argmin(chi)); c0 = chi[i]
    ok = np.flatnonzero(chi <= c0 + 1)
    return float(FINE[i]), float(FINE[ok[0]]), float(FINE[ok[-1]]), float(c0), Pf


def main():
    E = json.load(open("results/ecc_prior.json"))
    data = {k: np.array(v) for k, v in E["data"].items() if k.startswith("h")}
    out = {"runs": {}}
    for rn, run in E["runs"].items():
        grid = np.array(run["alpha_grid"])
        G = run["grid"]
        key = lambda a: f"{round(a, 2)}"
        med = {bn: np.array([G[key(a)][f"med_{bn}"][0] for a in grid]) for bn in ("low", "mid", "high")}
        lm = lambda bn, a: np.log10(np.interp(a, grid, med[bn]))
        sens = {bn: float((lm(bn, 1.4) - lm(bn, 1.2)) / 0.2) for bn in med}
        res = {"sensitivity_dlogmed_per_alpha_at_1.3": sens, "dalpha_needed_for_yardstick": float(YARD / abs(sens["low"])),
               "masks": {}}
        for mk, sl in MASKS.items():
            rm = {"fits": {}}
            for hk in sorted(data):
                n = data[hk][sl]
                P = np.array([np.array(G[key(a)][hk])[sl] for a in grid]); P = P / P.sum(1, keepdims=True)
                a, lo, hi, c0, Pf = fit(n, P, grid)
                N = int(n.sum())
                boots = [FINE[np.argmin(((RNG.multinomial(N, n / N)[None, :] - N * Pf) ** 2 / (N * Pf)).sum(1))] for _ in range(B)]
                rm["fits"][hk] = dict(alpha=a, lo=lo, hi=hi, chi2=c0, dof=len(n) - 2, N=N, boot_sd=float(np.std(boots)),
                                      boots=np.array(boots))
            bl, bm = rm["fits"]["hf_low"]["boots"], rm["fits"]["hf_mid"]["boots"]
            al, am = rm["fits"]["hf_low"]["alpha"], rm["fits"]["hf_mid"]["alpha"]
            d_meas = lm("low", al) - lm("mid", am); d_boot = lm("low", bl) - lm("mid", bm)
            rm["measured"] = dict(alpha_low=al, alpha_mid=am, alpha_high=rm["fits"]["hf_high"]["alpha"],
                                  dalpha_low_minus_mid=al - am, dalpha_sd=float(np.std(bl - bm)),
                                  dmed_lm=float(d_meas), dmed_lm_sd=float(np.std(d_boot)))
            rm["measured_vs_priors"] = {L: dict(change=float(d_meas - o["dmed_lm"][0]),
                                                sd=float(np.hypot(np.std(d_boot), o["dmed_lm"][1]))) for L, o in run["laws"].items()}
            for hk in rm["fits"]:
                rm["fits"][hk].pop("boots")
            res["masks"][mk] = rm
        res["priors"] = {L: dict(dmed_minus_saturating=o["dmed_lm_minus_saturating"],
                                 dlogmed_minus_saturating=[o[f"dlogmed_{bn}_minus_saturating"][0] for bn in ("low", "mid", "high")])
                         for L, o in run["laws"].items()}
        out["runs"][rn] = res
        print(f"== {rn}   sensitivity dlog med/dalpha l/m/h " + "/".join(f"{sens[b]:+.4f}" for b in ("low", "mid", "high"))
              + f";  dalpha for 0.078 dex {res['dalpha_needed_for_yardstick']:.1f}")
        for L, o in res["priors"].items():
            print(f"   prior {L:15s} minus saturating: dmed {o['dmed_minus_saturating'][0]:+.4f}+-{o['dmed_minus_saturating'][1]:.4f}"
                  f"  dlogmed l/m/h " + "/".join(f"{x:+.3f}" for x in o["dlogmed_minus_saturating"]))
        for mk, rm in res["masks"].items():
            f = rm["fits"]; m = rm["measured"]
            print(f"   [{mk:13s}] alpha low {f['hf_low']['alpha']:.2f}+-{f['hf_low']['boot_sd']:.2f} (chi2 {f['hf_low']['chi2']:.0f}/{f['hf_low']['dof']})"
                  f"  mid {f['hf_mid']['alpha']:.2f}+-{f['hf_mid']['boot_sd']:.2f} (chi2 {f['hf_mid']['chi2']:.0f})"
                  f"  high {f['hf_high']['alpha']:.2f}+-{f['hf_high']['boot_sd']:.2f} (chi2 {f['hf_high']['chi2']:.0f})"
                  f"  low-mid {m['dalpha_low_minus_mid']:+.2f}+-{m['dalpha_sd']:.2f}"
                  f"  -> vs hwang_eq29 {rm['measured_vs_priors']['hwang_eq29']['change']:+.4f}+-{rm['measured_vs_priors']['hwang_eq29']['sd']:.4f}"
                  f", vs const=2.0 {rm['measured_vs_priors']['const=2.0']['change']:+.4f}")
            print("      s-bins:", {k[3:]: f"{f[k]['alpha']:.2f}+-{f[k]['boot_sd']:.2f}" for k in f if k.startswith("hf_s")})
    json.dump(out, open("results/ecc_fit.json", "w"), indent=1)


if __name__ == "__main__":
    main()
