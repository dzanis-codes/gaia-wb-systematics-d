"""Systematic (c), part 3: does modelling projection and line-of-sight effects change the psi-angle eccentricity fit of
ecc_fit.py, and does it explain the excess of radially aligned pairs (|cos psi| > 0.9) in the mid and high bins?

Reads results/perspective_data.json (data |cos psi| histograms, uncorrected) and results/perspective_mock.json (alpha grid
with projection effects off and full, same random numbers). Fits alpha per bin as ecc_fit.fit does (chi^2 over cells,
1000 multinomial bootstrap replicates) and records, per bin, the data's excess in the |cos psi| > 0.9 cell over the best
all-cell model, next to the change of that cell's fraction that the projection effects produce in the mock.
Writes results/perspective_fit.json.
"""
import json
import numpy as np
import ecc_fit as EF

RNG = np.random.default_rng(20261232)
B = 1000


def main():
    D = json.load(open("results/perspective_data.json"))
    M = json.load(open("results/perspective_mock.json"))
    data = {k: np.array(v) for k, v in D["psi_hist"]["none"].items() if k.startswith("hf_")}
    out = {"runs": {}}
    for rn, run in M["runs"].items():
        grid = np.array(run["alpha_grid"]); key = lambda a: f"{round(a, 2)}"
        res = {}
        for mode in ("off", "full"):
            G = run["grid"][mode]
            med = {bn: np.array([G[key(a)][f"med_{bn}"][0] for a in grid]) for bn in ("low", "mid", "high")}
            lm = lambda bn, a: np.log10(np.interp(a, grid, med[bn]))
            rm = {}
            for mk, sl in EF.MASKS.items():
                fits = {}
                for hk in ("hf_low", "hf_mid", "hf_high"):
                    n = data[hk][sl]
                    P = np.array([np.array(G[key(a)][hk])[sl] for a in grid]); P = P / P.sum(1, keepdims=True)
                    a, lo, hi, c0, Pf = EF.fit(n, P, grid)
                    N = int(n.sum())
                    boots = np.array([EF.FINE[np.argmin(((RNG.multinomial(N, n / N)[None, :] - N * Pf) ** 2 / (N * Pf)).sum(1))] for _ in range(B)])
                    f = dict(alpha=a, chi2=c0, dof=len(n) - 2, N=N, boot_sd=float(np.std(boots)), boots=boots)
                    if mk == "all":
                        Pa = Pf[int(np.argmin(np.abs(EF.FINE - a)))]
                        f["excess_frac_cos>0.9"] = float(n[-1] / N - Pa[-1])
                        f["pull_cos>0.9"] = float((n[-1] - N * Pa[-1]) / np.sqrt(N * Pa[-1]))
                    fits[hk] = f
                bl, bm = fits["hf_low"]["boots"], fits["hf_mid"]["boots"]
                al, am = fits["hf_low"]["alpha"], fits["hf_mid"]["alpha"]
                rm[mk] = dict(fits={k: {kk: vv for kk, vv in v.items() if kk != "boots"} for k, v in fits.items()},
                              dalpha_low_minus_mid=al - am, dalpha_sd=float(np.std(bl - bm)),
                              dmed_lm_at_fit=float(lm("low", al) - lm("mid", am)),
                              dmed_lm_at_fit_sd=float(np.std(lm("low", bl) - lm("mid", bm))))
            res[mode] = rm
        # what the projection effects do to the |cos psi| > 0.9 fraction at fixed alpha (laws, full minus off)
        res["mock_change_frac_cos>0.9"] = {L: {bn: run["laws"][f"{L}|full"][f"change_frac_cos>0.9_{bn}"] for bn in ("low", "mid", "high")}
                                           for L in ("hwang_eq29", "saturating_1.2")}
        out["runs"][rn] = res
        print(f"== {rn}")
        for mode in ("off", "full"):
            for mk, rm in res[mode].items():
                f = rm["fits"]
                print(f"  {mode:4s} [{mk:13s}] " + "  ".join(f"{h[3:]} {f[h]['alpha']:.2f}+-{f[h]['boot_sd']:.2f} (chi2 {f[h]['chi2']:.0f}/{f[h]['dof']})" for h in f)
                      + f"  dalpha {rm['dalpha_low_minus_mid']:+.2f}+-{rm['dalpha_sd']:.2f}")
            f = res[mode]["all"]["fits"]
            print(f"       excess frac(cos>0.9) l/m/h " + "/".join(f"{f[h]['excess_frac_cos>0.9']:+.4f}({f[h]['pull_cos>0.9']:+.1f}s)" for h in f))
        print("  mock change of frac(cos>0.9), full - off:", res["mock_change_frac_cos>0.9"])
    json.dump(out, open("results/perspective_fit.json", "w"), indent=1)


if __name__ == "__main__":
    main()
