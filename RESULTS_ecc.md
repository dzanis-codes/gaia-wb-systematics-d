# Systematic (b): the eccentricity prior, on the common low-acceleration statistic

Scope: a PARTIAL answer to SciNet problem c0630402. It quantifies systematic (b), the eccentricity prior, on the same
pinned catalogue, Chae-like sample (R < 0.01) and statistic as [RESULTS.md](RESULTS.md),
[RESULTS_noise.md](RESULTS_noise.md) and [RESULTS_companions.md](RESULTS_companions.md):

* δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, every effect is compared with 0.078 dex.

Deprojection choices are **not** assessed: this statistic bins on projected g_N and uses no deprojection.

**This analysis takes no position on MOND versus Newtonian gravity.** Only *changes* of the Newtonian expectation
between eccentricity laws are reported, never a comparison of mock and data contrasts. The ψ-angle measurement uses
orbit shape, not velocity scale.

## Summary

* **Choice of prior barely moves the contrast.** The published priors are Hwang et al. 2022's fit and table, the
  constants 1.0, 1.32 and 1.47, Banik et al.'s γ ≈ 2, and the saturating law used in the companion mock. They change
  the Newtonian expectation of δ_med(low−mid) by **≤ 0.004** relative to one another (≤ 0.003 with companions
  modelled), at most 6% of the yardstick. A uniform distribution (α = 0), which no camp uses, gives −0.006 to −0.008.
* **It does move the absolute level.** One unit of α moves each bin's log median v~ by −0.018 to −0.030 dex. Banik
  et al.'s flat-prior γ ≈ 2 against Hwang's α ≈ 1.3 is therefore −0.013 to −0.024 dex per bin, 17–31% of the
  yardstick, in any statistic compared with an absolute Newtonian template. To move the *contrast* by 0.078 dex, the
  low and mid bins would need eccentricity indices about **4** apart.
* **Measured from the data, via the angle ψ between separation and relative motion.**
  * **Result:** the low bin is, if anything, *less* eccentric than the mid bin. All-cell fits give
    Δα(low−mid) = −0.41 to −0.48 (± 0.15–0.21). That corresponds to +0.009 to +0.013 on the contrast relative to
    Hwang's α(s).
  * **Caveat:** the e^α model fits the mid and high bins poorly (χ² 19–27 for 8 dof). The cause is an excess of pairs
    moving almost exactly along their separation (|cos ψ| > 0.9). Without that cell, every fit is acceptable, but
    Δα = 0.00 to −0.43 (± 0.22–0.36) and the contrast effect is +0.001 to +0.009 (± 0.006–0.007), consistent with
    zero.
* **Budget entry for (b) on this contrast:**
  * choice among published priors: ≤ 0.004;
  * a separation-dependent eccentricity difference between the bins, as measured: 0 to +0.013. This entry is not
    robust; the robust upper end is about +0.009.
  * In all cases it is ≤ 17% of the yardstick (0.013 / 0.078).

## 1. Method (`ecc_prior.py` → `results/ecc_prior.json`)

The template, Gaia response and companion model are those of `mock_companions.py`. Each of the 36,879 Chae-like
pairs keeps its observed masses, s, d, G and PM errors. It gets a Newtonian outer orbit with p(e) = (α+1) e^α,
isotropic orientation and uniform phase.

* **Common random numbers.** The same uniform deviate u is used across every α (e = u^(1/(α+1))), together with the
  same mean anomaly and orientation. Differences between eccentricity laws therefore carry little Monte Carlo noise.
* **Constant-α grid:** α = 0, 0.1, …, 2.6.
* **Per-pair laws:**
  * Hwang et al. 2022 Eq. 29: α = 1.25 tanh((log s − 1.87)/0.88) + 0.12;
  * Hwang Table 1 as a step function;
  * the saturating law clip(−1.26 + 0.85 log s, 0, 1.2) used in the companion mock;
  * constants 0, 1 (thermal), 1.32 (Hwang, a few kau), 1.47 and 2.0. The last two stand in for Banik et al.'s
    Gaussian-prior and flat-prior γ.
* **Observation.** Exactly as for the data: catalogued PM noise (×1.0 or ×1.3) and, in two of the four setups, hidden
  companions at the RUWE-calibrated rate (f_pop = 0.6). Mass is inferred from light; binning and windowing use
  inferred quantities.
* **The angle ψ** is measured between the sky separation vector and the relative PM vector; |cos ψ| = 1 means motion
  along the separation.
  * Radial orbits put |cos ψ| near 1; circular orbits seen face-on put it near 0.
  * Its distribution depends on the eccentricities, not on the velocity scale. This is the method of Hwang et al. 2022.
  * |cos ψ| histograms (10 cells) are recorded per acceleration bin and per Hwang separation bin. Three selections
    are used:
    * the full ERH21 sample, with only the catalogue's bound-orbit cut applied identically to data and mock;
    * the statistic's window;
    * the window with S/N > 3.
  * The primary fits use the full sample. The window removes high-velocity, mostly eccentric pairs, so a different
    velocity scale would bias an α measured inside it.
* **Setups.** Four observation setups: with or without companions, crossed with noise ×1.0 or ×1.3. Each has 16
  realizations.

## 2. Sensitivity and the camps' priors (`ecc_fit.py` → `results/ecc_fit.json`)

Change in the Newtonian expectation relative to the saturating law, as a range over the four setups (MC errors
≤ 0.001):

| prior | Δδ_med(low−mid) | Δ log med low | Δ log med mid | Δ log med high |
|---|---|---|---|---|
| Hwang+22 Eq. 29 | −0.0008 to −0.0012 | −0.003 | −0.002 | 0.000 |
| Hwang+22 Table 1 (step) | +0.0010 to +0.0020 | −0.001 | −0.002 to −0.003 | −0.001 |
| thermal, α = 1 | −0.0009 to −0.0012 | +0.003 to +0.005 | +0.004 to +0.006 | +0.003 to +0.004 |
| α = 1.32 | +0.0001 to +0.0008 | −0.002 | −0.002 to −0.003 | −0.005 to −0.006 |
| α = 1.47 | +0.0004 to +0.0015 | −0.005 to −0.006 | −0.005 to −0.007 | −0.008 to −0.011 |
| α = 2.0 (≈ Banik et al. flat prior) | +0.0012 to +0.0044 | −0.013 to −0.016 | −0.015 to −0.020 | −0.019 to −0.024 |
| uniform, α = 0 | −0.0059 to −0.0083 | +0.025 to +0.035 | +0.032 to +0.042 | +0.034 to +0.043 |

**Sensitivity per unit α near 1.3, in d log med / dα:**

| bin | range |
|---|---|
| low | −0.018 to −0.021 |
| mid | −0.020 to −0.027 |
| high | −0.023 to −0.030 |

Matching 0.078 dex through the contrast alone would need |α_low − α_mid| ≈ 3.7–4.4.

## 3. Measurement from the data (`ecc_fit.py`)

The fit is χ² over the |cos ψ| cells against the α grid, interpolated in α. Errors come from 1000 multinomial
bootstrap replicates of each data histogram. Headline setup: companions at f_pop = 0.6, catalogued noise.

| cells used | α low (N = 3548) | α mid (N = 11680) | α high (N = 17269) | Δα(low−mid) | Δδ_med vs Hwang Eq. 29 |
|---|---|---|---|---|---|
| all 10 | 1.10 ± 0.18 (χ² 11/8) | 1.56 ± 0.12 (χ² 27/8) | 1.34 ± 0.07 (χ² 26/8) | −0.46 ± 0.21 | +0.010 ± 0.004 |
| without \|cos ψ\| > 0.9 | 0.80 ± 0.19 (χ² 8/7) | 1.18 ± 0.16 (χ² 6/7) | 1.14 ± 0.08 (χ² 15/7) | −0.38 ± 0.25 | +0.008 ± 0.006 |
| without both end cells | 0.80 ± 0.22 | 1.23 ± 0.17 | 1.20 ± 0.09 | −0.43 ± 0.28 | +0.009 ± 0.006 |

Across all four setups and three cell choices:

* Δα(low−mid) ranges from −0.48 to 0.00.
* The contrast effect relative to Hwang Eq. 29 ranges from +0.001 to +0.013. With all cells it is +0.009 to +0.013,
  at 2.3–3.4σ. Without the |cos ψ| > 0.9 cell (or both end cells) it is +0.001 to +0.009, each below 1.5σ.
* Fits inside the statistic's window, or with S/N > 3, agree with the full-sample fits to within 0.12 in α.

**The poor fits in the mid and high bins** come from a specific residual pattern. Data exceed the best e^α model at
|cos ψ| > 0.9 (+1.9 to +2.6σ) and near 0, and fall short at 0.5–0.8 (right panel of `results/fig6_eccentricity.png`).
The low bin shows no such pattern. Possible causes, none tested here:
* perspective effects, i.e. systematic (c), which add an apparent relative PM along the separation;
* astrometric systematics in closer pairs (the median θ is 5″ in the high bin and 17″ in the mid bin);
* a real departure from a power-law p(e).

Until one of these is modelled, the measured low-vs-mid eccentricity difference is model-dependent.

**Comparison with Hwang et al. 2022 Table 1.** Our fits per separation bin follow their α(s) trend: about 1.1–1.2 at
log s = 2.5–2.75, rising to 1.2–1.5 at 3.0–3.5. Hwang find a dip at 10–30 kau (1.17 after 1.32); our fits put the
lowest value in the 3.5–4.0 bin instead, at 0.7–1.3 depending on the cells used (left panel of the figure). Hwang's
selection differs from ours: Δμ/σ > 3, θ > 1.5″, R < 0.1, no M_tot or window cut.

## Caveats

* **The model is a pure power law in e.** The residual pattern shows this is not exact in the mid and high bins. A
  measured α is therefore a summary, not a parameter of the true distribution.
* **Window effect on the measurement.** ψ is independent of the velocity scale only up to ERH21's bound-orbit
  truncation at v~ ≈ 2.2/√M_tot. In the full sample this truncation removes few pairs, and the window fits agree.
* **Bound-orbit cut applied by formula.** The mock applies ERH21's cut using Δμ_orbit = 0.44 ϖ^1.5 θ^−0.5 mas/yr
  with a 2σ allowance. The errors propagated here ignore the per-star PM correlation.
* **Chae 2023's approach is not reproduced.** He assigns each binary its individual Hwang et al. eccentricity
  posterior, an approach between "a prior" and "a measurement". It would, in principle, carry any low-vs-mid
  difference that ψ shows.
* **Not assessed:** deprojection (this statistic needs none), and eccentricity–mass correlations.

## Reproduce

```
python ecc_prior.py   # sensitivity grid, laws, psi histograms; 4 setups x 16 realizations -> results/ecc_prior.json (~9 min)
python ecc_fit.py     # alpha fits, bootstrap, contrast changes                             -> results/ecc_fit.json
python fig_ecc.py     # results/fig6_eccentricity.png
```

`prep.py` must have been run first (see RESULTS.md). `ecc_prior.py` imports the template and Gaia response from
`mock_companions.py`. The seeds are fixed in the scripts.
