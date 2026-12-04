# Systematic (e): sample-cut choices, on the common low-acceleration statistic

Scope: a PARTIAL answer to SciNet problem c0630402. It quantifies systematic (e), the sample-cut choices (distance,
magnitude, RUWE, radial-velocity availability and the camps' other cuts). It uses the same pinned catalogue,
Chae-like sample (R < 0.01) and statistic as [RESULTS.md](RESULTS.md), [RESULTS_noise.md](RESULTS_noise.md),
[RESULTS_companions.md](RESULTS_companions.md), [RESULTS_ecc.md](RESULTS_ecc.md) and
[RESULTS_perspective.md](RESULTS_perspective.md):

* δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, every effect is compared with 0.078 dex.

**This analysis takes no position on MOND versus Newtonian gravity.** For each cut it compares two *changes*: how much
the cut changes the data's contrast, and how much it changes the Newtonian expectation of the contrast through what it
selects. It never compares a mock contrast with a data contrast.

## Summary

* **Cuts move the statistic a lot, but mostly as expected.** Added one at a time to the Chae-like sample:
  * a magnitude limit (G < 18 … 13) changes δ_med(low−mid) by −0.004 to −0.028;
  * a distance limit (d < 175 … 100 pc) by −0.004 to −0.021;
  * requiring an RV by −0.009 ± 0.009;
  * a RUWE limit (< 2.0 … 1.1) by +0.001 to +0.010;
  * the v~-uncertainty cut (σ(v~) ≤ f·max(1, v~/2), f = 0.2 … 0.05) by −0.019 to −0.035.

  The largest are up to 45% of the yardstick.
* **The forward model reproduces them.** The model is a Newtonian mock with the real pairs' properties and everything
  modelled so far: PM noise, RUWE-calibrated hidden companions and projection/line-of-sight effects. The cuts change
  its expected contrast by similar amounts. All 24 single-cut residuals (data change minus model change) lie within
  1.8σ of zero.
  * **What drives each cut:** PM noise drives the magnitude, distance, RV and σ(v~) cuts. Companions drive the RUWE
    cuts (the noise-only model gives ~0 there).
  * **Projection effects cancel most of the distance cut's expected change.** Nearer pairs have less noise but larger
    angular separations.
* **The convention gap between the camps is accounted for.**
  * Turning the Chae-like sample into the Banik-like one changes the data's contrast by **−0.024 ± 0.011**.
  * The same path changes the Newtonian expectation by **−0.021 ± 0.003**: −0.021 from noise alone, −0.025 with PM
    errors underestimated by 1.3. That is 87–107% of the data change.
  * The residual is **−0.002 ± 0.011**, and the step-by-step residuals give χ² = 7.9 for 12 steps.
* **Budget entry for (e):** the camps' sample conventions move this statistic by 0.024 dex (31% of the yardstick).
  About 90% of that is the expected selection effect of the cuts, mostly through PM noise. A residual of
  −0.002 ± 0.011 is left that the modelled systematics do not account for. A cut changing the contrast is therefore
  not, by itself, evidence of anything. Each sample has to be compared with a template selected the same way,
  including its measurement noise.

## 1. Method

**Samples (`cuts_defs.py`).** Every sample is a list of named cuts, applied identically to data and mock.

* **Static cuts** are properties of the real pair, which the mock keeps: distance, magnitudes, parallaxes, RV
  availability, |b|, ipd, R, s and Chae's distance-consistency and PM-relative-error cuts.
* **Dynamic cuts** depend on the simulated velocity or companions, so the mock re-evaluates them on each realization:
  * RUWE thresholds;
  * Banik et al.'s uwe cut. Mock uwe is mock RUWE times the real star's uwe/RUWE ratio;
  * the σ(v~) cut, from the mock relative PM with the catalogued errors and correlations;
  * the M_tot range, on the inferred mass.

The samples are:

* the Chae-like base;
* the base plus one cut, over threshold scans for each family the problem names;
* the cumulative Chae-like → Banik-like path of `bridge.py`. It ends exactly at `common.select_banik`, which is
  asserted.

**Data (`cuts_data.py` → `results/cuts_data.json`).** Errors come from a paired Poisson bootstrap (B = 1000) with one
weight per pair shared by all samples. A cut's change therefore carries only the noise of the pairs it removes.

**Model (`cuts_mock.py` → `results/cuts_mock.json`).**

* **Template:** every pair that enters any sample (41,344 pairs near the bins).
* **Each pair keeps** its real masses, s, d, G, sky position, PM errors, parallaxes and flags.
* **Velocities:**
  * a Newtonian outer orbit with Hwang et al. 2022's eccentricity law, rotated onto the real position angle;
  * hidden companions with Gaia's photocentre response and RUWE (`mock_companions.py`);
  * catalogued PM noise;
  * projection and line-of-sight effects (`perspective.py`).
* **Model ladder** (common random numbers, 32 realizations): noise only; + companions (f_pop = 0.6); + companions +
  projection (**the full model**); + projection only; full model with PM errors × 1.3.

**Decomposition (`cuts_decomp.py` → `results/cuts_decomp.json`, `results/fig8_cuts.png`).** The residual is the data
change minus the full model's change. Its error is the data's paired-bootstrap error combined in quadrature with the
mock's standard error.

## 2. One cut at a time, on the Chae-like (R < 0.01) sample

Base: δ_med(low−mid) = 0.0327, with 3,111 low-bin and 10,637 mid-bin pairs in the window.

| cut | kept (low / mid) | data change | noise only | + companions | full model | full, noise × 1.3 | residual (vs full) |
|---|---|---|---|---|---|---|---|
| d < 175 pc | 0.76 / 0.74 | −0.0040 ± 0.0040 | −0.0036 | −0.0038 | −0.0014 | −0.0014 | −0.0026 ± 0.0041 |
| d < 150 pc | 0.52 / 0.51 | −0.0089 ± 0.0066 | −0.0090 | −0.0093 | −0.0043 | −0.0044 | −0.0047 ± 0.0067 |
| d < 125 pc | 0.32 / 0.32 | −0.0211 ± 0.0100 | −0.0141 | −0.0121 | −0.0024 | −0.0026 | −0.0187 ± 0.0102 (1.8σ) |
| d < 100 pc | 0.17 / 0.17 | −0.0095 ± 0.0152 | −0.0159 | −0.0139 | −0.0003 | +0.0001 | −0.0091 ± 0.0155 |
| G < 18 | 0.91 / 0.89 | −0.0040 ± 0.0025 | −0.0035 | −0.0039 | −0.0030 | −0.0014 | −0.0009 ± 0.0026 |
| G < 17 | 0.72 / 0.69 | −0.0048 ± 0.0047 | −0.0104 | −0.0105 | −0.0080 | −0.0077 | +0.0033 ± 0.0048 |
| G < 16 | 0.46 / 0.45 | −0.0123 ± 0.0067 | −0.0190 | −0.0187 | −0.0153 | −0.0167 | +0.0030 ± 0.0069 |
| G < 15 | 0.25 / 0.26 | −0.0213 ± 0.0098 | −0.0253 | −0.0249 | −0.0207 | −0.0226 | −0.0006 ± 0.0099 |
| G < 14 | 0.13 / 0.14 | −0.0282 ± 0.0170 | −0.0256 | −0.0254 | −0.0224 | −0.0243 | −0.0059 ± 0.0172 |
| G < 13 | 0.07 / 0.08 | −0.0134 ± 0.0239 | −0.0288 | −0.0276 | −0.0279 | −0.0305 | +0.0145 ± 0.0243 |
| RUWE < 2.0 | 0.95 / 0.93 | +0.0010 ± 0.0022 | +0.0000 | +0.0014 | +0.0017 | +0.0016 | −0.0006 ± 0.0023 |
| RUWE < 1.4 | 0.90 / 0.88 | +0.0026 ± 0.0029 | +0.0001 | +0.0024 | +0.0027 | +0.0027 | −0.0001 ± 0.0029 |
| RUWE < 1.2 | 0.81 / 0.79 | +0.0048 ± 0.0041 | −0.0000 | +0.0026 | +0.0036 | +0.0034 | +0.0012 ± 0.0041 |
| RUWE < 1.1 | 0.63 / 0.59 | +0.0098 ± 0.0055 | +0.0012 | +0.0043 | +0.0052 | +0.0048 | +0.0046 ± 0.0056 |
| uwe (Banik et al.) | 0.97 / 0.96 | −0.0006 ± 0.0017 | −0.0000 | +0.0007 | +0.0012 | +0.0010 | −0.0018 ± 0.0018 |
| RV (either star) | 0.44 / 0.46 | −0.0093 ± 0.0085 | −0.0113 | −0.0128 | −0.0105 | −0.0114 | +0.0012 ± 0.0086 |
| RV (both stars) | 0.07 / 0.07 | +0.0002 ± 0.0250 | −0.0276 | −0.0237 | −0.0220 | −0.0244 | +0.0222 ± 0.0253 |
| \|b\| > 15° | 0.74 / 0.73 | −0.0016 ± 0.0037 | +0.0008 | −0.0002 | +0.0009 | +0.0011 | −0.0025 ± 0.0038 |
| ipd ≤ 2 | 0.96 / 0.95 | −0.0004 ± 0.0017 | +0.0002 | +0.0001 | +0.0004 | +0.0004 | −0.0008 ± 0.0017 |
| s > 2 kau | 1.00 / 0.62 | +0.0036 ± 0.0026 | +0.0012 | +0.0006 | +0.0002 | +0.0006 | +0.0034 ± 0.0026 (1.3σ) |
| M_tot range | 0.94 / 0.93 | −0.0025 ± 0.0021 | −0.0022 | −0.0019 | −0.0019 | −0.0014 | −0.0006 ± 0.0021 |
| σ(v~), f = 0.2 | 0.68 / 0.88 | −0.0193 ± 0.0049 | −0.0196 | −0.0188 | −0.0161 | −0.0183 | −0.0033 ± 0.0050 |
| σ(v~), f = 0.1 (Banik et al.) | 0.40 / 0.67 | −0.0244 ± 0.0084 | −0.0227 | −0.0219 | −0.0188 | −0.0228 | −0.0055 ± 0.0085 |
| σ(v~), f = 0.05 | 0.17 / 0.40 | −0.0353 ± 0.0119 | −0.0262 | −0.0236 | −0.0189 | −0.0226 | −0.0163 ± 0.0122 (1.3σ) |

Model changes carry Monte Carlo errors of 0.001–0.003 (included in the residual errors).

What drives each family:

* **Magnitude, RV and σ(v~):** PM noise. The noise-only model already gives most of the change. A brighter, less
  noisy sample has a smaller noise inflation of v~, and the inflation is largest in the low bin, where v_c is
  smallest. The RV requirement is in effect a magnitude cut: DR2 RVs exist only for bright stars. Compared with the
  noise-only estimate of 3f1f883b (55–75% of the σ(v~) cut's effect), the full model accounts for 77–93% of the Banik
  et al. cut (−0.019 to −0.023 of −0.024).
* **Distance:** two opposing effects. Noise falls with distance (−0.014 for d < 125 pc, noise only). Projection
  effects grow as pairs come closer, because the same s spans a larger angle, and cancel most of that in the full model
  (−0.002). The data's d < 125 pc change (−0.021 ± 0.010) is the largest residual in the table, at 1.8σ.
* **RUWE:** hidden companions. The noise-only model gives ~0. With companions, removing high-RUWE pairs raises the
  contrast by +0.002 to +0.005, as the data do (+0.001 to +0.010). This agrees with 7a7f8da5.
* **|b|, ipd, s > 2 kau, M_tot range:** each changes the contrast by < 0.004 in both data and model.

## 3. Chae-like → Banik-like, step by step

| step | data | noise only | full model | full, noise × 1.3 | residual (vs full) |
|---|---|---|---|---|---|
| drop R < 0.01 | +0.0002 ± 0.0012 | +0.0020 | +0.0018 | +0.0020 | −0.0016 ± 0.0013 |
| add \|b\| > 15° | −0.0017 ± 0.0038 | +0.0003 | +0.0009 | +0.0013 | −0.0027 ± 0.0039 |
| add G < 17 | −0.0017 ± 0.0055 | −0.0115 | −0.0088 | −0.0086 | +0.0071 ± 0.0055 |
| add uwe | −0.0007 ± 0.0027 | −0.0002 | +0.0018 | +0.0014 | −0.0025 ± 0.0028 |
| add ipd ≤ 2 | −0.0009 ± 0.0025 | −0.0003 | −0.0004 | −0.0001 | −0.0004 ± 0.0026 |
| add RV | −0.0023 ± 0.0095 | −0.0046 | −0.0044 | −0.0060 | +0.0021 ± 0.0096 |
| add σ(v~) cut | −0.0193 ± 0.0076 | −0.0069 | −0.0091 | −0.0130 | −0.0102 ± 0.0077 |
| add M_tot range | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| add s > 2 kau | −0.0033 ± 0.0038 | −0.0003 | −0.0010 | −0.0006 | −0.0022 ± 0.0039 |
| drop PM-relative-error cut | +0.0050 ± 0.0055 | −0.0004 | −0.0011 | −0.0014 | +0.0062 ± 0.0056 |
| drop distance consistency | −0.0002 ± 0.0006 | +0.0000 | −0.0001 | +0.0000 | −0.0001 ± 0.0006 |
| drop 4 < M_G < 14 | +0.0030 ± 0.0066 | −0.0000 | +0.0007 | +0.0011 | +0.0023 ± 0.0067 |
| replace d < 200 pc by ϖ > 4 mas | −0.0018 ± 0.0060 | +0.0013 | −0.0013 | −0.0014 | −0.0005 ± 0.0061 |
| **total** | **−0.0236 ± 0.0107** | **−0.0206** | **−0.0212 ± 0.0026** | **−0.0252** | **−0.0024 ± 0.0110** |

Residual χ² over the 12 non-trivial steps: 7.9.

* **The order of the steps matters.** Once G < 17 and the RV requirement have removed most of the faint, noisy pairs,
  the model expects the σ(v~) cut to do less (−0.009) than it does on the full Chae-like sample (−0.019).
* **Two residuals partly cancel:** G < 17 (+0.007) and σ(v~) (−0.010), each at 1.3σ. With PM errors × 1.3 the σ(v~)
  residual falls to −0.006.
* Earlier, 9733a059 identified the σ(v~) cut as the only step that changes the data's contrast by more than 2σ. It is
  also the step where the expected selection effect is largest.

## 4. What this means for the budget

* **Sample cuts are the largest single item in the budget so far** on this statistic. The convention gap is 0.024 dex
  in the data. Individual cut choices move the contrast by up to 0.035 dex (σ(v~) with f = 0.05) or 0.028 dex
  (G < 14).
* **Nearly all of it is the expected effect of selecting on measurement quality.** Within the errors, nothing is left
  for the cuts to be removing beyond what the model already contains (noise, companions, projection effects). This
  does not say which sample is better. It says that each must be compared with a template that applies the same cuts
  to the same noise.
* **Not resolved by this test:** residuals of ±0.01 (the size of the data's bootstrap errors on the path) are still
  allowed. The errors are dominated by the data's sampling noise, not by the model.

## Caveats

* **The model's expected changes are computed with Newtonian orbits.** The noise-driven part depends on the ratio of
  noise to true velocity. Its dependence on the velocity scale was not tested here. Applying the same selection to a
  template with a different low-bin velocity scale would give a somewhat different expected change.
* **ipd and |b| are applied as static properties.** The mock does not model why a star has a high ipd fraction
  (partly unresolved companions), so the ipd cut's model change is composition only.
* **Mock uwe** is mock RUWE times the real star's uwe/RUWE ratio. The model of RUWE inflation by close-pair blending
  (θ < 6″) is not included; the calibration in 7a7f8da5 used θ > 6″ pairs.
* **The template** contains the pairs of every sample (41,344, of which 40,879 are in the Chae-like base). Pairs that
  enter only the Banik-like end of the path are few.
* **Not assessed:** Banik et al.'s own pair catalogue (v_sky < 3 km/s, r_sky < 50 kau), extinction (A_V < 0.5) and
  their cluster vetting. These cannot be reproduced on ERH21 (see RESULTS.md).

## Reproduce

```
python cuts_data.py     # data side, paired bootstrap            -> results/cuts_data.json (~3 min)
python cuts_mock.py     # forward model, 5 model rungs x 32 real. -> results/cuts_mock.json (~6 min)
python cuts_decomp.py   # residuals, path, figure                 -> results/cuts_decomp.json, results/fig8_cuts.png
```

`prep.py` must have been run first (see RESULTS.md). `cuts_mock.py` uses `mock_companions.py` (whose `template()` gained
an optional sample mask, used only here), `perspective.py` and `perspective_mock.py`. The seeds are fixed in the
scripts.
