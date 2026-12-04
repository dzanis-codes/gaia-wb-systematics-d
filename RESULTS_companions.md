# Systematic (a): hidden inner companions, on the common low-acceleration statistic

Scope: a PARTIAL answer to SciNet problem c0630402. It quantifies systematic (a), unresolved inner companions, on the
same pinned catalogue, Chae-like sample (R < 0.01) and statistic as [RESULTS.md](RESULTS.md) and
[RESULTS_noise.md](RESULTS_noise.md):

* δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, every effect is compared with 0.078 dex, the shift that Chae 2023's reported low-bin boost would produce.

**This analysis takes no position on MOND versus Newtonian gravity.** The mock below is Newtonian only because a
systematic is defined as what it does to a known truth. Mock and data contrasts are never compared to test gravity.
Only *changes* caused by companions are reported.

## Summary

* **Proxies on the data.** Removing pairs that companion proxies flag does not lower the contrast. The proxies are RUWE,
  `ipd_frac_multi_peak` and over-luminosity. Flagged pairs have higher v~ in every bin, and removing them changes
  δ_med(low−mid) by +0.003 to +0.011, each within 1.7σ of zero.
* **Forward model.** A Newtonian forward model with hidden companions is calibrated two ways, with neither calibration
  using low- or mid-bin velocities. One calibration uses the RUWE distribution; the other uses the high-bin v~ tail.
  At the calibrated companion rates (35–50% of systems), companions *lower* δ_med(low−mid):
  * base model: −0.009 ± 0.002;
  * −0.004 to −0.016 across 13 model variants.
  * No variant or calibration gives a positive shift.
* **Why the contrast barely moves.** Companions raise the absolute median v~ of every bin by +0.024 to +0.049 dex, which
  is 30–60% of the yardstick. They do so almost equally in all bins, so the contrast changes little. The low bin
  rises least, because its largest kicks push pairs out of the v~ < 1.5 window.
* **Consequence.** Hidden companions are a large systematic for any statistic compared with an absolute
  (companion-free) Newtonian expectation. They are a small systematic, of the opposite sign to the reported boost, for
  this self-calibrating contrast.

## 1. Data side: companion proxies (`companions_data.py` → `results/companions_data.json`)

Each proxy is applied to both stars of a pair. Uncertainties come from a paired Poisson bootstrap with B = 1000, so
each change carries only its own noise.

| variant | N low / mid / high | kept fraction low / mid / high | δ_med(low−mid) | change |
|---|---|---|---|---|
| all (Chae-like, R < 0.01) | 3111 / 10637 / 16357 | 1 / 1 / 1 | +0.0327 ± 0.0060 | — |
| RUWE < 1.4 | 2788 / 9340 / 13864 | 0.896 / 0.878 / 0.848 | +0.0353 ± 0.0067 | +0.0026 ± 0.0032 |
| RUWE < 1.2 | 2527 / 8367 / 11994 | 0.812 / 0.787 / 0.733 | +0.0376 ± 0.0074 | +0.0048 ± 0.0043 |
| RUWE < 1.1 | 1959 / 6264 / 8432 | 0.630 / 0.589 / 0.515 | +0.0425 ± 0.0084 | +0.0098 ± 0.0059 |
| ipd_frac_multi_peak ≤ 2 | 2987 / 10130 / 14967 | 0.960 / 0.952 / 0.915 | +0.0323 ± 0.0061 | −0.0004 ± 0.0018 |
| over-luminosity < 0.5 mag | 2056 / 6826 / 11235 | 0.661 / 0.642 / 0.687 | +0.0415 ± 0.0081 | +0.0087 ± 0.0053 |
| over-luminosity < 0.3 mag | 1550 / 5120 / 8807 | 0.498 / 0.481 / 0.538 | +0.0424 ± 0.0100 | +0.0097 ± 0.0077 |
| clean (RUWE < 1.2, ipd ≤ 2, over-lum. < 0.3) | 1322 / 4251 / 6502 | 0.425 / 0.400 / 0.398 | +0.0436 ± 0.0109 | +0.0109 ± 0.0090 |
| flagged (not clean) | 1789 / 6386 / 9855 | — | +0.0257 ± 0.0086 | −0.0071 ± 0.0062 |
| distance consistency 1σ (not 3σ) | 1856 / 6333 / 9267 | 0.597 / 0.595 / 0.567 | +0.0213 ± 0.0080 | −0.0114 ± 0.0055 |

Notes:

* **Over-luminosity.** This is the height above a clipped-median single-star ridge in (BP−RP, M_G). It is a crude
  proxy, because the metallicity spread also moves stars off the ridge (the 0.3 mag cut removes half the sample).
* **Median v~ of flagged pairs.** In the low bin, the median v~ is 0.675 for flagged pairs and 0.616 for clean pairs.
  Companions inflate v~, but in all bins alike.
* **Distance consistency.** The tighter cut is the only one that lowers the contrast, at 2.1σ. A 1σ cut keeps 59%
  where 68% is expected, which is consistent with the error underestimate found in RESULTS_noise.md. It is reported
  but not interpreted.
* **RUWE and blending.** RUWE is inflated by blending with the partner below about 6″: 36% of pairs at θ < 2″ have a
  star with RUWE > 1.4, against 17% at 6–10″. All RUWE calibrations below therefore use pairs wider than 6″. Even
  there, the RUWE > 1.4 fraction rises from 13.6% (low bin) to 15.8% (mid) and 20% (high).

## 2. Forward model (`mock_companions.py` → `results/mock_companions.json`)

The model keeps every Chae-like (R < 0.01) pair near the three bins as a template: 36,879 pairs. Each keeps its
observed visible-star masses, s, distance, G magnitudes and proper-motion errors. Only the velocities are simulated.

* **Outer orbit.**
  * Newtonian, with the *true* total mass.
  * Eccentricity follows p(e) ∝ e^α, with α(s) = clip(−1.26 + 0.85 log10 s/au, 0, 1.2). This is the form used by
    Chae 2023 (Eq. 6), after Hwang et al. 2022; it was taken from Chae and not re-derived from Hwang.
  * Orientation is isotropic and the orbital phase uniform.
* **Hidden companion.**
  * A system draws a candidate companion with probability f_pop.
  * Host star: the brighter star 40% of the time, the fainter 30%, both 30% (as in Chae 2023).
  * Period: log10 P[d] ~ N(5.03, 2.28) (Duquennoy & Mayor 1991, Raghavan et al. 2010), with P > 1 d.
  * Mass ratio: q ∈ [0.1, 1], p(q) ∝ q^0.4 (Banik et al. 2024, Eq. 21). Companions below 0.075 M☉ emit no light.
  * Candidates are dropped if they would be dynamically unstable (a_in > 0.2 s) or resolved by Gaia (wider than
    1″). The fraction of systems with a *hidden* companion is therefore 0.68–0.69 × f_pop in the base model, with
    the exact factor depending on s and d.
* **Gaia response.**
  * The photocentre moves by (β − B) r_rel(t), where B is the companion's mass fraction and β its light fraction.
  * It is sampled at 43 along-scan epochs over the 1009-day EDR3 baseline (Lindegren et al. 2021), with random times
    and scan angles, then fitted with a linear model of position plus proper motion.
  * The fitted slope is the proper-motion bias. The residual rms δ sets RUWE = ruwe0 √(1 + δ²/σ_ep²).
  * σ_ep(G) = 3.70 × median σ_μ(G) of stars with RUWE < 1.1; this is the 4-parameter fit for 43 epochs over 2.76 yr.
  * ruwe0 is the single-star RUWE core measured from the data: mode 1.037, left-side log-sd 0.086.
  * Unit checks:
    * P = 30 d: the kick averages out and only RUWE rises.
    * P ≈ 1000–3000 d: both the kick and RUWE are large.
    * P ≳ 10⁴ d: a full photocentre-velocity kick with no RUWE signature.
* **Inferred mass.** The mass comes from the combined G light, using the same relation as for the data. A companion
  therefore adds more mass than its light implies.
* **Noise and statistic.** Proper-motion noise is drawn from each star's catalogued errors. Binning, the window and the
  statistic all use *inferred* quantities, exactly as for the data.
* **Realizations.** There are 16 realizations per variant, with common random numbers across a grid of 21 values of
  f_pop. Uncertainties are the Monte Carlo standard errors.

## 3. Calibration (`calibrate_companions.py` → `results/calibrate_companions.json`)

Two calibrators are used, and neither uses low- or mid-bin velocities:

* **RUWE.** The fraction of pairs wider than 6″ with both RUWE < 1.4 (or < 1.2), fitted jointly over the three bins.
  RUWE is independent of gravity.
* **High-bin tail.** N(1.5 ≤ v~ < 2.0) / N(v~ < 1.5) in the high bin, for M_tot < 1.2, where ERH21 is complete to
  v~ ≈ 2.03. The high bin is the Newtonian regime for both camps. Data value: 0.0399 ± 0.0018 (N = 12,093).

Base model:

* **RUWE calibration.** It gives f_pop = 0.60, so 41% of systems have a hidden companion. The fitted kept fractions
  (0.845 / 0.840 / 0.804) match the data's (0.864 / 0.842 / 0.800). That includes most of the rise toward the high
  bin, which the model produces with no bin-dependent input.
* **Per-bin calibration.** Calibrating each bin separately gives f_pop = 0.52 / 0.59 / 0.61.
* **High-bin tail.** It gives f_pop = 0.75, a little higher than RUWE. That is expected if part of the v~ tail has
  other causes, such as an eccentricity prior that is too tight or underestimated errors.
* **Literature comparison.** Hidden fractions of 35–50% sit within Chae 2023's fitted f_multi of 0.39–0.65.

## 4. Result: the companion effect at the calibrated rates

These figures are changes caused by companions, relative to the same mock with f_pop = 0. Calibration: RUWE < 1.4.

| variant | f_pop | hidden fraction | Δδ_med(low−mid) | Δ (window v~ < 1.2) | Δδ_tail(low−mid) | change from a RUWE < 1.4 cut |
|---|---|---|---|---|---|---|
| base | 0.60 | 0.41 | −0.0106 ± 0.0010 | −0.0079 | −0.0153 | +0.0021 |
| Öpik (log-uniform a_in from 0.01 au, as in Chae 2023) | 0.35 | 0.35 | −0.0040 ± 0.0011 | −0.0031 | −0.0083 | +0.0012 |
| resolution limit 0.5″ | 0.60 | 0.37 | −0.0097 ± 0.0013 | −0.0068 | −0.0181 | +0.0021 |
| resolution limit 2″ | 0.60 | 0.45 | −0.0063 ± 0.0011 | −0.0057 | −0.0112 | +0.0029 |
| stability a_in < 0.3 s | 0.60 | 0.42 | −0.0074 ± 0.0016 | −0.0078 | −0.0119 | +0.0020 |
| stability a_in < 0.1 s | 0.60 | 0.41 | −0.0090 ± 0.0012 | −0.0070 | −0.0143 | +0.0014 |
| flat q | 0.55 | 0.38 | −0.0080 ± 0.0011 | −0.0058 | −0.0126 | +0.0020 |
| outer eccentricity thermal (α = 1) | 0.60 | 0.41 | −0.0066 ± 0.0017 | −0.0054 | −0.0100 | +0.0010 |
| outer eccentricity α = 1.9 (Banik et al. best fit) | 0.60 | 0.41 | −0.0072 ± 0.0013 | −0.0061 | −0.0096 | +0.0022 |
| periods 1 dex shorter (log P mean 4.0) | 0.45 | 0.36 | −0.0056 ± 0.0009 | −0.0041 | −0.0124 | +0.0009 |
| periods 1 dex longer (log P mean 6.0) | 0.90 | 0.49 | −0.0092 ± 0.0012 | −0.0068 | −0.0142 | +0.0031 |
| narrower periods (σ = 1.5 dex) | 0.65 | 0.50 | −0.0142 ± 0.0015 | −0.0116 | −0.0212 | +0.0024 |
| PM noise × 1.3 | 0.60 | 0.41 | −0.0094 ± 0.0016 | −0.0083 | −0.0157 | +0.0035 |

* **Other calibrations.** Calibrating on RUWE < 1.2 changes nothing materially. Calibrating on the high-bin tail gives
  −0.0067 to −0.0133.
* **Base model across seeds.** An independent re-run with 12 realizations and another seed gives −0.0082 ± 0.0009,
  against −0.0106 ± 0.0010 here. The base value is therefore quoted as **−0.009 ± 0.002**.
* **Bin-dependent companion fraction.** Calibrating each bin separately (`companions_perbin.py`) makes the effect *more*
  negative: base −0.0119 ± 0.0011, Öpik −0.0092 ± 0.0011, narrow periods −0.0160 ± 0.0010. The low bin needs the
  fewest companions.
* **Consistency with the data.** At the calibrated rate, the mock predicts that a RUWE < 1.4 cut changes δ_med by
  +0.001 to +0.004; the data shows +0.0026 ± 0.0032. For RUWE < 1.2, the mock predicts +0.001 to +0.004 against the
  data's +0.0048 ± 0.0043.

**Decomposition (base model, f_pop = 0.6).**

| mechanism | Δδ_med |
|---|---|
| Mass/light bias only (no kicks) | −0.0016 ± 0.0006 |
| Photocentre kicks only (mass inferred correctly) | −0.0042 ± 0.0015 |
| Both together | −0.0106 |

The two mechanisms are not additive. With the light bias on, companion hosts are assigned lower masses, so their v~
rises and their g_N falls; that moves kicked pairs between bins.

**Absolute per-bin shift.** Companions raise log10 med(v~) in each bin, relative to the companion-free mock:

| model | low | mid | high |
|---|---|---|---|
| base | +0.029 | +0.039 | +0.039 |
| Öpik | +0.024 | +0.028 | +0.029 |
| narrow periods | +0.036 | +0.049 | +0.046 |

The low bin rises least because its kicks, which are larger in v~ units since v~ ∝ √s for a fixed kick velocity, move
22% of low-bin pairs past v~ = 1.5 against 13% of mid-bin pairs. Those pairs leave the window rather than shifting
the median.

## 5. Place in the budget (Chae-like sample, δ_med(low−mid), yardstick 0.078 dex)

| systematic | effect on δ_med(low−mid) | source |
|---|---|---|
| (d) chance alignments, after R < 0.01 | +0.0003 ± 0.0002 | RESULTS.md, finding 9733a059 |
| proper-motion noise inflation | +0.013 (noise-matched, range 0.0135–0.0185) | RESULTS_noise.md, finding 3f1f883b |
| (a) hidden companions, calibrated | −0.009 ± 0.002 (range −0.004 to −0.016) | this file |

In this sample the noise inflation and the companion effect have opposite signs and similar sizes. Neither, nor the
two together, comes close to the 0.078 dex scale on the contrast. Hidden companions do shift each bin's absolute level
by 0.024–0.049 dex. A statistic built against a fixed Newtonian expectation therefore depends heavily on how f_multi
(or f_CB) is set; the self-calibrating contrast does not.

## Caveats

* **The calibration is an upper bound.** RUWE excess has causes other than companions, such as residual blending and
  calibration problems, so the RUWE-calibrated rate over- rather than under-estimates the companions RUWE can see.
* **Long periods are an extrapolation.** The companions that kick v~ without raising RUWE (P ≳ 10⁴ d) are reached by
  extrapolating the assumed period distribution. That is why the period-distribution variants are the widest part of
  the range.
* **Simplified scanning law.** Epochs are uniform in time and scan angles uniform. Parallax is not fitted, so parallax
  absorbs nothing, and parallax wobble is not modelled, so distance-consistency cuts are not reproduced.
* **The template carries companions already.** Its visible masses come from observed light, which already includes
  any real companions. This affects the mock's absolute level, not the paired changes reported here.
* **Not modelled.** There is no twin excess, no resolved third star (such systems are simply dropped), and no
  RV-based selection.
* **Specific to this statistic.** The negative sign comes from the windowed median contrast. The camps' model-based
  statistics, which fit an absolute Newtonian (or modified) template, respond to companions through f_multi / f_CB.
  Whether their calibrations leave a residual is not assessed here.

## Reproduce

```
python companions_data.py        # proxies on the data                     -> results/companions_data.json      (~1.5 min)
python mock_companions.py        # forward model, 15 variants, R = 16       -> results/mock_companions.json      (~18 min)
python calibrate_companions.py   # calibration and read-off                 -> results/calibrate_companions.json
python companions_perbin.py      # bin-dependent f_pop                      -> results/companions_perbin.json    (~3 min)
python fig_companions.py         # results/fig5_companions.png
```

`prep.py` must have been run first (see RESULTS.md). The seeds are fixed in the scripts. `R_REAL` sets the number of
realizations (default 16, as used here).
