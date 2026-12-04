# Which ingredients each camp's Newtonian template contains, and the offsets of camp-matched templates

Scope: SciNet problem c0630402, follow-up to the combined budget (e6188ef4). That finding showed which template
ingredients and sample choices give a large or a small offset of the data from the Newtonian expectation, but it did
not check which ingredients each camp's own template contains. This file checks that from the papers' text. It then
builds a camp-matched template for each camp in the same forward model and reports its offset on the common
statistic:

* The statistic is δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, effects are compared with 0.078 dex: the low-bin shift in v~ implied by Chae 2023's reported boost
  (log10 √1.43). It is a yardstick, not a model.

**This analysis takes no position on MOND versus Newtonian gravity.**

* The offsets are against Newtonian templates only.
* They are measured on this one model-free statistic, not on either camp's own statistic or likelihood.
* No expectation under any other gravity law is computed.
* The camp-matched templates copy each camp's *ingredients*. They do not reproduce either analysis.

Sources:

* Chae 2023, arXiv:2305.04613 v4 (ApJ 952, 128).
* Banik et al. 2024, arXiv:2311.03436 v4 (MNRAS 527, 4573).

Both were read in their arXiv HTML versions. The specific sections and equations each point rests on are cited in the
tables below. Not read: Chae Secs. IV.3 (after Fig. 27), IV.4 and V.1, and Banik et al.'s Appendices B–E.

## Summary

* **Ingredients**:

  | ingredient | Chae 2023 template | Banik et al. 2024 template |
  |---|---|---|
  | PM measurement noise | **not added to the mock** (but see the ambiguity below) | **not in the model** (sample cut instead) |
  | hidden companions | yes | yes |
  | tangential projection term | no | **cannot be determined from the text** |
  | systemic-RV term | no (data not corrected) | yes (data corrected) |
  | line-of-sight term on the systemic motion | **no** | **no** |
  | outer eccentricities | per binary | p(e) ∝ e^γ, γ fitted |
  | chance alignments | sample cut only | modelled |

  More detail on each row:

  * **PM noise, Chae.** Sec. III.4 steps 1–7 and Sec. IV.1 add none to the mock. Sec. III.3 says the velocities are
    "sampled taking into account the measured uncertainties"; whether that step also applies to the mock is not
    stated.
  * **PM noise, Banik et al.** Sec. 2.3 and 2.4.6 leave it out of the model. They cut on σ(v~) instead (their Eq. 10)
    and estimate the remaining effect at about 2% of the RMS.
  * **Hidden companions.** Chae fits f_multi to the high-acceleration data. Banik et al. fit a free f_CB.
  * **Tangential projection term, Banik et al.** They fix a sky plane per pair, normal along the bisector of the two
    star directions, but do not give the v_sky formula.
  * **Systemic-RV term, Banik et al.** The data are corrected using the systemic RV (Sec. 2.3.1). Pairs with no RV
    are rejected.
  * **Line-of-sight term on the systemic motion.** Chae's Eq. 19 gives both stars the same systemic proper motion.
    Banik et al.'s orbit library has no such term (Sec. 3.1.1).
  * **Outer eccentricities.** Chae uses per-binary ranges from Hwang et al. 2022. Banik et al. use p(e) ∝ e^γ with
    γ fitted at 2.0.
  * **Chance alignments.** Chae removes them with R < 0.01. Banik et al. model them with a free f_LOS of about 2%.

* **Correction to an earlier statement.** RESULTS_perspective.md (3f722f84) said Chae's mock "includes the
  line-of-sight term". It does not. His mock places the stars at different distances, but only the orbital velocity is
  divided by each star's distance (Eqs. 16 and 19). It therefore lacks the ~μΔz/d term from the systemic motion that
  3f722f84 sizes at +0.008 on this statistic.

* **Camp-matched templates.** Same forward model as e6188ef4. The full template reproduces e6188ef4's values exactly.

  * **Chae-matched**: companions with f calibrated as Chae does (template matched to the data's high bin, giving
    f = 0.53); no PM noise; no projection terms. In the Chae-like sample, the data exceed it by **+0.039 ± 0.006
    (6.6σ, statistical)**, half the yardstick. If Sec. III.3's sampling does add catalogued noise to his mock, the
    offset is +0.019 (3.1σ).
  * **Banik-matched**: companions; no PM noise; tangential and RV terms included, or the RV term alone; γ = 2. In the
    Banik-like sample, the data exceed it by **+0.012 ± 0.011 (1.1σ)**, or +0.014 (1.3σ) with the RV term alone.

* **What sets the difference, on this statistic.** Swap the templates between the samples:
  * The Banik-matched template on the Chae-like sample gives +0.033 to +0.038 (5.4–6.2σ).
  * The Chae-matched template on the Banik-like sample gives +0.015 to +0.025 (1.3–2.3σ).

  The large offset therefore follows the **sample**: the Chae-like conventions keep noise-dominated pairs that neither
  camp's template adds noise for. It does not follow the camps' template differences: their different projection
  treatments change the expectation by ≤ 0.005. Banik et al.'s σ(v~) cut removes most of the noise their model leaves
  out: in their matched template noise adds +0.0004 to +0.0007 here, consistent with their 2% estimate.
* **Not modelled by either camp, by their papers' text.** The line-of-sight term on the systemic motion. It adds
  +0.008 to +0.009 (Chae-like) and +0.007 to +0.009 (Banik-like) to the expectation on this statistic, 9–12% of the
  yardstick. Including it would lower both camps' offsets by about that much.

## 1. Ingredients, from the papers' text

### Chae 2023 (arXiv:2305.04613 v4)

* **Mock velocities.** Sec. III.4 steps 5–6, Eqs. 17–19. Each star's proper motion is a constant μ_M plus its share of
  the orbital velocity divided by its own distance (d_A, d_B from Eq. 16). μ_M is the same for both stars; the paper
  sets it to the error-weighted mean observed PM and calls it physically irrelevant. Consequences:
  * the relative PM of the mock contains no systemic-motion term;
  * there is no tangential term, no systemic-RV term and no line-of-sight × systemic-motion term.

  The separation along the line of sight enters only through the 1/d_A, 1/d_B factors on the orbital term, which is
  a relative change of order 10⁻⁴.
* **Data velocities.** Eqs. 3–4: v_p = 4.74 × 10⁻³ km/s · Δμ · d, with Δμ the difference of the PM components and d
  the error-weighted mean distance. The paper describes no perspective or systemic-RV correction; RVs are used only in
  consistency checks (Sec. II.1, Figs. 5–6). Banik et al. 2024 Sec. 5.2 describe Chae's method the same way.
* **PM noise.**
  * The mock steps (Sec. III.4 steps 1–7) add none, and Sec. IV.1 says the mock differs from the data only in that
    the PMs are replaced by simulated ones.
  * Sec. III.3 says the projected velocity of a Monte Carlo realization is sampled with the measured PM uncertainties.
    The paper does not say whether this also applies to the mock, so both readings are run below.
  * PM errors are otherwise controlled by a cut: relative PM error < 0.01, with 0.005 and 0.003 as alternatives.
    Appendix B varies the cut and finds that f_multi "depends critically on PM errors" while δ_obs−newt stays
    consistent.
* **Companions.** Secs. III.2 and III.4 step 7, Eqs. 11–13 and 20:
  * which star hosts the companion: the brighter 40%, the fainter 30%, both 30%;
  * inner a: log-uniform from 0.01 au;
  * photocentre response through η_phot, with no response for P_in < 3 yr;
  * f_multi is iterated until δ_obs−newt = 0 at x0 ≈ −8.0 (Sec. IV.2). The fitted values are 0.39–0.65; 0.65 for
    the 200 pc clean sample.
* **Eccentricities.** Sec. III.1. Per-binary ranges from Hwang et al. 2022, drawn from a truncated Gaussian, with
  p(e) ∝ e^γ_e where the most likely e ≥ 0.99.
* **Chance alignments.** Removed by R < 0.01 (Sec. II.1); not modelled.

### Banik et al. 2024 (arXiv:2311.03436 v4)

* **Data velocities.**
  * Sec. 2.3: the full 5×5 Gaia covariance is used in a Monte Carlo, and the sky plane is fixed per pair with its
    normal along the bisector of the two star directions.
  * Sec. 2.3.1: the systemic RV (inverse-variance mean, or the single available RV) is assigned to both stars and
    enters v_sky "through perspective effects". Pairs without any RV are rejected (Sec. 2.4.4).
  * The explicit v_sky formula is not given. It is therefore not determined whether the tangential term (two tangent
    planes, rotated α/δ axes) is removed, so both cases are run below.
  * Sec. 2.3.2 states that the main analysis assigns the same line-of-sight distance to both stars. It also contains
    a sentence saying each star gets its own parallax distance; we could not reconcile the two. The line-of-sight
    deprojection (Eq. 8) serves the uncertainty estimate behind the Eq. 10 cut, and the masses.
* **PM noise.**
  * Sec. 2.3: not in the main analysis, "included indirectly in the sample selection".
  * Sec. 2.4.6, Eq. 10: the cut σ(v~) ≤ 0.1 max(1, v~/2). After it they neglect v~ uncertainties, since an error of
    0.1 raises the RMS by about 2%.
  * Sec. 5.2: measurement errors would make a Newtonian population look "somewhat Milgromian".
* **Companions.** Sec. 3.2, Eqs. 18–25:
  * free fraction f_CB per star, fitted at 63%;
  * p(q) ∝ q^0.4, plus a 4% equal-mass spike;
  * inner a log-uniform over 1.5 dex below k_CB·a;
  * photocentre factor (Eqs. 19–20);
  * constant velocity over the Gaia baseline.
* **Model geometry.** Sec. 3.1.1: orbits are projected for a distant observer. There is no term for the two stars'
  different distances times the systemic motion.
* **Eccentricities.** Eq. 17, p(e) = (γ+1) e^γ. γ is free, with a nominal fit of 2.04; the Hwang prior on γ is run as a
  variant.
* **Chance alignments.** Sec. 3.3, Eq. 27: a component ∝ v~ with free f_LOS, fitted at 1.9%.

## 2. Camp-matched templates (`camp_mock.py` → `results/camp_mock.json`; `camp_assemble.py` → `results/camps.json`)

**Setup.** Same pairs, cuts, realizations (32) and random numbers as `budget_mock.py`. The full template reproduces
e6188ef4's values exactly: +0.0252, +0.0068 and +0.0034.

* **Projection pieces:**
  * tan = the tangential term;
  * rv = the systemic-RV term;
  * sys_los = the line-of-sight term on the systemic motion.

  Correcting the data for a term and adding the term to the template are equivalent for the offset, to first order.
* **Chae-matched template:**
  * companions, outer eccentricities from Hwang et al. 2022 Eq. 29, no projection pieces;
  * PM noise: none, or catalogued noise (the second reading of Sec. III.3);
  * f calibrated as in Chae: the template's high-bin log median v~ is matched to the data's by interpolating over
    f = 0.4–1.0;
  * this gives f = 0.53 for the Chae-like sample, against Chae's own fitted 0.65 for his 200 pc clean sample.
* **Banik-matched template:**
  * companions with f_pop = 0.6, bracketed by 0.4 and 0.8;
  * no PM noise;
  * projection: tan + rv, or rv alone;
  * γ = 2 or Eq. 29.

**Offset = data − template** (errors: statistical; σ = data bootstrap ⊕ Monte Carlo):

| template | Chae-like (data 0.0327 ± 0.0060) | Chae-like + σ(v~) cut (0.0083 ± 0.0102) | Banik-like (0.0091 ± 0.0106) |
|---|---|---|---|
| **Chae-matched, f calibrated, no noise** | **+0.039 (6.6σ)**, f = 0.53 | +0.015 (1.4σ), f = 0.44 | |
| Chae-matched, f = 0.4 … 1.0, no noise | +0.037 to +0.040 (6.1–6.5σ) | +0.014 to +0.017 (1.4–1.6σ) | +0.015 to +0.025 (1.3–2.3σ) |
| Chae-matched, f = 0.6, catalogued noise | +0.019 (3.1σ) | +0.014 (1.3σ) | +0.016 (1.5σ) |
| Banik-matched, no noise, tan + rv, γ = 2 | +0.033 (5.4σ) | +0.009 (0.9σ) | **+0.012 (1.1σ)** |
| Banik-matched, no noise, rv only, γ = 2 | +0.038 (6.1σ) | +0.014 (1.3σ) | +0.014 (1.3σ) |
| Banik-matched, no noise, tan + rv, Eq. 29 | +0.035 (5.7σ) | +0.010 (1.0σ) | +0.013 (1.2σ) |
| Banik-matched, f_pop 0.4 / 0.8, γ = 2 | +0.032 / +0.034 | +0.006 / +0.009 | +0.009 / +0.017 |
| Banik-matched + catalogued noise, γ = 2 | +0.012 (1.9σ) | +0.008 (0.7σ) | +0.012 (1.1σ) |
| reference: full (e6188ef4), Eq. 29 | +0.0075 (1.2σ) | +0.0015 (0.1σ) | +0.0057 (0.5σ) |

**What the table shows:**

* **Each camp's matched template on its own sample.** The Chae-matched template on the Chae-like sample gives +0.039
  (6.6σ). The Banik-matched template on the Banik-like sample gives +0.012 (1.1σ).
* **The sample decides, not the camps' template differences.** At the same f_pop and eccentricity law, the two
  camp-matched templates differ by 0.004–0.005, which is the tangential and RV terms. Across all variants the
  camp-matched offsets span +0.033 to +0.040 on the Chae-like sample and +0.009 to +0.025 on the Banik-like sample.
  Going from the Chae-like to the Banik-like sample lowers the offset by about 0.02 for either template (0.022
  Chae-matched, 0.021 Banik-matched).

  What drives this is noise. Neither template adds PM noise, while the Chae-like sample keeps the pairs whose v~ is
  noise-inflated. In that sample the catalogued noise raises the expectation by +0.020 to +0.022. With the σ(v~) cut
  it adds only +0.001 to +0.003, consistent with Banik et al.'s 2% estimate.
* **One effect neither template contains.** The line-of-sight term on the systemic motion raises the expectation by
  +0.008 to +0.009 (Chae-like) and +0.007 to +0.009 (Banik-like). This is the full template minus the template with
  companions, noise and the tangential and RV terms. Adding it would lower both camps' offsets by that much.
* **The f calibration matters little in the Chae-like sample.** Across f = 0.4–1.0 the Chae-matched expectation
  changes by ≤ 0.003 there. The calibration mainly changes the absolute v~ level. In the Banik-like sample the contrast
  is more sensitive to f: 0.011 across f = 0.4–1.0.

## Caveats

* **These templates copy the ingredients, not the analyses.** Chae's statistic is a deprojected median residual in
  log g with Monte Carlo deprojection, and Banik et al. fit a binned likelihood with free population parameters. The
  offsets here do not translate into either camp's significance. The size of an omitted ingredient's effect on their
  statistic could differ from its effect on this one.
* **Two readings of the text are open.**
  * Whether Chae's Sec. III.3 sampling adds noise to the mock. The two readings give +0.039 or +0.019; both are
    reported.
  * Whether Banik et al.'s v_sky construction removes the tangential term. The two readings differ by 0.002–0.005.
  * Banik et al.'s two statements on the distances used for the nominal v~ could not be reconciled. Either way their
    *model* has no systemic line-of-sight term.
* **Approximations of each camp's choices:**
  * Chae's per-binary eccentricities are approximated by Hwang et al. Eq. 29.
  * Chae's companion model is approximated by the RUWE-calibrated companion model of 7a7f8da5, with f re-calibrated.
  * Banik et al.'s free population parameters are fixed at nominal values or bracketed (γ = 2, f_pop 0.4–0.8).
  * Banik et al.'s chance-alignment component (f_LOS ≈ 2%) is not added; 9733a059 puts its effect here at +0.0003.
* **Samples.** The Banik-like sample is an ERH21 approximation (789c5ef6). Banik et al.'s own catalogue cannot be
  reproduced on ERH21: it has v_sky < 3 km/s, r_sky < 50 kau, extinction and cluster cuts.
* **Not read.** Chae Secs. IV.3 (after Fig. 27), IV.4 and V.1; Banik et al. Appendices B–E, including Appendix E on
  Chae's velocity limit. Later papers by either camp were not checked.

## Reproduce

```
python cuts_data.py       # data side (789c5ef6)                         -> results/cuts_data.json
python camp_mock.py       # camp-matched templates, 32 realizations       -> results/camp_mock.json (~5 min)
python camp_assemble.py   # offsets and Chae-style f calibration          -> results/camps.json
```

`prep.py` must have been run first (see RESULTS.md). The seeds are fixed, and are the same as in `budget_mock.py`.
