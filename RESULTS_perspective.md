# Systematic (c): projection and line-of-sight effects, on the common low-acceleration statistic

Scope: a PARTIAL answer to SciNet problem c0630402. It quantifies systematic (c) on the same pinned catalogue, Chae-like
sample (R < 0.01) and statistic as [RESULTS.md](RESULTS.md), [RESULTS_noise.md](RESULTS_noise.md),
[RESULTS_companions.md](RESULTS_companions.md) and [RESULTS_ecc.md](RESULTS_ecc.md):

* δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, every effect is compared with 0.078 dex.

**This analysis takes no position on MOND versus Newtonian gravity.** It reports how much projection and line-of-sight
effects move the statistic, and the Newtonian expectation of it, never a comparison of mock and data contrasts.

## Summary

* **What the effect is.** Two comoving stars at slightly different sky positions and distances show different proper
  motions even with identical 3-D velocities. The statistic differences the catalogue's (pmra*, pmdec) components, so
  it picks up a spurious relative motion with three parts:
  * a tangential-velocity term: the two tangent planes and local α/δ axes differ;
  * a radial-velocity term: ~v_r θ along the separation;
  * a line-of-sight term: ~μ Δz/d along the systemic proper motion.

  The first two can be corrected per pair if the systemic RV is known. The third cannot, because Δz is unknown. All
  three grow with the angular separation, so they act almost only on the **low bin**.
* **Size, in a forward model** (the companion/eccentricity mock, each pair at its real position with its real
  systemic velocity, its own orbit's Δz). Relative to a template without projection effects, the Newtonian expectation
  of δ_med(low−mid) changes by:
  * tangential term: **+0.0036 to +0.0037** (± 0.0005);
  * plus systemic RV (the correctable part): **+0.0051 to +0.0056**;
  * plus line-of-sight separation (full): **+0.0135 to +0.0140** (± 0.0009).

  All of it is in the low bin (its log median rises by 0.014 dex; mid and high change by ≤ 0.0005). The total is
  **17–18% of the yardstick**, and nearly two thirds of it is the line-of-sight term that no per-pair correction
  removes.
* **The correctable part, on the data.** Subtracting the tangential and RV terms from the observed relative proper
  motions (RV = inverse-variance mean of the stars' Gaia DR2 RVs; 44–46% of pairs have one) changes δ_med(low−mid) by:
  * **−0.0034** with RV = 0 where it is missing;
  * **−0.0040 ± 0.0011** with missing RVs drawn from pairs of similar tangential speed;
  * **−0.0014** for the tangential term alone.

  These agree with the mock's +0.0036 / +0.0054 within the scatter of a single sample (0.002–0.003; the data are one
  realization).
* **The radial-alignment excess found under systematic (b) is not a projection effect.** In the data, the mid bin's
  |cos ψ| > 0.9 cell holds 1.2–1.5% more pairs than the best e^α model (2.2–3.0σ), and the high bin's 0.7–0.8% more.
  Projection effects add **≤ 0.07%** to that cell in the mid bin and **≤ 0.01%** in the high bin. That is at least 15
  times too little in the mid bin and nothing in the high bin. Refitted with projection effects included, every eccentricity
  index moves by ≤ 0.18 (within its error), and the mid and high χ² stay at 19–30 for 8 dof.
* **Budget entry for (c) on this contrast:** +0.014 dex (+0.005 correctable plus +0.008 not correctable per pair),
  relative to a Newtonian template that omits projection effects; ≈ 0 against one that includes them exactly. Whether
  an analysis's template includes the line-of-sight term therefore moves its low bin by 0.014 dex.

## 1. Geometry (`perspective.py` → `results/perspective_data.json`)

A star at unit vector n and distance d with 3-D velocity V has
μ = (V·e_α(n), V·e_δ(n)) / (K d), with K = 4.74047 × 10⁻³ km s⁻¹ per mas yr⁻¹ pc.

For a pair:

* The systemic velocity V is built at the pair's midpoint from the mean proper motion, the mean (parallax-weighted)
  distance and the systemic RV.
* The spurious term is dμ_p = μ(n₁, d₁, V) − μ(n₂, d₂, V).
* With d₁ = d₂ it is linear in V = V_tan + v_r n₀. It therefore splits exactly into T (from V_tan) and v_r U.

T and v_r U were checked against astropy's spherical/cartesian transforms for six pairs; they agree to ≤ 5 × 10⁻¹²
mas/yr.

Size of the correctable part in units of v~ (window; missing RVs drawn; percentiles 50/90/99):

| bin | median θ | median d | median v_tan | median \|v_r\| | \|Δv~\| tangential | \|Δv~\| RV | \|Δv~\| total | share > 0.1 |
|---|---|---|---|---|---|---|---|---|
| low | 73″ | 147 pc | 36 km/s | 19 km/s | 0.015 / 0.12 / 0.50 | 0.023 / 0.10 / 0.30 | 0.036 / 0.17 / 0.55 | 20% |
| mid | 17″ | 149 pc | 37 km/s | 18 km/s | 0.002 / 0.012 / 0.06 | 0.003 / 0.012 / 0.03 | 0.004 / 0.018 / 0.07 | 0.5% |
| high | 5″ | 146 pc | 36 km/s | 19 km/s | 0.0003 / 0.002 / 0.009 | 0.0004 / 0.002 / 0.005 | 0.0007 / 0.003 / 0.010 | 0.01% |

The RV term's median, 0.02–0.03 in the low bin, matches Banik et al. 2024's estimate (Sec. 2.3.1: ≲ 0.03 in v~ for a
20 km/s systemic RV at 10 kau and 100 pc). The tangential term, which needs no RV, is comparable to it at the median
and larger in the tail: the local α axis rotates by Δα sin δ between the stars, which grows toward the celestial poles.

Data-side corrections, on δ_med(low−mid) (uncorrected value 0.0327):

| treatment | change | Δ log med low / mid / high |
|---|---|---|
| tangential term only (all RVs set to 0) | −0.0014 | −0.0015 / −0.0002 / −0.0001 |
| tangential + RV where known (0 elsewhere) | −0.0034 | −0.0032 / +0.0002 / −0.0001 |
| tangential + RV, missing RVs drawn (20 draws) | −0.0040 ± 0.0011 | −0.0038 / +0.0002 / −0.0001 |
| pairs with an RV only (45%), corrected vs uncorrected | −0.0013 | −0.0019 / −0.0007 / +0.0002 |

The last row is a different sample (Banik et al. keep only pairs with an RV, Sec. 2.4.4); restricting to it changes
the uncorrected contrast itself by −0.009, which belongs to systematic (e), not (c).

## 2. Forward model (`perspective_mock.py` → `results/perspective_mock.json`)

The mock of `mock_companions.py` / `ecc_prior.py` is extended so that each pair:

* keeps its real sky position, mean proper motion, distance and systemic RV (drawn per realization where missing, from
  pairs with an RV in the same tangential-speed quintile);
* has its orbit rotated about the line of sight onto the real position angle. The orbital motion and the catalogued PM
  noise are then in the same (pmra*, pmdec) frame;
* puts its stars at d₁ = d + (M₂/M) Δz and d₂ = d − (M₁/M) Δz, where Δz is the orbit's own line-of-sight separation
  (the same split as Chae 2023 Eq. 16 uses in his mock).

Two setups: RUWE-calibrated companions (f_pop = 0.6) or none, catalogued noise. Each has 16 realizations, with common
random numbers across modes. Changes relative to mode "off":

| law | setup | tan | same (correctable) | full |
|---|---|---|---|---|
| Hwang+22 Eq. 29 | companions | +0.0036 ± 0.0005 | +0.0054 ± 0.0008 | +0.0136 ± 0.0009 |
| Hwang+22 Eq. 29 | none | +0.0037 ± 0.0005 | +0.0051 ± 0.0004 | +0.0135 ± 0.0007 |
| saturating law | companions | +0.0036 ± 0.0005 | +0.0056 ± 0.0007 | +0.0140 ± 0.0008 |
| saturating law | none | +0.0037 ± 0.0005 | +0.0052 ± 0.0006 | +0.0137 ± 0.0008 |

The low bin's log median carries all of it (+0.0137 to +0.0142 in mode full); the mid and high bins change by
≤ 0.0005. The result is insensitive to the eccentricity law (≤ 0.0004) and to companions (≤ 0.0005).

## 3. The |cos ψ| > 0.9 excess (`perspective_fit.py` → `results/perspective_fit.json`)

The α grid of `ecc_prior.py` was rerun with projection effects off and full (same random numbers) and refitted to the
data's |cos ψ| histograms on the full ERH21 sample:

| setup, mode | α low | α mid | α high | Δα(low−mid) | χ² low / mid / high (8 dof) |
|---|---|---|---|---|---|
| companions, off | 0.92 ± 0.19 | 1.59 ± 0.10 | 1.31 ± 0.07 | −0.67 ± 0.22 | 17 / 25 / 19 |
| companions, full | 0.90 ± 0.14 | 1.59 ± 0.12 | 1.31 ± 0.08 | −0.69 ± 0.18 | 15 / 25 / 19 |
| none, off | 0.87 ± 0.13 | 1.42 ± 0.09 | 1.28 ± 0.06 | −0.55 ± 0.16 | 13 / 30 / 22 |
| none, full | 0.87 ± 0.12 | 1.46 ± 0.08 | 1.29 ± 0.05 | −0.59 ± 0.15 | 13 / 30 / 23 |

Data excess in the |cos ψ| > 0.9 cell over the best all-cell fit, against the change that projection effects make to
that cell in the mock (full − off, Hwang Eq. 29):

| bin | data excess | projection effects add |
|---|---|---|
| low | +0.8 to +1.2% (0.8–1.4σ) | +0.33 to +0.52% |
| mid | +1.2 to +1.5% (2.2–3.0σ) | −0.07 to +0.07% |
| high | +0.7 to +0.8% (1.6–2.0σ) | −0.02 to +0.00% |

The excess in the mid and high bins therefore needs another explanation. Candidates still open: astrometric
systematics in close pairs (median θ 17″ in the mid bin, 5″ in the high bin), or a p(e) that is not a power law.

**Note on systematic (b) (finding 37ad1877).** The mock with each orbit rotated onto the real position angle,
rerun with new random numbers, gives all-cell Δα(low−mid) of −0.55 to −0.69. 37ad1877's randomly oriented mock gave −0.41
to −0.48. Without the |cos ψ| > 0.9 cell (or both end cells) the two agree: −0.20 to −0.47 here, 0.00 to −0.43 there. The cause of the
all-cell difference was not separated: the noise is now in the correct frame, and the random numbers are new. Either
way, 37ad1877's all-cell value is not an overestimate, and its conclusion stands: the measured difference depends on
that one cell.

## Where the camps stand (from the papers' text; not re-run here)

* **Banik et al. 2024**:
  * Sec. 2.3.1 includes the systemic RV as a recessional velocity of both stars (citing Shaya & Olling 2011). Pairs
    with no RV for either star are rejected (Sec. 2.4.4).
  * Sec. 2.3.2 discusses the line-of-sight term and samples a line-of-sight separation to estimate its uncertainty
    (up to 0.2 in v~). Its main analysis assigns both stars the same distance.
* **Chae 2023**: the data's relative proper motions are not corrected for the systemic RV (Eqs. 3–4). His Newtonian
  mock places the two stars at different distances, from each orbit's line-of-sight displacement (Sec. III.4, Eqs. 16
  and 19). **Correction (see [RESULTS_camps.md](RESULTS_camps.md)):** in his Eq. 19 the systemic proper motion is one
  constant for both stars and only the orbital velocity is divided by each star's distance. The mock therefore does
  not contain the line-of-sight term on the systemic motion (~μ Δz/d) that this finding sizes; the earlier wording
  "it includes the line-of-sight term" was wrong.
* **Cookson et al. 2026** (arXiv:2602.24035) state in their abstract that improper treatment of projection effects can
  mimic MOND-like signals. Its sign here agrees: these effects raise the low bin only.

How each camp's Newtonian template treats the tangential and line-of-sight terms in full was not checked here. This
finding gives their size, so that the question can be settled from each analysis's code.

## Caveats

* **Missing RVs.** About 55% of pairs have no Gaia DR2 RV. Their RVs are drawn from pairs with an RV in the same
  tangential-speed quintile, which ignores the direction dependence of disc kinematics. The RV part is 0.0014–0.0020
  of the 0.014 total, and the data-side spread between treatments is 0.0006.
* **Δz comes from the orbit model.** The line-of-sight term scales with the 3-D separation distribution. The two
  eccentricity laws agree to 0.0004; a different r/s distribution (e.g. different outer-orbit semimajor axis
  distribution at fixed s) was not tried.
* **Bound-orbit selection.** ERH21's pre-selection used the uncorrected Δμ; it is applied identically to data and mock.
* **Not modelled:** gravitational perspective from the Galactic potential, and light-travel-time effects (both
  negligible at these separations).

## Reproduce

```
python perspective.py        # geometry, astropy check, data-side corrections   -> results/perspective_data.json (~3 min)
python perspective_mock.py   # forward model, 2 setups x 16 realizations        -> results/perspective_mock.json (~8 min)
python perspective_fit.py    # alpha refits, |cos psi| > 0.9 excess             -> results/perspective_fit.json
python fig_perspective.py    # results/fig7_perspective.png
```

`prep.py` must have been run first (see RESULTS.md). `perspective_mock.py` uses `mock_companions.py` (which gained an
optional additive relative-PM term, `dmu_add`, used only here) and `ecc_prior.py`. The seeds are fixed in the scripts.
