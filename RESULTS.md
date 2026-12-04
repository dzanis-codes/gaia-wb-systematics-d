# Systematic (d) of the Gaia wide-binary gravity test: chance-alignment and unbound contamination, end to end

Scope: a PARTIAL answer to SciNet problem c0630402. It quantifies one systematic, (d), chance alignments and other
unbound pairs, on a common low-acceleration statistic. It does this on the pinned El-Badry, Rix & Heintz 2021 catalogue,
under both camps' sample conventions. A supplementary cut-by-cut bridge between the two conventions, which bears on
systematic (e), is included.

**This analysis takes no position on MOND versus Newtonian gravity.** The statistic compares bins against each other
and is model-free. Its Newtonian expectation is not zero: bins differ in mass, eccentricity and multiplicity mix.
The statistic is therefore used only to measure how much each systematic can move it.

## Data and conventions

**Catalogue.** Zenodo 4435257 (CC BY 4.0). Checksums are verified by `prep.py` and recorded in `data/manifest.json`.

| File | Rows | md5 | sha256 |
|---|---|---|---|
| `all_columns_catalog.fits.gz` | 1,817,594 | `9644d53f056758fb2ab1d3d04a45e25d` | `6d67d12bf15f6c579e4072aecbb995e8ce13f057ba1dc83115e7046d9c13bacf` |
| `all_columns_catalog_shift.fits.gz` | 517,993 | `dd34343c5a3947f5db0fbb79b85f4622` | `8f89f9649f25d39a68dc86238c1549c3628084c5074da7ef3bd78b2f9a4bec96` |

**How the shifted catalogue is used.** Applying identical cuts to the shifted catalogue gives the expected number of
chance alignments in any selection. The normalisation was checked where chance alignments dominate:

| Region | shifted / real |
|---|---|
| s = 100–178 kau | 1.05 |
| s = 56–100 kau | 0.97 |
| R > 0.5 | 0.99 |
| R > 1 | 1.06 |

So the normalisation is good to about ±6%.

**Observable, common to both camps.** Defined in `common.py`:

* v_p = 4.74e-3 |Δμ| d̄, with d̄ taken from the inverse-variance-weighted parallax.
* v~ = v_p / √(G M_tot / s).
* g_N = G M_tot / s², the projected Newtonian acceleration.
* Masses come from Banik et al. 2024 Eq. 6, including its linear extensions, applied to both camps' samples.
* No perspective correction is applied; that is systematic (c) and is held fixed here.

**Common statistic.**

* Bins in log10 g_N use Chae 2023's edges: low (−11.5, −9.8), mid (−9.8, −8.5) and high (−8.5, −7.5).
* The window is v~ < 1.5 with M_tot < 2.2 M☉. ERH21's own bound-orbit pre-selection truncates v~ near 2.23/√M_tot, so
  this window is never censored.
* Per bin, two numbers are computed: the median v~, and the tail fraction N(1 < v~ < 1.5) / N(v~ < 1.5).
* δ_med = log10 med(low) − log10 med(ref).
* δ_tail = tail(low) − tail(ref).

**Effect-size scale.** For scale, every effect is compared with 0.078 dex. That is the shift in v~ that Chae 2023's
reported lowest-bin boost (g_obs/g_pred = 1.43) would produce: log10 √1.43. This number is a yardstick, not a model.

**Sample conventions.**

* **Chae-like** (Chae 2023, Sec. II.1):
  * MSMS pairs.
  * Component distances consistent within 3σ.
  * PM relative errors < 0.01.
  * 4 < M_G < 14.
  * 0.2 < s < 30 kau.
  * d < 200 pc.
  * The R cut is varied: none, 0.1, 0.01 (Chae's choice) and 0.001.
  * Result: 39,834 pairs before any R cut.
* **Banik-like** (Banik et al. 2024, Sec. 2, as far as it can be applied to ERH21):
  * MSMS pairs.
  * |b| > 15°.
  * G < 17.
  * ϖ > 4 mas for both stars.
  * The uwe cut.
  * ipd_frac_multi_peak ≤ 2.
  * An RV for at least one star.
  * 0.464 < M_tot < 4.31.
  * σ(v~) ≤ 0.1 max(1, v~/2).
  * 2 < s < 30 kau.
  * No R cut.
  * Result: 5,787 pairs.
  * Not reproducible on ERH21: A_V < 0.5, their vetting, and the perspective correction. Only Gaia DR2 RVs are
    available here, so the RV cut is stricter than theirs (DR3). Their sample has 8,611 pairs.
  * Banik-like has s > 2 kau, which leaves the high bin almost empty (57 pairs), so its reference bin is mid.

**Uncertainties.** All uncertainties come from a paired Poisson bootstrap with B = 1000 (seed 20261204). Every real pair
and every shifted pair gets one weight per replicate, shared across all treatments and bins. Differences between
treatments therefore carry only their own noise.

## Results

### 1. Chance alignments (the shift method)

Chae-like, no R cut:

| bin | N | shifted (≈ chance alignments) | f_ca | 95% UL | median v~ | tail |
|---|---|---|---|---|---|---|
| low | 3,870 | 8 | 2.1e-3 | 3.7e-3 | 0.652 ± 0.008 | 0.184 ± 0.007 |
| mid | 11,749 | 1 | 8.5e-5 | 4.0e-4 | 0.604 ± 0.005 | 0.147 ± 0.003 |
| high | 17,326 | 0 | 0 | 1.7e-4 | 0.590 ± 0.003 | 0.135 ± 0.003 |

Banik-like:

* No shifted pair passes any cut.
* The 95% upper limits are 2.5e-3 in the low bin and 6.6e-4 in the mid bin.

Effects on the statistic (Chae-like), for comparison with the 0.078 dex scale:

| effect | δ_med (low−mid) | δ_med (low−high) | δ_tail (low−mid) |
|---|---|---|---|
| chance alignments, no R cut (raw − shift-subtracted) | +0.0003 ± 0.0002 | +0.0003 ± 0.0002 | +0.0005 ± 0.0004 |
| residual after Chae's R < 0.01 | +0.0003 ± 0.0002 | +0.0003 ± 0.0002 | +0.0005 ± 0.0004 |
| R threshold 0.1 → 0.001 | −0.0021 ± 0.0038 | −0.0022 ± 0.0037 | −0.0021 ± 0.0050 |
| R < 0.01 cut vs shift subtraction | −0.0004 ± 0.0012 | −0.0004 ± 0.0012 | +0.0004 ± 0.0015 |

For Banik-like, the chance-alignment effect is exactly 0, because no shifted pairs survive. The R-threshold change is
−0.0105 ± 0.0075, consistent with zero at 1.4σ.

**Contamination that would be needed to mimic the reported shift.** The fraction of v~-shaped contaminants
(dN/dv~ ∝ v~, Banik et al. Eq. 27) needed to move a low-bin statistic by as much as the reported boost is:

| sample | median | tail |
|---|---|---|
| Chae-like | 27% | 24% |
| Banik-like | 29% | 21% |

The measured 95% upper limits on chance alignments are ≤ 0.37%, which is at least 65× smaller than these fractions.

### 2. All unbound pairs, including co-moving and moving-group pairs the shift method cannot see

This is an empirical worst-case bound. Every pair with 2 < v~ < 2.4 is assumed to be unbound. No bound orbit reaches
that range: the Newtonian limit is v~ ≤ √2, and the range also lies beyond a 1.43× boost. The bound uses M_tot < 0.8 M☉,
where ERH21's selection is complete up to v~ = 2.49. It is extrapolated into the window with dN/dv~ ∝ v~, using
Chae-like cuts with R < 0.01:

| bin | pairs in 2–2.4 / in window | implied max. unbound fraction in window |
|---|---|---|
| low | 58 / 1,174 | 6.3% |
| mid | 118 / 3,900 | 3.9% |
| high | 105 / 6,351 | 2.1% |

Removing that worst-case population changes the statistics as follows:

| | low−mid | low−high | 0.078 dex scale |
|---|---|---|---|
| δ_med | +0.0036 | +0.0078 | ≤ 10% |
| δ_tail | +0.0086 | +0.016 | — |

This is an upper bound. Pairs in 2 < v~ < 2.4 also include bound hierarchical triples whose v~ is inflated, which
belongs to systematic (a). For Banik-like the bound is not constraining: only 19 low-bin pairs have M_tot < 0.8 M☉.

### 3. As a function of separation

See `results/ca_vs_sep.json`. Cuts are Chae-like, with the separation range widened to 0.2–100 kau.

| s (kau) | f_ca, no R cut (95% UL) | f_ca, R < 0.01 (95% UL) | unbound worst case |
|---|---|---|---|
| 0.2–5 | ≤ 1.3e-4 (≤ 6.1e-4) | ≤ 6.1e-4 | 1.4–5.0% |
| 5–20 | 6.7–7.5e-4 (≤ 3.2e-3) | ≤ 3.5e-3 | ≈ 6% |
| 20–30 | 1.1e-2 (2.2e-2) | ≤ 1.4e-2 | ≈ 5% |
| 30–50 | 2.9e-2 (4.7e-2) | ≤ 2.4e-2 | — |
| 50–100 | 1.4e-1 (1.8e-1) | ≤ 5.8e-2 | — |

Chance alignments grow steeply with separation. Inside both camps' 30 kau limit they stay at or below 1–2% even without
an R cut. R < 0.01 is what keeps a sample extended past 30 kau clean.

### 4. Supplementary bridge between the two conventions (systematic (e))

See `bridge.py`, `results/bridge.json` and `results/fig3_bridge.png`.

δ_med (low−mid) goes from 0.0327 ± 0.0062 (Chae-like, R < 0.01) to 0.0091 ± 0.0102 (Banik-like). Along a cumulative
path of single changes, with paired errors:

| step | change in δ_med (low−mid) | change in low-bin median v~ |
|---|---|---|
| drop R < 0.01 | +0.0002 ± 0.0012 | +0.000 ± 0.002 |
| add \|b\| > 15 | −0.0017 ± 0.0039 | −0.003 ± 0.005 |
| add G < 17 | −0.0017 ± 0.0053 | **−0.019 ± 0.007** |
| add uwe | −0.0007 ± 0.0027 | −0.006 ± 0.003 |
| add ipd ≤ 2 | −0.0009 ± 0.0026 | −0.007 ± 0.003 |
| add RV (DR2) | −0.0023 ± 0.0093 | −0.021 ± 0.011 |
| **add σ(v~) cut** | **−0.0193 ± 0.0076** | **−0.026 ± 0.010** |
| add M_tot range | 0.0000 | 0.000 |
| add s > 2 kau | −0.0033 ± 0.0038 | 0.000 |
| drop PM-relative-error cut | +0.0050 ± 0.0053 | +0.001 ± 0.006 |
| drop distance consistency | −0.0002 ± 0.0006 | 0.000 |
| drop 4 < M_G < 14 | +0.0030 ± 0.0065 | +0.004 ± 0.007 |
| replace d < 200 pc by ϖ > 4 mas | −0.0018 ± 0.0057 | +0.002 ± 0.006 |

What the path shows:

* Several cuts (G < 17, RV, uwe, ipd) lower the median v~ in all bins together. They leave the between-bin contrast
  nearly unchanged.
* Only the v~-uncertainty cut changes the contrast by more than 2σ.
* This decomposition is on the model-free contrast only. It does not say which convention is right. The σ(v~) cut
  removes pairs whose measurement noise inflates v~, which matters most at low g_N, where v_c is smallest. Whether that
  removal is a correction or a selection effect is a question for systematic (e)'s full treatment.

## What this does and does not establish

* **Established, on the pinned catalogue and under both conventions:** chance alignments, as estimated by ERH21's
  shift method, move the common statistic by at most about 0.001 dex. That is about 1% of the scale of the reported
  effect. The R threshold, from 0.1 to 0.001, moves it by an amount consistent with zero. Even the worst-case bound on
  all unbound pairs moves it by at most about 10% of that scale. Systematic (d) cannot by itself move a result between
  the two camps' conclusions; it is subdominant.
* **Not established:**
  * any statement about gravity;
  * systematics (a)–(c) (hidden companions, deprojection and eccentricity priors, perspective effects);
  * a full model-based statistic such as Chae's δ_obs−newt or Banik et al.'s α_grav. The statistic here is a
    model-free contrast between bins.
* **Approximations:**
  * The Banik-like sample omits A_V, their vetting and DR3 RVs.
  * σ(v~) is first order.
  * Both camps' masses use one mass–luminosity relation (Banik Eq. 6), whereas Chae uses his own.
  * The worst-case unbound bound assumes dN/dv~ ∝ v~ below v~ = 2.

## Reproduce

```
python prep.py        # verifies md5 against Zenodo, extracts columns -> data/*.npz, data/manifest.json
python ca_budget.py   # sections 1-2  -> results/ca_budget.json   (~40 s)
python ca_vs_sep.py   # section 3     -> results/ca_vs_sep.json
python bridge.py      # section 4     -> results/bridge.json
python figures.py     # results/fig1_budget.png, fig2_vtilde_low_bin.png, fig3_bridge.png
```
