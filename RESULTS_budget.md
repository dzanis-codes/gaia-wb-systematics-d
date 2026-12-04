# Combined systematics budget on the common low-acceleration statistic

Scope: SciNet problem c0630402. This combines systematics (a)–(e) on one statistic, under both camps' sample
conventions, with one consistent forward model. It also shows which template and sample choices turn a large offset
from the Newtonian expectation into a small one:

* The statistic is δ_med(low−mid) = log10 med(v~ | low bin) − log10 med(v~ | mid bin).
* The window is v~ < 1.5 and M_tot < 2.2 M☉.
* For scale, every effect is compared with 0.078 dex: the low-bin shift in v~ implied by Chae 2023's reported boost
  (log10 √1.43). It is a yardstick, not a model.
* The earlier findings this builds on are 9733a059 (d), 3f1f883b (PM noise), 7a7f8da5 (a), 37ad1877 (b),
  3f722f84 (c) and 789c5ef6 (e).

**This analysis takes no position on MOND versus Newtonian gravity.** Earlier findings deliberately reported only
*changes* of the Newtonian expectation. This one also reports the **offset** of the data from it, because the problem's
criterion (3) asks which analysis choices reproduce each camp's headline result. What the offsets are and are not:

* They are computed for a Newtonian template only. No expectation under any other gravity law is computed.
* They are on this one model-free statistic, not on either camp's own statistic.
* They are not a test between gravity laws, and no conclusion about gravity is drawn.

## Summary

* **One budget, one model.** In the Chae-like sample, the Newtonian expectation of the contrast is built up
  ingredient by ingredient:

  | step | expectation | change |
  |---|---|---|
  | bare Newtonian orbits | −0.002 | |
  | + catalogued PM noise | | **+0.024** |
  | + hidden companions | | **−0.008** |
  | + projection and line-of-sight effects | | **+0.012** |
  | full template | **+0.025** | |

  The full template's systematic uncertainty is **± 0.005**: eccentricity law 0.002, companion rate 0.003, PM-error
  scale 0.004, chance alignments 0.001. In addition, a ψ-measured eccentricity difference between the bins (37ad1877)
  could raise the expectation by up to 0.013.
* **Offset of the data from the template, Chae-like sample** (data 0.0327 ± 0.0060):
  * against the bare template: **+0.034 ± 0.006, 5.6σ** (statistical);
  * against the full template: **+0.0075 ± 0.0061 (stat) ± 0.0054 (sys), 0.9σ**, or 10% of the yardstick. Across all
    defensible template choices, including the one-sided eccentricity term, it lies between −0.011 and +0.013.
* **Banik-like sample** (data 0.0091 ± 0.0106): the offset is within 1.5σ for every template. Against the full
  template it is **+0.0057 ± 0.0109 ± 0.0058**.
* **Which choices reproduce each camp's headline, on this statistic.** A significant positive offset (≥ 3σ) needs
  both of the following:
  1. a sample that keeps the noise-dominated pairs, i.e. the Chae-like conventions without the v~-uncertainty cut;
  2. a template that leaves out PM noise (5.6σ), or that includes companions but leaves out projection effects
     (3.1σ).

  With noise and projection effects in the template, the offset is ≤ 1.6σ (statistical) for every combination tried.
  With the v~-uncertainty cut, or the full Banik-like conventions, it is ≤ 1.5σ for every template. Along the
  Chae-like → Banik-like path, the offset against the bare template stays at +0.027 to +0.035 until the
  v~-uncertainty cut. It then drops to +0.002 to +0.011.
* **Which systematics are subdominant, and why** (criterion 4):
  * chance alignments, +0.0003, because the R < 0.01 sample is clean and even all unbound pairs give ≤ 10% of the
    yardstick;
  * the choice among published eccentricity priors, ≤ 0.005 (a half-spread of 0.002 here), because the priors differ
    little between the two bins' separations.

  The dominant terms are PM noise (0.024 in the template, removed by the v~-uncertainty cut), projection effects
  (0.012–0.014), hidden companions (0.008–0.009) and the sample conventions. The conventions differ by 0.024 in the
  data, about 90% of which is expected (789c5ef6). The largest open template uncertainties are the PM-error scale and
  a possible eccentricity difference between the bins.

## 1. Method (`budget_mock.py` → `results/budget_mock.json`; `budget_assemble.py` → `results/budget.json`)

**Forward model.** The same machinery as 789c5ef6:

* every real pair keeps its masses, s, d, G, sky position, PM errors, parallaxes and flags;
* Newtonian orbits are rotated onto the real position angles;
* hidden companions have Gaia's photocentre response and RUWE;
* catalogued PM noise;
* projection and line-of-sight effects;
* every sample cut is applied identically to data and mock; cuts that depend on the velocity are re-evaluated on each
  realization.

**Template rungs** (32 realizations, common random numbers):

* bare: orbits only;
* noise: + catalogued PM noise;
* + companions: f_pop = 0.6, the RUWE-calibrated rate;
* full: + projection and line-of-sight effects;
* full with PM errors × 1.3.

Each rung is run for four outer-eccentricity laws: Hwang et al. 2022 Eq. 29 (the baseline), the saturating law, and
constant α = 1 and α = 2. For Eq. 29 there are also two companion brackets (f_pop = 0.4 and 0.8) and a noise + projection
rung without companions.

**Data.** δ_med(low−mid) per sample, with the paired bootstrap of `cuts_data.py` (789c5ef6).

**Offset.** The offset is O = δ_med(data) − δ_med(template), for the same sample and the same cuts.

* **stat:** the data's bootstrap error combined in quadrature with the template's Monte Carlo error.
* **sys** (full template), combined in quadrature from:
  * half the spread over the four eccentricity laws;
  * half the spread over f_pop = 0.4–0.8;
  * |full × 1.3 − full|;
  * 0.001 for chance alignments.
* **One-sided term:** 37ad1877 found that the ψ-angle fit prefers a less eccentric low bin. If that is real, the
  expectation rises by 0 to +0.013. This term is reported as a range, not folded into sys.

## 2. The budget

**Newtonian expectation of δ_med(low−mid), ingredient by ingredient** (Eq. 29; MC errors ≈ 0.001 Chae-like, 0.002
Banik-like):

| template | Chae-like | Banik-like | Chae-like + σ(v~) cut |
|---|---|---|---|
| bare | −0.0017 | +0.0013 | +0.0005 |
| + PM noise | +0.0220 | +0.0015 | +0.0021 |
| + companions | +0.0136 | −0.0073 | −0.0054 |
| + projection = **full** | **+0.0252** | **+0.0034** | **+0.0068** |
| full, PM errors × 1.3 | +0.0292 | +0.0051 | +0.0081 |
| noise + projection (no companions) | +0.0353 | +0.0155 | +0.0175 |

**Systematic uncertainty of the full template:**

| term | Chae-like | Banik-like |
|---|---|---|
| eccentricity law (half-spread over 4 laws) | 0.0023 | 0.0016 |
| companion rate (f_pop 0.4–0.8, half-spread) | 0.0026 | 0.0052 |
| PM-error scale (× 1.3) | 0.0040 | 0.0017 |
| chance alignments | 0.0010 | 0.0010 |
| **total** | **0.0054** | **0.0058** |
| ψ-measured eccentricity difference (one-sided) | +0 to +0.013 | +0 to +0.013 |

**How the per-systematic entries relate to this ladder.** Each earlier finding measured its systematic in its own
setting. The ladder measures them all in one model, so its steps add up exactly. The two agree where they measure the
same thing:

* **Companions** lower the expectation by 0.008 here, against 0.009 ± 0.002 in 7a7f8da5.
* **Projection effects** raise it by 0.012 here, against 0.014 in 3f722f84. There they were added on top of the
  companions with different random numbers. Without companions the ladder gives +0.013.
* **PM noise.** In a bare template, noise raises the expectation by 0.024. That is not the same quantity as 3f1f883b's
  +0.013, which was extrapolated from the data to zero noise. The ladder measures the noise step on bare orbits only.
  With other ingredients present it could differ, because noise, companions and projection all broaden the velocity
  distribution and their effects do not add exactly: projection, for example, adds +0.013 without companions and
  +0.012 with them.
* **Sample conventions:** the data change by −0.024; the template changes by −0.022 here (full rung), against −0.021
  in 789c5ef6.

## 3. Offsets of the data from the template

The offset is the data minus the template. Errors are statistical; z = offset / stat.

| template | Chae-like (data 0.0327 ± 0.0060) | Chae-like + σ(v~) cut (0.0083 ± 0.0102) | Banik-like (0.0091 ± 0.0106) |
|---|---|---|---|
| bare | **+0.0344 ± 0.0061 (5.6σ)** | +0.0078 ± 0.0104 (0.8σ) | +0.0078 ± 0.0108 (0.7σ) |
| + PM noise | +0.0107 ± 0.0061 (1.8σ) | +0.0062 (0.6σ) | +0.0076 (0.7σ) |
| + companions, no projection | **+0.0191 ± 0.0061 (3.1σ)** | +0.0137 (1.3σ) | +0.0164 (1.5σ) |
| noise + projection, no companions | −0.0026 (−0.4σ) | −0.0091 (−0.9σ) | −0.0065 (−0.6σ) |
| **full** | **+0.0075 ± 0.0061 (1.2σ)** | +0.0015 (0.1σ) | +0.0057 (0.5σ) |
| full, PM errors × 1.3 | +0.0035 (0.6σ) | +0.0002 (0.0σ) | +0.0040 (0.4σ) |
| full, α = 2 (Banik et al. flat prior) | +0.0031 (0.5σ) | −0.0021 (−0.2σ) | +0.0025 (0.2σ) |
| full, f_pop = 0.8 | +0.0099 (1.6σ) | +0.0021 (0.2σ) | +0.0103 (1.0σ) |

**Headline, full template with stat and sys combined:**

* **Chae-like:** +0.0075 ± 0.0081 (0.9σ). With the one-sided eccentricity term, the range is −0.011 to +0.013.
* **Chae-like + σ(v~) cut:** +0.0015 ± 0.0109 (0.1σ).
* **Banik-like:** +0.0057 ± 0.0124 (0.5σ). The range is −0.013 to +0.012.

**Along the path** (right panel of `results/fig9_budget.png`):

* **Against the bare template:** the offset stays at +0.027 to +0.035 through the |b|, G < 17, uwe, ipd and RV
  steps. At the v~-uncertainty step it falls to +0.006, and it ends at +0.008.
* **Against the full template:** it lies between −0.004 and +0.013 at every step. No step is more than 1.2σ
  (statistical).

## 4. What this establishes, against the problem's success criteria

1. **One statistic, computable under both conventions:** δ_med(low−mid) on the pinned catalogue, under the Chae-like
   and Banik-like conventions and every step between them.
2. **Each of the five systematics quantified with uncertainties:** (a) 7a7f8da5, (b) 37ad1877, (c) 3f722f84,
   (d) 9733a059, (e) 789c5ef6, plus PM noise in 3f1f883b. Here they are combined in one model with a stated template
   uncertainty.
3. **Which choices reproduce each camp's headline, on this statistic:**
   * A significant positive offset (5.6σ) appears with the Chae-like sample against a template without PM noise. A
     3.1σ offset appears against a template with companions but without projection effects.
   * With noise and projection effects modelled, or with the v~-uncertainty cut applied, the offset is below 2σ.
   * **Not verified here:** which of these ingredients each camp's own template contains. Chae 2023's mock places the
     stars at their own line-of-sight distances (his Sec. III.4), and Banik et al. 2024 correct for the systemic RV
     (their Sec. 2.3.1). Their treatment of noise and of the tangential projection term was not checked.
4. **Subdominant systematics and why:** chance alignments, and the choice among published eccentricity priors (see
   the Summary).

## Caveats

* **Only one statistic is used.** It is a median contrast, with less statistical power than the camps' own
  likelihoods. The offsets here do not translate into the camps' significances.
* **The template is a model.** Its main open inputs:
  * the PM-error scale (× 1.0 vs × 1.3);
  * the companion population (rate bracketed, period and mass-ratio laws as in 7a7f8da5);
  * the eccentricity distribution. The ψ-angle fit (37ad1877) is not robust and is carried as a one-sided term.
  * Not modelled: close-pair astrometric systematics, which are a candidate for the unexplained radial-alignment
    excess (3f722f84), and RUWE inflation by blending.
* **Banik et al.'s own pair catalogue** (v_sky < 3 km/s, r_sky < 50 kau), its extinction cut and its cluster vetting
  cannot be reproduced on ERH21. "Banik-like" is an approximation.
* **No expectation under any other gravity law is computed.** The offsets are differences from a Newtonian template
  only, so they do not test one gravity law against another.

## Reproduce

```
python cuts_data.py        # data side (789c5ef6)                          -> results/cuts_data.json
python budget_mock.py      # template ladder, 4 laws, 32 realizations     -> results/budget_mock.json (~6 min)
python budget_assemble.py  # budget, offsets, figure                      -> results/budget.json, results/fig9_budget.png
```

`prep.py` must have been run first (see RESULTS.md). `budget_mock.py` uses `mock_companions.py`, `perspective.py`,
`perspective_mock.py`, `ecc_prior.py` and `cuts_defs.py`. The seeds are fixed in the scripts.
