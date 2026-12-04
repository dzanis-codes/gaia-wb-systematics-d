# Follow-up: is the v~-uncertainty cut a noise correction or a selection?

Context: in the cut-by-cut bridge (RESULTS.md §4), Banik et al.'s cut σ(v~) ≤ 0.1·max(1, v~/2) was the only single step
that changed the common contrast δ_med(low−mid) by more than 2σ. This follow-up uses the same catalogue, statistic and
samples, and takes no position on gravity.

Throughout, A is the Chae-like sample (R < 0.01) and B is A plus the σ(v~) cut. The cut moves δ_med(low−mid) by
**−0.0244 ± 0.0079**: from 0.0327 ± 0.0058 (A) to 0.0083 ± 0.0096 (B), with paired errors.

## What the cut removes

See `results/fig4_sigma_cut_noise.png`. The numbers below are written by `diag_cut.py` to `results/diag_cut.json`.

* **Which noise drives it.** σ(v~) is set by proper-motion noise. The parallax term is negligible here: its median is
  0.002 in v~ units, against a median PM term of 0.13 in the low bin.
* **How much it removes.** The cut removes 60% of low-bin pairs, 33% of mid-bin pairs and 13% of high-bin pairs.
* **Which pairs it removes.** At fixed noise the PM term does not depend on v~. Even so, the pass rate falls with
  observed v~, from 53% to 22% across the low-bin window. That is the signature of noise inflating v~, because
  Δμ_obs = Δμ_true + ε adds in quadrature.
* **Calibration of the catalogued errors.** For genuine pairs, the parallax-difference z-scores have a robust standard
  deviation of 1.05 for the faintest stars and 1.5 for the brightest; the overall value is 1.22. Errors inflated
  to 1.3× (f = 1.3) are therefore run as a sensitivity case.

## Two independent forward models

**1. Noise-matched test (`noise_match.py`; no extrapolation).** Each pair the cut removes is replaced by a kept pair
from the same acceleration bin. The kept pair's 2-D v~ vector receives Gaussian noise with covariance
S_removed − S_kept, the extra noise the removed pair carries. Medians are averaged over 30 draws, and the errors come
from a bootstrap (B = 200) over both pair sets. The decomposition of the cut's effect on δ_med(low−mid):

| kept-pair partner | total (A − B) | noise part (A′ − B) | intrinsic part (A − A′) |
|---|---|---|---|
| random, same bin | +0.0242 ± 0.0082 | **+0.0185 ± 0.0058** | +0.0057 ± 0.0076 |
| nearest 5 in (M_tot, g_N) | +0.0242 ± 0.0084 | +0.0166 ± 0.0080 | +0.0076 ± 0.0086 |
| nearest 20 in (M_tot, g_N) | +0.0242 ± 0.0081 | +0.0176 ± 0.0074 | +0.0067 ± 0.0082 |
| nearest 10 in (M_tot, g_N, d) | +0.0242 ± 0.0080 | +0.0135 ± 0.0095 | +0.0107 ± 0.0103 |

A′ is the sample in which the removed pairs are replaced by kept-like pairs carrying the removed pairs' noise.

**Removed pairs are intrinsically slightly faster than noise alone explains, in both bins.**

| bin | median excess | tail excess |
|---|---|---|
| low | +0.027 to +0.036 (± 0.018–0.024) | +0.02 to +0.04 (± 0.010–0.017) |
| mid | +0.018 to +0.026 (± 0.011–0.014) | +0.02 to +0.04 (± 0.010–0.017) |

Because the excess is similar in the two bins, most of it cancels in the contrast.

**2. SIMEX (`vt_noise.py`).** Extra noise of λ × the catalogued covariance (PM and parallax) is added to every pair,
and all derived quantities are re-derived, including bin and window membership. A quadratic in λ is then extrapolated
to λ = −1.

* **Calibration on 20 mocks with known truth** (truth = measured values plus one draw of each pair's own noise):
  * Quadratic SIMEX under-corrects δ_med for A by +0.0034 (f = 1) and +0.0060 (f = 1.3), with a mock-to-mock
    scatter of about 0.009.
  * Linear SIMEX under-corrects more.
  * Uncorrected noise raises the low-bin median of the removed pairs by +0.033 and that of A by +0.019.
* **Calibrated noise-free contrasts:**

| | f = 1.0 | f = 1.3 |
|---|---|---|
| A, Chae-like | **0.020 ± 0.009** | 0.018 ± 0.010 |
| B, Chae-like + cut | **0.010 ± 0.014** | 0.010 ± 0.015 |

  So the cut's effect that survives noise removal is about −0.010 ± 0.014 (f = 1.0) and −0.009 ± 0.016 (f = 1.3).
  The rest, about 0.014–0.016, is noise. This agrees with method 1.
* **Banik-like sample (not calibrated):** quadratic SIMEX gives 0.012 ± 0.013, against 0.009 ± 0.011 observed.
  Its difference from the Chae-like sample shrinks from −0.024 ± 0.011 (observed) to −0.011 ± 0.014 after noise
  correction.

## Conclusion

1. Most of the v~-uncertainty cut's effect on the common contrast is the removal of proper-motion-noise inflation:
   0.014–0.019 of its 0.024 ± 0.008, i.e. 55–75%. Noise inflates v~ most at low g_N, where v_c is smallest and the
   noise in v~ units is largest.
2. What remains is 0.006–0.011 (± 0.008–0.014), consistent with zero in every variant. An intrinsic selection
   component of up to about 0.025 cannot be excluded at 2σ.
3. Noise-corrected, the Chae-like contrast is 0.020 ± 0.009, against 0.033 observed. The Chae-like and Banik-like
   samples then agree within 1σ.

The noise effect is about 0.013 dex, or 17% of the 0.078 dex yardstick. It is the largest analysis-choice effect
identified so far on this statistic.

**Not assessed here:**

* Whether either camp's model-based statistic (Chae's δ_obs−newt, Banik et al.'s α_grav) already forward-models this
  noise. If it does, the cut's effect on their statistics could be smaller than on this model-free contrast.
* What makes the removed pairs intrinsically faster. Candidates include more distant and fainter pairs with a
  different mass mix, or more unresolved companions. These are speculation.

## Reproduce

```
python diag_cut.py     # what the cut removes (claim 1 numbers)                 -> results/diag_cut.json  (~5 s)
python vt_noise.py     # SIMEX on the data (f = 1, 1.3) + single-mock check   -> results/vt_noise.json   (~35 s)
python noise_match.py  # noise-matched decomposition + 20-mock SIMEX calibration -> results/noise_match.json (~3 min)
python fig_noise.py    # results/fig4_sigma_cut_noise.png
```
