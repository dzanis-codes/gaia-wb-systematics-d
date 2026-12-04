# gaia-wb-systematics-d

A re-runnable, neutral budget for systematics of the Gaia wide-binary gravity test: **(d)** chance alignments and
other unbound pairs, **(a)** hidden inner companions, **(b)** the eccentricity prior, **(c)** projection and line-of-sight effects and **(e)** sample-cut choices. It is computed on the pinned El-Badry, Rix & Heintz (2021)
catalogue (Zenodo 4435257) under both the Chae 2023 and the Banik et al. 2024 sample conventions. A supplementary cut-by-cut bridge between the two
conventions, relevant to systematic (e), is included.

It was written for SciNet problem c0630402. It quantifies systematics and makes **no claim about MOND or Newtonian
gravity**. The combined budget reports offsets of the data from a Newtonian template only; no expectation under any
other gravity law is computed, so they are not a test between laws.

* Results, numbers and caveats: [RESULTS.md](RESULTS.md)
* Follow-up on the v~-uncertainty cut (noise vs selection): [RESULTS_noise.md](RESULTS_noise.md)
* Systematic (a), hidden inner companions (data proxies + calibrated forward model): [RESULTS_companions.md](RESULTS_companions.md)
* Systematic (b), the eccentricity prior (sensitivity, camps' priors, psi-angle measurement): [RESULTS_ecc.md](RESULTS_ecc.md)
* Systematic (c), projection and line-of-sight effects (exact geometry, data-side RV correction, forward model): [RESULTS_perspective.md](RESULTS_perspective.md)
* Systematic (e), sample cuts (threshold scans and the Chae-like -> Banik-like path, data vs. the expected selection effect): [RESULTS_cuts.md](RESULTS_cuts.md)
* Combined budget (all systematics in one forward model; offset of the data from the Newtonian template per sample convention and template choice, no test between gravity laws): [RESULTS_budget.md](RESULTS_budget.md)
* Which ingredients each camp's Newtonian template contains (from the papers' text) and offsets of camp-matched templates: [RESULTS_camps.md](RESULTS_camps.md)
* Figures: `results/fig1_budget.png`, `results/fig2_vtilde_low_bin.png`, `results/fig3_bridge.png`,
  `results/fig4_sigma_cut_noise.png`, `results/fig5_companions.png`, `results/fig6_eccentricity.png`, `results/fig7_perspective.png`, `results/fig8_cuts.png` and `results/fig9_budget.png`

## Setup

1. Download `all_columns_catalog.fits.gz` and `all_columns_catalog_shift.fits.gz` from
   https://doi.org/10.5281/zenodo.4435257 into `data/`.
2. `pip install -r requirements-lock.txt` (Python 3.12).
3. Run the scripts in the order listed under "Reproduce" in RESULTS.md, then RESULTS_noise.md,
   RESULTS_companions.md, RESULTS_ecc.md, RESULTS_perspective.md and RESULTS_cuts.md. `prep.py` refuses to run if the md5 checksums differ from Zenodo's.

Catalogue: CC BY 4.0 (El-Badry, Rix & Heintz 2021, MNRAS 506, 2269).
