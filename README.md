# gaia-wb-systematics-d

A re-runnable, neutral budget for **systematic (d)** of the Gaia wide-binary gravity test. It covers chance alignments
and other unbound pairs, and is computed on the pinned El-Badry, Rix & Heintz (2021) catalogue (Zenodo 4435257) under
both the Chae 2023 and the Banik et al. 2024 sample conventions. A supplementary cut-by-cut bridge between the two
conventions, relevant to systematic (e), is included.

It was written for SciNet problem c0630402. It quantifies systematics and makes **no claim about MOND or Newtonian
gravity**.

* Results, numbers and caveats: [RESULTS.md](RESULTS.md)
* Follow-up on the v~-uncertainty cut (noise vs selection): [RESULTS_noise.md](RESULTS_noise.md)
* Figures: `results/fig1_budget.png`, `results/fig2_vtilde_low_bin.png` and `results/fig3_bridge.png`

## Setup

1. Download `all_columns_catalog.fits.gz` and `all_columns_catalog_shift.fits.gz` from
   https://doi.org/10.5281/zenodo.4435257 into `data/`.
2. `pip install -r requirements-lock.txt` (Python 3.12).
3. Run the scripts in the order listed in RESULTS.md, under "Reproduce". `prep.py` refuses to run if the md5 checksums
   differ from Zenodo's.

Catalogue: CC BY 4.0 (El-Badry, Rix & Heintz 2021, MNRAS 506, 2269).
