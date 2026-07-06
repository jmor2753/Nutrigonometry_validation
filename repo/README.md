# Formalising Statistical Inference for Nutrigonometry

## Overview

This repository contains all code, data, and simulation outputs needed
to reproduce the analyses, figures, and tables in:

> Morimoto, J. (*in review*). Formalising statistical inference for
> Nutrigonometry: bootstrap confidence intervals for the angular
> separation between nutritional optima. *Methods in Ecology and
> Evolution*.

The Nutrigonometry model quantifies the strength of nutritional
trade-offs between life-history traits by computing the angular
separation θ̂₁₂ between the nutritional optima of two fitted response
surfaces in the Geometric Framework for Nutrition (GFN). This paper
provides the first comprehensive simulation-based validation of the
model's inferential properties — bootstrap CI coverage, convergence
rate, boundary conditions, and practical prevalence of degraded-coverage
configurations — and extends the estimator to an N-trait pairwise
angular trade-off matrix.

---

## Repository structure

```
/
├── README.md                        # this file
├── session_info.txt                 # R session used for all analyses
├── functions/
│   └── nutriginometry_FUNCTIONS_v5_FINAL.R   # all shared functions
├── validation/
│   ├── nutrigonometry_CENTRALITY_COMPARISON_STUDY.R
│   ├── nutrigonometry_TWOSURFACE_COVERAGE_STUDY.R
│   ├── nutrigonometry_CONVERGENCE_STUDY.R
│   ├── nutrigonometry_ANGLE_SEPARATION_UNIFIED_SWEEP.R
│   ├── nutrigonometry_EDGE_EDGE_STUDY.R
│   ├── nutrigonometry_PREVALENCE_STUDY.R
│   └── nutrigonometry_CI_RELIABILITY.R
├── applications/
│   ├── nutrigonometry_REALDATA_LEE_EXAMPLE.R
│   ├── nutrigonometry_TRAITxENV_MATRIX.R
│   ├── nutrigonometry_TRAITxENV_FIGURES.R
│   └── nutrigonometry_TRAITxENV_SUPPFIGURES.R
├── data/
│   ├── lee_drosophila.csv           # Lee et al. (2008) Drosophila dataset
│   ├── survival_originaldata.csv    # Zanco et al. (2025) viability data
│   └── wingsizedata.csv             # Zanco et al. (2025) wing size data
└── outputs/
    ├── Table1_Centrality_Summary.csv
    ├── Table2_ConvergenceRates.csv
    ├── Table_HeadlineTraitTradeoff.csv
    ├── SuppTable1_Coverage_Full144cells.csv
    ├── SuppTable2_UnifiedSweep.csv
    ├── SuppTable3_Prevalence.csv
    └── SuppTable4_TraitEnvMatrix.csv
```

---

## Requirements

- **R version:** 4.5.0 (2025-04-11)
- **Platform tested:** macOS 26.3.1, aarch64-apple-darwin20

The analyses use only base R and the packages listed below. All
packages are available from CRAN. See `session_info.txt` for exact
version numbers.

### Required packages

| Package | Version | Used for |
|---|---|---|
| `ggplot2` | 3.5.2 | all figures |
| `ggdendro` | 0.2.0 | dendrogram figure |
| `ggrepel` | 0.9.6 | MDS labels |
| `gridExtra` | 2.3 | multi-panel figures |
| `reshape2` | 1.4.4 | matrix reshaping |
| `patchwork` | 1.3.0 | Lee figure layout |
| `viridis` | 0.6.5 | colour scales |
| `boot` | 1.3-31 | bootstrap (base R) |
| `MASS` | 7.3-65 | statistical utilities |
| `dplyr` | 1.2.1 | data manipulation |
| `tidyr` | 1.3.1 | data reshaping |
| `OptimaRegion` | 1.2 | comparison with Del Signore et al. (2022) |

Install all at once with:

```r
install.packages(c(
  "ggplot2", "ggdendro", "ggrepel", "gridExtra", "reshape2",
  "patchwork", "viridis", "boot", "MASS", "dplyr", "tidyr",
  "OptimaRegion"
))
```

---

## How to reproduce the analyses

Every script sources the shared functions library as its first step:

```r
source("functions/nutriginometry_FUNCTIONS_v5_FINAL.R")
```

All paths in the scripts are relative to the repository root. Set your
working directory to the repository root before running any script:

```r
setwd("/path/to/this/repository")
```

### Recommended run order

Scripts are independent of each other (they do not read each other's
outputs) except where noted below. Run in any order within each group.

#### 1. Validation studies (main paper results)

These are computationally intensive. Indicative runtimes on the
development machine (Apple M-series, 16 GB RAM) are given alongside
each script. Results are written to `outputs/`.

| Script | What it produces | Runtime |
|---|---|---|
| `validation/nutrigonometry_CENTRALITY_COMPARISON_STUDY.R` | Table 1, Table 2, Figure 2 | ~10 min |
| `validation/nutrigonometry_TWOSURFACE_COVERAGE_STUDY.R` | Supp Table 1, Figure 3 | ~6.5 h |
| `validation/nutrigonometry_CONVERGENCE_STUDY.R` | Table 2 convergence, Figure 3 | ~2 min |
| `validation/nutrigonometry_ANGLE_SEPARATION_UNIFIED_SWEEP.R` | Supp Table 2, Figure 5 | ~16 h |
| `validation/nutrigonometry_EDGE_EDGE_STUDY.R` | Supp Figure S2 | ~3 h |
| `validation/nutrigonometry_PREVALENCE_STUDY.R` | Supp Table 3, Figure 6 | ~45 min |
| `validation/nutrigonometry_CI_RELIABILITY.R` | validation grid object | ~5 min |

The pre-computed outputs in `outputs/` allow all figures and tables to
be reproduced without re-running the long simulations, by loading the
CSV files directly.

#### 2. Applied examples

| Script | What it produces | Runtime |
|---|---|---|
| `applications/nutrigonometry_REALDATA_LEE_EXAMPLE.R` | Figure 7 | ~2 min |
| `applications/nutrigonometry_TRAITxENV_MATRIX.R` | Supp Table 4, matrix objects | ~1 min |
| `applications/nutrigonometry_TRAITxENV_FIGURES.R` | Figure 8 panels | <1 min |
| `applications/nutrigonometry_TRAITxENV_SUPPFIGURES.R` | Supp Figure S3, S4 | ~3 min |

`nutrigonometry_TRAITxENV_FIGURES.R` and
`nutrigonometry_TRAITxENV_SUPPFIGURES.R` both read
`outputs/SuppTable4_TraitEnvMatrix.csv`, so run
`nutrigonometry_TRAITxENV_MATRIX.R` first.

---

## Data sources

**Lee et al. (2008):** Lee, K.P., Simpson, S.J., Clissold, F.J.,
Brooks, R., Ballard, J.W.O., Taylor, P.W., Soran, N. & Raubenheimer,
D. (2008). Lifespan and reproduction in *Drosophila*: new insights
from nutritional geometry. *PNAS*, 105(7), 2498–2503.
https://doi.org/10.1073/pnas.0710787105

The Lee dataset is included in `data/lee_drosophila.csv` with the
original authors' permission. Please cite the original paper when
using these data.

**Zanco et al. (2025):** Zanco, B., Morimoto, J., Cockerell, F.,
Mirth, C. & Sgrò, C.M. (2025). Nutritional optima for life-history
traits vary with temperature and across locally-adapted populations.
*Journal of Insect Physiology*, 163, 104815.
https://doi.org/10.1016/j.jinsphys.2025.104815

The Zanco et al. data (`survival_originaldata.csv`,
`wingsizedata.csv`) are available at:
https://figshare.com/s/3d1a481c778f40199240

---

## Functions library

All statistical machinery is implemented in a single self-contained
file: `functions/nutriginometry_FUNCTIONS_v5_FINAL.R`. This includes:

- `compare_landscape_angles()` — main user-facing function; fits two
  surfaces and returns θ̂₁₂ with bootstrap CI
- `fit_and_extract_region()` — fits one quadratic surface and extracts
  the top-quantile peak/valley region
- `estimate_optimum()` — hybrid closed-form / Monte Carlo optimum
  estimator
- `representative_point()` — centrality measures for summarising the
  peak region (max, centroid, weighted mean, circular mean, trimmed mean)
- `build_design_hull()` — constructs the convex hull of the
  experimental design
- `sample_points_in_design_hull()` — uniform sampling within the hull
- `build_validation_grid()` — builds the per-result reliability
  diagnostic grid
- `assess_ci_reliability()` — k-nearest-neighbour reliability
  diagnostic for an applied result
- `build_rail_ratios()` / `build_rail_design()` — simulation design
  helpers

---

## Key results summary

| Study | Key finding |
|---|---|
| Centrality comparison | `max` is the only consistent centrality measure; averaging-based alternatives converge to the wrong answer |
| Coverage (144 cells) | Mean coverage 98.1%; 128/144 cells ≥ 95%; minimum 81.5% |
| Convergence | Root-N rate in 20/24 conditions; mean exponent −0.488 |
| Angular sweep | Recovery threshold 0.10–0.75° depending on condition; upper boundary clean to 70.72° |
| Prevalence | Under realistic elongation: 1.6–1.8% degraded configurations |
| Lee application | θ̂₁₂ = 20.51° [10.99°, 26.14°], flagged RELIABLE |
| Trade-off matrix | Melbourne viability–wing size trade-off collapses at 25/28°C; Townsville remains ~21° |

---

## Citation

If you use this code, please cite the paper:

> Morimoto, J. (*in review*). Formalising statistical inference for
> Nutrigonometry: bootstrap confidence intervals for the angular
> separation between nutritional optima. *Methods in Ecology and
> Evolution*.

And the original Nutrigonometry papers:

> Morimoto, J. et al. (2023). Nutrigonometry I: using right-angle
> triangles to quantify nutritional trade-offs in performance
> landscapes. *The American Naturalist*, 201(5), 725–740.
> https://doi.org/10.1086/723599

---

## Contact

Juliano Morimoto — j.morimoto@abdn.ac.uk  
Institute of Mathematics, University of Aberdeen, Scotland, UK

---

## Licence

Code: MIT licence (see `LICENSE` file).  
Data: see individual data source licences above.
