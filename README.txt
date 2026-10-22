SUPPLEMENTARY CODE 1
Bootstrap inference for angular separation between nutritional optima in the
Geometric Framework for Nutrition

All scripts are run from this folder. In R, first run:
  setwd("<path to this folder>")
Outputs (CSV tables, RDS objects and figures) are written to ./outputs/.
R 4.5.0 was used. Packages: base R for the inferential functions; boot
(optional, BCa intervals); ggplot2, patchwork, ggdendro and ggrepel for
figures.

----------------------------------------------------------------------------
1. APPLYING THE METHOD TO YOUR OWN DATA
----------------------------------------------------------------------------
nutrigonometry_USER_FUNCTIONS.R  User-facing functions (nutrigon_fit,
                                 nutrigon_compare, nutrigon_elongation,
                                 nutrigon_snr, nutrigon_build_grid,
                                 nutrigon_check). These are thin wrappers
                                 around nutrigonometry_FUNCTIONS.R.
nutrigonometry_USER_EXAMPLE.R    Worked example (Lee et al. 2008): angular
                                 separation with bootstrap CI, and the
                                 design- and SNR-matched coverage check.

----------------------------------------------------------------------------
2. FUNCTION LIBRARY
----------------------------------------------------------------------------
nutrigonometry_FUNCTIONS.R       Surface fitting, hybrid optimum estimator
                                 (closed form, else constrained Monte Carlo
                                 search with the "max" rule), case-resampling
                                 bootstrap, risk factors, validation grids
                                 and the coverage check. Sourced by every
                                 other script.

----------------------------------------------------------------------------
3. REPRODUCING THE PAPER (suggested order)
----------------------------------------------------------------------------
 1  nutrigonometry_CENTRALITY_COMPARISON_STUDY.R   centrality-measure comparison
 2  nutrigonometry_TWOSURFACE_COVERAGE_STUDY.R     144-cell coverage study
 3  nutrigonometry_CONVERGENCE_STUDY.R             consistency and convergence
 4  nutrigonometry_ANGLE_SEPARATION_UNIFIED_SWEEP.R angular-separation sweep
 5  nutrigonometry_EDGE_EDGE_STUDY.R               edge-edge position
 6  nutrigonometry_PREVALENCE_STUDY.R              screening rule (Stages 1-3)
 7  nutrigonometry_REALDATA_LEE_EXAMPLE.R          Lee et al. application and
                                                   design-matched grids
 8  nutrigonometry_TRAITxENV_MATRIX.R              Zanco et al. angular
                                                   trade-off matrix
 9  nutrigonometry_FIGURES_AND_TABLES.R            builds the main and
                                                   supplementary tables and
                                                   figures from ./outputs/
    nutrigonometry_CI_RELIABILITY.R                optional stand-alone
                                                   example of the coverage
                                                   check

Scripts 1-6 are simulation studies and are computationally intensive
(hours to days on a single core). Script 7 builds three validation grids
(tens of minutes each). Script 9 only reads saved outputs.

----------------------------------------------------------------------------
4. DATA (./data/)
----------------------------------------------------------------------------
Dataset_Lee_Nutrigonometry.csv  Lee et al. (2008) PNAS 105: 2498-2503.
                                Missing values coded as "."
survival_originaldata.csv       Zanco et al. (2025) J Insect Physiol 163:
                                104815; egg-to-adult viability per vial.
wingsizedata.csv                Zanco et al. (2025); wing centroid size per
                                fly.
