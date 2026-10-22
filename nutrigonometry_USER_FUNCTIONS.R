# ============================================================================
# nutrigonometry_USER_FUNCTIONS.R
#
# User-facing interface to the angular-separation (nutrigonometry) pipeline.
# Each nutrigon_*() function is a thin wrapper around the validated
# functions in nutrigonometry_FUNCTIONS.R, which must be in the same
# folder. The results are identical to those reported in the paper.
#
#   nutrigon_fit()        fit one quadratic surface; return its peak/valley
#                         region (for plotting) and fitted model
#   nutrigon_compare()    compare the optima of two surfaces: angular
#                         separation with a percentile bootstrap CI
#                         (case resampling; paired or unpaired)
#   nutrigon_elongation() curvature elongation ratio of a fitted surface
#                         (ratio of absolute Hessian eigenvalues)
#   nutrigon_snr()        signal-to-noise ratio of a fitted surface
#                         (sd of fitted values / residual sd)
#   nutrigon_build_grid() design-matched validation grid: simulates
#                         configurations on YOUR design and at YOUR
#                         surfaces' signal-to-noise ratio
#   nutrigon_check()      design-matched coverage check for one result
#                         (k nearest grid configurations; results with an
#                         angle below min_angle are not assessed - use an
#                         equivalence approach for alignment instead)
#
# QUICK START
#   setwd("<folder containing these files>")
#   source("nutrigonometry_USER_FUNCTIONS.R")
#   res  <- nutrigon_compare(dat, "P", "C", "trait1", dat, "P", "C", "trait2",
#                            design_id_col1 = "diet", design_id_col2 = "diet",
#                            paired = TRUE, B = 500, seed = 1)
#   print(res)
#
# See nutrigonometry_USER_EXAMPLE.R for a worked example (Lee et al. 2008),
# and nutrigonometry_TRAITxENV_MATRIX.R for the N-surface trade-off matrix
# with a quasi-binomial survival surface (Zanco et al. 2025).
#
# REQUIREMENTS: base R for the inferential functions; ggplot2 for plots.
# ============================================================================

local({
  here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  f <- if (!is.null(here) && file.exists(file.path(here, "nutrigonometry_FUNCTIONS.R")))
    file.path(here, "nutrigonometry_FUNCTIONS.R") else "nutrigonometry_FUNCTIONS.R"
  if (!file.exists(f))
    stop("nutrigonometry_FUNCTIONS.R not found. Set the working directory to the ",
         "folder containing both files before sourcing.")
  source(f, local = FALSE)
})


#' Fit one quadratic surface and extract its top- (or bottom-) quantile
#' region within the design hull. Returns the object used by the plotting
#' code and by nutrigon_elongation() / nutrigon_snr().
nutrigon_fit <- function(data, x_col, y_col, z_col,
                         design_id_col = NULL, hull_level = "individual",
                         peak = TRUE, region_quantile = NULL,
                         n_cloud_points = 1000, n_reps = 100) {
  fit_and_extract_region(data, x_col = x_col, y_col = y_col, z_col = z_col,
                         design_id_col = design_id_col, hull_level = hull_level,
                         peak = peak, region_quantile = region_quantile,
                         n_cloud_points = n_cloud_points, n_reps = n_reps)
}

#' Angular separation between the optima of two surfaces, with a 95%
#' percentile bootstrap CI. Use the UNSIGNED interval
#' (result$ci_percentile_unsigned) for the angle |theta1 - theta2|.
#' paired = TRUE when both traits were measured on the same individuals
#' (rows of data1 and data2 must then correspond).
nutrigon_compare <- function(data1, x1_col, y1_col, z1_col,
                             data2, x2_col, y2_col, z2_col,
                             design_id_col1 = NULL, design_id_col2 = NULL,
                             paired = TRUE, peak1 = TRUE, peak2 = TRUE,
                             B = 500, n_cloud_points = 100, n_reps_cloud = 10,
                             seed = NULL, ...) {
  compare_landscape_angles(data1, x1_col, y1_col, z1_col,
                           data2, x2_col, y2_col, z2_col,
                           design_id_col1 = design_id_col1,
                           design_id_col2 = design_id_col2,
                           paired = paired, peak1 = peak1, peak2 = peak2,
                           B = B, n_cloud_points = n_cloud_points,
                           n_reps_cloud = n_reps_cloud, seed = seed, ...)
}

#' Curvature elongation ratio (>= 1) of a fitted surface.
nutrigon_elongation <- function(fit) estimate_elongation_from_fit(fit)

#' Signal-to-noise ratio of a fitted surface.
nutrigon_snr <- function(fit) estimate_snr(fit)

#' Design-matched validation grid. Pass your own data as `design` (with the
#' intake and design-point columns) and, ideally, the SNRs of your two
#' fitted surfaces. Slow: 100 configurations x 20 datasets x B = 50 can take
#' tens of minutes; build once and save it (saveRDS).
nutrigon_build_grid <- function(design, x_col, y_col, design_id_col,
                                snr = NULL, paired = TRUE,
                                n_grid_points = 100, n_sim_per_point = 20,
                                B_boot = 50, hull_level = "individual",
                                seed = 1, verbose = TRUE, ...) {
  build_validation_grid(n_grid_points = n_grid_points,
                        n_sim_per_point = n_sim_per_point, B_boot = B_boot,
                        design = design, x_col = x_col, y_col = y_col,
                        design_id_col = design_id_col, hull_level = hull_level,
                        snr = snr, paired = paired, seed = seed,
                        verbose = verbose, ...)
}

#' Design-matched coverage check for one result. Returns the estimated
#' coverage of the k nearest grid configurations (with a Wilson 95% CI),
#' the risk factors (max elongation, min edge distance, angle difference)
#' and a plain-language flag. Results with an angle below min_angle are not
#' assessed.
nutrigon_check <- function(result, elong1, elong2, validation_grid,
                           k = 10, min_angle = 5, conf_level = 0.95) {
  assess_ci_reliability(result, elong1 = elong1, elong2 = elong2,
                        validation_grid = validation_grid, k = k,
                        min_angle = min_angle, conf_level = conf_level)
}
