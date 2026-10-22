# ============================================================================
# nutrigonometry_FUNCTIONS.R
#
# Complete, validated nutrigonometry angle-estimation pipeline.
#
# WHAT THIS FILE CONTAINS (and nothing else - no plotting, no file I/O):
#   1. Surface fitting (quadratic) + design-hull-bounded region extraction
#   2. Centrality measures for summarising a region to one representative point
#   3. Angle calculation (single point, and signed/unsigned between two points)
#   4. A HYBRID optimum estimator (estimate_optimum()) that tries the
#      closed-form stationary point first, falling back to the Monte
#      Carlo region-search only when needed - this is what
#      bootstrap_surface_angle() and compare_landscape_angles() actually
#      use internally for every point estimate (see its own section
#      header for the validation finding this is based on).
#   5. Case-resampling bootstrap (single surface, and paired/independent
#      two-surface comparison)
#   6. A rail-design helper, for building a Geometric-Framework-style
#      design (fixed nutrient ratios x intake levels) from scratch -
#      useful for power analysis / simulation; NOT needed if you already
#      have your own real intake data with its own design structure.
#   7. CI-reliability diagnostics: an OPTIONAL tool that flags whether a
#      result's configuration (curvature shape, distance of each peak
#      from a design boundary, angle-difference magnitude) resembles ones
#      that validated well or poorly in repeated simulation.
#
# HOW THIS FILE IS ORGANISED FOR A FIRST-TIME USER:
#   The two functions you will likely call most are:
#     fit_and_extract_region()      - fit ONE surface, get its peak/valley
#                                      REGION (the quantile cloud, e.g. for
#                                      plotting) - NOTE this always runs
#                                      the Monte Carlo region-search
#                                      unconditionally, since its job is to
#                                      return a region, not just a point;
#                                      use estimate_optimum() instead if
#                                      you only need the point and want
#                                      the faster, lower-noise hybrid path
#     compare_landscape_angles()    - compare TWO surfaces' optima, with a
#                                      bootstrap CI on the angle between them
#   Both have PRINT METHODS that show a short, readable summary by
#   default (the angle estimate, its CI, and a one-line interpretation) -
#   the full underlying object (bootstrap distributions, diagnostics,
#   every intermediate quantity) is always there if you need it; it is
#   just not dumped to the console automatically. See print.nutrigon_angle()
#   below, and the companion examples file for a full worked example.
#
# DESIGN PRINCIPLES:
#   - Fully flexible column naming throughout. Every function takes x_col,
#     y_col, z_col (and design_id_col where relevant) as arguments - your
#     data can use ANY column names (protein/carbs, fat/protein, intake_A/
#     intake_B, etc.). Internally, computations use generic field names,
#     but inputs/outputs always honour YOUR actual column names.
#   - NOTHING in this file writes a file, opens a plotting device, or
#     prints anything beyond what a function explicitly returns (PRINT
#     METHODS are an exception by design - that is what print() is for -
#     but even they only run when you print/auto-print a result, never
#     as a side effect of computation). Source this file and you get
#     FUNCTIONS only.
#   - Built to be extended to real-world data: every function accepts
#     plain data.frames with user-specified column names, with no
#     dependency on how the data was simulated - the same functions used
#     throughout this script's own validation are exactly what you would
#     call on a real dataset. See the companion examples file for a
#     worked example using real published data.
#
# DOMAIN DEFINITION (validated against two independent reference figures -
# a concentration-based design and an intake-based design with visibly
# irregular/scalloped boundaries):
#   The peak/valley region is bounded by the CONVEX HULL OF THE DESIGN
#   POINTS (the actual achieved rail x intake-level combinations) - NOT a
#   convex hull of every noisy individual replicate (which produces an
#   artifact: a locally tilted/bulging boundary purely from small-N
#   sampling noise), and NOT an
#   idealised analytic wedge (two rail equations + a max-intake line),
#   which does not reproduce the irregular boundaries seen in real
#   intake-based designs. Two hull_level options are provided
#   (see build_design_hull()) since both reference figure types were
#   matched by different choices.
#
# SURFACE TYPE: quadratic (z = ax^2+by^2+cx+dy+exy), NOT a thin-plate
# spline. A TPS was tested during development and confirmed to produce
# SPURIOUS BIMODAL peak regions at small sample sizes (the fitted surface
# picks up a local wiggle and the "peak" splits into two disconnected
# clusters) - a quadratic's Hessian is constant everywhere, so it has
# exactly one critical point and cannot fail this way. TPS remains
# available purely for VISUALIZATION (see the companion examples file),
# never for any inferential quantity.
#
# CENTRALITY MEASURE: "max" (the single best-predicted point in the
# region, no averaging) is the validated default, particularly important
# for any peak/valley that might be near a design boundary - "weighted_mean"
# and other averaging-based measures were confirmed to be severely biased
# there (up to ~20 degrees in validation), because averaging over a region
# that is one-sidedly truncated by a boundary systematically pulls the
# estimate toward the interior. "centroid" (the plain unweighted mean of
# the region) was tested directly and confirmed WORSE than every other
# measure, including "weighted_mean" - interior bias -1.15 deg, edge-
# adjacent bias 25.47 deg - since it has no weighting at all to
# counteract the boundary-truncation mechanism; it is provided for
# completeness/comparison only, never recommended. See
# representative_point() below for the full set of options and their
# validated trade-offs.
#
# HYBRID OPTIMUM ESTIMATOR: bootstrap_surface_angle() and
# compare_landscape_angles() do not use the Monte Carlo region-search
# unconditionally for every point estimate. Because the fitted surface is
# an exact quadratic, its unconstrained stationary point has a closed
# form; estimate_optimum() tries this first (exact, free, zero search
# noise) and falls back to the region-search only when that point falls
# outside the design hull or has the wrong curvature sign - confirmed to
# happen in the large majority of cases (97.5-100% closed-form across the
# practical sample-size range tested). This matters because the Monte
# Carlo search's own noise does NOT shrink with sample size, while
# genuine data-sampling variability does - left unconditional, search
# noise was confirmed to dominate up to 96% of an estimate's total
# variance at large N in one tested scenario. fit_and_extract_region()
# itself is unchanged (it always returns a genuine region, e.g. for
# plotting) - the hybrid logic lives in the separate estimate_optimum(),
# which is what the bootstrap/comparison functions call internally. See
# that function's own section header for full detail.
#
# RANK-DEFICIENCY SAFEGUARD:
# at sparse design density, a bootstrap resample can by chance lose so
# many distinct design points that the 6-parameter quadratic design
# matrix is no longer full rank. lm() does NOT error in this case - it
# silently drops a coefficient and predict() returns unreliable values
# with only a warning. fit_and_extract_region() explicitly checks for
# this (any(is.na(coef(mod)))) and raises an error, so such replicates
# are correctly counted as FAILURES (via the existing failure_rate
# machinery) instead of silently corrupting downstream bootstrap
# distributions.
#
# SIGNED VS UNSIGNED CI (important): the angle DIFFERENCE between two surfaces
# can be reported either signed (theta1 - theta2, tells you the
# DIRECTION of the difference) or unsigned (|theta1 - theta2|, the
# magnitude only). compare_landscape_angles() returns BOTH bootstrap CIs
# explicitly (ci_percentile_signed, ci_percentile_unsigned) - always
# compare an UNSIGNED true/target value against the UNSIGNED CI, and a
# SIGNED value against the SIGNED CI. Mixing them (e.g. comparing the
# unsigned CI's bounds against a signed value, or vice versa) can produce
# a CI that appears to fail "deterministically" even when the underlying
# estimate is excellent: a
# configuration with theta1 consistently below theta2 across every
# bootstrap replicate produced a signed CI entirely below zero, which can
# never contain a positive unsigned true value, regardless of estimation
# quality.
# ============================================================================


# ============================================================================
# 0. DEPENDENCIES
# ============================================================================
# Base R only for the inferential pipeline (chull, lm, optimisation-free
# closed-form quadratic fitting). The `boot` package is used for the BCa
# confidence interval option. No geospatial/tidymodels/mgcv dependency is
# required for any INFERENTIAL function in this file.
if (!requireNamespace("boot", quietly = TRUE)) {
  warning("Package 'boot' is not installed - BCa confidence intervals will ",
          "not be available (percentile/basic bootstrap CIs do not need it).")
}


# ============================================================================
# 0B. RAIL DESIGN HELPER (for building a SIMULATED design from scratch -
# e.g. for power analysis. If you already have real intake data, you do
# NOT need this - just supply your own data.frame with its own design_id
# column, or use hull_level="individual" with no design_id at all)
# ============================================================================

#' Build a Geometric-Framework-style rail design: fixed nutrient ratios,
#' each offered at several total-intake levels
#'
#' @param rail_ratios   numeric vector of y/x ratios, one per rail (e.g.
#'                       c(0.1, 0.3, 1, 3, 10) for 5 fixed ratios spanning
#'                       low-protein-biased to high-protein-biased diets,
#'                       if x=protein, y=carbohydrate)
#' @param n_levels      number of total-intake levels per rail (>=1; per
#'                       this package's own validation, use n_levels >= 3
#'                       for realistic designs - n_levels=1 was confirmed
#'                       to produce severe estimation bias)
#' @param max_total     maximum total intake (x+y) per rail
#' @param min_total     minimum total intake per rail (ignored if n_levels==1,
#'                       in which case only max_total is used)
#'
#' @return data.frame with columns: nominal_x, nominal_y (the INTENDED
#'         design coordinates - your actual achieved data will scatter
#'         around these with intake noise), rail_id, level_id, design_id
#'         (a unique label per rail x level combination, ready to use as
#'         design_id_col in fit_and_extract_region() etc. if you are
#'         simulating data from this design)
build_rail_design <- function(rail_ratios, n_levels, max_total, min_total = 15) {
  nominal <- do.call(rbind, lapply(seq_along(rail_ratios), function(i) {
    r <- rail_ratios[i]
    t_vals <- if (n_levels == 1) max_total else seq(min_total, max_total, length.out = n_levels)
    data.frame(nominal_x = t_vals/(1+r), nominal_y = t_vals*r/(1+r),
               rail_id = i, level_id = seq_len(n_levels))
  }))
  nominal$design_id <- paste(nominal$rail_id, nominal$level_id, sep = "_")
  nominal
}

#' Generate n_rails log-spaced ratios between rail_min and rail_max,
#' inclusive of both extremes. Used to vary RAIL COUNT as a factorial
#' factor while keeping the angular support [theta_min, theta_max] fixed
#' across all rail-count levels, so rail-count effects are not confounded
#' with angular-range effects.
#' @return numeric vector of length n_rails
build_rail_ratios <- function(n_rails, rail_min = 0.1, rail_max = 10) {
  if (n_rails < 2) stop("n_rails must be >= 2 to span [rail_min, rail_max].")
  exp(seq(log(rail_min), log(rail_max), length.out = n_rails))
}


# ============================================================================
# 1. GEOMETRY HELPERS
# ============================================================================

#' Point-in-polygon test (ray casting)
#' @keywords internal
.point_in_polygon_vec <- function(px, py, poly_x, poly_y) {
  n <- length(poly_x)
  inside <- rep(FALSE, length(px))
  j <- n
  for (i in seq_len(n)) {
    xi <- poly_x[i]; yi <- poly_y[i]
    xj <- poly_x[j]; yj <- poly_y[j]
    cond <- (yi > py) != (yj > py)
    xint <- (xj - xi) * (py - yi) / (yj - yi) + xi
    flip <- cond & (px < xint)
    inside[flip] <- !inside[flip]
    j <- i
  }
  inside
}

#' Angle (in degrees) of a single (x,y) point from the origin
#' @keywords internal
.theta_of <- function(x, y) as.numeric(asin(y / sqrt(x^2 + y^2)) * 180 / pi)


# ============================================================================
# 2. DESIGN HULL: THE DOMAIN BOUNDARY
# ============================================================================

#' Compute the convex hull boundary from design/rail data
#'
#' @param data            data.frame with x_col, y_col, and (if
#'                         hull_level = "design_mean") a design_id_col
#'                         identifying the nominal design point/rail-level
#'                         grouping for each row
#' @param x_col,y_col     coordinate column names - use YOUR actual column
#'                         names (e.g. "protein_mg","carb_mg", "fat","sugar",
#'                         or anything else)
#' @param hull_level      "individual" (default - validated to reasonably
#'                          match BOTH a smooth concentration-based design
#'                          and a visibly irregular/scalloped intake-based
#'                          design, without needing to know in advance
#'                          which type your data is) or "design_mean"
#'                          (collapses to one point per design_id - i.e.
#'                          the mean achieved x,y at each nominal design
#'                          point - before taking the hull; produces a
#'                          smoother boundary by averaging out individual-
#'                          level achieved-intake noise per nominal point;
#'                          use if you specifically want that smoothing)
#' @param design_id_col   required if hull_level = "design_mean" - column
#'                         identifying which nominal design point/rail-
#'                         level each row belongs to (e.g. a rail x
#'                         intake-level combination label). Not required,
#'                         and ignored, for hull_level = "individual".
#'
#' @return list: hull_points (the points the hull was computed from),
#'         hull_vertices (the points lying ON the hull boundary, ordered),
#'         hull_level
build_design_hull <- function(data, x_col, y_col,
                              hull_level = c("individual", "design_mean"),
                              design_id_col = NULL) {
  hull_level <- match.arg(hull_level)
  
  if (hull_level == "design_mean") {
    if (is.null(design_id_col)) {
      stop("hull_level = 'design_mean' requires design_id_col (a column ",
           "identifying which nominal design point/rail-level each row ",
           "belongs to).")
    }
    hull_points <- aggregate(
      list(.x = data[[x_col]], .y = data[[y_col]]),
      by = list(design_id = data[[design_id_col]]), FUN = mean
    )
    names(hull_points)[2:3] <- c(x_col, y_col)
  } else {
    hull_points <- data.frame(data[[x_col]], data[[y_col]])
    names(hull_points) <- c(x_col, y_col)
  }
  
  if (nrow(hull_points) < 3) {
    stop("Need at least 3 distinct points to define a convex hull. Got ",
         nrow(hull_points), " after applying hull_level = '", hull_level, "'.")
  }
  
  hidx <- chull(hull_points[[x_col]], hull_points[[y_col]])
  list(hull_points = hull_points,
       hull_vertices = hull_points[hidx, , drop = FALSE],
       hull_level = hull_level)
}

#' Sample random points uniformly within a design hull
#'
#' @param design_hull  a build_design_hull() object
#' @param x_col,y_col  output column names (should match what the hull
#'                      was built with)
#' @param npoints      number of points to return
sample_points_in_design_hull <- function(design_hull, x_col, y_col, npoints = 500) {
  vx <- design_hull$hull_vertices[[x_col]]
  vy <- design_hull$hull_vertices[[y_col]]
  xr <- range(vx); yr <- range(vy)
  
  out_x <- numeric(0); out_y <- numeric(0); attempts <- 0
  while (length(out_x) < npoints && attempts < 50) {
    n_try <- (npoints - length(out_x)) * 3
    cand_x <- runif(n_try, xr[1], xr[2]); cand_y <- runif(n_try, yr[1], yr[2])
    keep <- .point_in_polygon_vec(cand_x, cand_y, vx, vy)
    out_x <- c(out_x, cand_x[keep]); out_y <- c(out_y, cand_y[keep])
    attempts <- attempts + 1
  }
  if (length(out_x) < npoints) {
    stop("Could not sample enough points inside the design hull - check it ",
         "is a non-degenerate polygon (need >= 3 non-collinear points).")
  }
  out <- data.frame(out_x[seq_len(npoints)], out_y[seq_len(npoints)])
  names(out) <- c(x_col, y_col)
  out
}


#' Angular support of a dataset's design hull
#'
#' Returns the range of angles (degrees, atan2(y, x)) spanned by the convex
#' hull of the intake data, as seen from the origin. For a convex hull in
#' the positive quadrant this range is attained at the hull vertices. Uses
#' the same hull_level as the optimum estimator, so the "edge" is the edge
#' of the region the optimum was actually constrained to. Rows with
#' non-finite intakes, or at the origin (where the angle is undefined), are
#' dropped first.
#'
#' @return named numeric vector: theta_min, theta_max (degrees)
.angular_support <- function(data, x_col, y_col, hull_level = "individual",
                             design_id_col = NULL) {
  x <- data[[x_col]]; y <- data[[y_col]]
  keep <- is.finite(x) & is.finite(y) & !(x == 0 & y == 0)
  h <- build_design_hull(data[keep, , drop = FALSE], x_col, y_col,
                         hull_level, design_id_col)$hull_vertices
  a <- atan2(h[[y_col]], h[[x_col]]) * 180 / pi
  c(theta_min = min(a), theta_max = max(a))
}

# ============================================================================
# 3. FIT QUADRATIC SURFACE + EXTRACT PEAK/VALLEY REGION
# ============================================================================

#' Fit a quadratic surface and extract its peak/valley region, bounded by
#' the convex hull of design points
#'
#' This is the core function of the package. Works with ANY two predictor
#' columns and ANY response column - just tell it the column names.
#'
#' @param data             data.frame with x_col, y_col, z_col, and
#'                          design_id_col if hull_level = "design_mean"
#' @param x_col,y_col,z_col  column names (strings) - fully flexible,
#'                          e.g. "protein","carbohydrate","viability", or
#'                          "fat","sugar","growth_rate", or your own
#'                          real-world column names
#' @param design_id_col    column identifying nominal design point/rail-
#'                          level grouping - required for hull_level =
#'                          "design_mean"; if you don't have/want this
#'                          grouping, use hull_level = "individual" instead
#'                          and leave this NULL
#' @param hull_level       "individual" (default) or "design_mean" -
#'                          see build_design_hull()
#' @param peak             TRUE for peak (top quantile), FALSE for valley
#'                          (bottom quantile)
#' @param region_quantile  quantile cutoff defining the region. Default
#'                          NULL resolves automatically based on peak:
#'                          0.95 (top 5%) when peak=TRUE, 0.05 (bottom
#'                          5%) when peak=FALSE - so the SAME "5%
#'                          region" intent is preserved automatically
#'                          whether extracting a peak or a valley,
#'                          without needing to remember to flip the
#'                          quantile by hand. Fully overridable for any other
#'                          quantile (e.g. 0.90 for peaks, 0.10 for
#'                          valleys, or anything else) by passing an
#'                          explicit value.
#' @param n_cloud_points   number of random points sampled per cloud draw
#'                         when evaluating the fitted surface across the
#'                         hull
#' @param n_reps           number of cloud draws pooled together (more
#'                          reps = smoother/more stable region estimate,
#'                          at higher computational cost)
#' @param min_region_n     minimum acceptable region size - errors (does
#'                          not silently continue) if the extracted region
#'                          has fewer points than this, since a tiny
#'                          region is itself diagnostic of an unstable fit
#'
#' @return list (class "design_hull_region_fit"):
#'   model            the fitted lm object (5 quadratic coefficients)
#'   region           data.frame with columns x_col, y_col, "pred" - the
#'                     quantile-filtered region, in YOUR column names
#'   data             the original (NA-omitted) data used for fitting
#'   design_hull      the build_design_hull() object defining the domain
#'   x_col,y_col,z_col,peak,region_quantile   metadata, for downstream use
fit_and_extract_region <- function(data, x_col, y_col, z_col,
                                   design_id_col = NULL,
                                   hull_level = c("individual", "design_mean"),
                                   peak = TRUE, region_quantile = NULL,
                                   n_cloud_points = 500, n_reps = 20,
                                   min_region_n = 5) {
  hull_level <- match.arg(hull_level)
  if (hull_level == "design_mean" && is.null(design_id_col)) {
    stop("hull_level = 'design_mean' requires design_id_col.")
  }
  # Resolve region_quantile based on peak if not explicitly supplied
  if (is.null(region_quantile)) region_quantile <- if (peak) 0.95 else 0.05
  
  dat <- data.frame(.x = data[[x_col]], .y = data[[y_col]], .z = data[[z_col]])
  if (hull_level == "design_mean") dat$.design_id <- data[[design_id_col]]
  dat <- na.omit(dat)
  if (nrow(dat) < 6) {
    stop("Need at least 6 observations to fit a 5-parameter quadratic surface ",
         "(a,b,c,d,e) with residual degrees of freedom. Got ", nrow(dat), ".")
  }
  
  # Quadratic fit: z = a*x^2 + b*y^2 + c*x + d*y + e*x*y
  # Validated choice over a thin-plate spline - see file header note on
  # bimodality risk. A quadratic structurally cannot produce a split/
  # bimodal region (constant Hessian -> exactly one critical point).
  mod <- lm(.z ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y, data = dat)
  
  # RANK-DEFICIENCY CHECK - found via comprehensive coverage validation:
  # at sparse design density (e.g. n_levels=2 per rail, ~10 total design
  # points), a bootstrap resample can by chance lose enough distinct
  # (x,y) combinations that the 6-parameter design matrix (intercept +
  # 5 quadratic terms) is no longer full rank. lm() does NOT error in
  # this case - it silently drops a coefficient (sets it NA) and
  # predict() then returns unreliable values with only a warning, not an
  # error. This was confirmed to be the direct cause of catastrophic
  # coverage failure (as low as 0% in some grid cells) in sparse-design,
  # two-surface comparison scenarios - a fraction of bootstrap replicates
  # were silently using a broken fit. Raising an explicit error here
  # ensures such replicates are counted as FAILURES (consistent with how
  # every other failure mode in this pipeline is handled - excluded and
  # reported via n_failed/failure_rate) rather than silently corrupting
  # downstream estimates.
  if (any(is.na(coef(mod)))) {
    stop("Quadratic fit is rank-deficient (fewer distinct design points ",
         "than model parameters after resampling) - this replicate is ",
         "being treated as a failure, not silently used. This is common ",
         "at sparse design density (e.g. few levels per rail) combined ",
         "with bootstrap resampling - consider a denser design if this ",
         "failure rate is high (see failure_rate in bootstrap output).")
  }
  
  dat_named <- dat[, c(".x", ".y", ".z")]
  names(dat_named) <- c(x_col, y_col, z_col)
  if (hull_level == "design_mean") dat_named[[design_id_col]] <- dat$.design_id
  
  design_hull <- build_design_hull(dat_named, x_col, y_col, hull_level, design_id_col)
  
  region_pool <- vector("list", n_reps)
  for (i in seq_len(n_reps)) {
    cloud <- sample_points_in_design_hull(design_hull, x_col, y_col, npoints = n_cloud_points)
    pred_input <- data.frame(.x = cloud[[x_col]], .y = cloud[[y_col]])
    cloud$pred <- predict(mod, newdata = pred_input)
    cutoff <- quantile(cloud$pred, region_quantile)
    region_pool[[i]] <- if (peak) cloud[cloud$pred > cutoff, ] else cloud[cloud$pred < cutoff, ]
  }
  region_df <- do.call(rbind, region_pool)
  if (nrow(region_df) < min_region_n) {
    stop(sprintf("Extracted region has only %d points (min_region_n = %d) - ",
                 nrow(region_df), min_region_n),
         "the fit may be unstable for this data/resample.")
  }
  
  structure(list(model = mod, region = region_df, data = dat_named,
                 design_hull = design_hull, x_col = x_col, y_col = y_col,
                 z_col = z_col, peak = peak, region_quantile = region_quantile),
            class = "design_hull_region_fit")
}


# ============================================================================
# 4. CENTRALITY MEASURES: SUMMARISING A REGION TO ONE REPRESENTATIVE POINT
# ============================================================================

#' @keywords internal
.rep_point_max <- function(region_df, x_col, y_col, peak) {
  idx <- if (peak) which.max(region_df$pred) else which.min(region_df$pred)
  c(x = region_df[[x_col]][idx], y = region_df[[y_col]][idx])
}

#' @keywords internal
#' Unweighted centroid: the plain arithmetic mean of every point in the
#' quantile region, with NO weighting by predicted value at all (every
#' point in the region counts equally, including ones sitting right at
#' the quantile cutoff, furthest from the true optimum). CONFIRMED DURING
#' VALIDATION to be the worst-performing of all centrality measures
#' tested: interior bias -1.15 deg (vs max's -0.07 deg) and, more
#' severely, edge-adjacent bias 25.47 deg (vs max's 1.59 deg) - WORSE
#' than even "weighted_mean", because centroid has no weighting at all
#' to partially counteract the one-sided truncation that occurs when the
#' quantile region is cut off by a design boundary. Included here for
#' completeness and for direct comparison against the other measures;
#' NOT recommended as a default - see representative_point()'s
#' documentation.
.rep_point_centroid <- function(region_df, x_col, y_col, peak) {
  c(x = mean(region_df[[x_col]]), y = mean(region_df[[y_col]]))
}

#' @keywords internal
.rep_point_weighted_mean <- function(region_df, x_col, y_col, peak) {
  pred <- region_df$pred
  w_raw <- if (peak) pred - min(pred) else max(pred) - pred
  if (sum(w_raw) < .Machine$double.eps) {
    return(c(x = mean(region_df[[x_col]]), y = mean(region_df[[y_col]])))
  }
  w <- w_raw / sum(w_raw)
  c(x = sum(w * region_df[[x_col]]), y = sum(w * region_df[[y_col]]))
}

#' @keywords internal
.rep_point_circular_mean <- function(region_df, x_col, y_col, peak) {
  x <- region_df[[x_col]]; y <- region_df[[y_col]]
  theta_rad <- atan2(y, x)
  pred <- region_df$pred
  w_raw <- if (peak) pred - min(pred) else max(pred) - pred
  w <- if (sum(w_raw) > .Machine$double.eps) w_raw / sum(w_raw) else rep(1/length(x), length(x))
  C <- sum(w * cos(theta_rad)); S <- sum(w * sin(theta_rad))
  theta_circ <- atan2(S, C)
  hyp_mean <- sum(w * sqrt(x^2 + y^2))
  c(x = hyp_mean * cos(theta_circ), y = hyp_mean * sin(theta_circ))
}

#' @keywords internal
.rep_point_trimmed_mean <- function(region_df, x_col, y_col, peak, trim_fraction = 0.1) {
  ord <- order(region_df$pred, decreasing = peak)
  keep_n <- ceiling((1 - trim_fraction) * nrow(region_df))
  idx <- ord[seq_len(keep_n)]
  c(x = mean(region_df[[x_col]][idx]), y = mean(region_df[[y_col]][idx]))
}

#' Compute a single representative point summarising a peak/valley region
#'
#' VALIDATED GUIDANCE (see package documentation / validation scripts for
#' full detail): "max" is the recommended default, especially whenever a
#' region might be near a design boundary - it was confirmed unbiased
#' there across many curvature/noise combinations, while "weighted_mean"
#' showed severe bias (up to ~20 degrees in the angle) in the same
#' conditions, and "centroid" (the plain unweighted mean of the region,
#' with no weighting by predicted value at all) was confirmed WORSE
#' STILL - interior bias -1.15 deg, edge-adjacent bias 25.47 deg, the
#' single worst-performing measure tested, since it has no weighting at
#' all to counteract the one-sided truncation that occurs near a design
#' boundary. "centroid" is provided for completeness and comparison
#' purposes only; it is NOT recommended for any inferential use. For
#' regions confirmed to be well clear of any boundary, "weighted_mean" or
#' "circular_mean" can give marginally tighter (lower-variance) estimates
#' than "max" - the bias difference there is small, so this is a minor
#' refinement, not a requirement.
#'
#' @param region_df  data.frame with x_col, y_col, and a "pred" column
#'                    (e.g. from fit_and_extract_region()$region)
#' @param x_col,y_col  coordinate column names
#' @param peak       TRUE/FALSE, must match what was used to extract the region
#' @param method     "max" (default, recommended), "weighted_mean",
#'                    "circular_mean", "trimmed_mean", or "centroid"
#'                    (validated worst-performing - completeness/
#'                    comparison only, not recommended)
#' @param design_hull  OPTIONAL - the build_design_hull() object used to
#'                      fit the surface (e.g. fit_obj$design_hull). If
#'                      supplied, a warning is raised when the resulting
#'                      representative point's ANGLE falls outside the
#'                      angular range actually spanned by the design hull's
#'                      vertices - this signals the surface is being
#'                      evaluated in a thinly-supported/extrapolated
#'                      region, which was confirmed (during this
#'                      package's own validation) to produce wild,
#'                      poorly-behaved bootstrap distributions. Omitting
#'                      this argument skips the check (no error - this is
#'                      a diagnostic warning, not a hard failure, since a
#'                      true peak CAN legitimately sit right at the edge
#'                      of support without being a problem on its own;
#'                      it is the COMBINATION with bootstrap instability
#'                      that matters, which this check cannot see from a
#'                      single point alone).
#'
#' @return named numeric vector c(x = ..., y = ...)
representative_point <- function(region_df, x_col, y_col, peak = TRUE,
                                 method = c("max", "weighted_mean",
                                            "circular_mean", "trimmed_mean",
                                            "centroid"),
                                 design_hull = NULL) {
  method <- match.arg(method)
  rp <- switch(method,
               max            = .rep_point_max(region_df, x_col, y_col, peak),
               weighted_mean  = .rep_point_weighted_mean(region_df, x_col, y_col, peak),
               circular_mean  = .rep_point_circular_mean(region_df, x_col, y_col, peak),
               trimmed_mean   = .rep_point_trimmed_mean(region_df, x_col, y_col, peak),
               centroid       = .rep_point_centroid(region_df, x_col, y_col, peak)
  )
  
  if (!is.null(design_hull)) {
    hull_theta <- .theta_of(design_hull$hull_vertices[[x_col]], design_hull$hull_vertices[[y_col]])
    rp_theta <- .theta_of(rp["x"], rp["y"])
    if (rp_theta < min(hull_theta) - 1e-6 || rp_theta > max(hull_theta) + 1e-6) {
      warning("representative_point()'s angle (", round(rp_theta, 2), " deg) falls ",
              "OUTSIDE the angular range spanned by the design hull (", round(min(hull_theta),2),
              " to ", round(max(hull_theta),2), " deg). This signals the fitted surface is ",
              "being evaluated in a thinly-supported/extrapolated region beyond your rails' ",
              "actual angular coverage - confirmed during package validation to produce ",
              "unstable, poorly-calibrated bootstrap distributions. Consider whether your ",
              "rail design's angular range actually covers the trait's true optimum.")
    }
  }
  rp
}


# ============================================================================
# 5. ANGLE CALCULATION
# ============================================================================

#' Compute hypotenuse and angle-from-origin for every point in a region
#' (useful for diagnostics/plotting - the inferential pipeline below uses
#' a single representative point, not the whole region's angle spread)
#'
#' @param region_df  data.frame containing x_col, y_col
#' @param x_col,y_col  coordinate column names
#' @return region_df with two columns appended: "hyp" and "theta_deg"
calculate_trig <- function(region_df, x_col, y_col) {
  x <- region_df[[x_col]]; y <- region_df[[y_col]]
  hyp <- sqrt(x^2 + y^2)
  theta_deg <- asin(y / hyp) * (180 / pi)
  data.frame(region_df, hyp = hyp, theta_deg = theta_deg)
}

#' Compute signed and unsigned angular separation between two points
#'
#' @param p_r,p_s  each a length-2 numeric vector c(x, y) (e.g. from
#'                  representative_point())
#' @param units    "degrees" (default) or "radians"
#'
#' @return list: phi_r, phi_s (each point's angle from the origin),
#'         signed_diff (phi_r - phi_s, wrapped to (-180,180] or (-pi,pi]),
#'         unsigned_angle (|signed_diff|), dot_product_angle (independent
#'         cross-check via the dot-product/arccos formula - should match
#'         unsigned_angle closely when both points are in the same
#'         quadrant; included as an internal consistency check),
#'         consistent (logical: do the two unsigned-angle computations agree?)
compute_angle_pair <- function(p_r, p_s, units = c("degrees", "radians")) {
  units <- match.arg(units)
  phi_r_rad <- atan2(p_r[2], p_r[1])
  phi_s_rad <- atan2(p_s[2], p_s[1])
  
  signed_rad <- phi_r_rad - phi_s_rad
  signed_rad <- ((signed_rad + pi) %% (2 * pi)) - pi
  unsigned_rad <- abs(signed_rad)
  
  cos_theta <- sum(p_r * p_s) / (sqrt(sum(p_r^2)) * sqrt(sum(p_s^2)))
  cos_theta <- max(-1, min(1, cos_theta))
  dot_angle_rad <- acos(cos_theta)
  consistent <- abs(unsigned_rad - dot_angle_rad) < 1e-6
  
  to_units <- function(rad) if (units == "degrees") rad * 180 / pi else rad
  list(phi_r = to_units(phi_r_rad), phi_s = to_units(phi_s_rad),
       signed_diff = to_units(signed_rad), unsigned_angle = to_units(unsigned_rad),
       dot_product_angle = to_units(dot_angle_rad), consistent = consistent, units = units)
}


# ============================================================================
# 6. HYBRID OPTIMUM ESTIMATOR (closed-form first, Monte Carlo fallback)
# ============================================================================
# WHY THIS EXISTS: fit_and_extract_region() + representative_point()
# locate the optimum via constrained maximisation over a MONTE CARLO
# SAMPLED region within the design hull. This sampling step contributes
# its own variance to the resulting point estimate, and that variance
# does NOT shrink as sample size N grows (it depends only on how finely
# a FIXED-size hull is searched), while genuine data-sampling variability
# DOES shrink with N. At large N, this can let Monte Carlo search noise
# dominate the estimate's total variance entirely (in validation,
# up to 96% of total variance at N=1000 in one tested scenario, when the
# region-search is used unconditionally on every replicate).
#
# THE APPROACH: because the underlying surface is an exact quadratic, its
# UNCONSTRAINED stationary point has a closed form (see
# the file-level documentation and the manuscript's equation for the
# stationary point) - exact, deterministic
# given the fitted coefficients, and essentially free (one lm() fit, no
# candidate sampling at all). estimate_optimum() below tries this point
# FIRST, and falls back to the existing Monte Carlo region-search ONLY
# when the closed-form point falls OUTSIDE the design hull, or has the
# wrong curvature sign (not a genuine peak/valley - e.g. a saddle).
# In validation, the closed-form point lands inside the hull with
# the correct sign in the large majority of replicates across the WHOLE
# practical sample-size range (97.5-100%, even for the hardest tested
# scenario: a boundary-adjacent optimum with elongated curvature, at the
# smallest tested N - rising to 100% by moderate N in every scenario
# tested). The Monte Carlo search is therefore the rare EXCEPTION, not
# the default mechanism, for both performance (essentially free in the
# large majority of cases) and statistical cleanliness (no search noise
# injected into the large majority of estimates at all).
#
# This is the default point-estimation path throughout this file
# (bootstrap_surface_angle(), compare_landscape_angles()).

#' Estimate one surface's optimum location: closed-form stationary point
#' first, Monte Carlo region-search fallback only when needed.
#'
#' @param data             data.frame with x_col, y_col, z_col (and
#'                          design_id_col if hull_level = "design_mean")
#' @param x_col,y_col,z_col  column names (strings)
#' @param design_id_col    see fit_and_extract_region()
#' @param hull_level       see build_design_hull() - passed through to
#'                          the Monte Carlo fallback if needed
#' @param peak             TRUE for peak, FALSE for valley
#' @param region_quantile  passed through to the Monte Carlo fallback if
#'                          needed; NULL resolves to 0.95/0.05 based on
#'                          peak, as in fit_and_extract_region()
#' @param n_cloud_points,n_reps,min_region_n  passed through to the
#'                          Monte Carlo fallback if needed
#' @param method           centrality measure used ONLY if the Monte
#'                          Carlo fallback is needed (the closed-form
#'                          branch does not use a centrality measure at
#'                          all, since it does not extract a region in
#'                          the first place - see file header)
#'
#' @return list:
#'   x, y               the estimated optimum coordinates
#'   used_fallback      logical - was the Monte Carlo branch needed?
#'   model              the fitted lm object (always returned, even on
#'                       the closed-form branch, e.g. for
#'                       estimate_elongation_from_fit())
#'   design_hull        the build_design_hull() object (always computed,
#'                       needed either way to check whether the
#'                       closed-form point falls inside it)
#'   region             the extracted region data.frame, ONLY if the
#'                       Monte Carlo fallback was used (NULL otherwise -
#'                       there is no region on the closed-form branch)
estimate_optimum <- function(data, x_col, y_col, z_col,
                             design_id_col = NULL,
                             hull_level = c("individual", "design_mean"),
                             peak = TRUE, region_quantile = NULL,
                             n_cloud_points = 500, n_reps = 20,
                             min_region_n = 5, method = "max") {
  hull_level <- match.arg(hull_level)
  if (hull_level == "design_mean" && is.null(design_id_col)) {
    stop("hull_level = 'design_mean' requires design_id_col.")
  }
  if (is.null(region_quantile)) region_quantile <- if (peak) 0.95 else 0.05
  
  dat <- data.frame(.x = data[[x_col]], .y = data[[y_col]], .z = data[[z_col]])
  if (hull_level == "design_mean") dat$.design_id <- data[[design_id_col]]
  dat <- na.omit(dat)
  if (nrow(dat) < 6) {
    stop("Need at least 6 observations to fit a 5-parameter quadratic surface ",
         "(a,b,c,d,e) with residual degrees of freedom. Got ", nrow(dat), ".")
  }
  
  mod <- lm(.z ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y, data = dat)
  if (any(is.na(coef(mod)))) {
    stop("Quadratic fit is rank-deficient (fewer distinct design points ",
         "than model parameters) - this replicate is being treated as a ",
         "failure, not silently used. See fit_and_extract_region()'s ",
         "documentation for detail on when this occurs.")
  }
  
  dat_named <- dat[, c(".x", ".y", ".z")]
  names(dat_named) <- c(x_col, y_col, z_col)
  if (hull_level == "design_mean") dat_named[[design_id_col]] <- dat$.design_id
  design_hull <- build_design_hull(dat_named, x_col, y_col, hull_level, design_id_col)
  
  cf <- coef(mod)
  a <- cf["I(.x^2)"]; b <- cf["I(.y^2)"]; e <- cf[".x:.y"]; cc <- cf[".x"]; d <- cf[".y"]
  denom <- 4*a*b - e^2
  is_valid_extremum <- isTRUE(denom > 0)  # excludes saddle points
  correct_sign <- if (peak) isTRUE(a < 0) else isTRUE(a > 0)
  
  if (is_valid_extremum && correct_sign) {
    x_star <- unname((e*d - 2*b*cc) / denom)
    y_star <- unname((e*cc - 2*a*d) / denom)
    inside <- isTRUE(.point_in_polygon_vec(
      x_star, y_star, design_hull$hull_vertices[[x_col]], design_hull$hull_vertices[[y_col]]
    ))
    if (inside) {
      return(list(x = x_star, y = y_star, used_fallback = FALSE,
                  model = mod, design_hull = design_hull, region = NULL))
    }
  }
  
  # FALLBACK: closed-form point invalid (saddle/wrong curvature) or
  # outside the design hull - use the Monte Carlo region-search.
  region_pool <- vector("list", n_reps)
  for (i in seq_len(n_reps)) {
    cloud <- sample_points_in_design_hull(design_hull, x_col, y_col, npoints = n_cloud_points)
    pred_input <- data.frame(.x = cloud[[x_col]], .y = cloud[[y_col]])
    cloud$pred <- predict(mod, newdata = pred_input)
    cutoff <- quantile(cloud$pred, region_quantile)
    region_pool[[i]] <- if (peak) cloud[cloud$pred > cutoff, ] else cloud[cloud$pred < cutoff, ]
  }
  region_df <- do.call(rbind, region_pool)
  if (nrow(region_df) < min_region_n) {
    stop(sprintf("Extracted region has only %d points (min_region_n = %d) - ",
                 nrow(region_df), min_region_n),
         "the fit may be unstable for this data/resample.")
  }
  rp <- representative_point(region_df, x_col, y_col, peak, method)
  list(x = unname(rp["x"]), y = unname(rp["y"]), used_fallback = TRUE,
       model = mod, design_hull = design_hull, region = region_df)
}


# ============================================================================
# 7. BOOTSTRAP: SINGLE SURFACE
# ============================================================================
# RESAMPLING STRATEGY NOTE: when there is an underlying rail/design

# structure, plain independent row resampling can occasionally distort
# the design hull itself (e.g. dropping all individuals at a boundary-
# defining design point by chance), conflating hull instability with
# genuine trait-surface uncertainty. "within_design_point" resampling
# (resample rows WITHIN each design_id group, holding the SET of design
# points fixed across replicates) avoids this. In validation, the two
# strategies gave near-identical results in every scenario tested, so
# "individuals" is a reasonable simpler default when you don't have/want
# a design_id grouping - but "within_design_point" remains the more
# principled choice when you do have one.

#' Bootstrap the angle of one surface's peak/valley location
#'
#' @inheritParams fit_and_extract_region
#' @param resample_strategy  "individuals" (default - simplest, validated
#'                            to perform equivalently to the alternative
#'                            in every tested scenario) or
#'                            "within_design_point" (requires design_id_col;
#'                            see note above)
#' @param method    representative_point() method (default "max")
#' @param B         number of bootstrap replicates
#' @param seed      optional RNG seed
#'
#' @return list (class "angle_boot"):
#'   point_estimate  list(x, y, theta_deg) from the full (non-resampled) data
#'   boot_theta      numeric vector, one angle per successful replicate
#'   boot_point      data.frame(x, y), one row per successful replicate
#'   n_success, n_failed, failure_rate
bootstrap_surface_angle <- function(data, x_col, y_col, z_col,
                                    design_id_col = NULL,
                                    hull_level = c("individual", "design_mean"),
                                    resample_strategy = c("individuals", "within_design_point"),
                                    peak = TRUE, region_quantile = NULL,
                                    n_cloud_points = 300, n_reps_cloud = 5,
                                    method = "max", B = 500, conf_level = 0.95, seed = NULL) {
  
  hull_level <- match.arg(hull_level)
  resample_strategy <- match.arg(resample_strategy)
  if (resample_strategy == "within_design_point" && is.null(design_id_col)) {
    stop("resample_strategy = 'within_design_point' requires design_id_col.")
  }
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(data)
  
  point_est <- estimate_optimum(
    data, x_col, y_col, z_col, design_id_col, hull_level, peak, region_quantile,
    n_cloud_points = n_cloud_points, n_reps = max(20, n_reps_cloud), method = method
  )
  point_theta <- .theta_of(point_est$x, point_est$y)
  
  if (resample_strategy == "within_design_point") {
    design_groups <- split(seq_len(n), data[[design_id_col]])
  }
  
  boot_theta <- rep(NA_real_, B)
  boot_x <- rep(NA_real_, B); boot_y <- rep(NA_real_, B)
  
  for (b in seq_len(B)) {
    idx <- if (resample_strategy == "individuals") {
      sample.int(n, n, replace = TRUE)
    } else {
      unlist(lapply(design_groups, function(g) sample(g, length(g), replace = TRUE)))
    }
    dat_b <- data[idx, , drop = FALSE]
    
    res <- tryCatch({
      est_b <- estimate_optimum(
        dat_b, x_col, y_col, z_col, design_id_col, hull_level, peak, region_quantile,
        n_cloud_points = n_cloud_points, n_reps = n_reps_cloud, method = method
      )
      list(x = est_b$x, y = est_b$y, theta = .theta_of(est_b$x, est_b$y))
    }, error = function(e) NULL)
    
    if (!is.null(res)) {
      boot_theta[b] <- res$theta; boot_x[b] <- res$x; boot_y[b] <- res$y
    }
  }
  
  ok <- !is.na(boot_theta)
  alpha <- 1 - conf_level
  default_ci <- if (sum(ok) >= 10) {
    quantile(boot_theta[ok], c(alpha/2, 1 - alpha/2), names = FALSE)
  } else {
    c(NA_real_, NA_real_)
  }
  structure(list(
    point_estimate = list(x = point_est$x, y = point_est$y, theta_deg = point_theta),
    ci_percentile = list(lower = default_ci[1], upper = default_ci[2]),
    conf_level = conf_level,
    boot_theta = boot_theta[ok],
    boot_point = data.frame(x = boot_x[ok], y = boot_y[ok]),
    n_success = sum(ok), n_failed = sum(!ok), failure_rate = mean(!ok),
    x_col = x_col, y_col = y_col, z_col = z_col, method = method, peak = peak,
    resample_strategy = resample_strategy, hull_level = hull_level
  ), class = "angle_boot")
}


# ============================================================================
# 8. CONFIDENCE INTERVALS FOR A BOOTSTRAPPED ANGLE
# ============================================================================

#' Build confidence intervals from a bootstrap_surface_angle() result
#'
#' @param boot_obj    an "angle_boot" object (or any list with $boot_theta
#'                     and $point_estimate$theta_deg)
#' @param conf_level  confidence level (default 0.95)
#'
#' @return data.frame, one row per method, with columns: method, estimate,
#'         lower, upper, width
make_ci <- function(boot_obj, conf_level = 0.95) {
  theta_hat <- boot_obj$point_estimate$theta_deg
  boot_theta <- boot_obj$boot_theta
  alpha <- 1 - conf_level
  
  ci_pct <- quantile(boot_theta, c(alpha/2, 1 - alpha/2), names = FALSE)
  ci_basic <- c(2*theta_hat - ci_pct[2], 2*theta_hat - ci_pct[1])
  se_boot <- sd(boot_theta)
  z_crit <- qnorm(1 - alpha/2)
  ci_normal <- c(theta_hat - z_crit*se_boot, theta_hat + z_crit*se_boot)
  
  data.frame(
    method = c("percentile", "basic", "normal_approx"),
    estimate = rep(theta_hat, 3),
    lower = c(ci_pct[1], ci_basic[1], ci_normal[1]),
    upper = c(ci_pct[2], ci_basic[2], ci_normal[2]),
    width = c(diff(ci_pct), diff(ci_basic), diff(ci_normal))
  )
}


# ============================================================================
# 9. TWO-SURFACE ANGLE COMPARISON (paired or independent designs)
# ============================================================================

#' Compare the peak/valley angle between two nutritional (or other 2D) landscapes
#'
#' @param data1,data2      data.frames for each surface (can be the SAME
#'                          data.frame with different z_col values, for a
#'                          paired same-individuals comparison)
#' @param x1_col,y1_col,z1_col   column names in data1
#' @param x2_col,y2_col,z2_col   column names in data2
#' @param design_id_col1,design_id_col2  design grouping columns (if using
#'                          hull_level = "design_mean" and/or
#'                          resample_strategy = "within_design_point")
#' @param paired           TRUE = same individuals (resamples the SAME row
#'                          index for both datasets each replicate,
#'                          preserving individual-level correlation between
#'                          the two traits); requires nrow(data1)==nrow(data2).
#'                          FALSE = independent datasets (resampled separately)
#' @param peak1,peak2       TRUE/FALSE per surface
#' @param method            representative_point() method (default "max"),
#'                          applied to both surfaces
#' @param hull_level1,hull_level2  domain hull option per surface
#' @param region_quantile,n_cloud_points,n_reps_cloud  passed through
#' @param B                 bootstrap replicates
#' @param conf_level        confidence level
#' @param seed              optional RNG seed
#'
#' @return list:
#'   point_estimate  list(theta1, theta2, signed_diff, unsigned_diff,
#'                    point1, point2)
#'   ci_percentile   list(lower, upper) for the unsigned angle difference
#'   boot_diff       full bootstrap distribution of (theta1 - theta2)
#'   diagnostics     list(n_success, n_failed_total, failure_rate)
compare_landscape_angles <- function(data1, x1_col, y1_col, z1_col,
                                     data2, x2_col, y2_col, z2_col,
                                     design_id_col1 = NULL, design_id_col2 = NULL,
                                     paired = TRUE,
                                     peak1 = TRUE, peak2 = TRUE,
                                     method = "max",
                                     hull_level1 = "individual", hull_level2 = "individual",
                                     region_quantile = NULL,
                                     n_cloud_points = 300, n_reps_cloud = 5,
                                     B = 1000, conf_level = 0.95, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  if (paired && nrow(data1) != nrow(data2)) {
    stop("paired = TRUE requires data1 and data2 to have the same number ",
         "of rows (same individuals). Got ", nrow(data1), " and ", nrow(data2), ".")
  }
  
  one_theta <- function(dat, x_col, y_col, z_col, design_id_col, hull_level, peak, n_reps) {
    est <- estimate_optimum(dat, x_col, y_col, z_col, design_id_col, hull_level,
                            peak, region_quantile, n_cloud_points = n_cloud_points,
                            n_reps = n_reps, method = method)
    list(x = est$x, y = est$y, theta = .theta_of(est$x, est$y))
  }
  
  pe1 <- one_theta(data1, x1_col, y1_col, z1_col, design_id_col1, hull_level1, peak1, max(20, n_reps_cloud))
  pe2 <- one_theta(data2, x2_col, y2_col, z2_col, design_id_col2, hull_level2, peak2, max(20, n_reps_cloud))
  signed_diff <- pe1$theta - pe2$theta
  unsigned_diff <- abs(signed_diff)
  
  n1 <- nrow(data1); n2 <- nrow(data2)
  boot_diff <- rep(NA_real_, B)
  
  for (b in seq_len(B)) {
    if (paired) {
      idx <- sample.int(n1, n1, replace = TRUE)
      dat1_b <- data1[idx, , drop = FALSE]; dat2_b <- data2[idx, , drop = FALSE]
    } else {
      dat1_b <- data1[sample.int(n1, n1, replace = TRUE), , drop = FALSE]
      dat2_b <- data2[sample.int(n2, n2, replace = TRUE), , drop = FALSE]
    }
    th1 <- tryCatch(one_theta(dat1_b, x1_col, y1_col, z1_col, design_id_col1, hull_level1, peak1, n_reps_cloud)$theta,
                    error = function(e) NA_real_)
    th2 <- tryCatch(one_theta(dat2_b, x2_col, y2_col, z2_col, design_id_col2, hull_level2, peak2, n_reps_cloud)$theta,
                    error = function(e) NA_real_)
    if (!is.na(th1) && !is.na(th2)) boot_diff[b] <- th1 - th2
  }
  
  ok <- !is.na(boot_diff)
  boot_diff_clean <- boot_diff[ok]
  alpha <- 1 - conf_level
  
  # SIGNED vs UNSIGNED intervals: boot_diff is the SIGNED difference
  # (th1 - th2) for each bootstrap replicate. When the two true angles are
  # far enough apart that resampling never flips which one is larger, the
  # whole bootstrap distribution lies on one side of zero, so a percentile
  # CI taken directly from boot_diff is a CI for the SIGNED difference and
  # cannot contain a positive UNSIGNED true value. Both CIs are therefore
  # returned: ci_percentile_signed (compare against signed_diff) and
  # ci_percentile_unsigned (built from abs(boot_diff); compare against
  # unsigned_diff). ci_percentile (no suffix) is the signed version, kept
  # for compatibility; coverage checks against an unsigned true value use
  # ci_percentile_unsigned.
  ci_pct_signed <- if (sum(ok) >= 10) quantile(boot_diff_clean, c(alpha/2, 1-alpha/2), names = FALSE) else c(NA, NA)
  ci_pct_unsigned <- if (sum(ok) >= 10) quantile(abs(boot_diff_clean), c(alpha/2, 1-alpha/2), names = FALSE) else c(NA, NA)
  
  ## Calculate support angle for each surface from data (not bootstrap)
  support1 <- .angular_support(data1, x1_col, y1_col, hull_level1, design_id_col1)
  support2 <- .angular_support(data2, x2_col, y2_col, hull_level2, design_id_col2)

  structure(list(
    point_estimate = list(theta1 = pe1$theta, theta2 = pe2$theta,
                          signed_diff = signed_diff, unsigned_diff = unsigned_diff,
                          point1 = c(x = pe1$x, y = pe1$y), point2 = c(x = pe2$x, y = pe2$y)),
    angular_support = list(surface1 = support1, surface2 = support2),
    ci_percentile = list(lower = ci_pct_signed[1], upper = ci_pct_signed[2]),
    ci_percentile_signed = list(lower = ci_pct_signed[1], upper = ci_pct_signed[2]),
    ci_percentile_unsigned = list(lower = ci_pct_unsigned[1], upper = ci_pct_unsigned[2]),
    boot_diff = boot_diff_clean,
    diagnostics = list(n_success = sum(ok), n_failed_total = B - sum(ok), failure_rate = (B - sum(ok))/B),
    conf_level = conf_level
  ), class = "nutrigon_angle_comparison")
}


# ============================================================================
# 10. CI RELIABILITY DIAGNOSTICS (OPTIONAL)
# ============================================================================
# These functions let you check whether a SPECIFIC result's configuration
# (curvature elongation, how close each peak is to a design boundary, and
# the angle-difference magnitude) resembles configurations that validated
# well or poorly in repeated simulation. This is a DIAGNOSTIC FLAG, NOT a
# corrected/adjusted CI - it does not change your reported interval, it
# tells you whether to trust it more or less based on this package's own
# validation work.
#
# TYPICAL USE:
#   1. Fit your surfaces and get your angle comparison as usual:
#        fit1 <- fit_and_extract_region(...); fit2 <- fit_and_extract_region(...)
#        result <- compare_landscape_angles(...)
#   2. Estimate each surface's curvature elongation from the ACTUAL fit:
#        elong1 <- estimate_elongation_from_fit(fit1)
#        elong2 <- estimate_elongation_from_fit(fit2)
#   3. Build a validation grid ONCE per experimental design (reusable for
#      every comparison made on that design). RECOMMENDED: a
#      design-matched grid, simulated on your own design points,
#      replication and intake noise:
#        my_grid <- build_validation_grid(n_grid_points = 100, n_sim_per_point = 20,
#                                         design = my_data, x_col = "x", y_col = "y",
#                                         design_id_col = "design_id")
#      (Without `design`, the grid uses the package's generic 5-rail
#      design, as in the paper's original validation; small grids such as
#      n_grid_points=20, n_sim_per_point=8 are fast but too coarse to
#      rely on.)
#   4. Check reliability (near-zero angles, < min_angle, are handled
#      separately - see assess_ci_reliability()):
#        assess_ci_reliability(result, elong1, elong2, my_grid, k = 10)
#
# The "distance to boundary" risk factor for YOUR result is computed from
# the angular support of YOUR data (each surface's own design hull, stored
# by compare_landscape_angles() in result$angular_support) - you do not
# need to supply it, and it is never taken from the simulation design.
#
# RAIL_RATIOS_DEFAULT below is the rail design used to SIMULATE the
# validation grid in build_validation_grid(). To simulate a grid that
# mirrors your own design, pass rail_ratios = your_own_ratios to
# build_validation_grid().
# ============================================================================

RAIL_RATIOS_DEFAULT <- c(0.1, 0.3, 1, 3, 10)

point_at_angle <- function(theta_deg, hyp) {
  th <- theta_deg * pi/180
  c(x = hyp * cos(th), y = hyp * sin(th))
}

#' Compute the validated risk factors for a configuration
#'
#' @param theta1,theta2  the two surfaces' angles (degrees, from atan2/
#'                         .theta_of - i.e. what you'd get from
#'                         compare_landscape_angles()$point_estimate$theta1/theta2)
#' @param elong1,elong2   each surface's elongation ratio (major/minor
#'                          curvature width, >=1; 1 = symmetric). If you
#'                          don't know this for a REAL fitted surface
#'                          (you generally won't, since you fit a
#'                          quadratic rather than specify curvature
#'                          directly), see
#'                          estimate_elongation_from_fit() below, which
#'                          derives an approximate elongation ratio from
#'                          the FITTED quadratic's own curvature.
#' @param rail_ratios     the rail ratios actually used in YOUR design -
#'                         must match for the angular range (theta_min,
#'                         theta_max) to be meaningful
#'
#' @return list: max_elongation, min_edge_distance, angle_diff
compute_risk_factors <- function(theta1, theta2, elong1, elong2,
                                 rail_ratios = RAIL_RATIOS_DEFAULT,
                                 theta_min = NULL, theta_max = NULL) {
  if (is.null(theta_min)) theta_min <- atan(min(rail_ratios)) * 180/pi
  if (is.null(theta_max)) theta_max <- atan(max(rail_ratios)) * 180/pi
  dist1 <- min(theta1 - theta_min, theta_max - theta1)
  dist2 <- min(theta2 - theta_min, theta_max - theta2)
  list(
    max_elongation = max(elong1, elong2),
    min_edge_distance = min(dist1, dist2),
    angle_diff = abs(theta1 - theta2)
  )
}

#' Approximate a fitted surface's elongation ratio from its quadratic
#' coefficients (for use when you have a REAL fitted surface, not a
#' simulated one with known curvature widths)
#'
#' The quadratic's Hessian eigenvalues describe curvature along its two
#' principal axes; their ratio is a natural elongation measure,
#' independent of how the axes happen to align with x/y.
#'
#' @param fit_obj  a "design_hull_region_fit" object, e.g. from
#'                  fit_and_extract_region()
#' @return a single number >= 1 (elongation ratio; 1 = symmetric curvature)
estimate_elongation_from_fit <- function(fit_obj) {
  cf <- coef(fit_obj$model)
  a <- cf["I(.x^2)"]; b <- cf["I(.y^2)"]; e <- cf[".x:.y"]
  H <- matrix(c(2*a, e, e, 2*b), 2, 2)
  eigs <- eigen(H, only.values = TRUE)$values
  # Both eigenvalues should have the same sign for a true peak/valley
  # (confirmed elsewhere in this package's validation); ratio of their
  # absolute values is the elongation, regardless of which axis it's along.
  ratio <- abs(eigs[1]) / abs(eigs[2])
  max(ratio, 1/ratio)
}

#' Build (or extend) a validation grid: many random two-surface
#' configurations, each with its REAL empirical coverage measured via
#' repeated simulation - the ground-truth lookup table for
#' assess_ci_reliability().
#'
#' TWO MODES
#'   1. Default (design = NULL): configurations are simulated on the
#'      package's generic rail design (rail_ratios, n_levels, max_total =
#'      200, one observation per design point), exactly as in the paper's
#'      original validation. Kept unchanged for reproducibility.
#'   2. Design-matched (design = your data): configurations are simulated
#'      on YOUR experimental design, so the lookup describes how the
#'      bootstrap CI performs for an experiment shaped like yours:
#'        - design points  = the mean (x, y) intake of each design_id in
#'                           your data, with the SAME number of replicate
#'                           observations per design point as your data;
#'        - intake noise   = the observed within-design-point SD of x and
#'                           of y, per design point (so e.g. a 0:1 rail
#'                           with protein intake exactly 0 stays at 0, and
#'                           no infinite carbohydrate:protein ratio is
#'                           ever needed);
#'        - angular support= taken from your design hull with the same
#'                           definition used by compare_landscape_angles()
#'                           (.angular_support(), same hull_level), so the
#'                           grid's edge distances are on the same scale
#'                           as your result's;
#'        - true optima    = angle drawn uniformly within that support and
#'                           radial distance drawn uniformly between the
#'                           radius_quantiles of your observed intakes,
#'                           accepted only if inside your design hull
#'                           (so radial position varies across the grid,
#'                           rather than being fixed at 145 and 90);
#'        - curvature scale= widths scaled by (max observed radius / 200)^2,
#'                           so that the response drop across the design,
#'                           and hence the signal-to-noise ratio relative
#'                           to response_sd, matches the default grid.
#'      intake_sd, rail_ratios, n_levels and n_per_point are ignored in
#'      this mode.
#'
#' REPRODUCIBLE, PAIRED GRIDS (design-matched mode): all configurations
#' (true optima, elongations, orientations) are drawn up front from `seed`,
#' before any simulation is run. Two grids built with the same `design` and
#' `seed` therefore contain IDENTICAL configurations even if other settings
#' differ (e.g. snr = NULL vs snr = c(...)), so their coverages can be
#' compared configuration by configuration. (The default mode keeps its
#' original draw order, so earlier results remain reproducible.)
#'
#' PAIRED vs UNPAIRED TRAITS (either mode): paired = TRUE (default) measures
#' both traits on the same individuals (one simulated intake dataset, paired
#' bootstrap), as in the paper's validation. paired = FALSE simulates the two
#' traits on INDEPENDENT individuals (separate intake draws on the same
#' design) and uses the unpaired bootstrap, so the covariance between the two
#' estimated optima is zero, as assumed by eq. 5. With the same `design` and
#' `seed`, paired and unpaired grids share identical configurations.
#'
#' SIGNAL-TO-NOISE MATCHING (optional, either mode): by default the
#' response noise is response_sd for every configuration, which gives a
#' very high signal-to-noise ratio (SNR) for most configurations. Supply
#' `snr` (e.g. from estimate_snr() on your fitted surfaces) to instead set,
#' for EACH configuration and trait, response noise SD = SD of the true
#' (noise-free) surface over the design points / snr. Simulated data then
#' have the same SNR as your data, whatever the curvature of each
#' configuration. response_sd is ignored when snr is supplied.
#'
#' @param n_grid_points    number of random configurations (default 20 -
#'                         see file header for the speed/accuracy tradeoff)
#' @param n_sim_per_point  simulated datasets per configuration (default 8).
#'                         Coverage at each grid point is estimated from
#'                         this many datasets, so it can only take values
#'                         in steps of 1/n_sim_per_point: use >= 20 for a
#'                         usable diagnostic.
#' @param B_boot           bootstrap replicates per simulated dataset
#'                          (default 50)
#' @param rail_ratios,n_levels,intake_sd,response_sd  design/noise settings
#'                          for the DEFAULT mode (defaults match this
#'                          package's other validation scripts). In
#'                          design-matched mode only response_sd is used.
#' @param n_per_point      currently unused (the default rail design has one
#'                          observation per design point); kept for
#'                          backward compatibility.
#' @param elongation_sampler  function() -> one elongation draw; default
#'                             draws uniformly across [1,40] - the "null
#'                             model" from the prevalence study, i.e. no
#'                             assumption about how asymmetric your real
#'                             surfaces tend to be. Pass your own sampler
#'                             (e.g. concentrated near 1) if you have a
#'                             reason to expect mostly-mild asymmetry.
#' @param n_cloud_points,n_reps_cloud  Monte Carlo fallback settings passed
#'                          to compare_landscape_angles()
#' @param design           OPTIONAL data.frame of your own data. Supplying
#'                          it switches on design-matched mode (above).
#' @param x_col,y_col      intake column names in `design` (required with
#'                          `design`)
#' @param design_id_col    design-point identifier column in `design`
#'                          (required with `design`), e.g. a rail x
#'                          concentration label such as "treatment"
#' @param hull_level       hull definition, "individual" (default) or
#'                          "design_mean"; use the SAME value as in your
#'                          compare_landscape_angles() call
#' @param paired           TRUE (default) = both traits on the same simulated
#'                          individuals; FALSE = independent individuals per
#'                          trait, analysed with the unpaired bootstrap
#' @param snr              OPTIONAL target signal-to-noise ratio(s): one
#'                          value for both traits, or two values
#'                          c(trait_1, trait_2) in the SAME order as the two
#'                          surfaces in your compare_landscape_angles() call.
#'                          SNR is defined as SD(fitted surface over the
#'                          design points) / residual SD - see estimate_snr().
#'                          NULL (default) = fixed response_sd, as before.
#' @param radius_quantiles quantiles of the observed radial intake
#'                          sqrt(x^2 + y^2) between which true optima are
#'                          placed in design-matched mode (default 0.25 and
#'                          0.95)
#' @param seed             RNG seed
#' @param verbose          print one line per grid point
#'
#' @return a data.frame, one row per grid configuration: max_elongation,
#'         min_edge_distance, angle_diff, coverage (the measured empirical
#'         coverage for that configuration), n_valid_sims, theta1, theta2,
#'         radius1, radius2 (the true optima's angles and radial
#'         distances). Attributes: "angular_support" (theta_min,
#'         theta_max used for edge distances), "grid_design"
#'         ("default_rails" or "user_design"), "snr" (NULL if fixed
#'         response_sd) and "paired"; assess_ci_reliability() uses the
#'         angular support to check the grid matches your result's design.
build_validation_grid <- function(n_grid_points = 20, n_sim_per_point = 8, B_boot = 50,
                                  rail_ratios = RAIL_RATIOS_DEFAULT, n_levels = 3,
                                  intake_sd = 8, response_sd = 2, n_per_point = 5,
                                  elongation_sampler = function() runif(1, 1, 40),
                                  n_cloud_points = 100, n_reps_cloud = 3,
                                  design = NULL, x_col = NULL, y_col = NULL,
                                  design_id_col = NULL, hull_level = "individual",
                                  radius_quantiles = c(0.25, 0.95),
                                  snr = NULL, paired = TRUE,
                                  seed = 1, verbose = TRUE) {

  use_design <- !is.null(design)
  if (!is.null(snr)) {
    if (!is.numeric(snr) || !(length(snr) %in% 1:2) || any(!is.finite(snr)) || any(snr <= 0))
      stop("snr must be one or two positive numbers.")
    snr <- rep(snr, length.out = 2)
  }

  if (!use_design) {
    # ---- DEFAULT MODE (unchanged from the paper's original validation) ----
    theta_min <- atan(min(rail_ratios)) * 180/pi
    theta_max <- atan(max(rail_ratios)) * 180/pi
    nominal <- build_rail_design(rail_ratios, n_levels, max_total = 200)
    width_scale <- 1
  } else {
    # ---- DESIGN-MATCHED MODE ----
    if (is.null(x_col) || is.null(y_col) || is.null(design_id_col))
      stop("design-matched mode needs x_col, y_col and design_id_col.")
    miss <- setdiff(c(x_col, y_col, design_id_col), names(design))
    if (length(miss)) stop("Column(s) not found in `design`: ", paste(miss, collapse = ", "))
    d <- design[is.finite(design[[x_col]]) & is.finite(design[[y_col]]) &
                  !is.na(design[[design_id_col]]), , drop = FALSE]
    ids <- as.character(d[[design_id_col]])
    sd0 <- function(v) { s <- sd(v); if (is.na(s)) 0 else s }
    # one row per observed replicate, carrying its design point's mean and SD
    sim_design <- data.frame(
      design_id = ids,
      mx = ave(d[[x_col]], ids, FUN = mean), my = ave(d[[y_col]], ids, FUN = mean),
      sx = ave(d[[x_col]], ids, FUN = sd0),  sy = ave(d[[y_col]], ids, FUN = sd0),
      stringsAsFactors = FALSE)
    support   <- .angular_support(d, x_col, y_col, hull_level, design_id_col)
    theta_min <- support[["theta_min"]]; theta_max <- support[["theta_max"]]
    hv <- build_design_hull(d, x_col, y_col, hull_level, design_id_col)$hull_vertices
    hull_x <- hv[[x_col]]; hull_y <- hv[[y_col]]
    radii  <- sqrt(d[[x_col]]^2 + d[[y_col]]^2)
    r_rng  <- quantile(radii, radius_quantiles, names = FALSE)
    width_scale <- (max(radii) / 200)^2
    # draw a true optimum: angle uniform in support, radius uniform in r_rng,
    # accepted only if it lies inside the design hull
    draw_peak <- function() {
      for (tries in 1:5000) {
        th <- runif(1, theta_min, theta_max); r <- runif(1, r_rng[1], r_rng[2])
        p  <- point_at_angle(th, r)
        if (.point_in_polygon_vec(p["x"], p["y"], hull_x, hull_y)) return(list(theta = th, r = r, p = p))
      }
      stop("Could not place a true optimum inside the design hull; ",
           "try widening radius_quantiles.")
    }
  }

  set.seed(seed)
  rows <- vector("list", n_grid_points)

  # Design-matched mode: draw every configuration BEFORE simulating, so the
  # configurations depend only on `seed` (not on how many random numbers the
  # simulations happen to consume).
  if (use_design) {
    cfgs <- lapply(seq_len(n_grid_points), function(i) {
      pk1 <- draw_peak(); pk2 <- draw_peak()
      list(pk1 = pk1, pk2 = pk2,
           elong1 = elongation_sampler(), elong2 = elongation_sampler(),
           orient1 = sample(c(TRUE, FALSE), 1), orient2 = sample(c(TRUE, FALSE), 1))
    })
  }

  for (i in seq_len(n_grid_points)) {
    if (!use_design) {
      # default mode: original draw order (unchanged, for reproducibility)
      theta1 <- runif(1, theta_min, theta_max)
      theta2 <- runif(1, theta_min, theta_max)
      elong1 <- elongation_sampler(); elong2 <- elongation_sampler()
      orient1 <- sample(c(TRUE, FALSE), 1); orient2 <- sample(c(TRUE, FALSE), 1)
    } else {
      cf <- cfgs[[i]]
      pk1 <- cf$pk1; pk2 <- cf$pk2
      theta1 <- pk1$theta; theta2 <- pk2$theta
      elong1 <- cf$elong1; elong2 <- cf$elong2
      orient1 <- cf$orient1; orient2 <- cf$orient2
    }
    base_width <- 50 * width_scale
    wX1 <- if (orient1) base_width else base_width*elong1
    wY1 <- if (orient1) base_width*elong1 else base_width
    wX2 <- if (orient2) base_width else base_width*elong2
    wY2 <- if (orient2) base_width*elong2 else base_width
    if (!use_design) {
      r1 <- 145; r2 <- 90
      peak1 <- point_at_angle(theta1, r1); peak2 <- point_at_angle(theta2, r2)
    } else {
      r1 <- pk1$r; r2 <- pk2$r
      peak1 <- pk1$p; peak2 <- pk2$p
    }
    true_diff <- abs(theta1 - theta2)

    # Response noise SD per trait: fixed (default) or matched to target SNR
    if (is.null(snr)) {
      resp_sd1 <- response_sd; resp_sd2 <- response_sd
    } else {
      gx <- if (use_design) sim_design$mx else nominal$nominal_x
      gy <- if (use_design) sim_design$my else nominal$nominal_y
      ztrue1 <- -(gx-peak1["x"])^2/wX1 - (gy-peak1["y"])^2/wY1
      ztrue2 <- -(gx-peak2["x"])^2/wX2 - (gy-peak2["y"])^2/wY2
      resp_sd1 <- max(sd(ztrue1), 1e-8) / snr[1]
      resp_sd2 <- max(sd(ztrue2), 1e-8) / snr[2]
    }

    covered <- logical(n_sim_per_point)
    for (s in seq_len(n_sim_per_point)) {
      set.seed(seed*1e6 + i*1000 + s)
      if (!use_design) {
        x <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, intake_sd), 0.1)
        y <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, intake_sd), 0.1)
        did <- nominal$design_id
      } else {
        n_obs <- nrow(sim_design)
        x <- pmax(sim_design$mx + rnorm(n_obs, 0, sim_design$sx), 0)
        y <- pmax(sim_design$my + rnorm(n_obs, 0, sim_design$sy), 0)
        did <- sim_design$design_id
      }
      # Unpaired: trait 2 measured on a second, independent set of individuals
      if (paired) {
        x2 <- x; y2 <- y
      } else if (!use_design) {
        x2 <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, intake_sd), 0.1)
        y2 <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, intake_sd), 0.1)
      } else {
        x2 <- pmax(sim_design$mx + rnorm(n_obs, 0, sim_design$sx), 0)
        y2 <- pmax(sim_design$my + rnorm(n_obs, 0, sim_design$sy), 0)
      }
      z1 <- -(x-peak1["x"])^2/wX1 - (y-peak1["y"])^2/wY1 + rnorm(length(x), 0, resp_sd1)
      z2 <- -(x2-peak2["x"])^2/wX2 - (y2-peak2["y"])^2/wY2 + rnorm(length(x2), 0, resp_sd2)
      if (paired) {
        dat1 <- dat2 <- data.frame(nutrient_x = x, nutrient_y = y, trait_1 = z1, trait_2 = z2, design_id = did)
      } else {
        dat1 <- data.frame(nutrient_x = x,  nutrient_y = y,  trait_1 = z1, design_id = did)
        dat2 <- data.frame(nutrient_x = x2, nutrient_y = y2, trait_2 = z2, design_id = did)
      }

      res <- tryCatch(
        compare_landscape_angles(dat1, "nutrient_x", "nutrient_y", "trait_1",
                                 dat2, "nutrient_x", "nutrient_y", "trait_2",
                                 design_id_col1 = "design_id", design_id_col2 = "design_id",
                                 hull_level1 = hull_level, hull_level2 = hull_level,
                                 paired = paired, B = B_boot, n_cloud_points = n_cloud_points,
                                 n_reps_cloud = n_reps_cloud, seed = seed*1e6 + i*1000 + s + 8e5),
        error = function(e) NULL
      )
      covered[s] <- if (is.null(res) || res$diagnostics$n_success < max(8, B_boot*0.2)) {
        NA
      } else {
        true_diff >= res$ci_percentile_unsigned$lower && true_diff <= res$ci_percentile_unsigned$upper
      }
    }

    rf <- if (!use_design) {
      compute_risk_factors(theta1, theta2, elong1, elong2, rail_ratios)
    } else {
      compute_risk_factors(theta1, theta2, elong1, elong2,
                           theta_min = theta_min, theta_max = theta_max)
    }
    rows[[i]] <- data.frame(max_elongation = rf$max_elongation, min_edge_distance = rf$min_edge_distance,
                            angle_diff = rf$angle_diff, coverage = mean(covered, na.rm = TRUE),
                            n_valid_sims = sum(!is.na(covered)),
                            theta1 = theta1, theta2 = theta2, radius1 = r1, radius2 = r2)
    if (verbose) cat(sprintf("  grid point %3d/%d: elong=%5.1f edge_dist=%5.1f angle_diff=%5.1f -> coverage=%.2f\n",
                             i, n_grid_points, rf$max_elongation, rf$min_edge_distance, rf$angle_diff,
                             tail(rows,1)[[1]]$coverage))
  }
  out <- do.call(rbind, rows)
  attr(out, "angular_support") <- c(theta_min = theta_min, theta_max = theta_max)
  attr(out, "grid_design") <- if (use_design) "user_design" else "default_rails"
  attr(out, "snr") <- snr
  attr(out, "paired") <- paired
  out
}


#' Signal-to-noise ratio of a fitted response surface
#'
#' SNR = SD of the fitted values over the observed data / residual SD.
#' Equivalent to sqrt(R^2 / (1 - R^2)) up to degrees-of-freedom
#' corrections. Use it to give build_validation_grid(snr = ...) the same
#' signal-to-noise as your own data, e.g.
#'   snr = c(estimate_snr(fit1), estimate_snr(fit2))
#'
#' @param fit_obj  a fit from fit_and_extract_region() (uses $model, an lm)
#' @return a single positive number
estimate_snr <- function(fit_obj) {
  m <- fit_obj$model
  s <- sigma(m)
  if (!is.finite(s) || s <= 0) stop("Residual SD is zero or undefined; SNR cannot be computed.")
  sd(fitted(m)) / s
}


# ============================================================================
# 10B. NEAREST-NEIGHBOR LOOKUP AGAINST THE GRID (part of CI reliability)
# ============================================================================

#' Assess how reliable a CI is LIKELY to be, given the configuration it
#' came from, by looking up similar configurations in a validation grid.
#'
#' NEAR-ZERO ANGLES are handled separately. When the true separation is
#' close to 0, the unsigned-angle percentile CI cannot contain 0 by
#' construction (a known structural limitation, not a risk-factor
#' effect). In design- and SNR-matched validation (Lee et al. design,
#' SNR ~0.7-1), coverage collapsed below ~5 degrees, and this zone widens
#' as signal-to-noise falls; hence the default min_angle = 5. Such configurations would contaminate the neighbour average
#' for results far from 0, and a k-NN lookup is not the right tool for a
#' result that is itself near 0. Therefore:
#'   - grid rows with angle_diff < min_angle are EXCLUDED from the
#'     neighbour search;
#'   - if YOUR result's angle_diff < min_angle, no coverage is estimated
#'     and the flag says so (assess alignment with an equivalence
#'     approach instead).
#'
#' DESIGN CHECK: if the grid carries an "angular_support" attribute (all
#' grids from build_validation_grid() do) and it differs from your
#' result's angular support by more than 1 degree, a warning is issued:
#' the grid was simulated on a different design from your data. Build a
#' design-matched grid with build_validation_grid(design = your_data, ...).
#'
#' @param result            a "nutrigon_angle_comparison" object from
#'                           compare_landscape_angles(). Its point estimates
#'                           (theta1, theta2) and $angular_support (each
#'                           surface's angular range, from its own design
#'                           hull) are used to compute the risk factors.
#' @param elong1,elong2     each surface's elongation ratio - use
#'                           estimate_elongation_from_fit() on your actual
#'                           fitted surfaces if you don't already know this
#' @param validation_grid   a data.frame from build_validation_grid()
#' @param k                 number of nearest grid neighbors to average
#'                           over (default 5 - balances stability against
#'                           losing local resolution; with a small grid,
#'                           k=5 may be a large fraction of all points,
#'                           which is itself informative about how coarse
#'                           the lookup is - see n_grid_points reported below)
#' @param min_angle         angle difference (degrees) below which a
#'                           configuration is treated as "near zero"
#'                           (default 5; see above)
#' @param conf_level        confidence level for the binomial interval on
#'                           the estimated coverage (default 0.95)
#'
#' @return list:
#'   estimated_coverage    mean coverage of the k nearest eligible grid
#'                           neighbors (NA for a near-zero result)
#'   coverage_ci            Wilson interval for the coverage, pooling the
#'                           neighbours' simulated datasets (covered / total).
#'                           It reflects simulation noise only, not the
#'                           choice of neighbours; a wide interval means the
#'                           grid is too small to be informative.
#'   n_sims_pooled          number of simulated datasets behind coverage_ci
#'   n_neighbors_used       k (or fewer, if the grid has fewer eligible points)
#'   n_grid_points_total    size of the validation grid supplied
#'   n_grid_points_eligible grid points with angle_diff >= min_angle
#'   neighbor_distances     the standardised distances to each neighbor
#'                           used (for judging how "near" they really are)
#'   neighbor_index         row indices of validation_grid for those neighbors
#'   risk_factors            this configuration's own computed risk factors
#'   flag                    a plain-language summary string

assess_ci_reliability <- function(result, elong1, elong2, validation_grid, k = 5,
                                  min_angle = 5, conf_level = 0.95) {
  if (is.null(result$angular_support))
    stop("`result` has no angular_support; rerun compare_landscape_angles().")
  th1 <- result$point_estimate$theta1; th2 <- result$point_estimate$theta2
  s1  <- result$angular_support$surface1; s2 <- result$angular_support$surface2
  rf <- list(
    max_elongation    = max(elong1, elong2),
    min_edge_distance = min(th1 - s1[["theta_min"]], s1[["theta_max"]] - th1,
                            th2 - s2[["theta_min"]], s2[["theta_max"]] - th2),
    angle_diff        = abs(th1 - th2))

  if (rf$min_edge_distance < 0)
    warning("An optimum lies outside its surface's angular support (edge distance = ",
            round(rf$min_edge_distance, 2), " deg). Check that the same hull_level ",
            "was used for estimation and support.")

  # Does the grid describe the same design as this result?
  grid_support <- attr(validation_grid, "angular_support")
  if (!is.null(grid_support)) {
    res_support <- c(min(s1[["theta_min"]], s2[["theta_min"]]),
                     max(s1[["theta_max"]], s2[["theta_max"]]))
    if (any(abs(grid_support - res_support) > 1))
      warning(sprintf(paste0("Validation grid was simulated on angular support [%.2f, %.2f] deg, ",
                             "but this result's design spans [%.2f, %.2f] deg. Build a ",
                             "design-matched grid: build_validation_grid(design = your_data, ...)."),
                      grid_support[1], grid_support[2], res_support[1], res_support[2]))
  }

  n_total <- nrow(validation_grid)
  eligible <- which(validation_grid$angle_diff >= min_angle &
                      !is.na(validation_grid$coverage))

  # Near-zero result: k-NN lookup is not meaningful (see documentation)
  if (rf$angle_diff < min_angle) {
    return(list(
      estimated_coverage = NA_real_, coverage_ci = c(lower = NA_real_, upper = NA_real_),
      n_sims_pooled = 0L, n_neighbors_used = 0L,
      n_grid_points_total = n_total, n_grid_points_eligible = length(eligible),
      neighbor_distances = numeric(0), neighbor_index = integer(0),
      risk_factors = rf,
      flag = sprintf(paste0("NEAR-ZERO ANGLE (%.2f deg < %.2f deg): the unsigned-angle CI cannot ",
                            "contain 0 by construction, so coverage is not estimated here. To ",
                            "assess whether the two optima are aligned, use an equivalence ",
                            "approach (e.g. is the CI contained within +/- a pre-specified ",
                            "smallest meaningful angle?)."), rf$angle_diff, min_angle)
    ))
  }
  if (length(eligible) == 0)
    stop("No grid points with angle_diff >= min_angle and non-missing coverage.")

  g <- validation_grid[eligible, , drop = FALSE]

  # Standardise each risk factor by the (eligible) GRID's own spread before
  # computing distance, so no single factor (e.g. elongation, which can range
  # over 1-40, versus angle_diff, which ranges over 0-80) dominates purely
  # because of its raw numeric scale.
  scale_factors <- c(
    elong = sd(g$max_elongation),
    edge  = sd(g$min_edge_distance),
    angle = sd(g$angle_diff)
  )
  scale_factors[is.na(scale_factors) | scale_factors == 0] <- 1  # guard against degenerate grids

  query_scaled <- c(
    elong = rf$max_elongation / scale_factors["elong"],
    edge  = rf$min_edge_distance / scale_factors["edge"],
    angle = rf$angle_diff / scale_factors["angle"]
  )
  grid_pts_scaled <- cbind(
    elong = g$max_elongation / scale_factors["elong"],
    edge  = g$min_edge_distance / scale_factors["edge"],
    angle = g$angle_diff / scale_factors["angle"]
  )

  dists <- sqrt(rowSums((grid_pts_scaled - matrix(query_scaled, nrow(grid_pts_scaled), 3, byrow = TRUE))^2))
  k_use <- min(k, nrow(g))
  nearest_local <- order(dists)[seq_len(k_use)]
  nearest_idx <- eligible[nearest_local]          # row indices in the FULL grid

  estimated_coverage <- mean(validation_grid$coverage[nearest_idx], na.rm = TRUE)

  # Binomial (Wilson) interval pooling the neighbours' simulated datasets
  nv <- validation_grid$n_valid_sims[nearest_idx]
  cv <- validation_grid$coverage[nearest_idx]
  ok <- !is.na(cv) & !is.na(nv) & nv > 0
  n_pool <- sum(nv[ok]); x_pool <- sum(round(cv[ok] * nv[ok]))
  coverage_ci <- if (n_pool > 0) {
    z <- qnorm(1 - (1 - conf_level) / 2); p <- x_pool / n_pool
    centre <- (p + z^2 / (2 * n_pool)) / (1 + z^2 / n_pool)
    half   <- z * sqrt(p * (1 - p) / n_pool + z^2 / (4 * n_pool^2)) / (1 + z^2 / n_pool)
    c(lower = max(0, centre - half), upper = min(1, centre + half))
  } else c(lower = NA_real_, upper = NA_real_)
  ci_txt <- if (n_pool > 0) sprintf(" [%.0f%% CI %.0f-%.0f%%, %d simulated datasets]",
                                    100 * conf_level, 100 * coverage_ci[1], 100 * coverage_ci[2], n_pool) else ""

  flag <- if (is.na(estimated_coverage)) {
    "Could not estimate (no valid neighbors) - check your validation grid."
  } else if (estimated_coverage >= 0.92) {
    sprintf("LOOKS RELIABLE: nearby validated configurations showed ~%.0f%% coverage%s (close to nominal 95%%).", 100*estimated_coverage, ci_txt)
  } else if (estimated_coverage >= 0.80) {
    sprintf("USE WITH SOME CAUTION: nearby validated configurations showed ~%.0f%% coverage%s (somewhat below nominal 95%%).", 100*estimated_coverage, ci_txt)
  } else {
    sprintf("USE WITH REAL CAUTION: nearby validated configurations showed only ~%.0f%% coverage%s (well below nominal 95%%) - consider this CI a rough guide, not a precise interval.", 100*estimated_coverage, ci_txt)
  }

  list(
    estimated_coverage = estimated_coverage,
    coverage_ci = coverage_ci,
    n_sims_pooled = n_pool,
    n_neighbors_used = k_use,
    n_grid_points_total = n_total,
    n_grid_points_eligible = length(eligible),
    neighbor_distances = dists[nearest_local],
    neighbor_index = nearest_idx,   # rows of validation_grid used (same scaled k-NN)
    risk_factors = rf,
    flag = flag
  )
}




# ============================================================================
# 11. PRINT / SUMMARY METHODS
# ============================================================================
# These make the package's two main outputs (a single-surface bootstrap
# result, and a two-surface angle comparison) easy to read at a glance:
# printing either object shows ONLY the angle estimate, its CI, and a
# one-line interpretation - not the full bootstrap distribution or every
# diagnostic field. Everything else is still there in the underlying
# list/object; access it directly (e.g. result$boot_diff,
# result$diagnostics) or call summary() for a more detailed breakdown.

#' @export
print.angle_boot <- function(x, ...) {
  ci <- x$ci_percentile
  cat(sprintf("Peak/valley angle: %.2f degrees\n", x$point_estimate$theta_deg))
  if (!is.na(ci$lower)) {
    cat(sprintf("%.0f%% CI: [%.2f, %.2f] degrees (width %.2f)\n",
                100*x$conf_level, ci$lower, ci$upper, ci$upper - ci$lower))
  } else {
    cat("CI: not available (too few successful bootstrap replicates)\n")
  }
  if (x$failure_rate > 0.1) {
    cat(sprintf("Note: %.0f%% of bootstrap replicates failed (n_success=%d/%d) - ",
                100*x$failure_rate, x$n_success, x$n_success + x$n_failed))
    cat("interpret with caution; see $failure_rate for detail.\n")
  }
  cat("(Full object includes $boot_theta, $boot_point, $point_estimate, etc. - see summary() for more.)\n")
  invisible(x)
}

#' @export
summary.angle_boot <- function(object, ...) {
  cat("=== Single-surface angle bootstrap summary ===\n")
  print(object)
  cat(sprintf("\nMethod: %s | Resample strategy: %s | Hull level: %s\n",
              object$method, object$resample_strategy, object$hull_level))
  cat(sprintf("Representative point: (%.2f, %.2f)\n", object$point_estimate$x, object$point_estimate$y))
  cat(sprintf("Bootstrap: %d successful / %d failed (failure rate %.1f%%)\n",
              object$n_success, object$n_failed, 100*object$failure_rate))
  if (object$n_success >= 10) {
    cat("Bootstrap theta distribution:\n")
    print(summary(object$boot_theta))
  }
  invisible(object)
}

#' @export
print.nutrigon_angle_comparison <- function(x, ...) {
  pe <- x$point_estimate
  ci <- x$ci_percentile_unsigned
  cat(sprintf("Angle 1: %.2f deg | Angle 2: %.2f deg\n", pe$theta1, pe$theta2))
  cat(sprintf("Angle difference (unsigned): %.2f degrees\n", pe$unsigned_diff))
  if (!is.na(ci$lower)) {
    cat(sprintf("%.0f%% CI: [%.2f, %.2f] degrees (width %.2f)\n",
                100*x$conf_level, ci$lower, ci$upper, ci$upper - ci$lower))
  } else {
    cat("CI: not available (too few successful bootstrap replicates)\n")
  }
  direction <- if (pe$signed_diff > 0) "surface 1 has the larger angle" else "surface 2 has the larger angle"
  cat(sprintf("Direction: %s (signed difference: %.2f deg)\n", direction, pe$signed_diff))
  if (x$diagnostics$failure_rate > 0.1) {
    cat(sprintf("Note: %.0f%% of bootstrap replicates failed (n_success=%d) - ",
                100*x$diagnostics$failure_rate, x$diagnostics$n_success))
    cat("interpret with caution; see $diagnostics for detail.\n")
  }
  cat("(Full object includes $ci_percentile_signed, $boot_diff, $diagnostics, etc. - see summary() for more.\n")
  cat(" Consider also assess_ci_reliability() - see nutrigonometry_CI_RELIABILITY.R - for a\n")
  cat(" diagnostic check of whether this CI's configuration resembles validated cases.)\n")
  invisible(x)
}

#' @export
summary.nutrigon_angle_comparison <- function(object, ...) {
  cat("=== Two-surface angle comparison summary ===\n")
  print(object)
  pe <- object$point_estimate
  cat(sprintf("\nSurface 1 optimum (x,y): (%.2f, %.2f)\n", pe$point1["x"], pe$point1["y"]))
  cat(sprintf("Surface 2 optimum (x,y): (%.2f, %.2f)\n", pe$point2["x"], pe$point2["y"]))
  cat(sprintf("Signed difference 95%% CI: [%.2f, %.2f]\n",
              object$ci_percentile_signed$lower, object$ci_percentile_signed$upper))
  cat(sprintf("Bootstrap: %d successful replicates (failure rate %.1f%%)\n",
              object$diagnostics$n_success, 100*object$diagnostics$failure_rate))
  if (length(object$boot_diff) >= 10) {
    cat("Bootstrap (signed) difference distribution:\n")
    print(summary(object$boot_diff))
  }
  invisible(object)
}

# ============================================================================
# 12. SHARED SIMULATION PRIMITIVES (used by Coverage, Convergence,
#     Prevalence, and CI-Reliability studies - consolidated here so all
#     four scripts call IDENTICAL logic instead of near-duplicate copies)
# ============================================================================
# All functions in this section take their settings as EXPLICIT
# arguments (no hidden dependence on global variables defined in a
# calling script) so they behave identically regardless of which study
# script calls them.

#' Simulate one trait's response values at given achieved intake (x,y),
#' with optional model misspecification (asymmetric cubic perturbation).
#' @param misspecified  if TRUE, adds -cubic_strength*(x-peak_x)^3
simulate_trait <- function(x, y, true_peak, wX, wY, response_noise_sd,
                            misspecified = FALSE, cubic_strength = 0.00004) {
  z <- -(x - true_peak["x"])^2/wX - (y - true_peak["y"])^2/wY
  if (misspecified) z <- z - cubic_strength * (x - true_peak["x"])^3
  z + rnorm(length(x), 0, response_noise_sd)
}

#' Simulate ONE full two-surface paired trial and check 95% CI coverage
#' against a known true angular separation. This is the single shared
#' primitive behind the Coverage study, the Prevalence study's Stage 1/
#' expensive check, and (in point-estimate-only mode) reusable for
#' Convergence.
#'
#' @param nominal        a build_rail_design() data.frame
#' @param true_peak1,true_peak2  c(x=...,y=...) true optima
#' @param wX,wY          curvature widths (SAME for both surfaces - pass
#'                        different values per surface by calling twice
#'                        if asymmetric curvature shapes are needed)
#' @param intake_sd,response_sd  noise settings
#' @param misspecified   passed to simulate_trait()
#' @param B,n_cloud_points,n_reps_cloud  bootstrap/estimation settings -
#'                        if B is NULL, NO bootstrap is run and only the
#'                        point estimate (theta_hat_rs) is returned (used
#'                        by the Convergence study, where no nested
#'                        bootstrap is needed)
#' @param seed           RNG seed
#'
#' @return if B is not NULL: c(covered, width, point_err) - coverage
#'         check, CI width, and signed point error, all NA on failure.
#'         if B is NULL: a single number, theta_hat_rs (point estimate
#'         only), NA on failure.
simulate_two_surface_trial <- function(nominal, true_peak1, true_peak2, wX, wY,
                                        intake_sd, response_sd, misspecified = FALSE,
                                        B = 100, n_cloud_points = 200, n_reps_cloud = 5,
                                        seed) {
  set.seed(seed)
  x <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, intake_sd), 0.1)
  y <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, intake_sd), 0.1)
  z1 <- simulate_trait(x, y, true_peak1, wX, wY, response_sd, misspecified)
  z2 <- simulate_trait(x, y, true_peak2, wX, wY, response_sd, misspecified)
  dat <- data.frame(nutrient_x = x, nutrient_y = y, trait_1 = z1, trait_2 = z2,
                     design_id = nominal$design_id)

  true_theta1 <- .theta_of(true_peak1["x"], true_peak1["y"])
  true_theta2 <- .theta_of(true_peak2["x"], true_peak2["y"])
  true_diff <- abs(true_theta1 - true_theta2)

  if (is.null(B)) {
    # POINT ESTIMATE ONLY (Convergence study mode) - no bootstrap
    res <- tryCatch({
      r1 <- estimate_optimum(dat, "nutrient_x", "nutrient_y", "trait_1", "design_id",
                              hull_level = "individual", peak = TRUE,
                              n_cloud_points = n_cloud_points, n_reps = n_reps_cloud)
      r2 <- estimate_optimum(dat, "nutrient_x", "nutrient_y", "trait_2", "design_id",
                              hull_level = "individual", peak = TRUE,
                              n_cloud_points = n_cloud_points, n_reps = n_reps_cloud)
      list(theta_rs = abs(.theta_of(r1$x, r1$y) - .theta_of(r2$x, r2$y)),
           used_fallback = isTRUE(r1$used_fallback) || isTRUE(r2$used_fallback))
    }, error = function(e) list(theta_rs = NA_real_, used_fallback = NA))
    return(list(theta_rs = res$theta_rs, dat = dat, used_fallback = res$used_fallback))
  }

  # COVERAGE-CHECK MODE - full bootstrap
  res <- tryCatch(
    compare_landscape_angles(
      dat, "nutrient_x", "nutrient_y", "trait_1",
      dat, "nutrient_x", "nutrient_y", "trait_2",
      design_id_col1 = "design_id", design_id_col2 = "design_id",
      paired = TRUE, B = B, n_cloud_points = n_cloud_points, n_reps_cloud = n_reps_cloud,
      seed = seed + 8e5
    ),
    error = function(e) NULL
  )
  if (is.null(res) || res$diagnostics$n_success < 10) {
    return(c(covered = NA, width = NA, point_err = NA))
  }
  # Use ci_percentile_unsigned (NOT ci_percentile) - see
  # compare_landscape_angles()'s own documentation for why the unsigned
  # field is required when comparing against an unsigned true difference.
  covered <- (true_diff >= res$ci_percentile_unsigned$lower) && (true_diff <= res$ci_percentile_unsigned$upper)
  c(covered = covered, width = res$ci_percentile_unsigned$upper - res$ci_percentile_unsigned$lower,
    point_err = res$point_estimate$unsigned_diff - true_diff)
}

#' Construct two true peaks at a target angular separation, for a given
#' rail design's angular support, either both interior or one interior/
#' one edge-adjacent.
#'
#' @param target_diff       desired true angular separation (degrees)
#' @param position_config   "both_interior" or "interior_and_edge"
#' @param rail_ratios       the rail ratios defining the angular support
#' @param hyp1,hyp2         total-intake (hypotenuse) for each peak
#' @return list(p1, p2) - each c(x=...,y=...)
construct_peaks <- function(target_diff, position_config, rail_ratios,
                             hyp1 = 145, hyp2 = 90) {
  theta_min <- atan(min(rail_ratios)) * 180/pi
  theta_max <- atan(max(rail_ratios)) * 180/pi
  margin <- 0.05 * (theta_max - theta_min)

  if (position_config == "both_interior") {
    mid <- (theta_min + theta_max) / 2
    theta1 <- min(mid + target_diff/2, theta_max - margin)
    theta2 <- max(mid - target_diff/2, theta_min + margin)
    p1 <- point_at_angle(theta1, hyp1); p2 <- point_at_angle(theta2, hyp2)
  } else if (position_config == "interior_and_edge") {
    theta_edge <- theta_min + margin
    theta_interior <- min(theta_edge + target_diff, theta_max - margin)
    p1 <- point_at_angle(theta_interior, hyp1)
    p2 <- point_at_angle(theta_edge, hyp2)
  } else {
    stop("position_config must be 'both_interior' or 'interior_and_edge'.")
  }

  th1_check <- .theta_of(p1["x"], p1["y"]); th2_check <- .theta_of(p2["x"], p2["y"])
  stopifnot(
    "peak1 angle outside rail fan range" = th1_check >= theta_min - 1e-6 && th1_check <= theta_max + 1e-6,
    "peak2 angle outside rail fan range" = th2_check >= theta_min - 1e-6 && th2_check <= theta_max + 1e-6
  )
  list(p1 = p1, p2 = p2)
}


# ============================================================================
# 13. PREVALENCE-STUDY PRIMITIVES (random configuration sampling +
#     cheap/expensive risk classification)
# ============================================================================

#' UNIFORM elongation sampler - "null model", no assumption about how
#' asymmetric real surfaces tend to be.
sample_elongation_uniform <- function() runif(1, 1, 50)

#' CONCENTRATED elongation sampler - most mass near 1 (mild asymmetry),
#' median ~3.31, extreme elongation rare.
sample_elongation_concentrated <- function() 1 + rexp(1, rate = 0.3)

#' Draw ONE random two-surface configuration: angles uniform across the
#' given angular support, elongation from the given sampler, axis of
#' elongation random per surface.
#' @param theta_min,theta_max  angular support (degrees) - depends on
#'                              rail_ratios, pass explicitly
draw_random_configuration <- function(elongation_sampler, theta_min, theta_max,
                                       base_hyp1 = 145, base_hyp2 = 90, base_width = 50) {
  theta1 <- runif(1, theta_min, theta_max)
  theta2 <- runif(1, theta_min, theta_max)
  elong1 <- elongation_sampler(); elong2 <- elongation_sampler()
  orient1 <- sample(c(TRUE, FALSE), 1); orient2 <- sample(c(TRUE, FALSE), 1)
  wX1 <- if (orient1) base_width else base_width * elong1
  wY1 <- if (orient1) base_width * elong1 else base_width
  wX2 <- if (orient2) base_width else base_width * elong2
  wY2 <- if (orient2) base_width * elong2 else base_width
  list(peak1 = point_at_angle(theta1, base_hyp1), peak2 = point_at_angle(theta2, base_hyp2),
       elong1 = elong1, elong2 = elong2, wX1 = wX1, wY1 = wY1, wX2 = wX2, wY2 = wY2,
       theta1 = theta1, theta2 = theta2)
}

#' Cheap, transparent risk classifier: thresholds on the three validated
#' risk factors (see compute_risk_factors()).
classify_risky_cheap <- function(max_elongation, min_edge_distance, angle_diff,
                                  elong_threshold, edge_dist_threshold, angle_diff_threshold) {
  (max_elongation > elong_threshold) &
    (min_edge_distance < edge_dist_threshold) &
    (angle_diff > angle_diff_threshold)
}

#' Run the expensive ground-truth coverage check for ONE random
#' configuration (thin wrapper around simulate_two_surface_trial(),
#' averaged over n_sim repeated datasets).
run_expensive_coverage_check <- function(config, nominal, intake_sd, response_sd,
                                          n_sim, B_boot, seed) {
  covered <- vapply(seq_len(n_sim), function(s) {
    res <- simulate_two_surface_trial(
      nominal, config$peak1, config$peak2, config$wX1, config$wY1,
      intake_sd, response_sd, misspecified = FALSE,
      B = B_boot, n_cloud_points = 100, n_reps_cloud = 3, seed = seed * 1000 + s
    )
    if (length(res) == 1 || any(is.na(res))) NA else as.logical(res["covered"])
  }, logical(1))
  mean(covered, na.rm = TRUE)
}

#' Scale-up prevalence estimate: draw N random configurations, classify
#' each as risky/safe (cheap classifier by default), report proportion risky.
run_stage3_scaleup <- function(N, elongation_sampler, thresholds, theta_min, theta_max,
                                nominal = NULL, intake_sd = 8, response_sd = 2,
                                n_sim = 20, B_boot = 500, seed = 1,
                                use_expensive_check = FALSE) {
  set.seed(seed)
  rows <- vector("list", N)
  for (i in seq_len(N)) {
    cfg <- draw_random_configuration(elongation_sampler, theta_min, theta_max)
    rf <- compute_risk_factors(cfg$theta1, cfg$theta2, cfg$elong1, cfg$elong2,
                                rail_ratios = NULL, theta_min = theta_min, theta_max = theta_max)
    if (use_expensive_check) {
      coverage_true <- run_expensive_coverage_check(cfg, nominal, intake_sd, response_sd,
                                                      n_sim, B_boot, seed = seed*1e5 + i)
      risky <- coverage_true < 0.85
    } else {
      risky <- classify_risky_cheap(rf$max_elongation, rf$min_edge_distance, rf$angle_diff,
                                     thresholds["elong"], thresholds["edge_dist"], thresholds["angle_diff"])
      coverage_true <- NA
    }
    rows[[i]] <- data.frame(config_id = i, max_elongation = rf$max_elongation,
                             min_edge_distance = rf$min_edge_distance, angle_diff = rf$angle_diff,
                             risky = risky, coverage_expensive = coverage_true,
                             theta1 = cfg$theta1, theta2 = cfg$theta2,
                             wX1 = cfg$wX1, wY1 = cfg$wY1, wX2 = cfg$wX2, wY2 = cfg$wY2)
  }
  configs_df <- do.call(rbind, rows)
  list(configs_df = configs_df, prevalence = mean(configs_df$risky),
       n_risky = sum(configs_df$risky), n_total = N)
}
