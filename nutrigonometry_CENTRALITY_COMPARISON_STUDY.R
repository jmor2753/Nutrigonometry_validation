# ============================================================================
# nutrigonometry_CENTRALITY_COMPARISON_STUDY.R
#
# Direct, head-to-head comparison of the five candidate centrality
# measures (max, weighted_mean, circular_mean, trimmed_mean, centroid)
# used to summarise a constrained top-quantile region to a single
# representative point. ALL functions used here are sourced from
# nutrigonometry_FUNCTIONS.R - this script contains ONLY the
# comparison design, the simulation loop, and plotting code.
#
# WHY THE MONTE CARLO BRANCH IS FORCED (not the hybrid estimator's
# default closed-form-first behaviour): the hybrid estimator
# (estimate_optimum(), used everywhere else in this package) bypasses
# centrality entirely whenever the closed-form stationary point already
# falls inside the design hull with the correct curvature sign - which
# is the case for the large majority of replicates (see the Convergence
# study). Centrality measures only matter for the CONSTRAINED branch
# (a region extracted via Monte Carlo candidate sampling). To compare
# the five measures at all, every replicate in this script calls
# fit_and_extract_region() DIRECTLY (bypassing estimate_optimum()'s
# hybrid logic), forcing the Monte Carlo region-search unconditionally,
# regardless of whether the closed-form point would have been valid.
# This is the opposite default from the rest of the package and is
# deliberate: this script's entire purpose is to characterise the
# constrained branch, which is otherwise rarely exercised.
#
# EFFICIENCY NOTE: a single fit_and_extract_region() call produces ONE
# region; ALL FIVE centrality measures are then computed from that SAME
# region via five representative_point() calls. This means the five
# measures are compared on IDENTICAL underlying region draws within a
# replicate - a clean comparison of the summary statistic alone, not
# confounded by re-sampling the region differently per method.
#
# THREE COMPLEMENTARY ANALYSES:
#   1. COVERAGE: bootstrap 95% CI coverage and bias, per method, crossed
#      with position (interior vs edge-adjacent) and curvature (symmetric
#      vs elongated), at a fixed, realistic sample size.
#   2. CONVERGENCE: bias and variance as a function of sample size N,
#      per method - does each method's bias shrink to zero, or converge
#      to a non-zero asymptote? Point estimates only (no nested
#      bootstrap), following the same logic as the package's main
#      Convergence study.
#   3. CI RELIABILITY: bootstrap CI width and width-stability (the
#      coefficient of variation of CI width across replicates) per
#      method - a method whose CI width itself varies wildly between
#      otherwise-identical datasets is a less trustworthy basis for
#      inference even when its average coverage looks acceptable.
#
# ESTIMATED RUNTIME: directly timed - a reduced-R slice (R_COVERAGE=5,
# R_CONVERGENCE=5) at full PUBLICATION_MODE B_BOOT/N_CLOUD settings took
# 54 seconds; scaling to the full R_COVERAGE=150/R_CONVERGENCE=300
# extrapolates to approximately 30-35 minutes for the complete run.
#
# Nothing in this script saves a file automatically.
# ============================================================================

# ---- Paths (edit REPO_DIR only if you move the folder) ----------------------
REPO_DIR <- getwd()   # run from the Supplementary Code 1 folder (setwd() to it first)
DATA_DIR <- file.path(REPO_DIR, "data")      # input CSVs
OUT_DIR  <- file.path(REPO_DIR, "outputs")   # all tables/figures written here
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
source(file.path(REPO_DIR, "nutrigonometry_FUNCTIONS.R"))
library(ggplot2)

PUBLICATION_MODE <- TRUE

METHODS <- c("max", "weighted_mean", "circular_mean", "trimmed_mean", "centroid")
RAIL_RATIOS <- build_rail_ratios(5)
THETA_MIN <- atan(min(RAIL_RATIOS)) * 180/pi
THETA_MAX <- atan(max(RAIL_RATIOS)) * 180/pi
INTAKE_SD <- 8
RESPONSE_SD <- 2
TARGET_DIFF <- 35

CURVATURE_SHAPES <- list(symmetric = c(wX = 50, wY = 50), elongated = c(wX = 15, wY = 300))
POSITION_CONFIGS <- c("both_interior", "interior_and_edge")

if (PUBLICATION_MODE) {
  R_COVERAGE <- 150
  B_BOOT <- 150
  R_CONVERGENCE <- 300
  N_CLOUD_FORCED <- 150
  N_REPS_FORCED <- 5
} else {
  R_COVERAGE <- 15
  B_BOOT <- 40
  R_CONVERGENCE <- 20
  N_CLOUD_FORCED <- 100
  N_REPS_FORCED <- 3
  cat("*** SANITY-CHECK MODE (PUBLICATION_MODE = FALSE) - NOT publication-grade ***\n\n")
}

N_LEVELS_CONVERGENCE <- c(3, 8, 25, 60, 130)   # N = 15,40,125,300,650
cat(sprintf("Rail-fan angular range: [%.2f, %.2f] degrees\n\n", THETA_MIN, THETA_MAX))


# ============================================================================
# SHARED CORE FUNCTION: one forced-MC replicate, ALL FIVE methods at once
# ============================================================================

#' Simulate ONE two-surface dataset and compute theta_hat_rs under EVERY
#' centrality method, from the SAME forced-Monte-Carlo region pair.
#' @return named numeric vector, one element per method in METHODS, or
#'         all-NA on failure
one_rep_all_methods <- function(nominal, peak1, peak2, wX, wY, n_cloud_points, n_reps, seed) {
  set.seed(seed)
  x <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, INTAKE_SD), 0.1)
  y <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, INTAKE_SD), 0.1)
  z1 <- simulate_trait(x, y, peak1, wX, wY, RESPONSE_SD)
  z2 <- simulate_trait(x, y, peak2, wX, wY, RESPONSE_SD)
  dat <- data.frame(nutrient_x = x, nutrient_y = y, trait_1 = z1, trait_2 = z2, design_id = nominal$design_id)

  out <- setNames(rep(NA_real_, length(METHODS)), METHODS)
  fit1 <- tryCatch(fit_and_extract_region(dat, "nutrient_x", "nutrient_y", "trait_1", design_id_col = "design_id",
            hull_level = "individual", peak = TRUE, n_cloud_points = n_cloud_points, n_reps = n_reps),
            error = function(e) NULL)
  fit2 <- tryCatch(fit_and_extract_region(dat, "nutrient_x", "nutrient_y", "trait_2", design_id_col = "design_id",
            hull_level = "individual", peak = TRUE, n_cloud_points = n_cloud_points, n_reps = n_reps),
            error = function(e) NULL)
  if (is.null(fit1) || is.null(fit2)) return(out)

  for (m in METHODS) {
    rp1 <- tryCatch(representative_point(fit1$region, "nutrient_x", "nutrient_y", TRUE, m), error = function(e) NULL)
    rp2 <- tryCatch(representative_point(fit2$region, "nutrient_x", "nutrient_y", TRUE, m), error = function(e) NULL)
    if (!is.null(rp1) && !is.null(rp2)) {
      out[m] <- abs(.theta_of(rp1["x"], rp1["y"]) - .theta_of(rp2["x"], rp2["y"]))
    }
  }
  out
}


# ============================================================================
# ANALYSIS 1: COVERAGE - bootstrap CI per method, crossed with
# position x curvature, at a fixed sample size (n_levels = 5, N = 25)
# ============================================================================

cat("################ ANALYSIS 1: COVERAGE ################\n\n")

N_LEVELS_COVERAGE <- 5
nominal_cov <- build_rail_design(RAIL_RATIOS, N_LEVELS_COVERAGE, max_total = 200)

coverage_results <- list()
cell_id <- 0
total_cov_cells <- length(POSITION_CONFIGS) * length(CURVATURE_SHAPES)

for (pos_name in POSITION_CONFIGS) {
  peaks <- construct_peaks(TARGET_DIFF, pos_name, RAIL_RATIOS)
  true_diff <- abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) - .theta_of(peaks$p2["x"], peaks$p2["y"]))

  for (curv_name in names(CURVATURE_SHAPES)) {
    curv <- CURVATURE_SHAPES[[curv_name]]
    cell_id <- cell_id + 1
    cat(sprintf("[%d/%d] position=%s curvature=%s (true_diff=%.2f)\n",
                cell_id, total_cov_cells, pos_name, curv_name, true_diff))

    for (r in seq_len(R_COVERAGE)) {
      boot_vals <- matrix(NA_real_, nrow = B_BOOT, ncol = length(METHODS),
                           dimnames = list(NULL, METHODS))
      base_seed <- cell_id * 1e6 + r * 1e3
      set.seed(base_seed)
      x0 <- pmax(nominal_cov$nominal_x + rnorm(nrow(nominal_cov), 0, INTAKE_SD), 0.1)
      y0 <- pmax(nominal_cov$nominal_y + rnorm(nrow(nominal_cov), 0, INTAKE_SD), 0.1)
      z10 <- simulate_trait(x0, y0, peaks$p1, curv["wX"], curv["wY"], RESPONSE_SD)
      z20 <- simulate_trait(x0, y0, peaks$p2, curv["wX"], curv["wY"], RESPONSE_SD)
      dat0 <- data.frame(nutrient_x = x0, nutrient_y = y0, trait_1 = z10, trait_2 = z20,
                          design_id = nominal_cov$design_id)
      n0 <- nrow(dat0)

      for (b in seq_len(B_BOOT)) {
        idx <- sample.int(n0, n0, replace = TRUE)
        dat_b <- dat0[idx, , drop = FALSE]
        fit1_b <- tryCatch(fit_and_extract_region(dat_b, "nutrient_x", "nutrient_y", "trait_1", design_id_col = "design_id",
                    hull_level = "individual", peak = TRUE, n_cloud_points = N_CLOUD_FORCED, n_reps = N_REPS_FORCED),
                    error = function(e) NULL)
        fit2_b <- tryCatch(fit_and_extract_region(dat_b, "nutrient_x", "nutrient_y", "trait_2", design_id_col = "design_id",
                    hull_level = "individual", peak = TRUE, n_cloud_points = N_CLOUD_FORCED, n_reps = N_REPS_FORCED),
                    error = function(e) NULL)
        if (is.null(fit1_b) || is.null(fit2_b)) next
        for (m in METHODS) {
          rp1 <- tryCatch(representative_point(fit1_b$region, "nutrient_x", "nutrient_y", TRUE, m), error = function(e) NULL)
          rp2 <- tryCatch(representative_point(fit2_b$region, "nutrient_x", "nutrient_y", TRUE, m), error = function(e) NULL)
          if (!is.null(rp1) && !is.null(rp2)) {
            boot_vals[b, m] <- abs(.theta_of(rp1["x"], rp1["y"]) - .theta_of(rp2["x"], rp2["y"]))
          }
        }
      }

      point_est <- one_rep_all_methods(nominal_cov, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
                                        N_CLOUD_FORCED, N_REPS_FORCED, seed = base_seed + 999)

      for (m in METHODS) {
        ok <- !is.na(boot_vals[, m])
        if (sum(ok) < 10) next
        ci <- quantile(boot_vals[ok, m], c(0.025, 0.975), names = FALSE)
        covered <- true_diff >= ci[1] && true_diff <= ci[2]
        coverage_results[[length(coverage_results) + 1]] <- data.frame(
          position = pos_name, curvature = curv_name, method = m, rep = r,
          point_err = point_est[m] - true_diff, ci_lower = ci[1], ci_upper = ci[2],
          ci_width = ci[2] - ci[1], covered = covered
        )
      }
    }
  }
}
coverage_df <- do.call(rbind, coverage_results)

cat("\n=== Coverage summary, by method x position x curvature ===\n")
cov_summary <- aggregate(cbind(covered, ci_width, point_err) ~ method + position + curvature,
                          data = coverage_df, FUN = mean)
cov_summary$bias <- cov_summary$point_err
cov_summary$point_err <- NULL
print(cov_summary[order(cov_summary$position, cov_summary$curvature, cov_summary$method), ], row.names = FALSE, digits = 3)

cov_width_sd <- aggregate(ci_width ~ method + position + curvature, data = coverage_df, FUN = sd)
names(cov_width_sd)[4] <- "ci_width_sd"
cov_summary <- merge(cov_summary, cov_width_sd)
cov_summary$ci_width_cv <- cov_summary$ci_width_sd / cov_summary$ci_width
cat("\n=== CI width stability (coefficient of variation) ===\n")
print(cov_summary[, c("method","position","curvature","ci_width","ci_width_cv")], row.names = FALSE, digits = 3)


# ============================================================================
# ANALYSIS 2: CONVERGENCE - bias/variance vs N, per method
# (point estimates only, no nested bootstrap)
# ============================================================================

cat("\n\n################ ANALYSIS 2: CONVERGENCE ################\n\n")

convergence_results <- list()
cell_id <- 0
total_conv_cells <- length(POSITION_CONFIGS) * length(CURVATURE_SHAPES) * length(N_LEVELS_CONVERGENCE)

for (pos_name in POSITION_CONFIGS) {
  peaks <- construct_peaks(TARGET_DIFF, pos_name, RAIL_RATIOS)
  true_diff <- abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) - .theta_of(peaks$p2["x"], peaks$p2["y"]))

  for (curv_name in names(CURVATURE_SHAPES)) {
    curv <- CURVATURE_SHAPES[[curv_name]]

    for (n_levels in N_LEVELS_CONVERGENCE) {
      cell_id <- cell_id + 1
      N <- n_levels * length(RAIL_RATIOS)
      nominal_n <- build_rail_design(RAIL_RATIOS, n_levels, max_total = 200)

      vals <- matrix(NA_real_, nrow = R_CONVERGENCE, ncol = length(METHODS), dimnames = list(NULL, METHODS))
      for (r in seq_len(R_CONVERGENCE)) {
        vals[r, ] <- one_rep_all_methods(nominal_n, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
                                          N_CLOUD_FORCED, N_REPS_FORCED, seed = cell_id * 1e5 + r)
      }

      for (m in METHODS) {
        errs <- vals[, m] - true_diff
        errs <- errs[!is.na(errs)]
        convergence_results[[length(convergence_results) + 1]] <- data.frame(
          position = pos_name, curvature = curv_name, method = m, n_levels = n_levels, N = N,
          n_valid = length(errs), bias = mean(errs), sd_err = sd(errs)
        )
      }
      cat(sprintf("[%2d/%2d] pos=%-18s curv=%-9s N=%4d done\n",
                  cell_id, total_conv_cells, pos_name, curv_name, N))
    }
  }
}
convergence_df <- do.call(rbind, convergence_results)

cat("\n=== Convergence: bias at largest N tested, per method (does bias -> 0?) ===\n")
largest_n <- max(convergence_df$N)
print(convergence_df[convergence_df$N == largest_n, c("position","curvature","method","N","bias","sd_err")],
      row.names = FALSE, digits = 4)


# ============================================================================
# COMBINED RESULTS TABLE AND SUMMARY
# ============================================================================

cat("\n\n=== FULL COVERAGE TABLE ===\n")
print(cov_summary, row.names = FALSE, digits = 3)
cat("\n\n=== FULL CONVERGENCE TABLE ===\n")
print(convergence_df, row.names = FALSE, digits = 4)

write.csv(coverage_df, file.path(OUT_DIR, "Centrality_Coverage_Full.csv"), row.names = FALSE)
write.csv(convergence_df, file.path(OUT_DIR, "Centrality_Convergence_Full.csv"), row.names = FALSE)


# ============================================================================
# GGPLOT2 VISUALIZATIONS
# ============================================================================

p_bias_by_method <- ggplot(cov_summary, aes(x = method, y = bias, fill = method)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  labs(title = "Point-estimate bias by centrality measure",
       subtitle = "Forced Monte Carlo branch; bias measured against the true angular separation",
       x = NULL, y = "Bias (degrees)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
# Display with: p_bias_by_method

p_coverage_by_method <- ggplot(cov_summary, aes(x = method, y = covered, fill = method)) +
  geom_col() +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "95% CI coverage by centrality measure",
       subtitle = "Dashed line = nominal 95%",
       x = NULL, y = "Empirical coverage") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
# Display with: p_coverage_by_method

p_ci_width <- ggplot(cov_summary, aes(x = method, y = ci_width, fill = method)) +
  geom_col() +
  facet_grid(curvature ~ position) +
  labs(title = "Mean 95% CI width by centrality measure",
       x = NULL, y = "Mean CI width (degrees)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
# Display with: p_ci_width

p_ci_width_cv <- ggplot(cov_summary, aes(x = method, y = ci_width_cv, fill = method)) +
  geom_col() +
  facet_grid(curvature ~ position) +
  labs(title = "CI width instability by centrality measure",
       subtitle = "Coefficient of variation of CI width across replicates - higher means a less consistently-trustworthy interval",
       x = NULL, y = "CV of CI width") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
# Display with: p_ci_width_cv

p_convergence_bias <- ggplot(convergence_df, aes(x = N, y = bias, colour = method)) +
  geom_point(size = 1.8) + geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ position) +
  scale_x_log10() +
  labs(title = "Bias vs. sample size, by centrality measure",
       subtitle = "A method whose bias does NOT approach zero is inconsistent, not just imprecise",
       x = "N (log scale)", y = "Bias (degrees)", colour = "Method") +
  theme_minimal(base_size = 12)
# Display with: p_convergence_bias

p_convergence_sd <- ggplot(convergence_df, aes(x = N, y = sd_err, colour = method)) +
  geom_point(size = 1.8) + geom_line() +
  facet_grid(curvature ~ position) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "SD of estimation error vs. sample size, by centrality measure",
       x = "N (log scale)", y = "SD (degrees, log scale)", colour = "Method") +
  theme_minimal(base_size = 12)
# Display with: p_convergence_sd


cat("\n\n================ CENTRALITY COMPARISON STUDY COMPLETE ================\n")
cat("Coverage results: coverage_df, cov_summary\n")
cat("Convergence results: convergence_df\n")
cat("Plots: p_bias_by_method, p_coverage_by_method, p_ci_width, p_ci_width_cv,\n")
cat("       p_convergence_bias, p_convergence_sd\n")
if (!PUBLICATION_MODE) {
  cat("\n*** REMINDER: SANITY-CHECK run only. Set PUBLICATION_MODE <- TRUE for the real run.\n")
}
