# ============================================================================
# nutrigonometry_EDGE_EDGE_STUDY.R
#
# Standalone supplementary comparison adding a THIRD position condition,
# edge_edge (both optima near opposite extremes of the rail fan's angular
# support), alongside the two position conditions already used in the
# main Coverage and Convergence studies (both_interior, interior_and_edge).
# ALL functions used here are sourced from nutrigonometry_FUNCTIONS.R.
#
# WHY THIS IS A STANDALONE SCRIPT, NOT A THIRD LEVEL ADDED TO THE MAIN
# position x magnitude factorial design: edge_edge is only geometrically
# meaningful at LARGE separations. The rail fan's angular support spans
# theta_min=5.71 to theta_max=84.29 deg (a 78.6 deg range, minus a 5%
# safety margin on each side, leaving ~70.7 deg available). To place BOTH
# optima near opposite edges, their separation must be close to this full
# available span: at the main studies' "small"
# (12 deg) and "moderate" (35 deg) magnitudes, attempting opposite-edge
# placement either fails outright or silently degenerates into something
# close to interior_and_edge (one peak ends up well clear of either edge).
# Only at "large" (65 deg, the existing magnitude closest to the ~70.7 deg
# available span) does a genuine edge_edge configuration exist. This
# script therefore fixes magnitude at "large" throughout and varies
# position (3 levels) x every other factor already used in the main
# studies, rather than attempting to cross edge_edge with magnitude
# levels where it is not a coherent condition.
#
# edge_edge IS constructed slightly differently from the other two
# conditions: rather than achieving an EXACT target separation (as
# both_interior/interior_and_edge do via construct_peaks()), it pins
# both peaks to theta_min+margin and theta_max-margin directly, so its
# realised separation (70.72 deg) is fixed by the rail fan's geometry,
# not by the nominal "large" magnitude (65 deg) - confirmed to differ
# slightly (70.72 vs 65 deg) and reported as such throughout, not
# silently treated as identical.
#
# ALL OTHER FACTOR LEVELS MATCH THE MAIN STUDIES EXACTLY:
#   Coverage half:    curvature (symmetric/elongated), density (3/5
#                      levels), model correctness, rail count (3/5/7) -
#                      same R_SIMS/B_BOOT/N_CLOUD settings as the main
#                      Coverage study.
#   Convergence half: curvature, model correctness, the full 11-point
#                      N grid - same R_DATA/R_MC_CALIB/fallback settings
#                      as the main Convergence study.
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

LARGE_MAGNITUDE <- 65   # matches the main studies' "large" angle-difference level
CURVATURE_SHAPES <- list(symmetric = c(wX = 50, wY = 50), elongated = c(wX = 15, wY = 300))
MODEL_CORRECTNESS <- c(correctly_specified = FALSE, misspecified = TRUE)
INTAKE_SD <- 8
RESPONSE_SD <- 2

#' Construct peaks for any of the three position conditions, at a fixed
#' rail ratio set. both_interior/interior_and_edge delegate to the
#' shared construct_peaks(); edge_edge pins both peaks to opposite
#' extremes of the angular support directly (see header note on why its
#' realised separation is NOT forced to equal target_diff).
construct_peaks_three_way <- function(target_diff, position_config, rail_ratios,
                                      hyp1 = 145, hyp2 = 90) {
  if (position_config == "edge_edge") {
    theta_min <- atan(min(rail_ratios)) * 180/pi
    theta_max <- atan(max(rail_ratios)) * 180/pi
    margin <- 0.05 * (theta_max - theta_min)
    p1 <- point_at_angle(theta_min + margin, hyp1)
    p2 <- point_at_angle(theta_max - margin, hyp2)
    return(list(p1 = p1, p2 = p2))
  }
  construct_peaks(target_diff, position_config, rail_ratios, hyp1, hyp2)
}

POSITION_CONFIGS_3WAY <- c("both_interior", "interior_and_edge", "edge_edge")

if (PUBLICATION_MODE) {
  R_SIMS <- 200; B_BOOT <- 150; N_CLOUD <- 200; N_REPS_CLOUD <- 5
  R_DATA <- 200; R_MC_CALIB <- 50; N_CLOUD_POINTS_FALLBACK <- 2000; N_REPS_MC <- 30
} else {
  R_SIMS <- 15; B_BOOT <- 60; N_CLOUD <- 100; N_REPS_CLOUD <- 3
  R_DATA <- 15; R_MC_CALIB <- 8; N_CLOUD_POINTS_FALLBACK <- 800; N_REPS_MC <- 15
  cat("*** SANITY-CHECK MODE (PUBLICATION_MODE = FALSE) - NOT publication-grade ***\n\n")
}

DENSITY_LEVELS <- c(realistic_min = 3, adequate = 5)
RAIL_COUNTS <- c(sparse = 3, standard = 5, dense = 7)
N_LEVELS_CONVERGENCE <- c(3, 5, 8, 12, 18, 25, 40, 60, 90, 130, 200)


# ============================================================================
# SANITY CHECK: realised separations per position condition, per rail count
# ============================================================================

cat("=== Realised true angle differences, by position x rail count ===\n")
for (n_rails in RAIL_COUNTS) {
  rr <- build_rail_ratios(n_rails)
  for (pos in POSITION_CONFIGS_3WAY) {
    p <- construct_peaks_three_way(LARGE_MAGNITUDE, pos, rr)
    diff <- abs(.theta_of(p$p1["x"], p$p1["y"]) - .theta_of(p$p2["x"], p$p2["y"]))
    cat(sprintf("  rails=%d  position=%-18s  true_diff=%.2f deg\n", n_rails, pos, diff))
  }
}
cat("\n")


# ============================================================================
# PART A: COVERAGE (position x curvature x density x model x rail count)
# 3 x 2 x 2 x 2 x 3 = 72 cells
# ============================================================================

cat("################ PART A: COVERAGE (edge_edge vs. the other two positions) ################\n\n")

total_cov_cells <- length(POSITION_CONFIGS_3WAY) * length(CURVATURE_SHAPES) *
  length(DENSITY_LEVELS) * length(MODEL_CORRECTNESS) * length(RAIL_COUNTS)
cat(sprintf("Running %d cells, R=%d sims/cell, B=%d bootstrap reps/sim...\n\n",
            total_cov_cells, R_SIMS, B_BOOT))

cov_results <- list()
cell_id <- 0

for (rail_name in names(RAIL_COUNTS)) {
  n_rails <- RAIL_COUNTS[[rail_name]]
  rail_ratios <- build_rail_ratios(n_rails)
  
  for (pos_name in POSITION_CONFIGS_3WAY) {
    peaks <- construct_peaks_three_way(LARGE_MAGNITUDE, pos_name, rail_ratios)
    true_diff <- abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) - .theta_of(peaks$p2["x"], peaks$p2["y"]))
    
    for (curv_name in names(CURVATURE_SHAPES)) {
      curv <- CURVATURE_SHAPES[[curv_name]]
      for (density_name in names(DENSITY_LEVELS)) {
        n_levels <- DENSITY_LEVELS[[density_name]]
        nominal <- build_rail_design(rail_ratios, n_levels, max_total = 200)
        for (model_name in names(MODEL_CORRECTNESS)) {
          misspecified <- MODEL_CORRECTNESS[[model_name]]
          cell_id <- cell_id + 1
          
          res <- vapply(seq_len(R_SIMS), function(s)
            simulate_two_surface_trial(nominal, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
                                       INTAKE_SD, RESPONSE_SD, misspecified = misspecified,
                                       B = B_BOOT, n_cloud_points = N_CLOUD, n_reps_cloud = N_REPS_CLOUD,
                                       seed = cell_id * 1013 + s),
            FUN.VALUE = c(covered = NA_real_, width = NA_real_, point_err = NA_real_))
          
          n_valid <- sum(!is.na(res["covered", ]))
          coverage_est <- mean(res["covered", ], na.rm = TRUE)
          coverage_se <- if (n_valid > 0) sqrt(coverage_est*(1-coverage_est)/n_valid) else NA
          
          cov_results[[cell_id]] <- data.frame(
            n_rails = n_rails, rail_density = rail_name, position = pos_name,
            curvature = curv_name, density = density_name, model = model_name,
            true_diff = true_diff, coverage = coverage_est, coverage_se = coverage_se,
            mean_width = mean(res["width", ], na.rm = TRUE),
            mean_point_err = mean(res["point_err", ], na.rm = TRUE),
            rmse = sqrt(mean(res["point_err", ]^2, na.rm = TRUE)),
            n_valid = n_valid, n_sims = R_SIMS
          )
          
          cat(sprintf("[%2d/%d] rails=%d pos=%-18s curv=%-9s dens=%-9s model=%-20s coverage=%.2f (SE %.3f) width=%6.2f rmse=%.2f\n",
                      cell_id, total_cov_cells, n_rails, pos_name, curv_name, density_name, model_name,
                      coverage_est, coverage_se, mean(res["width", ], na.rm = TRUE),
                      sqrt(mean(res["point_err", ]^2, na.rm = TRUE))))
        }
      }
    }
  }
}
edge_edge_coverage_df <- do.call(rbind, cov_results)
edge_edge_coverage_df$bias <- edge_edge_coverage_df$mean_point_err

cat("\n=== Coverage summary by position (marginal mean across all other factors) ===\n")
print(aggregate(cbind(coverage, mean_width, bias) ~ position, data = edge_edge_coverage_df, FUN = mean),
      row.names = FALSE, digits = 3)

write.csv(edge_edge_coverage_df, file.path(OUT_DIR, "EdgeEdge_Coverage.csv"), row.names = FALSE)


# ============================================================================
# PART B: CONVERGENCE (position x curvature x model x N)
# 3 x 2 x 2 x 11 = 132 cells
# ============================================================================

cat("\n\n################ PART B: CONVERGENCE (edge_edge vs. the other two positions) ################\n\n")

RAIL_RATIOS_CONV <- build_rail_ratios(5)   # standard 5 rails, matching the main Convergence study
total_conv_cells <- length(POSITION_CONFIGS_3WAY) * length(CURVATURE_SHAPES) *
  length(MODEL_CORRECTNESS) * length(N_LEVELS_CONVERGENCE)
cat(sprintf("Running %d cells\n\n", total_conv_cells))

conv_results <- list()
cell_id <- 0

for (pos_name in POSITION_CONFIGS_3WAY) {
  peaks <- construct_peaks_three_way(LARGE_MAGNITUDE, pos_name, RAIL_RATIOS_CONV)
  true_diff <- abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) - .theta_of(peaks$p2["x"], peaks$p2["y"]))
  
  for (curv_name in names(CURVATURE_SHAPES)) {
    curv <- CURVATURE_SHAPES[[curv_name]]
    
    for (model_name in names(MODEL_CORRECTNESS)) {
      misspecified <- MODEL_CORRECTNESS[[model_name]]
      
      for (n_levels in N_LEVELS_CONVERGENCE) {
        cell_id <- cell_id + 1
        N <- n_levels * length(RAIL_RATIOS_CONV)
        nominal_n <- build_rail_design(RAIL_RATIOS_CONV, n_levels, max_total = 200)
        
        theta_rs_vals <- numeric(R_DATA)
        fallback_flags <- logical(R_DATA)
        fixed_dat_for_calib <- NULL
        for (r in seq_len(R_DATA)) {
          seed_r <- cell_id * 1e5 + r
          sim <- simulate_two_surface_trial(nominal_n, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
                                            INTAKE_SD, RESPONSE_SD, misspecified = misspecified,
                                            B = NULL, n_cloud_points = N_CLOUD_POINTS_FALLBACK,
                                            n_reps_cloud = N_REPS_MC, seed = seed_r)
          theta_rs_vals[r] <- sim$theta_rs
          fallback_flags[r] <- isTRUE(sim$used_fallback)
          if (r == 1) fixed_dat_for_calib <- sim$dat
        }
        fallback_rate <- mean(fallback_flags, na.rm = TRUE)
        
        errs <- theta_rs_vals - true_diff
        errs <- errs[!is.na(errs)]
        n_valid <- length(errs)
        bias <- mean(errs)
        sd_total <- sd(errs)
        
        mc_vals <- vapply(seq_len(R_MC_CALIB), function(m) {
          set.seed(cell_id * 9e5 + m)
          r1 <- estimate_optimum(fixed_dat_for_calib, "nutrient_x", "nutrient_y", "trait_1", "design_id",
                                 hull_level = "individual", peak = TRUE,
                                 n_cloud_points = N_CLOUD_POINTS_FALLBACK, n_reps = N_REPS_MC)
          r2 <- estimate_optimum(fixed_dat_for_calib, "nutrient_x", "nutrient_y", "trait_2", "design_id",
                                 hull_level = "individual", peak = TRUE,
                                 n_cloud_points = N_CLOUD_POINTS_FALLBACK, n_reps = N_REPS_MC)
          abs(.theta_of(r1$x, r1$y) - .theta_of(r2$x, r2$y))
        }, numeric(1))
        sd_mc <- sd(mc_vals, na.rm = TRUE)
        sd_data <- sqrt(max(sd_total^2 - sd_mc^2, 0))
        
        conv_results[[cell_id]] <- data.frame(
          position = pos_name, curvature = curv_name, model = model_name,
          n_levels = n_levels, N = N, n_valid = n_valid, true_diff = true_diff,
          fallback_rate = fallback_rate, bias = bias, sd_total = sd_total,
          sd_mc = sd_mc, sd_data = sd_data
        )
        
        cat(sprintf("[%3d/%d] pos=%-18s curv=%-9s model=%-20s N=%4d: fallback=%.2f bias=%7.4f sd_data=%6.4f\n",
                    cell_id, total_conv_cells, pos_name, curv_name, model_name, N, fallback_rate, bias, sd_data))
      }
    }
  }
}
edge_edge_convergence_df <- do.call(rbind, conv_results)

cat("\n=== Convergence: bias at largest N tested, by position ===\n")
largest_n <- max(edge_edge_convergence_df$N)
print(edge_edge_convergence_df[edge_edge_convergence_df$N == largest_n,
                               c("position","curvature","model","N","bias","sd_data","fallback_rate")],
      row.names = FALSE, digits = 4)


# ============================================================================
# RATE-OF-CONVERGENCE REGRESSION, BY POSITION (3-way comparison)
# ============================================================================

cat("\n\n=== Rate-of-convergence regression, by position x curvature x model ===\n")
rate_results <- list()
for (pos_name in POSITION_CONFIGS_3WAY) {
  for (curv_name in names(CURVATURE_SHAPES)) {
    for (model_name in names(MODEL_CORRECTNESS)) {
      sub <- edge_edge_convergence_df[edge_edge_convergence_df$position == pos_name &
                                        edge_edge_convergence_df$curvature == curv_name &
                                        edge_edge_convergence_df$model == model_name, ]
      sub <- sub[sub$sd_data > 0, ]
      if (nrow(sub) < 3) next
      m <- lm(log(sd_data) ~ log(N), data = sub)
      slope <- coef(m)[2]; ci <- confint(m)[2, ]; r2 <- summary(m)$r.squared
      rate_results[[length(rate_results) + 1]] <- data.frame(
        position = pos_name, curvature = curv_name, model = model_name,
        exponent = slope, ci_lower = ci[1], ci_upper = ci[2], r_squared = r2, n_points = nrow(sub)
      )
    }
  }
}
edge_edge_rate_df <- do.call(rbind, rate_results)
print(edge_edge_rate_df, row.names = FALSE, digits = 4)

write.csv(edge_edge_convergence_df, file.path(OUT_DIR, "EdgeEdge_Convergence.csv"), row.names = FALSE)


# ============================================================================
# GGPLOT2 VISUALIZATIONS
# ============================================================================

p_coverage_3way <- ggplot(edge_edge_coverage_df, aes(x = factor(n_rails), y = coverage, colour = position, group = position)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = position)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ model) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Coverage by position, including edge_edge",
       subtitle = "Large magnitude only - the only condition where edge_edge is geometrically meaningful",
       x = "Number of rails", y = "Empirical coverage", colour = "Position") +
  theme_minimal(base_size = 11)
# Display with: p_coverage_3way

p_width_3way <- ggplot(edge_edge_coverage_df, aes(x = factor(n_rails), y = mean_width, colour = position, group = position)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = position)) +
  facet_grid(curvature ~ model) +
  labs(title = "Mean CI width by position, including edge_edge",
       x = "Number of rails", y = "Mean CI width (degrees)", colour = "Position") +
  theme_minimal(base_size = 11)
# Display with: p_width_3way

p_convergence_bias_3way <- ggplot(edge_edge_convergence_df, aes(x = N, y = bias, colour = position)) +
  geom_point(size = 1.6) + geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(curvature ~ model) +
  scale_x_log10() +
  labs(title = "Bias vs. sample size, by position, including edge_edge",
       x = "N (log scale)", y = "Bias (degrees)", colour = "Position") +
  theme_minimal(base_size = 11)
# Display with: p_convergence_bias_3way

p_convergence_sd_3way <- ggplot(edge_edge_convergence_df, aes(x = N, y = sd_data, colour = position)) +
  geom_point(size = 1.6) + geom_line() +
  facet_grid(curvature ~ model) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "SD (MC-corrected) vs. sample size, by position, including edge_edge",
       x = "N (log scale)", y = "SD, log scale", colour = "Position") +
  theme_minimal(base_size = 11)
# Display with: p_convergence_sd_3way


cat("\n\n================ EDGE_EDGE STUDY COMPLETE ================\n")
cat("Coverage results: edge_edge_coverage_df\n")
cat("Convergence results: edge_edge_convergence_df\n")
cat("Rate regression: edge_edge_rate_df\n")
cat("Plots: p_coverage_3way, p_width_3way, p_convergence_bias_3way, p_convergence_sd_3way\n")
if (!PUBLICATION_MODE) {
  cat("\n*** REMINDER: SANITY-CHECK run only. Set PUBLICATION_MODE <- TRUE for the real run.\n")
}