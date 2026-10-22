# ============================================================================
# nutrigonometry_TWOSURFACE_COVERAGE_STUDY.R
#
# Fully-factorial Monte Carlo coverage study for the two-surface angular
# separation estimator theta_hat_rs. ALL functions used here are sourced
# from nutrigonometry_FUNCTIONS.R - this script contains ONLY
# the factorial design, the simulation loop, and plotting code.
#
# FACTORS (6, fully crossed):
#   1. Angle-difference magnitude: small (12), moderate (35), large (65) deg
#   2. Curvature shape: symmetric (|a/b|=1) or elongated (|a/b|=20)
#   3. Position: both_interior or interior_and_edge
#   4. Design density: n_levels = 3 or 5 intake levels per rail
#   5. Model correctness: correctly-specified or misspecified (cubic term)
#   6. Rail count: 3, 5, or 7 rails, log-spaced between the SAME fixed
#      ratio extremes (0.1, 10) - so angular support [theta_min,theta_max]
#      is IDENTICAL across this factor, isolating rail-density effects
#      from angular-range effects. Added because the package's hybrid
#      closed-form-first estimator (estimate_optimum()) makes this factor
#      cheap to test, which it was not under the old, always-Monte-Carlo
#      approach.
#
# 3 x 2 x 2 x 2 x 2 x 3 = 144 cells.
#
# PARAMETERS:
#   PUBLICATION_MODE = TRUE:  R=200 sims/cell, B=150 bootstrap reps/sim.
#     Directly timed at ~0.8s/sim regardless of cell -> 144 x 200 x 0.8s
#     ~= 6.4 hours. Run on a machine you can leave alone.
#   PUBLICATION_MODE = FALSE: R=15, B=60 - fast sanity check only (a few
#     minutes), NOT publication-grade (coverage SE ~13%).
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

if (PUBLICATION_MODE) {
  R_SIMS <- 200
  B_BOOT <- 150
  N_CLOUD <- 200
  N_REPS_CLOUD <- 5
} else {
  R_SIMS <- 15
  B_BOOT <- 60
  N_CLOUD <- 100
  N_REPS_CLOUD <- 3
  cat("*** SANITY-CHECK MODE (PUBLICATION_MODE = FALSE) - NOT publication-grade ***\n\n")
}

INTAKE_SD <- 8
RESPONSE_SD <- 2

ANGLE_MAGNITUDES <- c(small = 12, moderate = 35, large = 65)
CURVATURE_SHAPES <- list(symmetric = c(wX = 50, wY = 50), elongated = c(wX = 15, wY = 300))
POSITION_CONFIGS <- c("both_interior", "interior_and_edge")
DENSITY_LEVELS <- c(realistic_min = 3, adequate = 5)
MODEL_CORRECTNESS <- c(correctly_specified = FALSE, misspecified = TRUE)
RAIL_COUNTS <- c(sparse = 3, standard = 5, dense = 7)


# ============================================================================
# RUN THE FULL GRID
# ============================================================================

total_cells <- length(ANGLE_MAGNITUDES) * length(CURVATURE_SHAPES) * length(POSITION_CONFIGS) *
               length(DENSITY_LEVELS) * length(MODEL_CORRECTNESS) * length(RAIL_COUNTS)
cat(sprintf("Running %d-cell grid, R=%d sims/cell, B=%d bootstrap reps/sim...\n\n",
            total_cells, R_SIMS, B_BOOT))

results_list <- list()
cell_counter <- 0

for (rail_name in names(RAIL_COUNTS)) {
  n_rails <- RAIL_COUNTS[[rail_name]]
  rail_ratios <- build_rail_ratios(n_rails)

  for (mag_name in names(ANGLE_MAGNITUDES)) {
    target_diff <- ANGLE_MAGNITUDES[[mag_name]]
    for (curv_name in names(CURVATURE_SHAPES)) {
      curv <- CURVATURE_SHAPES[[curv_name]]
      for (pos_name in POSITION_CONFIGS) {
        peaks <- construct_peaks(target_diff, pos_name, rail_ratios)
        for (density_name in names(DENSITY_LEVELS)) {
          n_levels <- DENSITY_LEVELS[[density_name]]
          nominal <- build_rail_design(rail_ratios, n_levels, max_total = 200)
          for (model_name in names(MODEL_CORRECTNESS)) {
            misspecified <- MODEL_CORRECTNESS[[model_name]]
            cell_counter <- cell_counter + 1

            res <- vapply(seq_len(R_SIMS), function(s)
              simulate_two_surface_trial(nominal, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
                                          INTAKE_SD, RESPONSE_SD, misspecified = misspecified,
                                          B = B_BOOT, n_cloud_points = N_CLOUD, n_reps_cloud = N_REPS_CLOUD,
                                          seed = cell_counter * 1009 + s),
              FUN.VALUE = c(covered = NA_real_, width = NA_real_, point_err = NA_real_))

            n_valid <- sum(!is.na(res["covered", ]))
            coverage_est <- mean(res["covered", ], na.rm = TRUE)
            coverage_se <- if (n_valid > 0) sqrt(coverage_est*(1-coverage_est)/n_valid) else NA

            results_list[[cell_counter]] <- data.frame(
              n_rails = n_rails, rail_density = rail_name,
              magnitude = mag_name, curvature = curv_name, position = pos_name,
              density = density_name, model = model_name,
              true_diff = abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) - .theta_of(peaks$p2["x"], peaks$p2["y"])),
              coverage = coverage_est, coverage_se = coverage_se,
              mean_width = mean(res["width", ], na.rm = TRUE),
              mean_point_err = mean(res["point_err", ], na.rm = TRUE),
              rmse = sqrt(mean(res["point_err", ]^2, na.rm = TRUE)),
              n_valid = n_valid, n_sims = R_SIMS
            )

            cat(sprintf("[%3d/%d] rails=%d mag=%-8s curv=%-9s pos=%-18s dens=%-9s model=%-20s coverage=%.2f (SE %.3f) width=%6.2f rmse=%.2f\n",
                        cell_counter, total_cells, n_rails, mag_name, curv_name, pos_name, density_name, model_name,
                        coverage_est, coverage_se, mean(res["width", ], na.rm = TRUE),
                        sqrt(mean(res["point_err", ]^2, na.rm = TRUE))))
          }
        }
      }
    }
  }
}

coverage_study_df <- do.call(rbind, results_list)


# ============================================================================
# BIAS / VARIANCE DECOMPOSITION OF RMSE
# ============================================================================

coverage_study_df$bias <- coverage_study_df$mean_point_err
coverage_study_df$variance <- pmax(coverage_study_df$rmse^2 - coverage_study_df$bias^2, 0)
coverage_study_df$sd_err <- sqrt(coverage_study_df$variance)
coverage_study_df$bias_fraction_of_mse <- ifelse(
  coverage_study_df$rmse > 0, coverage_study_df$bias^2 / coverage_study_df$rmse^2, NA
)

cat("\n\n=== OVERALL SUMMARY ===\n")
cat(sprintf("Cells with coverage < 0.90: %d / %d\n", sum(coverage_study_df$coverage < 0.90, na.rm = TRUE), nrow(coverage_study_df)))
cat(sprintf("Mean coverage across all cells: %.3f\n", mean(coverage_study_df$coverage, na.rm = TRUE)))

cat("\nCoverage by factor (marginal means):\n")
for (fac in c("n_rails", "magnitude", "curvature", "position", "density", "model")) {
  agg <- aggregate(coverage ~ get(fac), data = coverage_study_df, FUN = mean)
  names(agg) <- c(fac, "mean_coverage")
  cat(sprintf("  %s:\n", fac)); print(agg, row.names = FALSE)
}

write.csv(coverage_study_df, file.path(OUT_DIR, "Coverage_Full_Publication.csv"), row.names = FALSE)

coverage_study_df <- read.csv(file.path(OUT_DIR, "Coverage_Full_Publication.csv"))
# ============================================================================
# GGPLOT2 VISUALIZATIONS
# ============================================================================

p_coverage_by_rails <- ggplot(coverage_study_df,
                               aes(x = factor(n_rails), y = coverage, colour = model, group = model)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = model)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  facet_grid(magnitude ~ curvature + position) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Coverage by rail count, across the full factorial grid",
       subtitle = "Dashed line = nominal 95%",
       x = "Number of rails", y = "Empirical coverage") +
  theme_minimal(base_size = 11)
# Display with: p_coverage_by_rails

p_coverage_grid <- ggplot(coverage_study_df,
                           aes(x =  position, y = coverage, colour = model, group = model)) +
  geom_point(size = 2) + 
  geom_line(aes(group = model)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = coverage - 1.96*coverage_se, ymax = coverage + 1.96*coverage_se), width = 0.1) +
  facet_grid(magnitude ~ curvature + n_rails + density) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Coverage across the full factorial grid",
       x = "Position", y = "Empirical coverage") +
  theme_minimal(base_size = 10) + 
  theme(
    axis.text.x = element_text(angle = 90)) + 
  scale_fill_manual(values = c("purple", "black"))
# Display with: p_coverage_grid
p_coverage_grid


p_rmse_grid <- ggplot(coverage_study_df,
                       aes(x = factor(n_rails), y = rmse, colour = model, group = model)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = model)) +
  facet_grid(magnitude ~ curvature + position) +
  labs(title = "RMSE by rail count", x = "Number of rails", y = "RMSE (degrees)") +
  theme_minimal(base_size = 11)
# Display with: p_rmse_grid

p_bias_fraction <- ggplot(coverage_study_df,
                           aes(x = factor(n_rails), y = bias_fraction_of_mse, colour = model, group = model)) +
  geom_point(size = 2) + stat_summary(fun = mean, geom = "line", aes(group = model)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  facet_grid(curvature + position + density~ magnitude) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "Fraction of MSE attributable to bias, by rail count",
       x = "Number of rails", y = "Bias fraction of MSE") +
  theme_minimal(base_size = 11)
# Display with: p_bias_fraction


cat("\n\n================ TWO-SURFACE COVERAGE STUDY COMPLETE ================\n")
cat("Full results: coverage_study_df\n")
cat("Plots: p_coverage_by_rails, p_coverage_grid, p_rmse_grid, p_bias_fraction\n")
if (!PUBLICATION_MODE) {
  cat("\n*** REMINDER: SANITY-CHECK run only. Set PUBLICATION_MODE <- TRUE\n")
  cat("*** for the real run (~6.4 hours, directly timed).\n")
}
