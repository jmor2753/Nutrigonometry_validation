# ============================================================================
# nutrigonometry_CONVERGENCE_STUDY.R
#
# Characterises consistency and rate of convergence of theta_hat_rs as a
# function of sample size N. DELIBERATELY ALIGNED with the Coverage study
# so that the two sets of results can be presented together:
#
#   SHARED FACTORS (identical levels to Coverage study):
#     1. Angle magnitude:    small (12), moderate (35), large (65) deg
#     2. Position:           both_interior, interior_and_edge
#     3. Curvature:          symmetric (|a/b|=1), elongated (|a/b|=20)
#     4. Model correctness:  correctly-specified, misspecified
#
#   CONVERGENCE-SPECIFIC FACTOR:
#     5. Sample size N: 6 log-spaced values from 15 to 1000
#        (N = 15, 25, 40, 125, 300, 1000; n_levels = 3,5,8,25,60,200
#        under a fixed 5-rail design). 6 values fit the log-log slope
#        reliably while halving the cell count vs. the original 11-point
#        grid, with no loss of scientific content.
#
#   FIXED: 5 rails (standard arm of the Coverage study).
#
# TOTAL: 3 x 2 x 2 x 2 x 6 = 144 cells. Same count as Coverage.
# ESTIMATED RUNTIME: ~2 minutes at publication settings.
#
# WHY POINT ESTIMATES ONLY (no bootstrap):
#   Convergence asks "does the estimator approach the truth as N grows?"
#   The bootstrap CI is tested in Coverage at the two realistic N values.
#   Nesting a bootstrap inside this N-sweep would multiply runtime by B
#   for no additional scientific question answered.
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

RAIL_RATIOS <- build_rail_ratios(5)
THETA_MIN <- atan(min(RAIL_RATIOS)) * 180/pi
THETA_MAX <- atan(max(RAIL_RATIOS)) * 180/pi
INTAKE_SD <- 8
RESPONSE_SD <- 2

ANGLE_MAGNITUDES  <- c(small = 12, moderate = 35, large = 65)
POSITION_CONFIGS  <- c("both_interior", "interior_and_edge")
CURVATURE_SHAPES  <- list(symmetric = c(wX = 50, wY = 50),
                          elongated = c(wX = 15, wY = 300))
MODEL_CORRECTNESS <- c(correctly_specified = FALSE, misspecified = TRUE)

N_LEVELS_GRID <- c(3, 5, 8, 25, 60, 200)
N_GRID        <- N_LEVELS_GRID * length(RAIL_RATIOS)

if (PUBLICATION_MODE) {
  R_DATA                  <- 200
  R_MC_CALIB              <- 50
  N_CLOUD_POINTS_FALLBACK <- 2000
  N_REPS_MC               <- 30
} else {
  R_DATA                  <- 20
  R_MC_CALIB              <- 8
  N_CLOUD_POINTS_FALLBACK <- 800
  N_REPS_MC               <- 15
  cat("*** SANITY-CHECK MODE (PUBLICATION_MODE = FALSE) ***\n\n")
}

cat(sprintf("Rail-fan: [%.2f, %.2f] deg\nN grid: %s\n\n",
            THETA_MIN, THETA_MAX, paste(N_GRID, collapse = ", ")))


# ============================================================================
# MAIN GRID
# ============================================================================

total_cells <- length(ANGLE_MAGNITUDES) * length(POSITION_CONFIGS) *
  length(CURVATURE_SHAPES) * length(MODEL_CORRECTNESS) *
  length(N_LEVELS_GRID)
cat(sprintf("Running %d cells (%d mag x %d pos x %d curv x %d model x %d N)\n\n",
            total_cells, length(ANGLE_MAGNITUDES), length(POSITION_CONFIGS),
            length(CURVATURE_SHAPES), length(MODEL_CORRECTNESS),
            length(N_LEVELS_GRID)))

results_list <- list()
cell_id <- 0

for (mag_name in names(ANGLE_MAGNITUDES)) {
  target_diff <- ANGLE_MAGNITUDES[[mag_name]]
  
  for (pos_name in POSITION_CONFIGS) {
    peaks     <- construct_peaks(target_diff, pos_name, RAIL_RATIOS)
    true_diff <- abs(.theta_of(peaks$p1["x"], peaks$p1["y"]) -
                       .theta_of(peaks$p2["x"], peaks$p2["y"]))
    
    for (curv_name in names(CURVATURE_SHAPES)) {
      curv <- CURVATURE_SHAPES[[curv_name]]
      
      for (model_name in names(MODEL_CORRECTNESS)) {
        misspecified <- MODEL_CORRECTNESS[[model_name]]
        
        for (ni in seq_along(N_LEVELS_GRID)) {
          n_levels <- N_LEVELS_GRID[ni]
          N        <- N_GRID[ni]
          cell_id  <- cell_id + 1
          nominal  <- build_rail_design(RAIL_RATIOS, n_levels, max_total = 200)
          
          theta_rs_vals  <- numeric(R_DATA)
          fallback_flags <- logical(R_DATA)
          fixed_dat      <- NULL
          
          for (r in seq_len(R_DATA)) {
            sim <- simulate_two_surface_trial(
              nominal, peaks$p1, peaks$p2, curv["wX"], curv["wY"],
              INTAKE_SD, RESPONSE_SD, misspecified = misspecified,
              B = NULL,
              n_cloud_points = N_CLOUD_POINTS_FALLBACK,
              n_reps_cloud   = N_REPS_MC,
              seed = cell_id * 1e5 + r
            )
            theta_rs_vals[r]  <- sim$theta_rs
            fallback_flags[r] <- isTRUE(sim$used_fallback)
            if (r == 1) fixed_dat <- sim$dat
          }
          fallback_rate <- mean(fallback_flags, na.rm = TRUE)
          
          errs     <- theta_rs_vals - true_diff
          errs     <- errs[!is.na(errs)]
          n_valid  <- length(errs)
          bias     <- mean(errs)
          sd_total <- sd(errs)
          
          mc_vals <- vapply(seq_len(R_MC_CALIB), function(m) {
            set.seed(cell_id * 9e5 + m)
            r1 <- estimate_optimum(fixed_dat, "nutrient_x", "nutrient_y",
                                   "trait_1", "design_id",
                                   hull_level = "individual", peak = TRUE,
                                   n_cloud_points = N_CLOUD_POINTS_FALLBACK,
                                   n_reps = N_REPS_MC)
            r2 <- estimate_optimum(fixed_dat, "nutrient_x", "nutrient_y",
                                   "trait_2", "design_id",
                                   hull_level = "individual", peak = TRUE,
                                   n_cloud_points = N_CLOUD_POINTS_FALLBACK,
                                   n_reps = N_REPS_MC)
            abs(.theta_of(r1$x, r1$y) - .theta_of(r2$x, r2$y))
          }, numeric(1))
          sd_mc   <- sd(mc_vals, na.rm = TRUE)
          sd_data <- sqrt(max(sd_total^2 - sd_mc^2, 0))
          
          shapiro_p <- if (n_valid >= 5 && n_valid <= 5000)
            tryCatch(shapiro.test(errs)$p.value, error = function(e) NA_real_)
          else NA_real_
          
          results_list[[cell_id]] <- data.frame(
            magnitude = mag_name, position = pos_name,
            curvature = curv_name, model = model_name,
            n_levels  = n_levels, N = N, n_valid = n_valid,
            true_diff = true_diff, fallback_rate = fallback_rate,
            bias = bias, sd_total = sd_total,
            sd_mc = sd_mc, sd_data = sd_data,
            mc_fraction = if (sd_total > 0) sd_mc^2/sd_total^2 else NA_real_,
            shapiro_p = shapiro_p
          )
          
          cat(sprintf(
            "[%3d/%d] mag=%-8s pos=%-18s curv=%-9s model=%-20s N=%4d: fallback=%.2f bias=%7.4f sd_data=%6.4f\n",
            cell_id, total_cells, mag_name, pos_name, curv_name, model_name,
            N, fallback_rate, bias, sd_data))
        }
      }
    }
  }
}

convergence_df <- do.call(rbind, results_list)

write.csv(convergence_df, file.path(OUT_DIR, "Convergence_Full_Publication.csv"), row.names = FALSE)



cat("\n=== FULL RESULTS TABLE ===\n")
print(convergence_df, row.names = FALSE, digits = 4)


# ============================================================================
# RATE-OF-CONVERGENCE REGRESSION
# ============================================================================

cat("\n\n================ RATE-OF-CONVERGENCE REGRESSION ================\n")

rate_results <- list()
for (mag_name in names(ANGLE_MAGNITUDES)) {
  for (pos_name in POSITION_CONFIGS) {
    for (curv_name in names(CURVATURE_SHAPES)) {
      for (model_name in names(MODEL_CORRECTNESS)) {
        sub <- convergence_df[
          convergence_df$magnitude == mag_name &
            convergence_df$position  == pos_name &
            convergence_df$curvature == curv_name &
            convergence_df$model     == model_name &
            convergence_df$sd_data   >  0, ]
        if (nrow(sub) < 3) next
        m     <- lm(log(sd_data) ~ log(N), data = sub)
        slope <- coef(m)[2]; ci <- confint(m)[2, ]; r2 <- summary(m)$r.squared
        rate_results[[length(rate_results) + 1]] <- data.frame(
          magnitude  = mag_name, position = pos_name,
          curvature  = curv_name, model = model_name,
          exponent   = slope, ci_lower = ci[1], ci_upper = ci[2],
          r_squared  = r2,
          includes_root_n    = (ci[1] <= -0.5 && -0.5  <= ci[2]),
          includes_cube_root = (ci[1] <= -1/3 && -1/3  <= ci[2]),
          n_points   = nrow(sub)
        )
        cat(sprintf("%s / %s / %s / %s: exponent=%.3f [%.3f, %.3f]  R2=%.3f\n",
                    mag_name, pos_name, curv_name, model_name,
                    slope, ci[1], ci[2], r2))
      }
    }
  }
}
rate_df <- do.call(rbind, rate_results)
cat("\n=== RATE SUMMARY TABLE ===\n")
print(rate_df, row.names = FALSE, digits = 3)
write.csv(rate_df, file.path(OUT_DIR, "ConvergenceRate_Full_Publication.csv"), row.names = FALSE)


# ============================================================================
# GGPLOT2 VISUALIZATIONS
# Panels use the same facet structure as Coverage (curvature ~ magnitude)
# so figures from both studies sit naturally side by side.
# ============================================================================

# ---- Figure 1: Bias vs N ---------------------------------------------------
p_bias <- ggplot(convergence_df,
                 aes(x = N, y = bias, colour = position, linetype = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.6) + geom_line() +
  scale_x_log10() +
  facet_grid(curvature ~ magnitude) +
  labs(title = "Bias vs. sample size",
       subtitle = "Facets match the Coverage study's magnitude and curvature factor levels",
       x = "N (log scale)", y = "Bias (degrees)",
       colour = "Position", linetype = "Model") +
  theme_minimal(base_size = 11)
# Display with: p_bias

# ---- Figure 2: SD vs N (log-log) -------------------------------------------
p_rate <- ggplot(convergence_df[convergence_df$sd_data > 0, ],
                 aes(x = N, y = sd_data, colour = position, linetype = model)) +
  geom_point(size = 1.6) + geom_line() +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x,
              linewidth = 0.5, alpha = 0.5) +
  scale_x_log10() + scale_y_log10() +
  facet_grid(curvature ~ magnitude) +
  labs(title = "Rate of convergence (log-log)",
       subtitle = "Slope of fitted line = convergence rate exponent; -0.5 = standard root-N",
       x = "N (log scale)", y = "SD of theta_hat_rs (MC-corrected, log scale)",
       colour = "Position", linetype = "Model") +
  theme_minimal(base_size = 11)
# Display with: p_rate

# ---- Figure 3: Rate exponents (forest plot) --------------------------------
p_exponents <- ggplot(rate_df,
                      aes(x = exponent, xmin = ci_lower, xmax = ci_upper,
                          y = interaction(position, model, sep = "\n"),
                          colour = curvature)) +
  geom_vline(xintercept = -0.5,  linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = -1/3,  linetype = "dotted", colour = "grey60") +
  geom_errorbarh(height = 0.25) + geom_point(size = 2.5) +
  facet_wrap(~ magnitude, ncol = 3) +
  labs(title = "Rate-of-convergence exponents with 95% CI",
       subtitle = "Dashed = -0.5 (root-N); dotted = -1/3 (cube-root)",
       x = "Rate exponent", y = NULL, colour = "Curvature") +
  theme_minimal(base_size = 11)
# Display with: p_exponents

# ---- Figure 4: Fallback rate vs N ------------------------------------------
p_fallback <- ggplot(convergence_df,
                     aes(x = N, y = fallback_rate,
                         colour = position, linetype = model)) +
  geom_point(size = 1.6) + geom_line() +
  scale_x_log10() +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
  facet_grid(curvature ~ magnitude) +
  labs(title = "Monte Carlo fallback rate vs. sample size",
       subtitle = "Fraction of replicates where the closed-form stationary point was not admissible",
       x = "N (log scale)", y = "Fallback rate",
       colour = "Position", linetype = "Model") +
  theme_minimal(base_size = 11)
# Display with: p_fallback


cat("\n\n================ CONVERGENCE STUDY COMPLETE ================\n")
cat(sprintf("%d cells | N grid: %s\n", total_cells, paste(N_GRID, collapse=", ")))
cat("Results: convergence_df, rate_df\n")
cat("Plots:   p_bias, p_rate, p_exponents, p_fallback\n")
if (!PUBLICATION_MODE) {
  cat("\n*** SANITY-CHECK run only. Set PUBLICATION_MODE <- TRUE (~2 min).\n")
}