# ============================================================================
# nutrigonometry_ANGLE_SEPARATION_UNIFIED_SWEEP.R
#
# A single unified analysis covering the full separation range from near-zero to the
# geometric maximum, with asymmetric resolution: dense near the lower
# boundary (where coverage breaks down) and sparse at the upper end
# (where behaviour is confirmed good).
#
# SEPARATION GRID (23 values, asymmetrically spaced):
#   Dense (0.05 - 2 deg, 11 values): boundary zone where coverage
#     transitions from structural failure to nominal (~0.2 deg threshold)
#   Moderate (3 - 20 deg, 5 values): confirms the transition is complete
#   Sparse (25 - 55 deg, 4 values): flat coverage, included for completeness
#   Minimal (65 - 70.72 deg, 3 values): near geometric max, confirmed fine
#
# STRUCTURAL NOTE ON SEP=0:
#   Exactly zero separation is NOT in the grid. theta_hat_rs >= 0 by
#   construction so its CI lower bound is always > 0 and cannot contain
#   a true value of 0. Coverage = 0% at sep=0 is documented as a known
#   structural limitation of the unsigned-angle estimand, not a gap.
#
# DESIGN: 5 rails (extremes 0.1, 10), both_interior + interior_and_edge,
#   symmetric + elongated curvature, correctly-specified model, n_levels=5.
#
# TOTAL CELLS:
#   Coverage:    23 x 2 (position) x 2 (curvature) = 92 cells
#   Convergence: 23 x 2 x 2 x 11 (N) = 1012 cells (point estimates only)
#
# ESTIMATED RUNTIME (R=200, B=150): Coverage ~16h, Convergence ~13min.
#   Reduce to R=150, B=100 for ~8h Coverage run.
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
THETA_MIN   <- atan(min(RAIL_RATIOS)) * 180/pi
THETA_MAX   <- atan(max(RAIL_RATIOS)) * 180/pi
MARGIN      <- 0.05 * (THETA_MAX - THETA_MIN)
MID         <- (THETA_MIN + THETA_MAX) / 2
MAX_SEP     <- THETA_MAX - THETA_MIN - 2 * MARGIN
INTAKE_SD   <- 8
RESPONSE_SD <- 2

cat(sprintf("5 rails | span [%.2f, %.2f] deg | max sep = %.4f deg\n\n",
            THETA_MIN, THETA_MAX, MAX_SEP))

if (PUBLICATION_MODE) {
  R_SIMS <- 200; B_BOOT <- 150; N_CLOUD <- 200; N_REPS_CLOUD <- 5
  R_DATA <- 200; N_CLOUD_FALLBACK <- 2000; N_REPS_MC <- 30
} else {
  R_SIMS <- 20;  B_BOOT <- 60;  N_CLOUD <- 150; N_REPS_CLOUD <- 4
  R_DATA <- 20;  N_CLOUD_FALLBACK <- 800;  N_REPS_MC <- 15
  cat("*** SANITY-CHECK MODE (PUBLICATION_MODE = FALSE) ***\n\n")
}

TARGET_SEPS <- c(
  0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.75, 1.0, 1.5, 2.0,  # dense boundary
  3, 5, 8, 12, 20,                                                     # moderate
  25, 35, 45, 55,                                                       # sparse middle
  65, 68, MAX_SEP                                                        # minimal upper
)

POSITIONS  <- c("both_interior", "interior_and_edge")
CURVATURES <- list(symmetric = c(wX = 50, wY = 50), elongated = c(wX = 15, wY = 300))
N_LEVELS_COV <- 5
N_LEVELS_CONVERGENCE <- c(3, 5, 8, 12, 18, 25, 40, 60, 90, 130, 200)

peaks_for_sep <- function(target_diff, position) {
  if (position == "both_interior") {
    t1 <- min(MID + target_diff/2, THETA_MAX - MARGIN)
    t2 <- max(MID - target_diff/2, THETA_MIN + MARGIN)
  } else {
    t2 <- THETA_MIN + MARGIN
    t1 <- min(t2 + target_diff, THETA_MAX - MARGIN)
  }
  list(p1 = point_at_angle(t1, 145), p2 = point_at_angle(t2, 90), true_diff = t1 - t2)
}

cat("=== Realised separations ===\n")
for (td in TARGET_SEPS) {
  bi  <- peaks_for_sep(td, "both_interior")
  iae <- peaks_for_sep(td, "interior_and_edge")
  cat(sprintf("  target=%6.3f  both_interior=%6.3f  interior_and_edge=%6.3f\n",
              td, bi$true_diff, iae$true_diff))
}
cat("\n")


# ============================================================================
# PART A: COVERAGE SWEEP  (92 cells)
# ============================================================================

cat("################ PART A: COVERAGE SWEEP ################\n\n")

total_cov_cells <- length(TARGET_SEPS) * length(POSITIONS) * length(CURVATURES)
cat(sprintf("Running %d cells, R=%d, B=%d...\n\n", total_cov_cells, R_SIMS, B_BOOT))

nominal_cov  <- build_rail_design(RAIL_RATIOS, N_LEVELS_COV, max_total = 200)
cov_results  <- list()
cell_id      <- 0

for (pos_name in POSITIONS) {
  for (sep_idx in seq_along(TARGET_SEPS)) {
    pp <- peaks_for_sep(TARGET_SEPS[sep_idx], pos_name)
    
    for (curv_name in names(CURVATURES)) {
      curv    <- CURVATURES[[curv_name]]
      cell_id <- cell_id + 1
      
      res <- vapply(seq_len(R_SIMS), function(s)
        simulate_two_surface_trial(nominal_cov, pp$p1, pp$p2,
                                   curv["wX"], curv["wY"],
                                   INTAKE_SD, RESPONSE_SD,
                                   misspecified   = FALSE,
                                   B              = B_BOOT,
                                   n_cloud_points = N_CLOUD,
                                   n_reps_cloud   = N_REPS_CLOUD,
                                   seed = cell_id * 1031 + s),
        FUN.VALUE = c(covered = NA_real_, width = NA_real_, point_err = NA_real_))
      
      n_valid <- sum(!is.na(res["covered", ]))
      cov_est <- mean(res["covered",   ], na.rm = TRUE)
      cov_se  <- if (n_valid > 0) sqrt(cov_est*(1-cov_est)/n_valid) else NA_real_
      zone    <- if      (pp$true_diff <=  2) "boundary"
      else if (pp$true_diff <= 20) "lower_mid"
      else if (pp$true_diff <= 55) "middle"
      else                          "upper"
      
      cov_results[[cell_id]] <- data.frame(
        position = pos_name, curvature = curv_name,
        target_sep = TARGET_SEPS[sep_idx], true_diff = pp$true_diff, zone = zone,
        coverage   = cov_est, coverage_se = cov_se,
        mean_width = mean(res["width",     ], na.rm = TRUE),
        bias       = mean(res["point_err", ], na.rm = TRUE),
        rmse       = sqrt(mean(res["point_err", ]^2, na.rm = TRUE)),
        n_valid = n_valid
      )
      
      cat(sprintf("[%3d/%d] pos=%-18s sep=%6.3f curv=%-9s coverage=%.2f (SE %.3f) width=%6.3f bias=%7.4f\n",
                  cell_id, total_cov_cells, pos_name, pp$true_diff, curv_name,
                  cov_est, cov_se,
                  cov_results[[cell_id]]$mean_width,
                  cov_results[[cell_id]]$bias))
    }
  }
}
coverage_df <- do.call(rbind, cov_results)

cat("\n=== Boundary zone (<= 2 deg): where does coverage recover? ===\n")
print(coverage_df[coverage_df$zone == "boundary",
                  c("position","curvature","true_diff","coverage","mean_width","bias")],
      row.names = FALSE, digits = 3)

cat("\n=== Upper zone (>= 60 deg): no degradation expected ===\n")
print(coverage_df[coverage_df$true_diff >= 60,
                  c("position","curvature","true_diff","coverage","mean_width","bias")],
      row.names = FALSE, digits = 3)

write.csv(coverage_df, file.path(OUT_DIR, "UnifiedSweep_Coverage.csv"), row.names = FALSE)


# ============================================================================
# PART B: CONVERGENCE SWEEP  (1012 cells, point estimates only)
# ============================================================================

cat("\n\n################ PART B: CONVERGENCE SWEEP ################\n\n")

total_conv_cells <- length(TARGET_SEPS) * length(POSITIONS) *
  length(CURVATURES) * length(N_LEVELS_CONVERGENCE)
cat(sprintf("Running %d cells, R=%d...\n\n", total_conv_cells, R_DATA))

conv_results <- list()
cell_id      <- 0

for (pos_name in POSITIONS) {
  for (sep_idx in seq_along(TARGET_SEPS)) {
    pp <- peaks_for_sep(TARGET_SEPS[sep_idx], pos_name)
    
    for (curv_name in names(CURVATURES)) {
      curv <- CURVATURES[[curv_name]]
      
      for (n_levels in N_LEVELS_CONVERGENCE) {
        cell_id <- cell_id + 1
        N   <- n_levels * length(RAIL_RATIOS)
        nom <- build_rail_design(RAIL_RATIOS, n_levels, max_total = 200)
        
        vals           <- numeric(R_DATA)
        fallback_flags <- logical(R_DATA)
        
        for (r in seq_len(R_DATA)) {
          sim <- simulate_two_surface_trial(nom, pp$p1, pp$p2,
                                            curv["wX"], curv["wY"],
                                            INTAKE_SD, RESPONSE_SD,
                                            misspecified   = FALSE,
                                            B              = NULL,
                                            n_cloud_points = N_CLOUD_FALLBACK,
                                            n_reps_cloud   = N_REPS_MC,
                                            seed = cell_id * 1e5 + r)
          vals[r]           <- sim$theta_rs
          fallback_flags[r] <- isTRUE(sim$used_fallback)
        }
        
        errs <- vals - pp$true_diff
        errs <- errs[!is.na(errs)]
        
        conv_results[[cell_id]] <- data.frame(
          position = pos_name, curvature = curv_name,
          target_sep = TARGET_SEPS[sep_idx], true_diff = pp$true_diff,
          n_levels = n_levels, N = N, n_valid = length(errs),
          fallback_rate = mean(fallback_flags, na.rm = TRUE),
          bias = mean(errs), sd = sd(errs)
        )
        
        if (n_levels %in% N_LEVELS_CONVERGENCE[c(1, 6, 11)]) {
          cat(sprintf("[%4d/%d] pos=%-18s sep=%6.3f curv=%-9s N=%4d: bias=%7.4f sd=%6.4f\n",
                      cell_id, total_conv_cells, pos_name,
                      pp$true_diff, curv_name, N, mean(errs), sd(errs)))
        }
      }
    }
  }
}
convergence_df <- do.call(rbind, conv_results)
write.csv(convergence_df, file.path(OUT_DIR, "UnifiedSweep_Convergence.csv"), row.names = FALSE)


# ============================================================================
# RATE-OF-CONVERGENCE REGRESSION
# ============================================================================

cat("\n\n=== Rate regression (key separations) ===\n")
rate_results <- list()
for (td in TARGET_SEPS) {
  for (pos_name in POSITIONS) {
    for (curv_name in names(CURVATURES)) {
      ref_diff <- peaks_for_sep(td, pos_name)$true_diff
      sub <- convergence_df[abs(convergence_df$true_diff - ref_diff) < 0.01 &
                              convergence_df$position  == pos_name &
                              convergence_df$curvature == curv_name, ]
      sub <- sub[sub$sd > 0, ]
      if (nrow(sub) < 3) next
      m <- lm(log(sd) ~ log(N), data = sub)
      slope <- coef(m)[2]; ci <- confint(m)[2, ]; r2 <- summary(m)$r.squared
      rate_results[[length(rate_results) + 1]] <- data.frame(
        position = pos_name, curvature = curv_name,
        target_sep = td, true_diff = ref_diff,
        exponent = slope, ci_lower = ci[1], ci_upper = ci[2], r_squared = r2
      )
    }
  }
}
rate_df <- do.call(rbind, rate_results)
key_seps <- c(0.10, 0.20, 0.50, 2.0, 8.0, 35.0, 68.0)
print(rate_df[rate_df$target_sep %in% key_seps,
              c("position","curvature","true_diff","exponent","ci_lower","ci_upper","r_squared")],
      row.names = FALSE, digits = 3)
write.csv(rate_df, file.path(OUT_DIR, "UnifiedSweep_ConvergenceRate.csv"), row.names = FALSE)


# ============================================================================
# GGPLOT2 VISUALIZATIONS
# ============================================================================

COL_POS <- c(both_interior = "#4477AA", interior_and_edge = "#AA3377")

# ---- Figure 1: Coverage, full range, log1p x-axis -------------------------
p_coverage_full <- ggplot(coverage_df,
                          aes(x = true_diff, y = coverage,
                              colour = position, fill = position)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = coverage - 1.96*coverage_se,
                  ymax = coverage + 1.96*coverage_se), alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 1.8) +
  scale_colour_manual(values = COL_POS) + scale_fill_manual(values = COL_POS) +
  facet_wrap(~ curvature, ncol = 2) +
  scale_x_continuous(trans = "log1p",
                     breaks = c(0.2, 0.5, 1, 2, 5, 10, 20, 35, 55, 70)) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Coverage vs. true angular separation (full range)",
       subtitle = "Log1p x-axis preserves resolution at both ends. Dashed = 95% nominal.",
       x = "True angular separation (degrees, log1p scale)",
       y = "Empirical coverage", colour = "Position", fill = "Position") +
  theme_minimal(base_size = 12)
# Display with: p_coverage_full

# ---- Figure 2: Boundary zone only, linear x-axis --------------------------
p_coverage_boundary <- ggplot(coverage_df[coverage_df$true_diff <= 2, ],
                              aes(x = true_diff, y = coverage,
                                  colour = position, fill = position)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = coverage - 1.96*coverage_se,
                  ymax = coverage + 1.96*coverage_se), alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 2.5) +
  annotate("point", x = 0, y = 0, shape = 4, size = 5, stroke = 1.8, colour = "red") +
  annotate("text", x = 0.06, y = 0.06,
           label = "sep = 0: structural failure\n(CI lower bound always > 0)",
           hjust = 0, size = 2.8, colour = "red") +
  scale_colour_manual(values = COL_POS) + scale_fill_manual(values = COL_POS) +
  facet_wrap(~ curvature, ncol = 2) +
  scale_x_continuous(breaks = seq(0, 2, by = 0.25)) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Boundary zone: coverage for separations 0 to 2 degrees (linear scale)",
       x = "True angular separation (degrees)", y = "Empirical coverage",
       colour = "Position", fill = "Position") +
  theme_minimal(base_size = 12)
# Display with: p_coverage_boundary

# ---- Figure 3: CI width vs. separation, full range -------------------------
p_width_full <- ggplot(coverage_df,
                       aes(x = true_diff, y = mean_width,
                           colour = position, linetype = curvature)) +
  geom_line() + geom_point(size = 1.8) +
  scale_colour_manual(values = COL_POS) +
  scale_x_continuous(trans = "log1p",
                     breaks = c(0.2, 0.5, 1, 2, 5, 10, 20, 35, 55, 70)) +
  labs(title = "Mean CI width vs. true angular separation",
       x = "True angular separation (degrees, log1p scale)",
       y = "Mean CI width (degrees)", colour = "Position", linetype = "Curvature") +
  theme_minimal(base_size = 12)
# Display with: p_width_full

# ---- Figure 4: Convergence rate exponent vs. separation --------------------
p_rate_vs_sep <- ggplot(rate_df,
                        aes(x = true_diff, y = exponent,
                            colour = position, fill = position,
                            linetype = curvature,
                            group = interaction(position, curvature))) +
  geom_hline(yintercept = -0.5,  linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -1/3,  linetype = "dotted", colour = "grey60") +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.12, colour = NA) +
  geom_line() + geom_point(size = 1.8) +
  scale_colour_manual(values = COL_POS) + scale_fill_manual(values = COL_POS) +
  scale_x_continuous(trans = "log1p",
                     breaks = c(0.2, 0.5, 1, 2, 5, 10, 20, 35, 55, 70)) +
  labs(title = "Rate-of-convergence exponent vs. true separation",
       subtitle = "Dashed = -1/2 (root-N); dotted = -1/3 (cube-root). Shaded = 95% CI.",
       x = "True separation (degrees, log1p scale)", y = "Rate exponent",
       colour = "Position", fill = "Position", linetype = "Curvature") +
  theme_minimal(base_size = 12)
# Display with: p_rate_vs_sep

# ---- Figure 5: Convergence curves at 8 representative separations ----------
rep_seps <- c(0.10, 0.20, 0.50, 2.0, 8.0, 25.0, 55.0, 68.0)
conv_sub <- convergence_df[convergence_df$target_sep %in% rep_seps & convergence_df$sd > 0, ]
conv_sub$sep_label <- paste0(round(conv_sub$true_diff, 2), "\u00b0")
conv_sub$sep_label <- factor(conv_sub$sep_label,
                             levels = unique(conv_sub$sep_label[order(conv_sub$true_diff)]))
p_convergence_panels <- ggplot(conv_sub,
                               aes(x = N, y = sd,
                                   colour = position, linetype = curvature)) +
  geom_point(size = 1.2) + geom_line() +
  scale_colour_manual(values = COL_POS) +
  scale_x_log10() + scale_y_log10() +
  facet_wrap(~ sep_label, ncol = 4) +
  labs(title = "Convergence curves at 8 representative separations",
       subtitle = "SD vs N (log-log); slope = convergence rate exponent",
       x = "N (log scale)", y = "SD (log scale)",
       colour = "Position", linetype = "Curvature") +
  theme_minimal(base_size = 9)
# Display with: p_convergence_panels


cat("\n\n================ UNIFIED SWEEP COMPLETE ================\n")
cat(sprintf("%d separation values | %d coverage cells | %d convergence cells\n",
            length(TARGET_SEPS), total_cov_cells, total_conv_cells))
cat("Results: coverage_df, convergence_df, rate_df\n")
cat("Plots:   p_coverage_full, p_coverage_boundary, p_width_full,\n")
cat("         p_rate_vs_sep, p_convergence_panels\n")
cat("\nKEY: sep=0 excluded by design - structural CI limitation, not a gap.\n")
if (!PUBLICATION_MODE) {
  cat("\n*** SANITY-CHECK run only. Set PUBLICATION_MODE <- TRUE for real run.\n")
  cat("*** (~8h at R=150/B=100, ~16h at R=200/B=150 for Coverage part).\n")
}