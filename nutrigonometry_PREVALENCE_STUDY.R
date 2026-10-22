# ============================================================================
# nutrigonometry_PREVALENCE_STUDY.R
#
# Estimates how COMMON degraded-coverage configurations are, via a
# 3-stage approach. ALL functions used here are sourced from
# nutrigonometry_FUNCTIONS.R - this script contains ONLY the
# stage-running logic, calibration, and plotting code.
#
#   Stage 1 (EXPENSIVE GROUND TRUTH): real bootstrap-coverage check on a
#            small stratified sample of configurations, at a FIXED
#            standard rail count (5) - kept fixed here because Stage 1
#            calibrates the cheap classifier's THRESHOLDS, which are not
#            expected to be rail-count-specific, and tripling Stage 1's
#            cost (3 rail counts x 100 configs x 20 sims x 500 boot) for
#            that purpose is not worthwhile.
#   Stage 2 (CALIBRATION): fit the cheap classifier against Stage 1.
#   Stage 3 (SCALE-UP, large N): apply the cheap classifier across many
#            random configurations. RAIL COUNT IS A FACTOR HERE (3, 5, 7
#            rails) since Stage 3 is cheap (no bootstrap) and this is
#            exactly where it is informative to ask whether rail count
#            itself affects the prevalence of risky configurations.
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

FIXED_N_LEVELS <- 3
FIXED_INTAKE_SD <- 8
FIXED_RESPONSE_SD <- 2
STAGE1_RAIL_COUNT <- 5   # see header note - fixed for Stage 1/2

RAIL_RATIOS_STAGE1 <- build_rail_ratios(STAGE1_RAIL_COUNT)
THETA_MIN <- atan(min(RAIL_RATIOS_STAGE1)) * 180/pi
THETA_MAX <- atan(max(RAIL_RATIOS_STAGE1)) * 180/pi
NOMINAL_DESIGN <- build_rail_design(RAIL_RATIOS_STAGE1, FIXED_N_LEVELS, max_total = 200)
cat(sprintf("Stage 1/2 rail-fan angular range (5 rails): [%.2f, %.2f] degrees\n\n", THETA_MIN, THETA_MAX))


# ============================================================================
# STAGE 1: EXPENSIVE VALIDATION SUBSAMPLE
# ============================================================================

cat("################ STAGE 1: EXPENSIVE VALIDATION SUBSAMPLE ################\n\n")

N_STAGE1 <- 100
N_SIM_PER_CONFIG_STAGE1 <- 20
B_BOOT_STAGE1 <- 500

cat(sprintf("Drawing %d stratified configurations for Stage 1...\n", N_STAGE1))
set.seed(777)
stage1_configs <- vector("list", N_STAGE1)
for (i in seq_len(N_STAGE1)) {
  sampler <- if (i %% 2 == 0) sample_elongation_uniform else sample_elongation_concentrated
  stage1_configs[[i]] <- draw_random_configuration(sampler, THETA_MIN, THETA_MAX)
}

stage1_results <- vector("list", N_STAGE1)
for (i in seq_len(N_STAGE1)) {
  cfg <- stage1_configs[[i]]
  rf <- compute_risk_factors(cfg$theta1, cfg$theta2, cfg$elong1, cfg$elong2,
                              theta_min = THETA_MIN, theta_max = THETA_MAX)
  coverage_true <- run_expensive_coverage_check(cfg, NOMINAL_DESIGN, FIXED_INTAKE_SD, FIXED_RESPONSE_SD,
                                                  N_SIM_PER_CONFIG_STAGE1, B_BOOT_STAGE1, seed = i)
  stage1_results[[i]] <- data.frame(config_id = i, max_elongation = rf$max_elongation,
                                     min_edge_distance = rf$min_edge_distance, angle_diff = rf$angle_diff,
                                     coverage_expensive = coverage_true)
  cat(sprintf("  [%3d/%d] max_elong=%5.1f  edge_dist=%5.1f  angle_diff=%5.1f  -> coverage=%.2f\n",
              i, N_STAGE1, rf$max_elongation, rf$min_edge_distance, rf$angle_diff, coverage_true))
}
stage1_df <- do.call(rbind, stage1_results)

write.csv(stage1_df, file.path(OUT_DIR, "Stage1_Prevalence.csv"), row.names = FALSE)


cat("\nStage 1 summary:\n"); print(summary(stage1_df$coverage_expensive))
frac_extreme <- mean(stage1_df$coverage_expensive %in% c(0, 1))
cat(sprintf("\nFraction of Stage 1 configs with EXACTLY 0%% or 100%% coverage: %.0f%%\n", 100*frac_extreme))


# ============================================================================
# STAGE 2: CALIBRATE THE CHEAP RISK CLASSIFIER AGAINST STAGE 1
# ============================================================================

cat("\n\n################ STAGE 2: CALIBRATE CHEAP CLASSIFIER ################\n\n")

RISKY_COVERAGE_THRESHOLD <- 0.85
stage1_df$risky_truth <- stage1_df$coverage_expensive < RISKY_COVERAGE_THRESHOLD

cat("Calibrating thresholds via grid search against Stage 1 ground truth...\n")
best_agreement <- -1; best_thresholds <- NULL
for (et in c(2, 5, 8, 10, 15, 20)) {
  for (edt in c(5, 8, 10, 15, 20)) {
    for (adt in c(10, 20, 30, 40)) {
      pred <- classify_risky_cheap(stage1_df$max_elongation, stage1_df$min_edge_distance,
                                    stage1_df$angle_diff, et, edt, adt)
      agreement <- mean(pred == stage1_df$risky_truth)
      if (agreement > best_agreement) {
        best_agreement <- agreement
        best_thresholds <- c(elong = et, edge_dist = edt, angle_diff = adt)
      }
    }
  }
}
cat(sprintf("Best thresholds: elongation > %.0f, edge_distance < %.0f, angle_diff > %.0f\n",
            best_thresholds["elong"], best_thresholds["edge_dist"], best_thresholds["angle_diff"]))
cat(sprintf("Agreement with Stage 1 ground truth: %.1f%% (%d/%d)\n",
            100*best_agreement, round(best_agreement*N_STAGE1), N_STAGE1))

stage1_df$risky_predicted <- classify_risky_cheap(
  stage1_df$max_elongation, stage1_df$min_edge_distance, stage1_df$angle_diff,
  best_thresholds["elong"], best_thresholds["edge_dist"], best_thresholds["angle_diff"]
)
cat("\nConfusion matrix (rows = predicted, cols = truth):\n")
print(table(predicted = stage1_df$risky_predicted, truth = stage1_df$risky_truth))






# ============================================================================
# STAGE 2 SUPPLEMENT: STRATIFIED 5-FOLD CROSS-VALIDATION
# Standard k-fold CV is inappropriate here because the classes are
# imbalanced (~10% risky). Random fold assignment produces test folds
# with zero risky configurations, giving trivially inflated accuracy.
# Stratified CV forces each fold to contain a proportional mix of
# risky and safe configurations.
# ============================================================================

set.seed(42)
n_folds <- 5

# Stratified fold assignment: assign folds separately within each class,
# then combine - ensures each fold has ~equal risky/safe proportions
risky_idx <- which(stage1_df$risky_truth)
safe_idx  <- which(!stage1_df$risky_truth)

cat(sprintf("Class distribution: %d risky, %d safe (%.0f%% risky)\n",
            length(risky_idx), length(safe_idx),
            100 * length(risky_idx) / nrow(stage1_df)))
cat(sprintf("Per fold (approx): ~%.1f risky, ~%.1f safe\n",
            length(risky_idx)/n_folds, length(safe_idx)/n_folds))

fold_ids <- integer(nrow(stage1_df))
fold_ids[risky_idx] <- sample(rep(1:n_folds, length.out = length(risky_idx)))
fold_ids[safe_idx]  <- sample(rep(1:n_folds, length.out = length(safe_idx)))

cv_results <- lapply(1:n_folds, function(fold) {
  train <- stage1_df[fold_ids != fold, ]
  test  <- stage1_df[fold_ids == fold, ]
  
  n_risky_test <- sum(test$risky_truth)
  n_safe_test  <- sum(!test$risky_truth)
  
  # Find best thresholds on training fold
  best_agree_train <- -1
  best_thresh_fold <- NULL
  for (et  in c(2, 5, 8, 10, 15, 20)) {
    for (edt in c(5, 8, 10, 15, 20)) {
      for (adt in c(10, 20, 30, 40)) {
        pred_train <- classify_risky_cheap(train$max_elongation,
                                           train$min_edge_distance,
                                           train$angle_diff, et, edt, adt)
        agree <- mean(pred_train == train$risky_truth)
        if (agree > best_agree_train) {
          best_agree_train <- agree
          best_thresh_fold <- c(elong = et, edge_dist = edt, angle_diff = adt)
        }
      }
    }
  }
  
  # Evaluate on held-out test fold
  pred_test <- classify_risky_cheap(test$max_elongation,
                                    test$min_edge_distance,
                                    test$angle_diff,
                                    best_thresh_fold["elong"],
                                    best_thresh_fold["edge_dist"],
                                    best_thresh_fold["angle_diff"])
  overall_acc  <- mean(pred_test == test$risky_truth)
  # Sensitivity (recall on risky class) and specificity separately -
  # overall accuracy is dominated by the majority (safe) class
  sensitivity  <- if (n_risky_test > 0) mean(pred_test[test$risky_truth]) else NA
  specificity  <- if (n_safe_test  > 0) mean(!pred_test[!test$risky_truth]) else NA
  
  data.frame(fold = fold, n_risky_test = n_risky_test, n_safe_test = n_safe_test,
             cv_accuracy = overall_acc, sensitivity = sensitivity,
             specificity = specificity,
             best_elong = best_thresh_fold["elong"],
             best_edge  = best_thresh_fold["edge_dist"],
             best_angle = best_thresh_fold["angle_diff"])
})
cv_df <- do.call(rbind, cv_results)

cat("\n=== STRATIFIED 5-FOLD CROSS-VALIDATION RESULTS ===\n")
print(cv_df, row.names = FALSE, digits = 3)

cat(sprintf("\nTraining-set accuracy (Stage 2): %.1f%%\n", 100 * best_agreement))
cat(sprintf("CV overall accuracy (mean):      %.1f%% (SD = %.1f%%)\n",
            100 * mean(cv_df$cv_accuracy), 100 * sd(cv_df$cv_accuracy)))
cat(sprintf("CV sensitivity (risky recall):   %.1f%% (SD = %.1f%%)\n",
            100 * mean(cv_df$sensitivity, na.rm=TRUE),
            100 * sd(cv_df$sensitivity,   na.rm=TRUE)))
cat(sprintf("CV specificity (safe recall):    %.1f%% (SD = %.1f%%)\n",
            100 * mean(cv_df$specificity, na.rm=TRUE),
            100 * sd(cv_df$specificity,   na.rm=TRUE)))
cat(sprintf("Optimism (training - CV):        %.1f pp\n",
            100 * (best_agreement - mean(cv_df$cv_accuracy))))


write.csv(cv_df, file.path(OUT_DIR, "SuppTable_ClassifierCV.csv"), row.names = FALSE)
cat("\nCV results saved: SuppTable_ClassifierCV.csv\n")








# ============================================================================
# STAGE 3: SCALE-UP PREVALENCE ESTIMATE, CROSSED WITH RAIL COUNT
# ============================================================================

cat("\n\n################ STAGE 3: SCALE-UP PREVALENCE (BY RAIL COUNT) ################\n\n")

N_STAGE3 <- 500   # SE on prevalence ~2.2% at worst case p=0.5
RAIL_COUNTS_STAGE3 <- c(sparse = 3, standard = 5, dense = 7)

stage3_results <- list()
for (rail_name in names(RAIL_COUNTS_STAGE3)) {
  n_rails <- RAIL_COUNTS_STAGE3[[rail_name]]
  rr <- build_rail_ratios(n_rails)
  th_min <- atan(min(rr)) * 180/pi
  th_max <- atan(max(rr)) * 180/pi

  for (regime_name in c("uniform", "concentrated")) {
    sampler <- if (regime_name == "uniform") sample_elongation_uniform else sample_elongation_concentrated
    cat(sprintf("Running Stage 3: rails=%d, regime=%s, N=%d...\n", n_rails, regime_name, N_STAGE3))
    res <- run_stage3_scaleup(N_STAGE3, sampler, best_thresholds, th_min, th_max,
                               seed = n_rails*100 + (regime_name == "concentrated"))
    cat(sprintf("  -> prevalence = %.1f%% (%d/%d)\n", 100*res$prevalence, res$n_risky, res$n_total))
    stage3_results[[paste(rail_name, regime_name)]] <- data.frame(
      n_rails = n_rails, rail_density = rail_name, regime = regime_name,
      prevalence = res$prevalence, n_risky = res$n_risky, n_total = res$n_total
    )
    if (rail_name == "standard" && regime_name == "uniform") {
      stage3_reference_uniform <- res   # keep for example-plot selection below
    }
  }
}
stage3_summary_df <- do.call(rbind, stage3_results)
stage3_summary_df$se <- sqrt(stage3_summary_df$prevalence * (1-stage3_summary_df$prevalence) / stage3_summary_df$n_total)

write.csv(stage3_summary_df, file.path(OUT_DIR, "Stage3_Prevalence.csv"), row.names = FALSE)


cat("\n\n=== STAGE 3 SUMMARY (prevalence by rail count x regime) ===\n")
print(stage3_summary_df, row.names = FALSE, digits = 3)
write.csv(stage3_summary_df, file.path(OUT_DIR, "Stage3_Prevalence_Summary.csv"), row.names = FALSE)


# ============================================================================
# VISUALIZATION: SELECTED EXAMPLES (from the standard-rail, uniform-regime run)
# ============================================================================

cat("\n\n################ SELECTING EXAMPLES FOR VISUALIZATION ################\n\n")

pilot_df <- stage3_reference_uniform$configs_df
pilot_df <- pilot_df[order(-pilot_df$max_elongation * (1/pmax(pilot_df$min_edge_distance, 0.1))), ]
risky_examples <- pilot_df[pilot_df$risky, ]
safe_examples <- pilot_df[!pilot_df$risky, ]
n_risky_to_show <- min(3, nrow(risky_examples))
selected_risky <- if (n_risky_to_show > 0) risky_examples[seq_len(n_risky_to_show), ] else NULL
selected_safe <- if (nrow(safe_examples) > 0) safe_examples[1, ] else NULL

#' Build plot-ready data for one configuration (surface + region for both
#' traits).
build_example_plot_data <- function(cfg, nominal, intake_sd, response_sd, seed) {
  set.seed(seed)
  x <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, intake_sd), 0.1)
  y <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, intake_sd), 0.1)
  z1 <- -(x - cfg$peak1["x"])^2/cfg$wX1 - (y - cfg$peak1["y"])^2/cfg$wY1 + rnorm(nrow(nominal), 0, response_sd)
  z2 <- -(x - cfg$peak2["x"])^2/cfg$wX2 - (y - cfg$peak2["y"])^2/cfg$wY2 + rnorm(nrow(nominal), 0, response_sd)
  dat <- data.frame(nutrient_x = x, nutrient_y = y, trait_1 = z1, trait_2 = z2, design_id = nominal$design_id)

  fit1 <- fit_and_extract_region(dat, "nutrient_x", "nutrient_y", "trait_1", design_id_col = "design_id",
                                  hull_level = "individual", peak = TRUE, n_cloud_points = 400, n_reps = 20)
  fit2 <- fit_and_extract_region(dat, "nutrient_x", "nutrient_y", "trait_2", design_id_col = "design_id",
                                  hull_level = "individual", peak = TRUE, n_cloud_points = 400, n_reps = 20)
  rp1 <- representative_point(fit1$region, "nutrient_x", "nutrient_y", TRUE, "max")
  rp2 <- representative_point(fit2$region, "nutrient_x", "nutrient_y", TRUE, "max")

  build_contour <- function(fit, trait_label) {
    xr <- range(fit$data$nutrient_x); yr <- range(fit$data$nutrient_y)
    grid <- expand.grid(.x = seq(xr[1], xr[2], length.out = 80), .y = seq(yr[1], yr[2], length.out = 80))
    grid$predicted <- predict(fit$model, newdata = grid)
    data.frame(nutrient_x = grid$.x, nutrient_y = grid$.y, predicted = grid$predicted, trait = trait_label)
  }
  contour_df <- rbind(build_contour(fit1, "trait_1"), build_contour(fit2, "trait_2"))
  region_df <- rbind(
    data.frame(nutrient_x = fit1$region$nutrient_x, nutrient_y = fit1$region$nutrient_y, trait = "trait_1"),
    data.frame(nutrient_x = fit2$region$nutrient_x, nutrient_y = fit2$region$nutrient_y, trait = "trait_2")
  )
  close_hull <- function(hull_pts) rbind(hull_pts, hull_pts[1, , drop = FALSE])
  hull_df <- rbind(
    data.frame(close_hull(fit1$design_hull$hull_vertices)[, c("nutrient_x", "nutrient_y")], trait = "trait_1"),
    data.frame(close_hull(fit2$design_hull$hull_vertices)[, c("nutrient_x", "nutrient_y")], trait = "trait_2")
  )
  point_df <- data.frame(nutrient_x = c(rp1["x"], rp2["x"]), nutrient_y = c(rp1["y"], rp2["y"]), trait = c("trait_1", "trait_2"))
  true_peaks_df <- data.frame(nutrient_x = c(cfg$peak1["x"], cfg$peak2["x"]), nutrient_y = c(cfg$peak1["y"], cfg$peak2["y"]),
                               trait = c("trait_1", "trait_2"))
  design_df <- data.frame(nutrient_x = dat$nutrient_x, nutrient_y = dat$nutrient_y)
  list(contour_df = contour_df, region_df = region_df, hull_df = hull_df,
       point_df = point_df, true_peaks_df = true_peaks_df, design_df = design_df)
}

plot_example <- function(plot_data, title_label) {
  ggplot() +
    geom_contour_filled(data = plot_data$contour_df, aes(x = nutrient_x, y = nutrient_y, z = predicted),
                         alpha = 0.55, show.legend = FALSE) +
    geom_path(data = plot_data$hull_df, aes(x = nutrient_x, y = nutrient_y),
              colour = "black", linewidth = 0.5, linetype = "dashed") +
    geom_point(data = plot_data$design_df, aes(x = nutrient_x, y = nutrient_y),
               colour = "grey30", shape = 3, size = 1.2, alpha = 0.6) +
    geom_point(data = plot_data$region_df, aes(x = nutrient_x, y = nutrient_y),
               colour = "#1D9E75", alpha = 0.35, size = 0.6) +
    geom_point(data = plot_data$point_df, aes(x = nutrient_x, y = nutrient_y),
               colour = "black", shape = 8, size = 3, stroke = 1.3) +
    geom_point(data = plot_data$true_peaks_df, aes(x = nutrient_x, y = nutrient_y),
               colour = "red", shape = 4, size = 3, stroke = 1.3) +
    facet_wrap(~ trait, scales = "free") +
    labs(title = title_label, x = "Nutrient X", y = "Nutrient Y") +
    theme_minimal(base_size = 12)
}

recover_config_by_id <- function(config_id, elongation_sampler, theta_min, theta_max, seed) {
  set.seed(seed)
  cfg <- NULL
  for (i in seq_len(config_id)) cfg <- draw_random_configuration(elongation_sampler, theta_min, theta_max)
  cfg
}

example_plots <- list()
seed_used_for_stage3_standard_uniform <- 5*100 + 0
if (!is.null(selected_safe)) {
  cfg_obj <- recover_config_by_id(selected_safe$config_id, sample_elongation_uniform, THETA_MIN, THETA_MAX,
                                    seed = seed_used_for_stage3_standard_uniform)
  example_plots[["safe_1"]] <- plot_example(
    build_example_plot_data(cfg_obj, NOMINAL_DESIGN, FIXED_INTAKE_SD, FIXED_RESPONSE_SD, seed = 900),
    sprintf("SAFE example (elong=%.1f, edge_dist=%.1f, angle_diff=%.1f)",
            selected_safe$max_elongation, selected_safe$min_edge_distance, selected_safe$angle_diff)
  )
}
if (!is.null(selected_risky)) {
  for (k in seq_len(nrow(selected_risky))) {
    row <- selected_risky[k, ]
    cfg_obj <- recover_config_by_id(row$config_id, sample_elongation_uniform, THETA_MIN, THETA_MAX,
                                      seed = seed_used_for_stage3_standard_uniform)
    example_plots[[sprintf("risky_%d", k)]] <- plot_example(
      build_example_plot_data(cfg_obj, NOMINAL_DESIGN, FIXED_INTAKE_SD, FIXED_RESPONSE_SD, seed = 900 + k),
      sprintf("RISKY example %d (elong=%.1f, edge_dist=%.1f, angle_diff=%.1f)",
              k, row$max_elongation, row$min_edge_distance, row$angle_diff)
    )
  }
}
cat(sprintf("\nBuilt %d example plot(s) in `example_plots`.\n", length(example_plots)))


# ============================================================================
# PREVALENCE SUMMARY PLOT (by rail count and regime)
# ============================================================================

p_prevalence_by_rails <- ggplot(stage3_summary_df, aes(x = factor(n_rails), y = prevalence, fill = regime)) +
  geom_col(position = "dodge") +
  geom_errorbar(aes(ymin = pmax(0, prevalence - 1.96*se), ymax = pmin(1, prevalence + 1.96*se)),
                position = position_dodge(width = 0.9), width = 0.2) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  labs(title = "Prevalence of 'risky' configurations, by rail count and regime",
       x = "Number of rails", y = "Proportion classified risky", fill = NULL) +
  theme_minimal(base_size = 13)
# Display with: p_prevalence_by_rails


cat("\n\n================ PREVALENCE STUDY COMPLETE ================\n")
cat("Stage 1 ground truth: stage1_df\n")
cat("Stage 2 calibrated thresholds: best_thresholds\n")
cat("Stage 3 summary (by rail count x regime): stage3_summary_df\n")
cat("Example plots: example_plots (list)\n")
cat("Summary plot: p_prevalence_by_rails\n")
