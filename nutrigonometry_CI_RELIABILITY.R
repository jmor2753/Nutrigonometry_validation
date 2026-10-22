# ============================================================================
# nutrigonometry_CI_RELIABILITY.R
#
# Worked example for assess_ci_reliability() - the per-result reliability
# diagnostic. ALL core functions (build_validation_grid,
# assess_ci_reliability, estimate_elongation_from_fit, compute_risk_factors,
# etc.) are sourced from nutrigonometry_FUNCTIONS.R. This script
# contains ONLY the worked example.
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

# ============================================================================
# nutrigonometry_CI_RELIABILITY.R
#
# Applies the per-result reliability diagnostic (assess_ci_reliability())
# to a real fitted result, and reports the underlying validation grid as
# an actual table and figure - not console text inside a function you
# have to remember to call. ALL core functions (build_validation_grid,
# assess_ci_reliability, estimate_elongation_from_fit, etc.) are sourced
# from nutrigonometry_FUNCTIONS.R. This script just runs them
# and produces reportable output.
#
# WHAT YOU GET, AS PLAIN OBJECTS, AFTER RUNNING THIS SCRIPT TOP TO BOTTOM:
#   validation_grid       data.frame - one row per validated configuration
#                          (max_elongation, min_edge_distance, angle_diff,
#                          coverage, n_valid_sims). Print it, write it to
#                          csv, or hand it straight to xtable()/kable() for
#                          a methods-paper table.
#   my_result              the full compare_landscape_angles() object for
#                          the worked dataset below (angle estimate + CI)
#   reliability_result     the assess_ci_reliability() list for that
#                          result (estimated_coverage, flag, risk_factors,
#                          neighbor_distances)
#   reliability_summary_df ONE-ROW data.frame combining my_result's angle/
#                          CI with reliability_result's flag - the single
#                          summary table for a results section
#   p_validation_grid       ggplot - validation grid coloured by coverage,
#                          with the real result's position marked
#   p_neighbor_coverage     ggplot - bar chart of the k nearest grid
#                          neighbours' coverage values that the flag for
#                          my_result was actually built from
#
# Replace the worked dataset in STEP 1 with your own real data to use
# this on your own analysis - everything downstream is unchanged.
#
# Nothing in this script saves a file automatically.
# ============================================================================

# ============================================================================
# STEP 1: YOUR DATA (replace this block with your own real dataset)
# ============================================================================

RAIL_RATIOS <- build_rail_ratios(5)
nominal <- build_rail_design(RAIL_RATIOS, n_levels = 5, max_total = 300)
set.seed(123)
x <- pmax(nominal$nominal_x + rnorm(nrow(nominal), 0, 8), 0.1)
y <- pmax(nominal$nominal_y + rnorm(nrow(nominal), 0, 8), 0.1)
trait_1 <- -(x-70)^2/15 - (y-200)^2/300 + rnorm(nrow(nominal), 0, 2)
trait_2 <- -(x-30)^2/40 - (y-20)^2/40   + rnorm(nrow(nominal), 0, 2)
my_data <- data.frame(nutrient_x = x, nutrient_y = y, trait_1 = trait_1, trait_2 = trait_2,
                      design_id = nominal$design_id)


# ============================================================================
# STEP 2: FIT AND GET THE ANGLE ESTIMATE + CI (the fast, hybrid-estimator path)
# ============================================================================

my_result <- compare_landscape_angles(my_data, "nutrient_x", "nutrient_y", "trait_1",
                                      my_data, "nutrient_x", "nutrient_y", "trait_2",
                                      design_id_col1 = "design_id", design_id_col2 = "design_id",
                                      paired = TRUE, B = 500, n_cloud_points = 1000,
                                      n_reps_cloud = 5, seed = 1)
print(my_result)


# ============================================================================
# STEP 3: ELONGATION FROM THE ACTUAL FITS
# (needs a region, so this is the one place that still calls
# fit_and_extract_region() directly - once per surface, not in a loop)
# ============================================================================

fit1 <- fit_and_extract_region(my_data, "nutrient_x", "nutrient_y", "trait_1",
                               design_id_col = "design_id", hull_level = "individual",
                               peak = TRUE, n_cloud_points = 1000, n_reps = 30)
fit2 <- fit_and_extract_region(my_data, "nutrient_x", "nutrient_y", "trait_2",
                               design_id_col = "design_id", hull_level = "individual",
                               peak = TRUE, n_cloud_points = 1000, n_reps = 30)
elong1 <- estimate_elongation_from_fit(fit1)
elong2 <- estimate_elongation_from_fit(fit2)


# ============================================================================
# STEP 4: BUILD (OR LOAD) THE VALIDATION GRID
# ============================================================================
# This is the one genuinely slow step, because it runs the real
# bootstrap-coverage check at each grid point. The grid is DESIGN-MATCHED:
# simulated on this dataset's own design points, replication and intake
# scatter (pass your own data as `design`). Build it ONCE per design and
# reuse validation_grid for every comparison made on that design.

validation_grid <- build_validation_grid(n_grid_points = 100, n_sim_per_point = 20,
                                         design = my_data, x_col = "nutrient_x",
                                         y_col = "nutrient_y", design_id_col = "design_id",
                                         seed = 42)

cat("\n=== Validation grid (first 10 rows) ===\n")
print(head(validation_grid, 10), row.names = FALSE, digits = 3)
cat(sprintf("... %d rows total. Full table: validation_grid\n", nrow(validation_grid)))


# ============================================================================
# STEP 5: ASSESS RELIABILITY FOR THIS RESULT
# ============================================================================

# The edge-distance risk factor is taken from my_result$angular_support, i.e.
# from this dataset's own design hull (not the simulation design).
reliability_result <- assess_ci_reliability(result = my_result,
                                            elong1 = elong1, elong2 = elong2,
                                            validation_grid = validation_grid, k = 10,
                                            min_angle = 5)

cat("\n=== Reliability assessment for my_result ===\n")
cat(sprintf("Estimated coverage near this configuration: %.2f [95%% CI %.2f-%.2f, %d simulated datasets]\n",
            reliability_result$estimated_coverage,
            reliability_result$coverage_ci[1], reliability_result$coverage_ci[2],
            reliability_result$n_sims_pooled))
cat("Flag:", reliability_result$flag, "\n")


# ============================================================================
# THE ONE TABLE YOU WOULD ACTUALLY REPORT
# ============================================================================

reliability_summary_df <- data.frame(
  theta1 = my_result$point_estimate$theta1,
  theta2 = my_result$point_estimate$theta2,
  unsigned_diff = my_result$point_estimate$unsigned_diff,
  ci_lower = my_result$ci_percentile_unsigned$lower,
  ci_upper = my_result$ci_percentile_unsigned$upper,
  elong1 = elong1, elong2 = elong2,
  max_elongation = reliability_result$risk_factors$max_elongation,
  min_edge_distance = reliability_result$risk_factors$min_edge_distance,
  angle_diff = reliability_result$risk_factors$angle_diff,
  n_neighbors_used = reliability_result$n_neighbors_used,
  n_grid_points_total = reliability_result$n_grid_points_total,
  estimated_coverage = reliability_result$estimated_coverage,
  flag = reliability_result$flag
)

cat("\n=== reliability_summary_df (one row, ready to report) ===\n")
print(t(reliability_summary_df), quote = FALSE)


# ============================================================================
# FIGURES
# ============================================================================

# ---- Figure 1: the validation grid, coloured by coverage, with the real
# result's own risk-factor position marked ----------------------------------
my_point_df <- data.frame(
  max_elongation = reliability_result$risk_factors$max_elongation,
  min_edge_distance = reliability_result$risk_factors$min_edge_distance,
  angle_diff = reliability_result$risk_factors$angle_diff
)

p_validation_grid <- ggplot(validation_grid, aes(x = min_edge_distance, y = max_elongation,
                                                 colour = coverage, size = angle_diff)) +
  geom_point(alpha = 0.85) +
  scale_colour_gradient(low = "#D85A30", high = "#1D9E75", limits = c(0, 1)) +
  geom_point(data = my_point_df, aes(x = min_edge_distance, y = max_elongation, size = angle_diff),
             colour = "black", shape = 20, stroke = 1.6, inherit.aes = FALSE) +
  labs(title = "Validation grid: ground-truth coverage by configuration",
       subtitle = "Black point = this result's own configuration. Point size = angle difference.",
       x = "Min edge distance (degrees)", y = "Max elongation", colour = "Coverage", size = "Angle diff") +
  theme_minimal(base_size = 12)
p_validation_grid

# ---- Figure 2: the k nearest-neighbour coverage values the flag is based on
# Uses the exact neighbours assess_ci_reliability() used (standardised k-NN),
# so the bars match the reported estimate.
neighbor_df <- data.frame(
  neighbor_rank = seq_len(reliability_result$n_neighbors_used),
  coverage = validation_grid$coverage[reliability_result$neighbor_index]
)

p_neighbor_coverage <- ggplot(neighbor_df, aes(x = factor(neighbor_rank), y = coverage)) +
  geom_col(fill = "#7F77DD") +
  geom_hline(yintercept = reliability_result$estimated_coverage, linetype = "dashed", colour = "black") +
  geom_hline(yintercept = 0.95, linetype = "dotted", colour = "grey50") +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(title = "Coverage of the nearest validated configurations",
       subtitle = "Dashed = their mean (the reported estimate) | Dotted = nominal 95%",
       x = "Nearest-neighbour rank", y = "Ground-truth coverage") +
  theme_minimal(base_size = 12)
# Display with: p_neighbor_coverage


cat("\n\n================ DONE ================\n")
cat("Objects available: validation_grid, my_result, reliability_result,\n")
cat("                    reliability_summary_df (the one-row reportable table)\n")
cat("Plots: p_validation_grid, p_neighbor_coverage\n")
