# ============================================================================
# nutrigonometry_TRAITxENV_MATRIX.R
#
# Extends the pairwise Nutrigonometry estimator theta_hat_{1,2} to an
# N x N angular trade-off matrix across MULTIPLE trait-by-environment
# "surfaces", using two real GFN datasets:
#
#   survival_originaldata.csv - larval-to-adult viability (proportion
#     out of 20 eggs per vial), a BINOMIAL response
#   wingsizedata.csv          - adult wing length, a GAUSSIAN response
#
# Both datasets share an IDENTICAL rail design: 5 protein:carb ratios
# {(1:8),(1:4),(1:3),(2:3),(3:2)} x 5 concentration ("Food") levels
# {0.5,1,2,4,8} = 25 nominal design points, crossed with 2 populations
# (Melbourne, Townsville) and 4 temperature labels. ONE of those four
# temperature labels, "25" (constant, non-fluctuating), has only ONE
# design point (not a full rail design) and is EXCLUDED here - a
# quadratic surface cannot be fitted to a single point. The three
# genuine rail-design temperatures are "18fluc", "25fluc", "28fluc".
#
# This gives N = 2 traits x 3 temperatures x 2 populations = 12
# "surfaces", and the full pairwise matrix has choose(12,2) = 66
# entries.
#
# WHY THIS DATA CANNOT BE "MERGED" IN THE USUAL SENSE:
#   Survival is measured per VIAL (an egg cohort); wing size is
#   measured per INDIVIDUAL FLY. There is no shared individual/vial
#   identifier linking a specific survival observation to a specific
#   wing-size observation, so this is NOT a paired design (unlike the
#   Lee et al. example in the main paper, where both traits were
#   measured on the same individuals). All resampling below is
#   therefore UNPAIRED: each of the 12 surfaces is bootstrapped
#   independently, and pairwise angles are built by combining
#   independent bootstrap draws.
#
# WHY SURVIVAL USES A BINOMIAL GLM, NOT OLS ON THE RAW PROPORTION:
#   40 of 1,535 vials have Prop_viable exactly 0 or 1 (all die / all
#   survive). Fitting OLS directly to these proportions risks
#   predictions outside [0,1] and severe heteroscedasticity exactly
#   at the most informative (extreme) observations. A binomial GLM
#   with a logit link on cbind(Total_Adults, dead_adults) avoids
#   this. Because the logit link is monotonic, the location that
#   maximises the fitted probability of survival is identical to the
#   location that maximises the linear predictor - so the SAME
#   closed-form stationary-point algebra used throughout this paper
#   for Gaussian surfaces (H^-1 g) applies directly to the GLM's
#   linear predictor coefficients. Wing size, being continuous and
#   approximately normal, uses the standard Gaussian quadratic fit
#   unchanged.
#
# WHY NO INTAKE NOISE IS ADDED:
#   Unlike the simulation studies in the main paper (which added
#   noise to nominal design coordinates to emulate individual intake
#   variability), NEITHER of these datasets measured actual intake.
#   All replicates at a given (Ratio, Food) combination share an
#   IDENTICAL nominal (Prot, Carb) coordinate; only the response
#   varies across replicates. This is a completely standard fixed-
#   design response-surface regression (a classical no-choice GFN
#   design) and requires no modification to the existing geometry
#   functions (build_design_hull(), sample_points_in_design_hull(),
#   representative_point()), which operate purely on x,y coordinates
#   regardless of how continuous or discrete they are.
#
# CAVEAT ON VALIDATION: the pairwise entries of this matrix inherit
# the extensive coverage/convergence validation of theta_hat_{1,2}
# reported in the main paper, since each entry IS that same estimator
# applied to a real (rather than simulated) surface pair. The BINOMIAL
# GLM extension and the UNPAIRED bootstrap resampling strategy used
# here, however, have NOT themselves been subjected to a dedicated
# simulation validation program (unlike the Gaussian case) - a
# direction for future work, and results here should be read as an illustrative
# real-data proof of concept for the N-trait matrix extension, not as
# an additionally-validated inferential claim.
#
# Nothing in this script saves a file automatically except where
# noted (the two CSV/tex outputs at the end).
# ============================================================================

# ---- Paths (edit REPO_DIR only if you move the folder) ----------------------
REPO_DIR <- getwd()   # run from the Supplementary Code 1 folder (setwd() to it first)
DATA_DIR <- file.path(REPO_DIR, "data")      # input CSVs
OUT_DIR  <- file.path(REPO_DIR, "outputs")   # all tables/figures written here
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
source(file.path(REPO_DIR, "nutrigonometry_FUNCTIONS.R"))
library(ggplot2)

set.seed(2025)

# ============================================================================
# STEP 0: PARAMETERS
# ============================================================================

B_BOOT       <- 200     # bootstrap resamples per surface (independent draws)
N_CLOUD      <- 300     # MC fallback cloud size, if ever needed
N_REPS_CLOUD <- 5
MIN_REGION_N <- 5

TEMPS_TO_USE <- c("18fluc", "25fluc", "28fluc")   # excludes "25" (single-point control)
POPS_TO_USE  <- c("Melbourne", "Townsville")


# ============================================================================
# STEP 1: LOAD AND PREPARE DATA
# ============================================================================

surv <- read.csv(file.path(DATA_DIR, "survival_originaldata.csv"), stringsAsFactors = FALSE)
wing <- read.csv(file.path(DATA_DIR, "wingsizedata.csv"),          stringsAsFactors = FALSE)

surv <- surv[surv$Temperature %in% TEMPS_TO_USE & surv$Population %in% POPS_TO_USE, ]
wing <- wing[wing$Temperature %in% TEMPS_TO_USE & wing$Population %in% POPS_TO_USE, ]

# design_id = the nominal rail-design point (Ratio x Food combination),
# used for within-design-point bootstrap resampling (the more principled
# strategy when a design_id grouping is available - see Methods).
surv$design_id <- paste(surv$Ratio, surv$Food, sep = "_")
wing$design_id <- paste(wing$Ratio, wing$Food, sep = "_")

cat(sprintf("Survival rows retained: %d\n", nrow(surv)))
cat(sprintf("Wing size rows retained: %d\n", nrow(wing)))
cat(sprintf("Design points per environment: %d (survival), %d (wing)\n",
            length(unique(surv$design_id)), length(unique(wing$design_id))))


# ============================================================================
# STEP 2: GENERALISED HYBRID OPTIMUM ESTIMATOR
# (mirrors estimate_optimum()'s closed-form-first / MC-fallback logic,
#  generalised over model family: "gaussian" for wing size, "binomial"
#  for survival. All downstream geometry - build_design_hull(),
#  sample_points_in_design_hull(), representative_point() - is reused
#  unchanged from the main functions file, since it is family-agnostic.)
# ============================================================================

fit_surface_optimum_general <- function(data, x_col, y_col,
                                        family = c("quasibinomial", "gaussian", "binomial"),
                                        z_col = NULL,             # gaussian
                                        success_col = NULL,        # binomial
                                        failure_col = NULL,        # binomial
                                        peak = TRUE,
                                        region_quantile = NULL,
                                        n_cloud_points = N_CLOUD,
                                        n_reps = N_REPS_CLOUD,
                                        min_region_n = MIN_REGION_N) {
  family <- match.arg(family)
  if (is.null(region_quantile)) region_quantile <- if (peak) 0.95 else 0.05
  
  dat <- data.frame(.x = data[[x_col]], .y = data[[y_col]])
  if (family == "gaussian") {
    dat$.z <- data[[z_col]]
    dat <- na.omit(dat)
    if (nrow(dat) < 6) stop("Need >= 6 observations for a 5-parameter quadratic fit.")
    mod <- lm(.z ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y, data = dat)
  } else {
    dat$.s <- data[[success_col]]; dat$.f <- data[[failure_col]]
    dat <- na.omit(dat)
    if (nrow(dat) < 6) stop("Need >= 6 observations for a 5-parameter quadratic fit.")
    glm_family <- if (family == "binomial") binomial(link = "logit") else quasibinomial(link = "logit")
    mod <- glm(cbind(.s, .f) ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y,
               family = glm_family, data = dat)
  }
  if (any(is.na(coef(mod)))) stop("Quadratic fit is rank-deficient for this resample.")
  
  dat_named <- dat[, c(".x", ".y")]
  names(dat_named) <- c(x_col, y_col)
  design_hull <- build_design_hull(dat_named, x_col, y_col, hull_level = "individual")
  
  cf <- coef(mod)
  a <- cf["I(.x^2)"]; b <- cf["I(.y^2)"]; e <- cf[".x:.y"]; cc <- cf[".x"]; d <- cf[".y"]
  denom <- 4*a*b - e^2
  is_valid_extremum <- isTRUE(denom > 0)
  correct_sign <- if (peak) isTRUE(a < 0) else isTRUE(a > 0)
  
  if (is_valid_extremum && correct_sign) {
    x_star <- unname((e*d - 2*b*cc) / denom)
    y_star <- unname((e*cc - 2*a*d) / denom)
    inside <- isTRUE(.point_in_polygon_vec(
      x_star, y_star, design_hull$hull_vertices[[x_col]], design_hull$hull_vertices[[y_col]]
    ))
    if (inside) return(list(x = x_star, y = y_star, used_fallback = FALSE))
  }
  
  # MC fallback: predict on the LINEAR PREDICTOR scale for binomial (argmax
  # of linear predictor = argmax of fitted probability, since logit is
  # monotonic), or the response scale directly for gaussian.
  region_pool <- vector("list", n_reps)
  for (i in seq_len(n_reps)) {
    cloud <- sample_points_in_design_hull(design_hull, x_col, y_col, npoints = n_cloud_points)
    pred_input <- data.frame(.x = cloud[[x_col]], .y = cloud[[y_col]])
    cloud$pred <- if (family == "gaussian") {
      predict(mod, newdata = pred_input)
    } else {
      predict(mod, newdata = pred_input, type = "link")
    }
    cutoff <- quantile(cloud$pred, region_quantile)
    region_pool[[i]] <- if (peak) cloud[cloud$pred > cutoff, ] else cloud[cloud$pred < cutoff, ]
  }
  region_df <- do.call(rbind, region_pool)
  if (nrow(region_df) < min_region_n) stop("Extracted region too small - unstable resample.")
  rp <- representative_point(region_df, x_col, y_col, peak, "max")
  list(x = unname(rp["x"]), y = unname(rp["y"]), used_fallback = TRUE)
}


# ============================================================================
# STEP 3: WITHIN-DESIGN-POINT BOOTSTRAP FOR ONE SURFACE
# ============================================================================

bootstrap_surface <- function(data, x_col, y_col, family,
                              z_col = NULL, success_col = NULL, failure_col = NULL,
                              B = B_BOOT, seed_offset = 0) {
  point_est <- fit_surface_optimum_general(data, x_col, y_col, family,
                                           z_col, success_col, failure_col)
  theta_hat <- .theta_of(point_est$x, point_est$y)
  
  ids <- unique(data$design_id)
  theta_boot <- numeric(B)
  n_fail <- 0
  for (b in seq_len(B)) {
    set.seed(seed_offset * 1e5 + b)
    boot_rows <- do.call(rbind, lapply(ids, function(id) {
      sub <- data[data$design_id == id, ]
      sub[sample(nrow(sub), nrow(sub), replace = TRUE), ]
    }))
    res <- tryCatch(
      fit_surface_optimum_general(boot_rows, x_col, y_col, family,
                                  z_col, success_col, failure_col),
      error = function(e) NULL
    )
    theta_boot[b] <- if (is.null(res)) NA_real_ else .theta_of(res$x, res$y)
    if (is.null(res)) n_fail <- n_fail + 1
  }
  
  list(x = point_est$x, y = point_est$y, theta_hat = theta_hat,
       theta_boot = theta_boot, used_fallback = point_est$used_fallback,
       n_boot_fail = n_fail)
}


# ============================================================================
# STEP 3B: RISK-FACTOR INPUTS FOR ONE SURFACE (for the reliability screen)
# Curvature elongation from the fitted quadratic (link scale for the GLM),
# and the angular support of the surface's own design hull.
# ============================================================================

surface_risk_inputs <- function(data, x_col, y_col, family,
                                z_col = NULL, success_col = NULL, failure_col = NULL) {
  dat <- data.frame(.x = data[[x_col]], .y = data[[y_col]])
  if (family == "gaussian") {
    dat$.z <- data[[z_col]]; dat <- na.omit(dat)
    mod <- lm(.z ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y, data = dat)
  } else {
    dat$.s <- data[[success_col]]; dat$.f <- data[[failure_col]]; dat <- na.omit(dat)
    fam <- if (family == "binomial") binomial(link = "logit") else quasibinomial(link = "logit")
    mod <- glm(cbind(.s, .f) ~ .x + .y + I(.x^2) + I(.y^2) + .x:.y, family = fam, data = dat)
  }
  cf  <- coef(mod)
  H   <- matrix(c(2 * cf["I(.x^2)"], cf[".x:.y"], cf[".x:.y"], 2 * cf["I(.y^2)"]), 2, 2)
  eig <- abs(eigen(H, only.values = TRUE)$values)
  sup <- .angular_support(data, x_col, y_col)
  list(elongation = if (min(eig) > 0) max(eig) / min(eig) else NA_real_,
       theta_min = sup[["theta_min"]], theta_max = sup[["theta_max"]])
}


# ============================================================================
# STEP 4: FIT ALL 12 SURFACES (2 traits x 3 temps x 2 pops)
# ============================================================================

cat("\n================ FITTING 12 SURFACES ================\n\n")

surfaces <- list()
cell_id <- 0
for (temp in TEMPS_TO_USE) {
  for (pop in POPS_TO_USE) {
    cell_id <- cell_id + 1
    
    # --- Survival: binomial GLM ---
    surv_sub <- surv[surv$Temperature == temp & surv$Population == pop, ]
    key_s <- paste("survival", temp, pop, sep = "_")
    res_s <- bootstrap_surface(surv_sub, "Prot", "Carb", family = "quasibinomial",
                               success_col = "Total_Adults", failure_col = "dead_adults",
                               seed_offset = cell_id * 2 - 1)
    risk_s <- surface_risk_inputs(surv_sub, "Prot", "Carb", "quasibinomial",
                                  success_col = "Total_Adults", failure_col = "dead_adults")
    surfaces[[key_s]] <- c(res_s, risk_s, list(trait = "survival", temperature = temp, population = pop))
    cat(sprintf("[%s] theta=%.2f  fallback=%s  boot_fail=%d/%d\n",
                key_s, res_s$theta_hat, res_s$used_fallback, res_s$n_boot_fail, B_BOOT))
    
    # --- Wing size: gaussian OLS ---
    wing_sub <- wing[wing$Temperature == temp & wing$Population == pop, ]
    key_w <- paste("wingsize", temp, pop, sep = "_")
    res_w <- bootstrap_surface(wing_sub, "Prot", "Carb", family = "gaussian",
                               z_col = "WingSize", seed_offset = cell_id * 2)
    risk_w <- surface_risk_inputs(wing_sub, "Prot", "Carb", "gaussian", z_col = "WingSize")
    surfaces[[key_w]] <- c(res_w, risk_w, list(trait = "wingsize", temperature = temp, population = pop))
    cat(sprintf("[%s] theta=%.2f  fallback=%s  boot_fail=%d/%d\n",
                key_w, res_w$theta_hat, res_w$used_fallback, res_w$n_boot_fail, B_BOOT))
  }
}

cat(sprintf("\nTotal surfaces fitted: %d\n", length(surfaces)))


# ============================================================================
# STEP 5: BUILD THE FULL PAIRWISE ANGULAR TRADE-OFF MATRIX
# ============================================================================

cat("\n================ BUILDING PAIRWISE MATRIX ================\n\n")

surface_names <- names(surfaces)
N <- length(surface_names)
Theta_matrix    <- matrix(0, N, N, dimnames = list(surface_names, surface_names))
Theta_ci_lower  <- matrix(0, N, N, dimnames = list(surface_names, surface_names))
Theta_ci_upper  <- matrix(0, N, N, dimnames = list(surface_names, surface_names))

pair_results <- list()
pair_id <- 0
for (i in seq_len(N - 1)) {
  for (j in seq((i + 1), N)) {
    si <- surfaces[[surface_names[i]]]
    sj <- surfaces[[surface_names[j]]]
    
    theta_point <- abs(si$theta_hat - sj$theta_hat)
    
    # Unpaired bootstrap: combine independent draws from each surface.
    # Replicate b of surface i is the SAME draw in every pair that involves
    # surface i, so the dependence among the 66 entries (each surface enters
    # 11 pairs) is preserved: row b of the matrix is one coherent bootstrap
    # replicate of the whole Theta matrix (used in STEP 9B).
    diff_boot <- abs(si$theta_boot - sj$theta_boot)
    diff_boot <- diff_boot[!is.na(diff_boot)]
    ci <- if (length(diff_boot) >= 10) {
      quantile(diff_boot, c(0.025, 0.975))
    } else c(NA_real_, NA_real_)
    
    Theta_matrix[i, j]   <- Theta_matrix[j, i]   <- theta_point
    Theta_ci_lower[i, j] <- Theta_ci_lower[j, i] <- ci[1]
    Theta_ci_upper[i, j] <- Theta_ci_upper[j, i] <- ci[2]
    
    pair_id <- pair_id + 1
    pair_results[[pair_id]] <- data.frame(
      surface_1 = surface_names[i], surface_2 = surface_names[j],
      trait_1 = si$trait, trait_2 = sj$trait,
      temperature_1 = si$temperature, temperature_2 = sj$temperature,
      population_1 = si$population, population_2 = sj$population,
      theta_deg = theta_point,
      ci_lower = unname(ci[1]), ci_upper = unname(ci[2]),
      n_valid_boot = length(diff_boot)
    )
  }
}
pairwise_df <- do.call(rbind, pair_results)

cat(sprintf("Pairwise entries: %d (expected choose(%d,2) = %d)\n",
            nrow(pairwise_df), N, choose(N, 2)))


# ============================================================================
# STEP 6: SUPPLEMENTARY TABLE - ALL PAIRWISE ANGLES AND CIs
# ============================================================================

supp_table <- pairwise_df[order(pairwise_df$trait_1, pairwise_df$trait_2,
                                pairwise_df$temperature_1, pairwise_df$temperature_2), ]
supp_table[, c("theta_deg", "ci_lower", "ci_upper")] <-
  round(supp_table[, c("theta_deg", "ci_lower", "ci_upper")], 2)

write.csv(supp_table, file.path(OUT_DIR, "SuppTable4_TraitEnvMatrix.csv"), row.names = FALSE)
cat("\nSaved: SuppTable_TraitEnvMatrix.csv (", nrow(supp_table), "rows )\n")

print(head(supp_table, 10), row.names = FALSE)


# ============================================================================
# STEP 7: THE "HEADLINE" SUBSET - SURVIVAL vs WINGSIZE WITHIN THE SAME
# ENVIRONMENT (the 6 entries most directly comparable to a conventional
# single-pair trade-off analysis, e.g. as reported in the original paper)
# ============================================================================

cat("\n================ HEADLINE SUBSET: within-environment trait trade-off ================\n\n")

headline <- supp_table[supp_table$trait_1 != supp_table$trait_2 &
                         supp_table$temperature_1 == supp_table$temperature_2 &
                         supp_table$population_1  == supp_table$population_2, ]
headline <- headline[order(headline$temperature_1, headline$population_1), ]
print(headline[, c("temperature_1", "population_1", "theta_deg", "ci_lower", "ci_upper")],
      row.names = FALSE)

write.csv(headline, file.path(OUT_DIR, "Table_HeadlineTraitTradeoff.csv"), row.names = FALSE)
cat("\nSaved: Table_HeadlineTraitTradeoff.csv\n")


# ============================================================================
# STEP 7B: RELIABILITY SCREEN FOR THE HEADLINE PAIRS (risk factors)
# Same risk factors as nutrigon_check()/assess_ci_reliability(): maximum
# elongation, minimum distance of either optimum from the edge of its own
# design's angular support, and the angle difference. A k-NN coverage lookup
# is not reported here: the validation grids are Gaussian, whereas survival
# is a quasi-binomial GLM, so no matched grid exists for these pairs. Instead
# the pairs are screened against the risk zones identified in validation:
# near-zero angles (< 5 deg), where the unsigned-angle CI cannot be read as
# evidence of a difference or of alignment, and proximity to a design edge.
# ============================================================================

NEAR_ZERO_DEG <- 5
EDGE_RISK_DEG <- 3
screen <- do.call(rbind, lapply(seq_len(nrow(headline)), function(r) {
  s1 <- surfaces[[headline$surface_1[r]]]; s2 <- surfaces[[headline$surface_2[r]]]
  edge <- min(s1$theta_hat - s1$theta_min, s1$theta_max - s1$theta_hat,
              s2$theta_hat - s2$theta_min, s2$theta_max - s2$theta_hat)
  ang  <- abs(s1$theta_hat - s2$theta_hat)
  data.frame(temperature = headline$temperature_1[r], population = headline$population_1[r],
             angle_diff = ang, ci_lower = headline$ci_lower[r], ci_upper = headline$ci_upper[r],
             max_elongation = max(s1$elongation, s2$elongation),
             min_edge_distance = edge,
             screen = if (ang < NEAR_ZERO_DEG) {
               "NEAR-ZERO: CI not interpretable for difference or alignment; use equivalence test"
             } else if (edge < EDGE_RISK_DEG) {
               "Optimum near design edge: coverage may be below nominal"
             } else "Outside identified risk zones")
}))
cat("\n=== Reliability screen, headline survival-vs-wing-size pairs ===\n")
print(screen, row.names = FALSE, digits = 3)
write.csv(screen, file.path(OUT_DIR, "Table_HeadlineReliabilityScreen.csv"), row.names = FALSE)



# ============================================================================
# STEP 8: HIERARCHICAL CLUSTERING
# ============================================================================


library(ggplot2)
library(ggdendro)
library(ggrepel)

# Shared trait colours — same as the surface figures
TRAIT_COLS <- c("survival" = "#E69F00", "wingsize" = "#009E73")
TRAIT_LABS <- c("survival" = "Survival", "wingsize" = "Wing size")

# Readable short labels for dendrogram leaves
make_label <- function(x) {
  trait <- ifelse(grepl("^survival", x), "Survival", "Wing size")
  temp  <- sub(".*_(\\d{2})fluc.*", "\\1\u00b15\u00b0C", x)
  pop   <- sub(".*(Melbourne|Townsville)$", "\\1", x)
  paste0(trait, "\n", temp, "\n", pop)
}



cat("\n================ CLUSTERING ================\n\n")

dist_obj <- as.dist(Theta_matrix)
hc <- hclust(dist_obj, method = "average")

cat("Cluster order:\n")
print(hc$labels[hc$order])

# ============================================================================
# STEP 9: CLASSICAL MDS
# ============================================================================

mds <- cmdscale(dist_obj, k = 2, eig = TRUE)
mds_df <- data.frame(
  surface = surface_names,
  mds1 = mds$points[, 1], mds2 = mds$points[, 2],
  trait = sapply(surfaces, function(s) s$trait),
  temperature = sapply(surfaces, function(s) s$temperature),
  population = sapply(surfaces, function(s) s$population)
)
cat(sprintf("\nMDS eigenvalue fraction explained (first 2 axes): %.1f%%\n",
            100 * sum(mds$eig[1:2]) / sum(abs(mds$eig))))
cat(sprintf("MDS eigenvalue fraction explained by axis 1 alone: %.1f%%\n",
            100 * mds$eig[1] / sum(abs(mds$eig))))
# With two nutrients every optimum is described by ONE angle, so all entries of
# Theta are |theta_i - theta_j| and the configuration is intrinsically 1-D: MDS
# axis 2 is numerical noise. The 1-D ordering of the theta_i (STEP 9B) is the
# faithful representation; Theta/MDS become genuinely multidimensional only
# with 3+ nutrients.


# ============================================================================
# STEP 9B: BOOTSTRAP UNCERTAINTY FOR THE ORDERING AND THE CLUSTERING
# Each bootstrap replicate b gives one coherent replicate of all 12 optima
# (theta_i[b]) and hence of the whole Theta matrix (see STEP 5), so the
# dependence among the 66 entries is carried through to the clustering.
# ============================================================================

theta_boot_mat <- sapply(surfaces, function(s) s$theta_boot)   # B x 12
K_CLUST    <- 2
cl_point   <- cutree(hc, k = K_CLUST)
coph_point <- cophenetic(hc)
co_cluster <- matrix(0, N, N, dimnames = list(surface_names, surface_names))
coph_cor   <- numeric(0)
for (b in seq_len(nrow(theta_boot_mat))) {
  th <- theta_boot_mat[b, ]
  if (any(is.na(th))) next
  D_b  <- abs(outer(th, th, "-")); dimnames(D_b) <- list(surface_names, surface_names)
  hc_b <- hclust(as.dist(D_b), method = "average")
  cl_b <- cutree(hc_b, k = K_CLUST)
  co_cluster <- co_cluster + outer(cl_b, cl_b, "==")
  coph_cor <- c(coph_cor, cor(as.vector(cophenetic(hc_b)), as.vector(coph_point)))
}
n_boot_ok  <- length(coph_cor)
co_cluster <- co_cluster / n_boot_ok
cat(sprintf("\nClustering stability over %d complete bootstrap replicates:\n", n_boot_ok))
cat(sprintf("  cophenetic correlation with the point-estimate dendrogram: median %.3f [2.5%%-97.5%%: %.3f-%.3f]\n",
            median(coph_cor), quantile(coph_cor, 0.025), quantile(coph_cor, 0.975)))
stab <- sapply(surface_names, function(s) {
  mates <- setdiff(names(cl_point)[cl_point == cl_point[s]], s)
  if (length(mates) == 0) NA_real_ else mean(co_cluster[s, mates])
})
cat(sprintf("  per-surface co-clustering with its own point-estimate cluster (k = %d):\n", K_CLUST))
print(round(stab, 3))
write.csv(round(co_cluster, 3), file.path(OUT_DIR, "SuppTable_CoClustering.csv"))

# 1-D ordering of the optima with per-surface bootstrap CIs (replaces MDS)
theta1d_df <- data.frame(
  surface     = surface_names,
  trait       = sapply(surfaces, function(s) s$trait),
  temperature = sapply(surfaces, function(s) s$temperature),
  population  = sapply(surfaces, function(s) s$population),
  theta       = sapply(surfaces, function(s) s$theta_hat),
  lower       = apply(theta_boot_mat, 2, quantile, 0.025, na.rm = TRUE),
  upper       = apply(theta_boot_mat, 2, quantile, 0.975, na.rm = TRUE),
  cluster_stability = stab
)
theta1d_df$label <- paste0(ifelse(theta1d_df$trait == "survival", "Survival", "Wing size"), ", ",
                           sub("fluc", "\u00b15\u00b0C", theta1d_df$temperature), ", ",
                           theta1d_df$population)
theta1d_df$label <- factor(theta1d_df$label, levels = theta1d_df$label[order(theta1d_df$theta)])
write.csv(theta1d_df, file.path(OUT_DIR, "SuppTable_OptimumAngles_1D.csv"), row.names = FALSE)

p_theta1d <- ggplot(theta1d_df, aes(x = theta, y = label, colour = trait, shape = population)) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = c(survival = "#E69F00", wingsize = "#009E73"),
                      labels = c(survival = "Survival", wingsize = "Wing size"), name = "Trait") +
  scale_shape_manual(values = c(Melbourne = 16, Townsville = 17), name = "Population") +
  labs(x = "Angle of nutritional optimum (\u00b0, protein = 0\u00b0, carbohydrate = 90\u00b0)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.title = element_text(face = "bold"))
p_theta1d


# ============================================================================
# DENDROGRAM (ggplot2 via ggdendro)
# ============================================================================

dend_data   <- dendro_data(as.dendrogram(hc), type = "rectangle")
leaf_labels <- dend_data$labels
leaf_labels$short  <- make_label(as.character(leaf_labels$label))
leaf_labels$trait  <- ifelse(grepl("^survival", leaf_labels$label),
                             "survival", "wingsize")
leaf_labels$colour <- TRAIT_COLS[leaf_labels$trait]


p_dendro <- ggplot() +
  geom_segment(data = segment(dend_data),
               aes(x = x, y = y, xend = xend, yend = yend),
               colour = "grey30", linewidth = 0.5) +
  geom_text(data = leaf_labels,
            aes(x = x, y = -0.8, label = short, colour = trait),
            size = 3, hjust = 1, lineheight = 0.85) +
  scale_colour_manual(values = TRAIT_COLS,
                      labels = TRAIT_LABS,
                      name   = "Trait") +
  # Start axis at 0, add a little headroom at the top only
  scale_y_continuous(limits = c(NA, NA),
                     expand = expansion(mult = c(0, 0.05)),
                     breaks = pretty(c(0, max(segment(dend_data)$y)))) +
  coord_flip(clip = "off", ylim = c(0, max(segment(dend_data)$y) * 1.05)) +
  labs(x = NULL, y = "Angular separation (\u00b0)") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    panel.grid       = element_blank(),
    panel.border     = element_blank(),
    axis.line.x      = element_line(colour = "grey40", linewidth = 0.4),
    axis.text.x = element_text(size = 12, angle = 90, hjust = 1, vjust = 0.5),
    axis.title.x =  element_text(size = 14, face = "bold"),
    legend.position  = "right",
    legend.title     = element_text(size = 15),
    legend.text      = element_text(size = 12),
    # Add left margin so the labels (which extend outside clip) have room
    plot.margin      = margin(5, 10, 5, 80)
  )
p_dendro
ggsave(file.path(OUT_DIR, "Figure_Dendrogram.pdf"), p_dendro, width = 7, height = 6)
ggsave(file.path(OUT_DIR, "Figure_Dendrogram.png"), p_dendro, width = 7, height = 6, dpi = 300)






# ============================================================================
# MDS SCATTER WITH ELLIPSES
# ============================================================================

mds_df$trait_label <- TRAIT_LABS[mds_df$trait]
mds_df$temp_label  <- sub("fluc", "\u00b15\u00b0C", mds_df$temperature)
mds_df$is_anomaly  <- mds_df$surface == "survival_28fluc_Melbourne"

p_mds <- ggplot(mds_df, aes(x = mds1, y = mds2,
                            colour = trait, fill = trait)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.4) +
  stat_ellipse(aes(group = trait),
               type  = "norm", level = 0.70,
               geom  = "polygon",
               alpha = 0.08, linewidth = 0.5,
               linetype = "dashed") +
  geom_point(aes(shape = population), size = 4, alpha = 0.9) +
  geom_text_repel(aes(label = temp_label),
                  size          = 3.2,
                  colour        = "grey25",
                  box.padding   = 0.5,
                  point.padding = 0.35,
                  segment.colour = "grey65",
                  show.legend   = FALSE,
                  max.overlaps  = 20) +
  scale_colour_manual(values = TRAIT_COLS,
                      labels = TRAIT_LABS,
                      name   = "Trait") +
  scale_fill_manual(values   = TRAIT_COLS,
                    labels   = TRAIT_LABS,
                    name     = "Trait") +
  scale_shape_manual(values  = c("Melbourne" = 16, "Townsville" = 17),
                     name    = "Population") +
  labs(x = "MDS axis 1", y = "MDS axis 2") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.box      = "vertical",
    legend.title    = element_text(size = 12),
    legend.text     = element_text(size = 11),
    axis.text       = element_text(size = 11, colour = "black"),
    axis.title      = element_text(size = 14, face = "bold")
  )

p_mds
ggsave(file.path(OUT_DIR, "Figure_MDS.pdf"), p_mds, width = 7, height = 6)
ggsave(file.path(OUT_DIR, "Figure_MDS.png"), p_mds, width = 7, height = 6, dpi = 300)







# ========
# ---- Figure: headline subset with CIs -------------------------------------
# Format temperature labels to match the surface figures
headline$temp_label <- factor(
  headline$temperature_1,
  levels = c("18fluc", "25fluc", "28fluc"),
  labels = c("18 \u00b1 5\u00b0C", "25 \u00b1 5\u00b0C", "28 \u00b1 5\u00b0C")
)

p_headline <- ggplot(headline,
                     aes(x = temp_label, y = theta_deg,
                         colour = population_1, fill = population_1,
                         shape  = population_1,
                         ymin = ci_lower, ymax = ci_upper)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey60", linewidth = 0.5) +
  geom_linerange(position = position_dodge(0.35), linewidth = 0.8) +
  geom_point(position = position_dodge(0.35), size = 3.5, stroke = 0.8) +
  scale_colour_manual(values = c(Melbourne  = "#4477AA",
                                 Townsville = "#AA3377"),
                      name = "Population") +
  scale_fill_manual(values   = c(Melbourne  = "#4477AA",
                                 Townsville = "#AA3377"),
                    name = "Population") +
  scale_shape_manual(values  = c(Melbourne  = 16,
                                 Townsville = 17),
                     name = "Population") +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = "Temperature regime",
       y = "Angular separation (\u00b0)") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text  = element_text(size = 12, colour = "black"),
    axis.title = element_text(size = 15, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 11)
  )

p_headline
ggsave(file.path(OUT_DIR, "Figure_Headline_TradeOff.pdf"), p_headline, width = 6, height = 4.5)
ggsave(file.path(OUT_DIR, "Figure_Headline_TradeOff.png"), p_headline, width = 6, height = 4.5, dpi = 300)


cat("\n\n================ TRAIT x ENVIRONMENT MATRIX ANALYSIS COMPLETE ================\n")
cat("Full 66-pair supplementary table: SuppTable_TraitEnvMatrix.csv\n")
cat("Headline 6-pair subset: Table_HeadlineTraitTradeoff.csv\n")
cat("Objects in memory: Theta_matrix, Theta_ci_lower, Theta_ci_upper, pairwise_df,\n")
cat("                   mds_df, hc (hclust object), surfaces (list of 12 fits)\n")
cat("Plots: p_heatmap, p_mds, p_headline; plot(hc) for the dendrogram\n")












library(ggplot2)
library(ggrepel)      # for MDS temperature labels; install.packages("ggrepel") if needed
library(reshape2)      # for melt(); install.packages("reshape2") if needed

# ============================================================================
# SHARED SETUP
# ============================================================================

COL_SURVIVAL  <- "#E69F00"   # amber
COL_WINGSIZE  <- "#009E73"   # teal
COL_MELBOURNE <- "#4477AA"
COL_TOWNSVILLE <- "#AA3377"

theme_nutri <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold", size = base_size + 1),
      plot.subtitle    = element_text(size = base_size - 1, colour = "grey35"),
      legend.position  = "right"
    )
}

# Short, readable labels: "Surv 18\u00b15 Melb" instead of "survival_18fluc_Melbourne"
make_short_label <- function(x) {
  trait <- ifelse(grepl("^survival", x), "Surv", "Wing")
  temp  <- sub(".*_(\\d{2})fluc.*", "\\1\u00b15", x)
  pop   <- ifelse(grepl("Melbourne$", x), "Melb", "Town")
  paste(trait, temp, pop, sep = "  ")
}

surface_levels <- hc$labels[hc$order]
short_levels   <- make_short_label(surface_levels)


# ============================================================================
# FIGURE 2 — HEATMAP, ORDERED BY CLUSTERING, DIAGONAL MASKED
# ============================================================================

heat_df <- as.data.frame(as.table(Theta_matrix))
names(heat_df) <- c("surface_1", "surface_2", "theta_deg")

# Mask the diagonal (trivially zero, not informative) so it doesn't visually
# compete with the real off-diagonal structure
heat_df$theta_deg[heat_df$surface_1 == heat_df$surface_2] <- NA

heat_df$surface_1 <- factor(heat_df$surface_1, levels = surface_levels)
heat_df$surface_2 <- factor(heat_df$surface_2, levels = surface_levels)

# Flag the anomalous cell for a subtle highlight box (survival_28fluc_Melbourne
# clusters with the wing-size group rather than with other survival surfaces)
anomaly_id <- "survival_28fluc_Melbourne"
anomaly_pos <- which(surface_levels == anomaly_id)

p_heatmap <- ggplot(heat_df, aes(x = surface_1, y = surface_2, fill = theta_deg)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_tile(data = subset(heat_df, is.na(theta_deg)),
            fill = "grey92", colour = "white", linewidth = 0.5) +
  scale_fill_gradientn(
    colours  = c("#FFFFE5", "#FFF7BC", "#FEE391", "#FEC44F",
                 "#FE9929", "#D95F0E", "#993404"),
    na.value = "grey92",
    limits   = c(0, 46),
    name     = "Angular\nseparation\n(\u00b0)",
    guide    = guide_colourbar(barheight = unit(4, "cm"))
  ) +
  scale_x_discrete(labels = short_levels, expand = c(0, 0)) +
  scale_y_discrete(labels = short_levels, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title    = "Angular trade-off matrix across trait \u00d7 environment surfaces",
    subtitle = "Ordered by average-linkage hierarchical clustering  \u2022  diagonal masked (trivially zero)",
    x = NULL, y = NULL
  ) +
  theme_nutri(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8,
                               family = "mono"),
    axis.text.y = element_text(size = 8, family = "mono"),
    panel.grid  = element_blank(),
    panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.6)
  ) +
  # Highlight the row+column of the anomalous surface
  annotate("rect",
           xmin = anomaly_pos - 0.5, xmax = anomaly_pos + 0.5,
           ymin = 0.5, ymax = length(surface_levels) + 0.5,
           fill = NA, colour = "grey20", linewidth = 0.5, linetype = "22") +
  annotate("rect",
           xmin = 0.5, xmax = length(surface_levels) + 0.5,
           ymin = anomaly_pos - 0.5, ymax = anomaly_pos + 0.5,
           fill = NA, colour = "grey20", linewidth = 0.5, linetype = "22")

p_heatmap
ggsave(file.path(OUT_DIR, "MatrixFig_Heatmap.pdf"), p_heatmap, width = 8.5, height = 7.8)
ggsave(file.path(OUT_DIR, "MatrixFig_Heatmap.png"), p_heatmap, width = 8.5, height = 7.8, dpi = 300)


# ============================================================================
# DENDROGRAM — base R, leaf labels coloured by trait (no extra dependency)
# ============================================================================

dend <- as.dendrogram(hc)
leaf_trait <- ifelse(grepl("^survival", labels(dend)), COL_SURVIVAL, COL_WINGSIZE)

# Colour leaf labels by trait via dendrapply
colour_leaves <- function(node) {
  if (is.leaf(node)) {
    lab <- attr(node, "label")
    col <- if (grepl("^survival", lab)) COL_SURVIVAL else COL_WINGSIZE
    attr(node, "nodePar") <- list(lab.col = col, pch = NA)
    attr(node, "edgePar") <- list(col = col)
    attr(node, "label")   <- make_short_label(lab)   # short label, base R (no dendextend)
  }
  node
}
dend_coloured <- dendrapply(dend, colour_leaves)

pdf(file.path(OUT_DIR, "MatrixFig_Dendrogram.pdf"), width = 9, height = 5.5)
par(mar = c(8, 4, 3, 1))
plot(dend_coloured, main = "Hierarchical clustering of trait \u00d7 environment surfaces",
     xlab = "", sub = "", cex.main = 1.1)
legend("topright", legend = c("Survival", "Wing size"),
       text.col = c(COL_SURVIVAL, COL_WINGSIZE), bty = "n", cex = 0.9)
dev.off()


# ============================================================================
# FIGURE 3 — MDS SCATTER WITH TRAIT ELLIPSES
# ============================================================================

mds_df$trait_full <- ifelse(mds_df$trait == "survival", "Survival", "Wing size")
mds_df$pop_full    <- mds_df$population
mds_df$temp_label  <- sub("fluc", "\u00b1 5\u00b0C", mds_df$temperature)
mds_df$is_anomaly  <- mds_df$surface == anomaly_id

p_mds <- ggplot(mds_df, aes(x = mds1, y = mds2)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.4) +
  stat_ellipse(aes(colour = trait_full, group = trait_full),
               type = "norm", level = 0.7, linewidth = 0.7,
               linetype = "22", show.legend = FALSE) +
  geom_point(aes(colour = trait_full, shape = pop_full), size = 4.2, alpha = 0.9) +
  geom_point(data = subset(mds_df, is_anomaly),
             shape = 21, size = 6.5, colour = "grey20", stroke = 0.9, fill = NA) +
  geom_text_repel(aes(label = temp_label), size = 3, colour = "grey30",
                  box.padding = 0.5, point.padding = 0.35,
                  segment.colour = "grey70", segment.linewidth = 0.3,
                  max.overlaps = 20, show.legend = FALSE) +
  scale_colour_manual(values = c("Survival" = COL_SURVIVAL, "Wing size" = COL_WINGSIZE),
                      name = "Trait") +
  scale_shape_manual(values = c("Melbourne" = 16, "Townsville" = 17),
                     name = "Population") +
  labs(
    title    = "Nutritional optimum space: multidimensional scaling",
    subtitle = "Points close together share similar optimal protein:carbohydrate ratios  \u2022  ellipses = 70% trait envelope\nCircled point: survival optimum at 28\u00b15\u00b0C in Melbourne, positioned among the wing-size cluster",
    x = "MDS axis 1", y = "MDS axis 2"
  ) +
  theme_nutri(base_size = 12) +
  theme(legend.box = "vertical", plot.subtitle = element_text(lineheight = 1.15))

p_mds
ggsave(file.path(OUT_DIR, "MatrixFig_MDS.pdf"), p_mds, width = 8.5, height = 7)
ggsave(file.path(OUT_DIR, "MatrixFig_MDS.png"), p_mds, width = 8.5, height = 7, dpi = 300)









### surface overlaid










# ============================================================================
# STEP 1: LOAD DATA
# ============================================================================

surv_all <- read.csv(file.path(DATA_DIR, "survival_originaldata.csv"), stringsAsFactors = FALSE)
wing_all <- read.csv(file.path(DATA_DIR, "wingsizedata.csv"),          stringsAsFactors = FALSE)



surv_all <- surv_all[surv_all$Temperature %in% c("18fluc","25fluc","28fluc"), ]
wing_all <- wing_all[wing_all$Temperature %in% c("18fluc","25fluc","28fluc"), ]

TEMPS      <- c("18fluc", "25fluc", "28fluc")
POPS       <- c("Townsville", "Melbourne")   # Townsville top, Melbourne bottom, matching paper
TEMP_LABELS <- c("18fluc" = "18 \u00b1 5\u00b0C",
                 "25fluc" = "25 \u00b1 5\u00b0C",
                 "28fluc" = "28 \u00b1 5\u00b0C")
N_GRID <- 150

# ---- helper: regular grid clipped to convex hull -------------------------
grid_in_hull <- function(x, y, n = N_GRID) {
  gx  <- seq(min(x), max(x), length.out = n)
  gy  <- seq(min(y), max(y), length.out = n)
  grd <- expand.grid(Prot = gx, Carb = gy)
  hv  <- chull(x, y)
  hx  <- c(x[hv], x[hv[1]])
  hy  <- c(y[hv], y[hv[1]])
  ins <- rep(FALSE, nrow(grd))
  for (k in seq_len(length(hx) - 1)) {
    cond <- ((hy[k] > grd$Carb) != (hy[k+1] > grd$Carb)) &
      (grd$Prot < (hx[k+1]-hx[k])*(grd$Carb-hy[k])/(hy[k+1]-hy[k]) + hx[k])
    ins <- xor(ins, cond)
  }
  grd[ins, ]
}

# ---- helper: ratio lines (from origin through each unique ratio) ----------
ratio_lines <- function(data) {
  ratios <- unique(data[, c("Ratio","Prot","Carb")])
  # direction per ratio: use the mean P:C slope for that ratio
  do.call(rbind, lapply(unique(ratios$Ratio), function(r) {
    sub  <- ratios[ratios$Ratio == r, ]
    slope <- mean(sub$Carb / sub$Prot)
    xmax  <- max(data$Prot) * 1.05
    data.frame(Ratio = r,
               x0 = 0, y0 = 0,
               x1 = xmax, y1 = xmax * slope)
  }))
}

# ============================================================================
# BUILD ALL PANEL DATA IN ONE LOOP, COLLECT INTO SINGLE DATA FRAMES
# ============================================================================

all_surf   <- list()
all_region <- list()
all_opt    <- list()
all_hull   <- list()
all_rails  <- list()

for (trait in c("survival", "wingsize")) {
  raw <- if (trait == "survival") surv_all else wing_all
  
  for (pop in POPS) {
    for (temp in TEMPS) {
      sub <- raw[raw$Population == pop & raw$Temperature == temp, ]
      
      # Replace pred_fn and link_fn inside the loop with these:
      
      if (trait == "survival") {
        mod <- glm(cbind(Total_Adults, dead_adults) ~
                     Prot + Carb + I(Prot^2) + I(Carb^2) + Prot:Carb,
                   family = quasibinomial, data = sub)
        pred_fn <- function(grd)
          predict(mod, newdata = grd[, c("Prot","Carb")], type = "response")
        link_fn <- function(grd)
          predict(mod, newdata = grd[, c("Prot","Carb")], type = "link")
      } else {
        mod <- lm(WingSize ~ Prot + Carb + I(Prot^2) + I(Carb^2) + Prot:Carb,
                  data = sub)
        pred_fn <- function(grd)
          predict(mod, newdata = grd[, c("Prot","Carb")])
        link_fn <- pred_fn
      }
      
      grd        <- grid_in_hull(sub$Prot, sub$Carb)
      grd$pred   <- pred_fn(grd)
      grd$link   <- link_fn(grd)
      grd$trait  <- trait
      grd$pop    <- pop
      grd$temp   <- temp
      
      # peak region: top 5% of link scale
      cutoff     <- quantile(grd$link, 0.95)
      reg        <- grd[grd$link >= cutoff, ]
      reg_hull   <- reg[chull(reg$Prot, reg$Carb), ]
      reg_hull   <- rbind(reg_hull, reg_hull[1,])  # close polygon
      
      # optimum: the estimator's own optimum for this surface (STEP 4), so the
      # figure shows exactly the points the angles were computed from
      key_opt    <- paste(trait, temp, pop, sep = "_")
      opt_row    <- data.frame(Prot = surfaces[[key_opt]]$x, Carb = surfaces[[key_opt]]$y,
                               pred = NA_real_, link = NA_real_,
                               trait = trait, pop = pop, temp = temp)
      
      # design hull polygon
      hi         <- chull(sub$Prot, sub$Carb)
      hull_poly  <- sub[c(hi, hi[1]), c("Prot","Carb")]
      hull_poly$trait <- trait; hull_poly$pop <- pop; hull_poly$temp <- temp
      
      # rail lines
      rl         <- ratio_lines(sub)
      rl$trait   <- trait; rl$pop <- pop; rl$temp <- temp
      
      all_surf   <- c(all_surf,   list(grd))
      all_region <- c(all_region, list(reg_hull))
      all_opt    <- c(all_opt,    list(opt_row))
      all_hull   <- c(all_hull,   list(hull_poly))
      all_rails  <- c(all_rails,  list(rl))
    }
  }
}

surf_df   <- do.call(rbind, all_surf)
region_df <- do.call(rbind, all_region)
opt_df    <- do.call(rbind, all_opt)
hull_df   <- do.call(rbind, all_hull)
rails_df  <- do.call(rbind, all_rails)

# factor levels for facet order
surf_df$pop    <- factor(surf_df$pop,    levels = POPS)
surf_df$temp   <- factor(surf_df$temp,   levels = TEMPS, labels = TEMP_LABELS)
region_df$pop  <- factor(region_df$pop,  levels = POPS)
region_df$temp <- factor(region_df$temp, levels = TEMPS, labels = TEMP_LABELS)
opt_df$pop     <- factor(opt_df$pop,     levels = POPS)
opt_df$temp    <- factor(opt_df$temp,    levels = TEMPS, labels = TEMP_LABELS)
hull_df$pop    <- factor(hull_df$pop,    levels = POPS)
hull_df$temp   <- factor(hull_df$temp,   levels = TEMPS, labels = TEMP_LABELS)
rails_df$pop   <- factor(rails_df$pop,   levels = POPS)
rails_df$temp  <- factor(rails_df$temp,  levels = TEMPS, labels = TEMP_LABELS)

# ============================================================================
# FIGURE: SURVIVAL
# ============================================================================

surv_surf   <- surf_df[surf_df$trait == "survival", ]
surv_region <- region_df[region_df$trait == "survival", ]
surv_opt    <- opt_df[opt_df$trait == "survival", ]
surv_hull   <- hull_df[hull_df$trait == "survival", ]

p_surv <- ggplot(data = surv_surf,
                 aes(x = Prot, y = Carb, fill = pred)) +
  geom_tile(alpha = 0.9) +
  geom_contour(data = surv_surf,
               aes(x = Prot, y = Carb, z = pred),
               colour = "black",
               linewidth = 0.08) +
  geom_polygon(data = surv_hull,
               aes(x = Prot, y = Carb),
               fill = NA, colour = "black",
               linewidth = 0.5,
               inherit.aes = FALSE) +
  geom_polygon(data = surv_region,
               aes(x = Prot, y = Carb),
               fill = "red", colour = "grey50",
               alpha = 0.2, linewidth = 0.7,
               inherit.aes = FALSE) +
  geom_point(data = surv_opt,
             aes(x = Prot, y = Carb),
             fill = "red", colour = "grey40",
             shape = 21, size = 3, stroke = 1,
             inherit.aes = FALSE) +
  scale_fill_distiller(palette = "Spectral",
                       name = "Viability") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 600)) +
  facet_grid(pop ~ temp) +
  labs(x = "Protein (g/L)", y = "Carbohydrate (g/L)") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid   = element_blank(),
    strip.text   = element_text(face = "bold", size = 10),
    axis.text    = element_text(size = 8, colour = "black"),
    axis.title   = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text  = element_text(size = 8)
  )

p_surv
ggsave(file.path(OUT_DIR, "FigureS_Surfaces_Survival.pdf"), p_surv, width = 9, height = 6)
ggsave(file.path(OUT_DIR, "FigureS_Surfaces_Survival.png"), p_surv, width = 9, height = 6, dpi = 300)


# ============================================================================
# FIGURE: WING SIZE
# ============================================================================

wing_surf   <- surf_df[surf_df$trait == "wingsize", ]
wing_region <- region_df[region_df$trait == "wingsize", ]
wing_opt    <- opt_df[opt_df$trait == "wingsize", ]
wing_hull   <- hull_df[hull_df$trait == "wingsize", ]

summary(wing_surf$pred)
p_wing <- ggplot(data = wing_surf,
                 aes(x = Prot, y = Carb, fill = pred)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = pred),
               colour = "grey40",
               linewidth = 0.25) +
  geom_polygon(data = wing_hull,
               aes(x = Prot, y = Carb),
               fill = NA, colour = "black",
               linewidth = 0.6,
               inherit.aes = FALSE) +
  geom_polygon(data = wing_region,
               aes(x = Prot, y = Carb),
               fill = "red", colour = "grey50",
               alpha = 0.2, linewidth = 0.7,
               inherit.aes = FALSE) +
  geom_point(data = wing_opt,
             aes(x = Prot, y = Carb),
             fill = "red", colour = "grey40",
             shape = 21, size = 3, stroke = 1,
             inherit.aes = FALSE) +
  scale_fill_distiller(palette = "Spectral",
                       name = "Wing size\n(mm)") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 600)) +
  facet_grid(pop ~ temp) +
  labs(x = "Protein (g/L)", y = "Carbohydrate (g/L)") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid      = element_blank(),
    strip.text      = element_text(face = "bold", size = 10),
    axis.text       = element_text(size = 8, colour = "black"),
    axis.title      = element_text(size = 10),
    legend.position = "right",
    legend.title    = element_text(size = 9),
    legend.text     = element_text(size = 8)
  )
p_wing
ggsave(file.path(OUT_DIR, "FigureS_Surfaces_WingSize.pdf"), p_wing, width = 9, height = 6)
ggsave(file.path(OUT_DIR, "FigureS_Surfaces_WingSize.png"), p_wing, width = 9, height = 6, dpi = 300)





# ============================================================================
# FIGURE: BOTH PEAK REGIONS OVERLAID ON THE SAME HULL
# one panel per temperature x population, no surface fill
# ============================================================================

# Combine region and optimum data, adding a trait label for colour mapping
both_region <- rbind(
  transform(surv_region, trait_label = "Survival"),
  transform(wing_region, trait_label = "Wing size")
)

both_opt <- rbind(
  transform(surv_opt, trait_label = "Survival"),
  transform(wing_opt, trait_label = "Wing size")
)

# Use the survival hull as the design hull (identical for both traits
# since the same 25-diet design was used for both)
# but we need a single hull per panel — use surv_hull
design_hull <- surv_hull

# Colour scheme: survival = amber, wingsize = teal (matching the paper palette)
TRAIT_COLS <- c("Survival" = "#E69F00", "Wing size" = "#009E73")

p_overlay <- ggplot() +
  # Design hull border only, no fill
  geom_polygon(data = design_hull,
               aes(x = Prot, y = Carb),
               fill = NA, colour = "black",
               linewidth = 0.6) +
  # Peak region polygons, semi-transparent fill
  geom_polygon(data = both_region,
               aes(x = Prot, y = Carb,
                   fill = trait_label,
                   colour = trait_label,
                   group = interaction(trait_label, pop, temp)),
               alpha = 0.35, linewidth = 0.7,
               inherit.aes = FALSE) +
  # Optimum points
  geom_point(data = both_opt,
             aes(x = Prot, y = Carb,
                 fill = trait_label),
             colour = "grey20",
             shape = 21, size = 3, stroke = 0.9,
             inherit.aes = FALSE) +
  scale_fill_manual(values = TRAIT_COLS, name = "Trait") +
  scale_colour_manual(values = TRAIT_COLS, name = "Trait") +
  scale_x_continuous(expand = c(0.02, 0)) +
  scale_y_continuous(expand = c(0.02, 0), limits = c(0, 600)) +
  facet_grid(pop ~ temp) +
  labs(x = "Protein (g/L)", y = "Carbohydrate (g/L)") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid      = element_blank(),
    strip.text      = element_text(face = "bold", size = 14),
    axis.text       = element_text(size = 12, colour = "black"),
    axis.text.x       = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.title      = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.title    = element_text(size = 12),
    legend.text     = element_text(size =11)
  )

p_overlay
ggsave(file.path(OUT_DIR, "Figure_PeakRegions_Overlay.pdf"), p_overlay, width = 9, height = 6)
ggsave(file.path(OUT_DIR, "Figure_PeakRegions_Overlay.png"), p_overlay, width = 9, height = 6, dpi = 300)

# Saved for the figures/tables script (trait x environment figure)
saveRDS(list(p_overlay = p_overlay, p_headline = p_headline, p_dendro = p_dendro,
             p_theta1d = p_theta1d, p_mds = p_mds),
        file.path(OUT_DIR, "TraitEnv_plots.rds"))










