# =============================================================================
# Atelopus morphological evolution
# =============================================================================

library(dplyr)
library(ape)
library(mvMORPH)
library(ggplot2)
library(phytools)
library(nlme)

# =============================================================================
# 1. LOAD DATA AND TREE
# =============================================================================

data <- read.csv("Atelopus_morphology_data.csv", header = TRUE)
tree <- read.tree("Loetters_et_al_tree.nwk")

names(data)[names(data) == "Spp"]                            <- "Species"
names(data)[names(data) == "AVERAGE_of_Estimated_Elevation"] <- "Elevation"

lat <- read.csv("your_latitude.csv")
colnames(lat) <- c("Species", "Sex", "Latitude")
lat <- lat %>%
  mutate(
    Latitude = na_if(Latitude, "#DIV/0!"),
    Latitude = as.numeric(Latitude),
    Sex      = trimws(Sex)
  ) %>%
  filter(!is.na(Latitude))

data <- data %>%
  left_join(lat %>% select(Species, Sex, Latitude), by = c("Species", "Sex"))

cat("Rows:", nrow(data), "\n")
cat("Rows with latitude:", sum(!is.na(data$Latitude)), "\n")

# =============================================================================
# 2. DEFINE VARIABLES
# =============================================================================

svl_var <- "AVERAGE_of_SVL"

raw_traits <- c(
  "AVERAGE_of_TIBL", "AVERAGE_of_FOOT", "AVERAGE_of_HSLQ",
  "AVERAGE_of_HDWD", "AVERAGE_of_ITOR", "AVERAGE_of_ITNA",
  "AVERAGE_of_HAND", "AVERAGE_of_SW"
)
raw_traits <- raw_traits[raw_traits %in% names(data)]

bioclims <- c(
  "AVERAGE_of_wc2.1_10m_bio_1",  "AVERAGE_of_wc2.1_10m_bio_2",
  "AVERAGE_of_wc2.1_10m_bio_3",  "AVERAGE_of_wc2.1_10m_bio_4",
  "AVERAGE_of_wc2.1_10m_bio_12", "AVERAGE_of_wc2.1_10m_bio_14",
  "AVERAGE_of_wc2.1_10m_bio_15", "AVERAGE_of_wc2.1_10m_bio_18"
)
bioclims <- bioclims[bioclims %in% names(data)]

bio_labels <- c(
  "AVERAGE_of_wc2.1_10m_bio_1"  = "BIO1 (Mean annual temp)",
  "AVERAGE_of_wc2.1_10m_bio_2"  = "BIO2 (Diurnal temp range)",
  "AVERAGE_of_wc2.1_10m_bio_3"  = "BIO3 (Isothermality)",
  "AVERAGE_of_wc2.1_10m_bio_4"  = "BIO4 (Temp seasonality)",
  "AVERAGE_of_wc2.1_10m_bio_12" = "BIO12 (Annual precip)",
  "AVERAGE_of_wc2.1_10m_bio_14" = "BIO14 (Driest month precip)",
  "AVERAGE_of_wc2.1_10m_bio_15" = "BIO15 (Precip seasonality)",
  "AVERAGE_of_wc2.1_10m_bio_18" = "BIO18 (Warmest quarter precip)"
)

# =============================================================================
# 3. SIZE CORRECTION
# =============================================================================

size_correct_traits <- function(df, svl_col, traits) {
  df$log10_SVL <- log10(as.numeric(df[[svl_col]]))
  for (trait in traits) {
    log_col <- paste0("log10_", trait)
    sc_col  <- paste0("SC_", trait)
    df[[log_col]] <- log10(as.numeric(df[[trait]]))
    valid <- !is.na(df$log10_SVL) & !is.na(df[[log_col]])
    if (sum(valid) >= 5) {
      lm_fit        <- lm(as.formula(paste0(log_col, " ~ log10_SVL")), data = df[valid, ])
      df[[sc_col]]  <- NA_real_
      df[valid, sc_col] <- residuals(lm_fit)
    } else {
      cat("WARNING: insufficient data for", trait, "\n")
      df[[sc_col]] <- NA_real_
    }
  }
  return(df)
}

data_females <- data %>% filter(Sex == "F")
data_males   <- data %>% filter(Sex == "M")
data_females <- size_correct_traits(data_females, svl_var, raw_traits)
data_males   <- size_correct_traits(data_males,   svl_var, raw_traits)

# =============================================================================
# 4. BUILD TRAIT MATRICES
# =============================================================================

build_trait_matrix <- function(df, raw_traits) {
  trait_list <- list()
  trait_list[["log10_SVL"]] <- as.numeric(df$log10_SVL)
  for (trait in raw_traits) {
    sc_col <- paste0("SC_", trait)
    if (sc_col %in% names(df))
      trait_list[[paste0("SC_", gsub("AVERAGE_of_", "", trait))]] <- as.numeric(df[[sc_col]])
  }
  mat <- do.call(cbind, trait_list)
  rownames(mat) <- df$Species
  storage.mode(mat) <- "numeric"
  return(mat)
}

trait_matrix_f <- build_trait_matrix(data_females, raw_traits)
trait_matrix_m <- build_trait_matrix(data_males,   raw_traits)

cat("Females:", nrow(trait_matrix_f), "x", ncol(trait_matrix_f), "\n")
cat("Males:  ", nrow(trait_matrix_m), "x", ncol(trait_matrix_m), "\n")

# =============================================================================
# 5. TREE-DATA MATCHING
# =============================================================================

match_data_tree <- function(trait_matrix, tree_obj) {
  sp <- rownames(trait_matrix)
  if (any(grepl(" ", sp))) { sp <- gsub(" ", "_", sp); rownames(trait_matrix) <- sp }
  common       <- intersect(sp, tree_obj$tip.label)
  if (length(common) == 0) stop("No matching species found!")
  trait_matrix <- trait_matrix[common, , drop = FALSE]
  tree_obj     <- keep.tip(tree_obj, common)
  ok           <- complete.cases(trait_matrix)
  trait_matrix <- trait_matrix[ok, , drop = FALSE]
  tree_obj     <- keep.tip(tree_obj, rownames(trait_matrix))
  cat("Retained:", nrow(trait_matrix), "species\n")
  return(list(trait_matrix = trait_matrix, tree = tree_obj))
}

cat("\nFEMALES:\n"); matched_f <- match_data_tree(trait_matrix_f, tree)
trait_matrix_f_matched <- matched_f$trait_matrix; tree_f <- matched_f$tree

cat("\nMALES:\n");   matched_m <- match_data_tree(trait_matrix_m, tree)
trait_matrix_m_matched <- matched_m$trait_matrix; tree_m <- matched_m$tree

data_females_matched <- data_females %>%
  filter(Species %in% rownames(trait_matrix_f_matched)) %>%
  slice(match(rownames(trait_matrix_f_matched), Species))

data_males_matched <- data_males %>%
  filter(Species %in% rownames(trait_matrix_m_matched)) %>%
  slice(match(rownames(trait_matrix_m_matched), Species))

# =============================================================================
# 6. HELPER FUNCTIONS
# =============================================================================

compute_bic <- function(fit, n, model_name, n_pred, n_traits) {
  k <- n_traits * (n_pred + 1) +
       n_traits * (n_traits + 1) / 2 +
       switch(model_name, BM = 0, EB = 1, OU = 1, lambda = 1)
  return(-2 * fit$logLik + k * log(n))
}

fit_all_models <- function(trait_matrix, predictors_df, tree_obj, label,
                            penalty = NULL, lambda_cv = FALSE) {
  cat("\n", strrep("=", 60), "\n", label, "\n", strrep("=", 60), "\n", sep = "")
  cat("Traits:", ncol(trait_matrix), "| Species:", nrow(trait_matrix), "\n")

  intercept_only <- is.null(predictors_df)
  n_pred <- if (intercept_only) 0L else ncol(predictors_df)

  if (!intercept_only) {
    common        <- Reduce(intersect, list(rownames(trait_matrix),
                                            rownames(predictors_df),
                                            tree_obj$tip.label))
    trait_matrix  <- trait_matrix[common, , drop = FALSE]
    predictors_df <- predictors_df[common, , drop = FALSE]
    tree_obj      <- keep.tip(tree_obj, common)
    ok            <- complete.cases(trait_matrix) & complete.cases(predictors_df)
  } else {
    common       <- intersect(rownames(trait_matrix), tree_obj$tip.label)
    trait_matrix <- trait_matrix[common, , drop = FALSE]
    tree_obj     <- keep.tip(tree_obj, common)
    ok           <- complete.cases(trait_matrix)
  }
  trait_matrix  <- trait_matrix[ok, , drop = FALSE]
  if (!intercept_only) predictors_df <- predictors_df[ok, , drop = FALSE]
  tree_obj <- keep.tip(tree_obj, rownames(trait_matrix))
  if (nrow(trait_matrix) < 5) { cat("Insufficient data\n"); return(NULL) }

  resp <- paste(colnames(trait_matrix), collapse = ", ")
  rhs  <- if (intercept_only) "1" else paste(colnames(predictors_df), collapse = " + ")
  fml  <- as.formula(paste0("cbind(", resp, ") ~ ", rhs))
  dat  <- if (intercept_only) as.data.frame(trait_matrix) else
    cbind(as.data.frame(trait_matrix), predictors_df)

  models <- c("BM", "EB", "OU", "lambda"); results <- list()

  for (mod in models) {
    cat("  Fitting", mod, "...\n")
    args <- list(fml, data = dat, tree = tree_obj, model = mod, method = "LL")
    if (!is.null(penalty)) { args$penalty <- penalty; if (lambda_cv) args$lambda <- "CV" }
    fit <- tryCatch(do.call(mvgls, args),
                    error = function(e) { cat("  [", mod, "] Error:", e$message, "\n"); NULL })
    if (!is.null(fit)) {
      bic <- compute_bic(fit, nrow(trait_matrix), mod, n_pred, ncol(trait_matrix))
      results[[mod]] <- list(fit = fit, bic = bic)
      cat("  [", mod, "] BIC:", round(bic, 2), "\n")
    }
  }

  if (length(results) == 0) { cat("ERROR: no models converged\n"); return(NULL) }
  bic_vals <- sapply(results, `[[`, "bic")
  best     <- names(which.min(bic_vals))
  cat("Best model:", best, "\n")

  list(best_model = best, best_fit = results[[best]]$fit,
       all_results = results, bic_vals = bic_vals)
}

run_climate_lasso <- function(trait_matrix, climate_df, tree_obj, sex_label) {
  common       <- Reduce(intersect, list(rownames(trait_matrix),
                                         rownames(climate_df), tree_obj$tip.label))
  trait_matrix <- trait_matrix[common, , drop = FALSE]
  climate_df   <- climate_df[common, , drop = FALSE]
  tree_obj     <- keep.tip(tree_obj, common)
  ok           <- complete.cases(trait_matrix, climate_df)
  trait_matrix <- trait_matrix[ok, , drop = FALSE]
  climate_df   <- climate_df[ok, , drop = FALSE]
  tree_obj     <- keep.tip(tree_obj, rownames(trait_matrix))
  if (nrow(trait_matrix) < 5) { cat(sex_label, "- insufficient sample\n"); return(NULL) }

  if (nzchar(sex_label))
    cat("\n", sex_label, "| Species:", nrow(trait_matrix),
        "| Predictors:", ncol(climate_df), "\n")

  resp    <- paste(colnames(trait_matrix), collapse = ", ")
  rhs     <- paste(colnames(climate_df), collapse = " + ")
  fml     <- as.formula(paste0("cbind(", resp, ") ~ ", rhs))
  dat     <- cbind(as.data.frame(trait_matrix), climate_df)
  models  <- c("BM", "EB", "OU", "lambda"); results <- list()

  for (mod in models) {
    if (nzchar(sex_label)) cat("  Fitting LASSO |", mod, "...\n")
    fit <- tryCatch(
      mvgls(fml, data = dat, tree = tree_obj,
            model = mod, method = "LL", penalty = "LASSO", lambda = "CV"),
      error = function(e) { if (nzchar(sex_label)) cat("  [", mod, "] Error:", e$message, "\n"); NULL }
    )
    if (!is.null(fit)) {
      bic <- compute_bic(fit, nrow(trait_matrix), mod, ncol(climate_df), ncol(trait_matrix))
      results[[mod]] <- list(fit = fit, bic = bic)
      if (nzchar(sex_label)) cat("  [", mod, "] BIC:", round(bic, 2), "\n")
    }
  }

  if (length(results) == 0) { cat("ERROR: no models converged\n"); return(NULL) }
  bic_vals <- sapply(results, `[[`, "bic")
  best     <- names(which.min(bic_vals))
  if (nzchar(sex_label)) { cat("Best model:", best, "\n\n"); print(summary(results[[best]]$fit)) }

  list(best_model = best, best_fit = results[[best]]$fit,
       all_results = results, bic_vals = bic_vals)
}

run_univariate_pgls <- function(trait_matrix, predictor_df, tree_obj,
                                 best_model, sex_label) {
  cat("\n--- Univariate PGLS:", sex_label, "---\n")
  pred_name <- colnames(predictor_df)[1]
  traits    <- colnames(trait_matrix)
  results   <- data.frame(trait = traits, coef = NA_real_, p_raw = NA_real_,
                           stringsAsFactors = FALSE)

  get_cor <- function(model, tree, form) {
    switch(model,
           "lambda" = corPagel(1,    phy = tree, fixed = FALSE, form = form),
           "BM"     = corBrownian(   phy = tree,                form = form),
           "OU"     = corMartins(1,  phy = tree, fixed = FALSE, form = form),
           "EB"     = corBlomberg(1, phy = tree, fixed = FALSE, form = form),
           corPagel(1, phy = tree, fixed = FALSE, form = form))
  }

  for (i in seq_along(traits)) {
    tr  <- traits[i]
    dat <- data.frame(trait     = trait_matrix[, tr],
                      predictor = predictor_df[, 1],
                      species   = rownames(trait_matrix),
                      row.names = rownames(trait_matrix))
    colnames(dat)[2] <- pred_name
    common   <- intersect(rownames(dat), tree_obj$tip.label)
    dat      <- dat[common, , drop = FALSE]
    tree_sub <- keep.tip(tree_obj, common)
    ok       <- complete.cases(dat[, c("trait", pred_name)])
    dat      <- dat[ok, , drop = FALSE]
    tree_sub <- keep.tip(tree_sub, rownames(dat))
    sp_var   <- as.formula("~ species")
    cor_s    <- tryCatch(get_cor(best_model, tree_sub, sp_var),
                          error = function(e) corPagel(1, phy = tree_sub,
                                                        fixed = FALSE, form = sp_var))
    fml <- as.formula(paste0("trait ~ ", pred_name))
    fit <- tryCatch(
      suppressWarnings(gls(fml, data = dat, correlation = cor_s, method = "REML")),
      error = function(e) {
        cor_f <- tryCatch(corPagel(0.5, phy = tree_sub, fixed = TRUE, form = sp_var),
                           error = function(e2) NULL)
        if (!is.null(cor_f))
          tryCatch(suppressWarnings(gls(fml, data = dat, correlation = cor_f, method = "REML")),
                   error = function(e2) NULL)
        else NULL
      }
    )
    if (!is.null(fit)) {
      s                <- summary(fit)
      results$coef[i]  <- round(s$tTable[pred_name, "Value"],   6)
      results$p_raw[i] <- round(s$tTable[pred_name, "p-value"], 4)
    }
  }
  cat("Results (raw p-values):\n"); print(results)
  return(results)
}

clean_trait <- function(x) {
  x <- gsub("SC_AVERAGE_of_|SC_", "", x)
  x <- gsub("log10_SVL", "SVL", x)
  x
}

# =============================================================================
# 7. GLOBAL MODEL COMPARISON
# =============================================================================

cat("\n########## STEP 1: GLOBAL MODEL COMPARISON ##########\n")
global_f <- fit_all_models(trait_matrix_f_matched, NULL, tree_f, "FEMALES - intercept-only")
global_m <- fit_all_models(trait_matrix_m_matched, NULL, tree_m, "MALES - intercept-only")

# =============================================================================
# 8. MORPHOLOGY ~ ELEVATION
# =============================================================================

cat("\n########## STEP 2: MORPHOLOGY ~ ELEVATION ##########\n")

elev_f <- data.frame(log10_Elevation = log10(as.numeric(data_females_matched$Elevation)),
                     row.names = rownames(trait_matrix_f_matched))
elev_m <- data.frame(log10_Elevation = log10(as.numeric(data_males_matched$Elevation)),
                     row.names = rownames(trait_matrix_m_matched))

elev_reg_f <- fit_all_models(trait_matrix_f_matched, elev_f, tree_f,
                              "FEMALES - morphology ~ log10(Elevation)")
elev_reg_m <- fit_all_models(trait_matrix_m_matched, elev_m, tree_m,
                              "MALES - morphology ~ log10(Elevation)")

cat("\nRobustness - Females: global =", global_f$best_model,
    "| elevation =", elev_reg_f$best_model, "\n")
cat("Robustness - Males:   global =", global_m$best_model,
    "| elevation =", elev_reg_m$best_model, "\n")

cat("\nFEMALES:\n"); print(summary(elev_reg_f$best_fit))
cat("\nMALES:\n");   print(summary(elev_reg_m$best_fit))

cat("\n--- Permutation MANOVA ---\n")
manova_elev_f <- manova.gls(elev_reg_f$best_fit, test = "Wilks", nperm = 999)
cat("\nFEMALES:\n"); print(manova_elev_f)
manova_elev_m <- manova.gls(elev_reg_m$best_fit, test = "Wilks", nperm = 999)
cat("\nMALES:\n");   print(manova_elev_m)

cat("\n--- Univariate PGLS ---\n")
uni_elev_f <- run_univariate_pgls(trait_matrix_f_matched, elev_f,
                                   tree_f, elev_reg_f$best_model, "FEMALES")
uni_elev_m <- run_univariate_pgls(trait_matrix_m_matched, elev_m,
                                   tree_m, elev_reg_m$best_model, "MALES")

# =============================================================================
# 9. MORPHOLOGY ~ LATITUDE
# =============================================================================

cat("\n########## STEP 3: MORPHOLOGY ~ LATITUDE ##########\n")

lat_f <- data.frame(Abs_Latitude = abs(as.numeric(data_females_matched$Latitude)),
                    row.names    = rownames(trait_matrix_f_matched))
lat_m <- data.frame(Abs_Latitude = abs(as.numeric(data_males_matched$Latitude)),
                    row.names    = rownames(trait_matrix_m_matched))

cat("Females with latitude:", sum(!is.na(lat_f$Abs_Latitude)), "\n")
cat("Males with latitude:  ", sum(!is.na(lat_m$Abs_Latitude)), "\n")

lat_reg_f <- fit_all_models(trait_matrix_f_matched, lat_f, tree_f,
                             "FEMALES - morphology ~ Abs_Latitude")
lat_reg_m <- fit_all_models(trait_matrix_m_matched, lat_m, tree_m,
                             "MALES - morphology ~ Abs_Latitude")

cat("\nFEMALES:\n"); print(summary(lat_reg_f$best_fit))
cat("\nMALES:\n");   print(summary(lat_reg_m$best_fit))

cat("\n--- Permutation MANOVA ---\n")
manova_lat_f <- manova.gls(lat_reg_f$best_fit, test = "Wilks", nperm = 999)
cat("\nFEMALES:\n"); print(manova_lat_f)
manova_lat_m <- manova.gls(lat_reg_m$best_fit, test = "Wilks", nperm = 999)
cat("\nMALES:\n");   print(manova_lat_m)

cat("\n--- Univariate PGLS ---\n")
uni_lat_f <- run_univariate_pgls(trait_matrix_f_matched, lat_f,
                                  tree_f, lat_reg_f$best_model, "FEMALES")
uni_lat_m <- run_univariate_pgls(trait_matrix_m_matched, lat_m,
                                  tree_m, lat_reg_m$best_model, "MALES")

# =============================================================================
# 10. COLLINEARITY: ELEVATION AND LATITUDE vs BIOCLIM
# =============================================================================

cat("\n########## STEP 4: COLLINEARITY ##########\n")

# Elevation vs bioclim
cor_data_elev <- data[complete.cases(data[, c("Elevation", bioclims)]), ]
cor_elev <- cor(
  cbind(log10_Elevation = log10(as.numeric(cor_data_elev$Elevation)),
        cor_data_elev[, bioclims]),
  use = "complete.obs"
)
cat("Correlations: log10(Elevation) vs bioclim\n")
print(round(cor_elev["log10_Elevation", ], 2))

# Latitude vs bioclim
cor_data_lat <- data[complete.cases(data[, c("Latitude", bioclims)]), ]
cor_lat_mat  <- cor(
  cbind(Latitude = as.numeric(cor_data_lat$Latitude),
        cor_data_lat[, bioclims]),
  use = "complete.obs"
)
cat("\nCorrelations: Latitude vs bioclim\n")
print(round(cor_lat_mat["Latitude", ], 2))

# Elevation vs latitude
common_elev_lat <- data[complete.cases(data[, c("Elevation", "Latitude")]), ]
cor_elev_lat    <- cor(log10(as.numeric(common_elev_lat$Elevation)),
                        as.numeric(common_elev_lat$Latitude),
                        use = "complete.obs")
cat("\nCorrelation: log10(Elevation) vs Latitude =", round(cor_elev_lat, 2), "\n")

cat("\nVariables collinear with elevation or latitude (|r| >= 0.7):\n")
elev_row <- cor_elev["log10_Elevation", names(bio_labels)]
lat_row  <- cor_lat_mat["Latitude",     names(bio_labels)]
flag_df  <- data.frame(
  Variable      = bio_labels,
  r_elevation   = round(elev_row, 2),
  r_latitude    = round(lat_row,  2),
  flag_elev     = abs(elev_row) >= 0.7,
  flag_lat      = abs(lat_row)  >= 0.7
)
print(flag_df)

# =============================================================================
# 11. MORPHOLOGY ~ CLIMATE (LASSO)
# =============================================================================

cat("\n########## STEP 5: MORPHOLOGY ~ CLIMATE (LASSO) ##########\n")

climate_f <- data_females_matched[, bioclims, drop = FALSE]
rownames(climate_f) <- rownames(trait_matrix_f_matched)
climate_m <- data_males_matched[, bioclims, drop = FALSE]
rownames(climate_m) <- rownames(trait_matrix_m_matched)

lasso_f <- run_climate_lasso(trait_matrix_f_matched, climate_f, tree_f, "FEMALES")
lasso_m <- run_climate_lasso(trait_matrix_m_matched, climate_m, tree_m, "MALES")

cat("\nRobustness - Females: global =", global_f$best_model,
    "| LASSO =", lasso_f$best_model, "\n")
cat("Robustness - Males:   global =", global_m$best_model,
    "| LASSO =", lasso_m$best_model, "\n")

cat("\n--- Permutation MANOVA ---\n")
manova_lasso_f <- manova.gls(lasso_f$best_fit, test = "Wilks", nperm = 999)
cat("\nFEMALES:\n"); print(manova_lasso_f)
manova_lasso_m <- manova.gls(lasso_m$best_fit, test = "Wilks", nperm = 999)
cat("\nMALES:\n");   print(manova_lasso_m)

# =============================================================================
# 12. SEX x CLIMATE INTERACTION
# =============================================================================

cat("\n########## STEP 6: SEX x CLIMATE INTERACTION ##########\n")

species_ref <- Reduce(intersect, list(
  rownames(trait_matrix_f_matched), rownames(trait_matrix_m_matched),
  tree_f$tip.label, tree_m$tip.label
))
cat("Shared species:", length(species_ref), "\n")

tree_ref      <- keep.tip(tree_f, species_ref)
tm_f_ref      <- trait_matrix_f_matched[species_ref, , drop = FALSE]
tm_m_ref      <- trait_matrix_m_matched[species_ref, , drop = FALSE]
climate_f_ref <- climate_f[species_ref, , drop = FALSE]
climate_m_ref <- climate_m[species_ref, , drop = FALSE]
trait_cols    <- colnames(tm_f_ref)

lasso_f_ref <- run_climate_lasso(tm_f_ref, climate_f_ref, tree_ref, "FEMALES (shared)")
lasso_m_ref <- run_climate_lasso(tm_m_ref, climate_m_ref, tree_ref, "MALES (shared)")

coef_f <- lasso_f_ref$best_fit$coefficients; rownames(coef_f) <- c("(Intercept)", bioclims)
coef_m <- lasso_m_ref$best_fit$coefficients; rownames(coef_m) <- c("(Intercept)", bioclims)
coef_diff <- coef_f[bioclims, ] - coef_m[bioclims, ]
cat("\nCoefficient differences (F - M):\n"); print(round(coef_diff, 5))

obs_bio_dist <- apply(coef_diff, 1, function(row) sqrt(sum(row^2)))

set.seed(42)
n_perm         <- 999
perm_bio_dists <- matrix(NA, nrow = n_perm, ncol = length(bioclims),
                          dimnames = list(NULL, bioclims))
cat("Running permutation test (", n_perm, "iterations)...\n")

for (i in seq_len(n_perm)) {
  combined_clim <- rbind(climate_f_ref, climate_m_ref)
  shuf          <- sample(nrow(combined_clim))
  perm_f        <- combined_clim[shuf[seq_len(length(species_ref))], , drop = FALSE]
  perm_m        <- combined_clim[shuf[seq(length(species_ref) + 1,
                                           nrow(combined_clim))], , drop = FALSE]
  rownames(perm_f) <- species_ref
  rownames(perm_m) <- species_ref
  fit_pf <- tryCatch(run_climate_lasso(tm_f_ref, perm_f, tree_ref, ""), error = function(e) NULL)
  fit_pm <- tryCatch(run_climate_lasso(tm_m_ref, perm_m, tree_ref, ""), error = function(e) NULL)
  if (!is.null(fit_pf) && !is.null(fit_pm)) {
    cf <- fit_pf$best_fit$coefficients; rownames(cf) <- c("(Intercept)", bioclims)
    cm <- fit_pm$best_fit$coefficients; rownames(cm) <- c("(Intercept)", bioclims)
    d  <- cf[bioclims, ] - cm[bioclims, ]
    perm_bio_dists[i, ] <- apply(d, 1, function(row) sqrt(sum(row^2)))
  }
  if (i %% 100 == 0) cat("  Permutation", i, "/", n_perm, "\n")
}

climate_sex_results <- data.frame(
  Bioclim  = bioclims,
  Label    = bio_labels[bioclims],
  Obs_dist = obs_bio_dist,
  p_perm   = NA_real_,
  stringsAsFactors = FALSE
)
for (j in seq_along(bioclims)) {
  valid <- perm_bio_dists[!is.na(perm_bio_dists[, j]), j]
  climate_sex_results$p_perm[j] <- mean(valid >= obs_bio_dist[j])
}
cat("\n--- Sex x climate results ---\n")
print(climate_sex_results[, c("Label", "Obs_dist", "p_perm")])


# =============================================================================
# 13. ANCESTRAL TRAIT TREES
# =============================================================================

trait_palette <- c("#8702d4", "#9d30db", "#c17de8",
                   "#ffffff", "#eb818b", "#de3747", "#d60215")

create_trait_contMap <- function(tree, data, trait_col, trait_label, sex_label) {
  cat("\n--- Trait tree:", sex_label, "|", trait_label, "---\n")
  trait_values <- setNames(as.numeric(data[[trait_col]]), data$Species)
  trait_values <- trait_values[!is.na(trait_values)]
  tree_pruned  <- keep.tip(tree, intersect(names(trait_values), tree$tip.label))
  trait_values <- trait_values[tree_pruned$tip.label]
  cat("  Species:", length(trait_values), "\n")
  tree_ultra <- force.ultrametric(tree_pruned, method = "extend")
  contmap    <- contMap(tree_ultra, trait_values, plot = FALSE)
  contmap    <- setMap(contmap, colors = trait_palette)
  plot(contmap, fsize = 0.55, lwd = 3,
       legend = 0.7 * max(nodeHeights(tree_ultra)), outline = TRUE)
  title(main = paste(sex_label, "-", trait_label), cex.main = 0.9, font.main = 2)
}

png("Figure4_trait_trees.png", width = 14, height = 16, units = "in", res = 300)
par(mfrow = c(2, 2), mar = c(2, 1, 3, 1), oma = c(1, 1, 3, 1))
create_trait_contMap(tree_f, data_females_matched, "log10_SVL",          "log10(SVL)", "Females")
mtext("(A)", side = 3, line = 0.5, adj = 0, cex = 0.9, font = 2)
create_trait_contMap(tree_f, data_females_matched, "SC_AVERAGE_of_TIBL", "SC_TIBL",    "Females")
mtext("(B)", side = 3, line = 0.5, adj = 0, cex = 0.9, font = 2)
create_trait_contMap(tree_m, data_males_matched,   "log10_SVL",          "log10(SVL)", "Males")
mtext("(C)", side = 3, line = 0.5, adj = 0, cex = 0.9, font = 2)
create_trait_contMap(tree_m, data_males_matched,   "SC_AVERAGE_of_TIBL", "SC_TIBL",    "Males")
mtext("(D)", side = 3, line = 0.5, adj = 0, cex = 0.9, font = 2)
dev.off()
cat("Saved: Figure4_trait_trees.png\n")

cat("\n=== DONE ===\n")
