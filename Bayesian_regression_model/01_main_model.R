# =============================================================================
# Comparison of three temperature-indicator models (INLA - spatiotemporal effects)
# Model 1: Annual_mean_temperature_celsius
# Model 2: Hottest_Quarter_Temp
# Model 3: Coldest_Quarter_Temp
# Common covariates: Temperature_annual_range_celsius, Annual_mean_precipitation_mm,
#                    Coefficient_of_precipitation_variation, Total_Antifungal_J02D01BADID,
#                    Total_pesticides_per_cropland_area_kgha, azole_new_kgha,
#                    GDP_per_capita_current_USD, Databank_factor_PC1
# Random effects: country (BYM) + year (RW1), PC prior
# Output: model comparison metrics (goodness-of-fit differences, baseline = New_Annual_Mean_Temp)
#         + merged fixed-effect ORs + merged random-effect hyperparameters
#         + merged VIF (correctly computed from binomial logistic regression)
#         + merged condition indices and variance decomposition
# Spatial adjacency: K-nearest-neighbor method (based on country centroid coordinates),
#                    automatically selects the smallest connected K
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(INLA)
library(rnaturalearth)
library(spdep)
library(sf)
library(openxlsx)   # for multiple sheets in one workbook
library(car)

# ----------------------- 0. Paths and output -----------------------
input_file <- "resistance_merged_factors_with_socioeconomics.xlsx"
output_file <- "INLA_3_temp_models_Kneighbor_comparison_v6.xlsx"

# ----------------------- 0.1 Candidate K-nearest-neighbor values -----------------------
k_candidates <- 1:10

# ----------------------- 1. Read and clean (clinical only) -----------------------
df_raw <- read_excel(input_file)
colnames(df_raw) <- make.names(colnames(df_raw), unique = TRUE)

if ("Location_INLA" %in% colnames(df_raw)) {
  df_raw <- rename(df_raw, INLA_location = Location_INLA)
} else if (!"INLA_location" %in% colnames(df_raw)) {
  stop("Country column not found in the data")
}

temp_vars <- c("New_Annual_Mean_Temp", "Hottest_Quarter_Temp", "Coldest_Quarter_Temp")
common_vars <- c("Temperature_annual_range_celsius",
                 "Annual_mean_precipitation_mm",
                 "Coefficient_of_precipitation_variation",
                 "Total_Antifungal_J02D01BADID",
                 "Total_pesticides_per_cropland_area_kgha",
                 "azole_new_kgha",
                 "GDP_per_capita_current_USD",
                 "Urbanization_rate",
                 "Databank_factor_PC1")

all_vars <- c(common_vars, temp_vars)

df <- df_raw %>%
  transmute(
    INLA_location   = as.character(INLA_location),
    year            = as.integer(Year),
    source_type     = Source,
    total_sample    = as.integer(Total.sample),
    resistant_sample = as.integer(Total.resistant.sample),
    across(all_of(all_vars))
  ) %>%
  #  filter(source_type == "clinical") %>%   # commented out, using all data
  na.omit()

if (nrow(df) == 0) stop("No valid clinical data.")
stopifnot(all(df$total_sample > 0))
stopifnot(all(df$resistant_sample >= 0 & df$resistant_sample <= df$total_sample))

sd_check <- sapply(df[all_vars], sd, na.rm = TRUE)
zero_sd_vars <- names(sd_check)[is.na(sd_check) | sd_check == 0]
if (length(zero_sd_vars) > 0) {
  warning("The following variables are constant or have SD = 0 and were removed from the analysis: ",
          paste(zero_sd_vars, collapse = ", "))
  all_vars <- setdiff(all_vars, zero_sd_vars)
  common_vars <- intersect(common_vars, all_vars)
  temp_vars <- intersect(temp_vars, all_vars)
}
if (length(temp_vars) == 0) stop("No usable temperature variables.")
if (length(common_vars) == 0) stop("No usable common covariates.")

# ----------------------- 2. Prepare spatial data (country centroids) -----------------------
unique_countries <- sort(unique(df$INLA_location))
world <- ne_countries(scale = "medium", returnclass = "sf")
world_sub <- world[match(unique_countries, world$admin), ]

if (any(is.na(world_sub$admin))) {
  missing <- unique_countries[is.na(match(unique_countries, world$admin))]
  stop("The following countries were not found in rnaturalearth: ", paste(missing, collapse = ", "))
}

world_sp <- as_Spatial(world_sub)
coords <- coordinates(world_sp)
n <- nrow(world_sub)
cat("Number of spatial units:", n, "\n")
dmat <- spDists(coords)
diag(dmat) <- Inf

country_map <- data.frame(INLA_location = world_sub$admin, graph_idx = seq_len(n))
df_model <- df
if ("graph_idx" %in% names(df_model)) df_model$graph_idx <- NULL
df_model <- left_join(df_model, country_map, by = "INLA_location")
stopifnot(!any(is.na(df_model$graph_idx)))

# ----------------------- 3. Time index -----------------------
min_year <- min(df_model$year)
df_model$year_idx <- df_model$year - min_year + 1
cat("Year range:", min_year, "-", max(df_model$year), "\n")

# ----------------------- 4. Standardize fixed effects -----------------------
df_model[all_vars] <- scale(df_model[all_vars])
if (any(sapply(df_model[all_vars], function(x) any(is.na(x))))) {
  stop("NA detected after standardization, please check the data.")
}

# ----------------------- 5. Helper functions -----------------------
calc_bilateral_p <- function(marginal, beta_mean, beta_sd) {
  p_left <- inla.pmarginal(0, marginal)
  if (!is.na(p_left) && p_left > 0 && p_left < 1) {
    return(2 * min(p_left, 1 - p_left))
  }
  p_left_norm <- pnorm(0, mean = beta_mean, sd = beta_sd)
  return(2 * min(p_left_norm, 1 - p_left_norm))
}

fmt_pval <- function(p, digits = 4) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 10^(-digits), sprintf("%.*e", digits, p),
                sprintf("%.*f", digits, p)))
}

# Modified extract_fixed_or: temperature variable on top, beta CI columns added
extract_fixed_or <- function(res, model_name) {
  fix_sum <- res$summary.fixed
  temp_var <- model_name  # temperature variable name
  
  or_tab <- fix_sum %>%
    mutate(
      Variable = rownames(.),
      OR = exp(mean),
      OR_lower = exp(`0.025quant`),
      OR_upper = exp(`0.975quant`),
      Model = model_name,
      beta = mean,
      beta_lower = `0.025quant`,
      beta_upper = `0.975quant`,
      beta_95CI = paste0("(", `0.025quant`, ", ", `0.975quant`, ")")
    )
  
  # Order: temperature variable first, other variables keep original order (intercept last)
  var_names <- rownames(fix_sum)
  ordered_vars <- c(temp_var, setdiff(var_names, temp_var))
  or_tab <- or_tab[match(ordered_vars, or_tab$Variable), ]
  
  marginals <- res$marginals.fixed
  
  or_tab$Posterior_P_beta_gt_0 <- sapply(names(marginals), function(nm) {
    m <- marginals[[nm]]; if (is.null(m)) NA else 1 - inla.pmarginal(0, m)
  })
  or_tab$Posterior_p_value <- mapply(function(var_name) {
    marg <- marginals[[var_name]]
    if (is.null(marg)) return(NA)
    calc_bilateral_p(marg,
                     beta_mean = fix_sum[var_name, "mean"],
                     beta_sd   = fix_sum[var_name, "sd"])
  }, or_tab$Variable)
  or_tab$Posterior_p_value <- fmt_pval(or_tab$Posterior_p_value)
  
  or_tab %>%
    select(Model, Variable, OR, beta, beta_lower, beta_upper, beta_95CI,
           OR_lower, OR_upper, Posterior_p_value, Posterior_P_beta_gt_0,
           SD = sd, mode, kld)
}

# =============================================================================
# Change: correctly compute VIF using binomial logistic regression
# Old approach lm(resistant_sample ~ ...) ignored total sample size and binomial structure
# New approach glm(cbind(resistant_sample, total_sample - resistant_sample) ~ ...,
#            family = binomial) + car::vif()
# =============================================================================
compute_vif_correct <- function(fixed_vars, data, model_name) {
  tryCatch({
    formula <- as.formula(
      paste("cbind(resistant_sample, total_sample - resistant_sample) ~",
            paste(fixed_vars, collapse = " + "))
    )
    glm_fit <- glm(formula, data = data, family = binomial)
    vif_values <- car::vif(glm_fit)
    
    # car::vif returns a matrix for glm: GVIF, Df, GVIF^(1/(2*Df))
    if (is.matrix(vif_values)) {
      vif_df <- data.frame(
        Variable  = rownames(vif_values),
        VIF       = vif_values[, "GVIF"],   # for continuous variables Df=1, GVIF equals VIF
        GVIF      = vif_values[, "GVIF"],
        Df        = vif_values[, "Df"],
        GVIF_root = vif_values[, "GVIF^(1/(2*Df))"],
        stringsAsFactors = FALSE
      )
    } else {
      vif_df <- data.frame(
        Variable = names(vif_values),
        VIF      = as.numeric(vif_values),
        stringsAsFactors = FALSE
      )
    }
    vif_df$Model <- model_name
    vif_df <- vif_df %>% select(Model, Variable, VIF, everything())
    return(vif_df)
  }, error = function(e) {
    warning("VIF computation failed (", model_name, "): ", e$message)
    return(data.frame(Model = model_name, Variable = character(), VIF = numeric(),
                      stringsAsFactors = FALSE))
  })
}

compute_condition_index <- function(fixed_vars, data, model_name) {
  if (length(fixed_vars) < 2) return(NULL)
  R <- cor(data[, fixed_vars], use = "pairwise.complete.obs")
  eig <- eigen(R)
  eigvals <- eig$values
  max_eig <- max(eigvals)
  condition_indices <- sqrt(max_eig / eigvals)
  eigvec <- eig$vectors
  phi <- eigvec^2 / rep(eigvals, each = nrow(eigvec))
  prop <- sweep(phi, 2, colSums(phi), FUN = "/")
  prop_df <- as.data.frame(t(prop))
  names(prop_df) <- fixed_vars
  prop_df <- cbind(
    Model             = model_name,
    Eigenvalue_index  = 1:length(eigvals),
    Eigenvalue        = round(eigvals, 6),
    Condition_index   = round(condition_indices, 4),
    prop_df
  )
  rownames(prop_df) <- NULL
  return(prop_df)
}

# ----------------------- 6. Find the smallest connected K -----------------------
build_knn_graph <- function(k) {
  M <- matrix(0, nrow = n, ncol = n)
  for (i in seq_len(n)) {
    knn_idx <- order(dmat[i, ])[1:min(k, n-1)]
    M[i, knn_idx] <- 1
    M[knn_idx, i] <- 1
  }
  diag(M) <- 0
  return(M)
}

is_connected <- function(adj_matrix) {
  n <- nrow(adj_matrix)
  visited <- rep(FALSE, n)
  dfs <- function(v) {
    visited[v] <<- TRUE
    for (u in which(adj_matrix[v, ] > 0)) {
      if (!visited[u]) dfs(u)
    }
  }
  dfs(1)
  all(visited)
}

selected_k <- NULL
selected_graph <- NULL
for (k in sort(k_candidates)) {
  cat("Trying K =", k, "... ")
  M_try <- build_knn_graph(k)
  if (any(rowSums(M_try) == 0)) {
    cat("isolated nodes present, skipped.\n")
    next
  }
  if (!is_connected(M_try)) {
    cat("graph is disconnected, skipped.\n")
    next
  }
  cat("conditions met (no isolated nodes and connected).\n")
  selected_k <- k
  selected_graph <- M_try
  break
}

if (is.null(selected_k)) {
  stop("No connected graph without isolated nodes was found among the candidate K values. Please increase the candidate range.")
}
cat("Final selected K =", selected_k, "\n")

adj_list <- lapply(seq_len(n), function(i) setdiff(which(selected_graph[i, ] > 0), i))
class(adj_list) <- "nb"
empty_cells <- which(lengths(adj_list) == 0)
if (length(empty_cells) > 0) stop("Nodes without neighbors: ", paste(empty_cells, collapse = ", "))

tmp_graph <- tempfile(fileext = ".graph")
nb2INLA(tmp_graph, adj_list)
g <- inla.read.graph(tmp_graph)
unlink(tmp_graph)

# ----------------------- 7. Model construction and fitting -----------------------
space_term <- paste0(
  "f(graph_idx, model = \"bym\", graph = g, ",
  "hyper = list(prec.unstruct = list(prior = \"pc.prec\", param = c(1, 0.05)), ",
  "prec.spatial   = list(prior = \"pc.prec\", param = c(1, 0.05)))))"
)
# The line above is deliberately kept in its original structure; note the original
# script notation is the standard notation, see below (unchanged here)
space_term <- paste0(
  "f(graph_idx, model = \"bym\", graph = g, ",
  "hyper = list(prec.unstruct = list(prior = \"pc.prec\", param = c(1, 0.05)), ",
  "prec.spatial   = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)
time_term <- paste0(
  "f(year_idx, model = \"rw1\", ",
  "hyper = list(prec = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)

fit_model <- function(temp_var) {
  fixed_vars <- c(common_vars, temp_var)
  fix_part <- paste(fixed_vars, collapse = " + ")
  formula_str <- paste0("resistant_sample ~ ", fix_part, " + ", space_term, " + ", time_term)
  formula <- as.formula(formula_str)
  
  cat("\n======================== Fitting model (", temp_var, ") ========================\n")
  
  res <- tryCatch({
    inla(formula, data = df_model, family = "binomial",
         Ntrials = df_model$total_sample,
         control.compute = list(dic = TRUE, waic = TRUE),  # only DIC and WAIC needed
         control.fixed = list(prec.intercept = 0.001),
         verbose = FALSE)
  }, error = function(e) stop("INLA failed (", temp_var, "): ", e$message))
  
  avg_dev <- res$dic$deviance.mean
  DIC <- res$dic$dic
  WAIC <- res$waic$waic
  
  # Extract fixed-effect ORs (temperature on top, with beta CI)
  fixed_or <- extract_fixed_or(res, temp_var)
  
  # Random-effect hyperparameters
  hyper <- res$summary.hyperpar
  rownames(hyper) <- c("BYM_unstructured_precision", "BYM_spatial_precision", "RW1_precision")
  hyper <- hyper %>% mutate(Parameter = rownames(.)) %>% select(Parameter, everything())
  hyper$Model <- temp_var
  
  # Collinearity diagnostics (VIF now uses the correct binomial logistic regression version)
  vif_res <- compute_vif_correct(fixed_vars, df_model, temp_var)
  ci_res  <- compute_condition_index(fixed_vars, df_model, temp_var)
  
  return(list(
    avg_dev = avg_dev, DIC = DIC, WAIC = WAIC,
    fixed_or = fixed_or,
    hyper = hyper,
    vif = vif_res,
    cond_index = ci_res
  ))
}

results_list <- list()
for (tv in temp_vars) {
  results_list[[tv]] <- fit_model(tv)
}

# ----------------------- 8. Summarize comparison metrics (goodness-of-fit differences, baseline = New_Annual_Mean_Temp) -----------------------
base_model <- "New_Annual_Mean_Temp"
if (!(base_model %in% names(results_list))) stop("Baseline model not found in the results")

base_avg_dev <- results_list[[base_model]]$avg_dev
base_DIC     <- results_list[[base_model]]$DIC
base_WAIC    <- results_list[[base_model]]$WAIC

comparison_df <- data.frame(
  Model              = names(results_list),
  Mean_Deviance_Diff = sapply(results_list, function(x) x$avg_dev - base_avg_dev),
  DIC_Diff           = sapply(results_list, function(x) x$DIC - base_DIC),
  WAIC_Diff          = sapply(results_list, function(x) x$WAIC - base_WAIC),
  stringsAsFactors = FALSE
)
rownames(comparison_df) <- NULL

# Ensure the baseline model's row has zero differences
comparison_df[comparison_df$Model == base_model, c("Mean_Deviance_Diff", "DIC_Diff", "WAIC_Diff")] <- 0

# ----------------------- 9. Merged output -----------------------
wb <- createWorkbook()

# Sheet1: Model comparison (difference table)
addWorksheet(wb, "Model_Comparison")
writeData(wb, sheet = "Model_Comparison", x = comparison_df, startCol = 1, startRow = 1)

# Other sheets
addWorksheet(wb, "Fixed_Effects_OR_Merged")
writeData(wb, sheet = "Fixed_Effects_OR_Merged", x = bind_rows(lapply(results_list, function(x) x$fixed_or)))

addWorksheet(wb, "Random_Effects_Hyperparameters_Merged")
writeData(wb, sheet = "Random_Effects_Hyperparameters_Merged", x = bind_rows(lapply(results_list, function(x) x$hyper)))

addWorksheet(wb, "Collinearity_VIF_Merged")
writeData(wb, sheet = "Collinearity_VIF_Merged", x = bind_rows(lapply(results_list, function(x) x$vif)))

addWorksheet(wb, "Condition_Index_Variance_Decomposition_Merged")
writeData(wb, sheet = "Condition_Index_Variance_Decomposition_Merged", x = bind_rows(lapply(results_list, function(x) x$cond_index)))

# Save
saveWorkbook(wb, file = output_file, overwrite = TRUE)

cat("\nModel comparison and basic information saved to:", output_file, "\n")
cat("K used =", selected_k, "\n")
cat("Baseline model for goodness-of-fit differences:", base_model, "\n")
print(comparison_df)