# =============================================================================
# Integrated script for the global antifungal resistance Bayesian regression of
# Aspergillus fumigatus and two counterfactual analyses
# Counterfactual 1: historical climate baseline (1960-1989 mean) vs fitted values
# Counterfactual 2: halving azole usage
# All inputs, operations, and outputs are in the current working directory.
# Figure format: PDF
# =============================================================================

library(readxl)
library(dplyr)
library(tidyr)
library(INLA)
library(rnaturalearth)
library(spdep)
library(sf)
library(writexl)
library(ggplot2)
library(car)

# =============================================================================
# 0. Path settings
# =============================================================================
input_file <- "resistance_merged_factors_with_socioeconomics.xlsx"
climate_file <- "Country_base_climate_merged.xlsx"
output_dir <- "."

# =============================================================================
# 1. Read and clean (clinical only)
# =============================================================================
df_raw <- read_excel(input_file)
colnames(df_raw) <- make.names(colnames(df_raw), unique = TRUE)

if ("Location_INLA" %in% colnames(df_raw)) {
  df_raw <- rename(df_raw, INLA_location = Location_INLA)
} else if (!"INLA_location" %in% colnames(df_raw)) {
  stop("Country column not found in the data")
}

df <- df_raw %>%
  transmute(
    INLA_location   = as.character(INLA_location),
    year            = as.integer(Year),
    source_type     = Source,
    Income          = as.character(Income),   # keep the income group column
    total_sample    = as.integer(Total.sample),
    resistant_sample = as.integer(Total.resistant.sample),
    Total_Antifungal_J02D01BADID,
    Annual_mean_temperature_celsius,
    Temperature_annual_range_celsius,
    Annual_mean_precipitation_mm,
    Coefficient_of_precipitation_variation,
    PM2.5_MERRA_ugm3,
    Total_pesticides_per_cropland_area_kgha,
    azole_new_kgha,
    GDP_per_capita_current_USD,
    Databank_factor_PC1,
    # People_using_at_least_basic_drinking_water_services_logit,
    # People_using_at_least_basic_sanitation_services_logit,
    Urbanization_rate,
    Education_index,
    Livestock_inventory_per_capita,
    Aquaculture_production_per_capita_ton,
    annual_roundwood_production_per_capita_m3
  ) %>%
  filter(source_type == "clinical") %>%
  na.omit()

stopifnot(nrow(df) > 0, all(df$total_sample > 0))
df_model <- df

# =============================================================================
# 2. Standardize fixed effects
# =============================================================================
fixed_vars <- c(
  "Total_Antifungal_J02D01BADID",
  "Annual_mean_temperature_celsius",
  "Temperature_annual_range_celsius",
  "Annual_mean_precipitation_mm",
  "Coefficient_of_precipitation_variation",
  "PM2.5_MERRA_ugm3",
  "Total_pesticides_per_cropland_area_kgha",
  "azole_new_kgha",
  "GDP_per_capita_current_USD",
  "Databank_factor_PC1",
  # "People_using_at_least_basic_drinking_water_services_logit",
  # "People_using_at_least_basic_sanitation_services_logit",
  "Urbanization_rate",
  "Education_index",
  "Livestock_inventory_per_capita",
  "Aquaculture_production_per_capita_ton",
  "annual_roundwood_production_per_capita_m3"
)

df_model[fixed_vars] <- scale(df[fixed_vars])

invalid_vars <- fixed_vars[sapply(df_model[fixed_vars], function(x) any(is.na(x)))]
if (length(invalid_vars) > 0) {
  warning("The following constant variables were removed: ", paste(invalid_vars, collapse = ", "))
  fixed_vars <- setdiff(fixed_vars, invalid_vars)
  df_model[invalid_vars] <- NULL
}
if (length(fixed_vars) == 0) stop("No valid fixed-effect variables.")

df_model$Temperature_sq <- df_model$Annual_mean_temperature_celsius^2
df_model$TEMP_raw  <- df$Annual_mean_temperature_celsius

# =============================================================================
# 3. Spatial adjacency graph
# =============================================================================
unique_countries <- sort(unique(df_model$INLA_location))
world <- ne_countries(scale = "medium", returnclass = "sf")
world_sub <- world[match(unique_countries, world$admin), ]

if (any(is.na(world_sub$admin))) {
  missing <- unique_countries[is.na(match(unique_countries, world$admin))]
  stop("The following countries were not found in rnaturalearth: ", paste(missing, collapse = ", "))
}

world_sp <- as_Spatial(world_sub)
coords <- coordinates(world_sp)
n <- nrow(world_sub)

nb_poly <- poly2nb(world_sp, queen = TRUE, snap = 0.1)
for (i in seq_len(n)) {
  nb_poly[[i]] <- as.integer(nb_poly[[i]])
  nb_poly[[i]] <- nb_poly[[i]][nb_poly[[i]] >= 1 & nb_poly[[i]] <= n]
  nb_poly[[i]] <- unique(nb_poly[[i]])
}
class(nb_poly) <- "nb"

M <- matrix(0, nrow = n, ncol = n)
for (i in seq_len(n)) {
  for (j in nb_poly[[i]]) { M[i, j] <- 1; M[j, i] <- 1 }
}

row_deg <- rowSums(M)
isolated <- which(row_deg == 0)
if (length(isolated) > 0) {
  cat("Found", length(isolated), "countries without a land neighbor:\n")
  connected <- which(row_deg > 0)
  dmat <- spDists(coords)
  if (length(connected) == 0) {
    diag(dmat) <- Inf
    pair <- which(dmat == min(dmat), arr.ind = TRUE)[1,]
    i <- pair[1]; j <- pair[2]
    M[i, j] <- M[j, i] <- 1
    connected <- c(i, j); isolated <- setdiff(isolated, c(i, j))
    row_deg[i] <- row_deg[j] <- 1
  }
  for (i_node in isolated) {
    j_node <- connected[which.min(dmat[i_node, connected])]
    M[i_node, j_node] <- M[j_node, i_node] <- 1
  }
}

get_components <- function(adj_matrix) {
  n <- nrow(adj_matrix); visited <- rep(FALSE, n)
  comp_id <- rep(NA_integer_, n); comp_counter <- 0
  dfs <- function(v) {
    visited[v] <<- TRUE; comp_id[v] <<- comp_counter
    for (u in which(adj_matrix[v, ] > 0)) if (!visited[u]) dfs(u)
  }
  for (v in seq_len(n)) if (!visited[v]) { comp_counter <- comp_counter + 1; dfs(v) }
  return(list(comp_id = comp_id, nc = comp_counter))
}

comp_info <- get_components(M)
if (comp_info$nc > 1) {
  main_comp <- which.max(table(comp_info$comp_id))
  main_idx <- which(comp_info$comp_id == main_comp)
  iso_comps <- setdiff(unique(comp_info$comp_id), main_comp)
  dmat <- spDists(coords)
  for (comp in iso_comps) {
    iso_idx <- which(comp_info$comp_id == comp)
    sub_dist <- dmat[iso_idx, main_idx, drop = FALSE]
    min_pos <- which(sub_dist == min(sub_dist), arr.ind = TRUE)[1,]
    i_node <- iso_idx[min_pos[1]]; j_node <- main_idx[min_pos[2]]
    M[i_node, j_node] <- M[j_node, i_node] <- 1
  }
  if (get_components(M)$nc > 1) stop("Graph is still disconnected after bridging!")
}

adj_list <- lapply(seq_len(n), function(i) setdiff(which(M[i, ] > 0), i))
class(adj_list) <- "nb"
empty_cells <- which(lengths(adj_list) == 0)
if (length(empty_cells) > 0) stop("Nodes without neighbors: ", paste(empty_cells, collapse = ", "))

tmp_graph <- tempfile(fileext = ".graph")
nb2INLA(tmp_graph, adj_list)
g <- inla.read.graph(tmp_graph)
unlink(tmp_graph)

country_map <- data.frame(INLA_location = world_sub$admin, graph_idx = seq_len(n))
if ("graph_idx" %in% names(df_model)) df_model$graph_idx <- NULL
df_model <- left_join(df_model, country_map, by = "INLA_location")
stopifnot(!any(is.na(df_model$graph_idx)))

min_year <- min(df_model$year)
df_model$year_idx <- df_model$year - min_year + 1

# =============================================================================
# 4. Model setup and fitting (shared)
# =============================================================================
space_term <- paste0(
  "f(graph_idx, model = \"bym\", graph = g, ",
  "hyper = list(prec.unstruct = list(prior = \"pc.prec\", param = c(1, 0.05)), ",
  "prec.spatial   = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)
time_term <- paste0(
  "f(year_idx, model = \"rw1\", ",
  "hyper = list(prec = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)

base_formula_part <- paste(fixed_vars, collapse = " + ")
models <- list(
  "Baseline model (linear terms only)"   = base_formula_part,
  "Model with temperature quadratic term" = paste0(base_formula_part, " + Temperature_sq")
)

fit_list <- list()
metrics <- data.frame(Model = names(models), DIC = NA, WAIC = NA,
                      Mean_Deviance = NA, `R²_corr` = NA, `R²_McFadden` = NA,
                      stringsAsFactors = FALSE, check.names = FALSE)

# Fit the null model for McFadden R²
null_formula_str <- paste0("resistant_sample ~ 1 + ", space_term, " + ", time_term)
res_null <- tryCatch({
  inla(as.formula(null_formula_str), data = df_model, family = "binomial",
       Ntrials = df_model$total_sample,
       control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
       control.predictor = list(compute = TRUE, link = 1),
       control.fixed = list(prec.intercept = 0.001), verbose = FALSE)
}, error = function(e) NULL)

null_dev <- if (!is.null(res_null)) {
  -2 * sum(dbinom(df_model$resistant_sample, size = df_model$total_sample,
                  prob = res_null$summary.fitted.values$mean, log = TRUE))
} else NA

# Fit the two models
for (m_name in names(models)) {
  cat("\n======================== Fitting", m_name, "========================\n")
  fix_part <- models[[m_name]]
  formula_str <- paste0("resistant_sample ~ ", fix_part, " + ", space_term, " + ", time_term)
  formula <- as.formula(formula_str)
  
  res <- tryCatch({
    inla(formula, data = df_model, family = "binomial",
         Ntrials = df_model$total_sample,
         control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
         control.predictor = list(compute = TRUE, link = 1),
         control.fixed = list(prec.intercept = 0.001), verbose = FALSE)
  }, error = function(e) stop("INLA failed (", m_name, "): ", e$message))
  
  fit_list[[m_name]] <- res
  
  dic_val <- res$dic$dic
  waic_val <- res$waic$waic
  dev_mean <- res$dic$deviance.mean
  fitted_prob <- res$summary.fitted.values$mean
  observed_prob <- df_model$resistant_sample / df_model$total_sample
  r2_corr <- cor(observed_prob, fitted_prob)^2
  
  r2_mcfadden <- NA
  if (!is.na(null_dev)) {
    full_dev <- -2 * sum(dbinom(df_model$resistant_sample, size = df_model$total_sample,
                                prob = fitted_prob, log = TRUE))
    r2_mcfadden <- 1 - full_dev / null_dev
  }
  
  metrics[metrics$Model == m_name, "DIC"] <- dic_val
  metrics[metrics$Model == m_name, "WAIC"] <- waic_val
  metrics[metrics$Model == m_name, "Mean_Deviance"] <- dev_mean
  metrics[metrics$Model == m_name, "R²_corr"] <- round(r2_corr, 4)
  metrics[metrics$Model == m_name, "R²_McFadden"] <- ifelse(is.na(r2_mcfadden), NA, round(r2_mcfadden, 4))
}

# Export model results (optional)
extract_fixed_or <- function(res, model_name) {
  fix_sum <- res$summary.fixed
  or_tab <- fix_sum %>%
    mutate(Variable = rownames(.), OR = exp(mean),
           OR_lower = exp(`0.025quant`), OR_upper = exp(`0.975quant`),
           Model = model_name, beta = mean)
  or_tab %>%
    select(Model, Variable, OR, beta, OR_lower, OR_upper,
           SD = sd, Posterior_lower = `0.025quant`, Posterior_upper = `0.975quant`, mode, kld)
}

all_fixed_df <- lapply(names(fit_list), function(nm) extract_fixed_or(fit_list[[nm]], nm)) %>% bind_rows()
all_fixed_df$Variable[all_fixed_df$Variable == "(Intercept)"] <- "Intercept"

summaries_model <- list(
  "Temperature quadratic model fixed effects" = all_fixed_df %>% filter(Model == "Model with temperature quadratic term"),
  "Baseline model fixed effects"              = all_fixed_df %>% filter(Model == "Baseline model (linear terms only)"),
  "Model fit comparison"                      = metrics
)

# =============================================================================
# 5. Counterfactual analysis 1: historical climate baseline (1960-1989 mean)
# =============================================================================
cat("\n========== Climate baseline counterfactual analysis ==========\n")

# 5.1 Read climate baseline data
climate_base <- read_excel(climate_file)
baseline_vars <- c("Annual_mean_temperature_celsius", "Temperature_annual_range_celsius",
                   "Annual_mean_precipitation_mm", "Coefficient_of_precipitation_variation")
colnames(climate_base)[-1] <- paste0(colnames(climate_base)[-1], "_baseline")

# 5.2 Match countries
valid_countries <- intersect(df$INLA_location, climate_base$Location)
cat(sprintf("Countries with climate baseline data: %d / %d\n", length(valid_countries), length(unique(df$INLA_location))))

# 5.3 Build the raw counterfactual dataset
df_base <- df %>%
  filter(INLA_location %in% valid_countries) %>%
  left_join(climate_base, by = c("INLA_location" = "Location"))

for (var in baseline_vars) {
  df_base[[var]] <- df_base[[paste0(var, "_baseline")]]
}

# 5.4 Generate the standardized model matrix
idx_cf <- which(df$INLA_location %in% valid_countries)
df_model_cf_climate <- df_model[idx_cf, ]

orig_means <- sapply(baseline_vars, function(v) mean(df[[v]], na.rm = TRUE))
orig_sds   <- sapply(baseline_vars, function(v) sd(df[[v]], na.rm = TRUE))

for (var in baseline_vars) {
  df_model_cf_climate[[var]] <- (df_base[[var]] - orig_means[var]) / orig_sds[var]
}

df_model_cf_climate$Temperature_sq <- df_model_cf_climate$Annual_mean_temperature_celsius^2

# 5.5 Posterior sampling and prediction
res_cf <- fit_list[["Model with temperature quadratic term"]]
n_samp <- 1000
set.seed(2025)
samples <- inla.posterior.sample(n = n_samp, res_cf, seed = 2025)

contents <- res_cf$misc$configs$contents
tag_char <- as.character(contents$tag)
start_vec <- contents$start; len_vec <- contents$length

pred_idx  <- which(tag_char == "Predictor")
space_idx <- which(tag_char == "graph_idx")
time_idx  <- which(tag_char == "year_idx")
fixed_idx <- seq_along(tag_char)[-c(pred_idx, space_idx, time_idx)]

fix_names <- rownames(res_cf$summary.fixed)
stopifnot(length(fixed_idx) == length(fix_names))

start_fixed <- start_vec[fixed_idx[1]]; len_fixed <- sum(len_vec[fixed_idx])
start_space <- start_vec[space_idx]; len_space <- len_vec[space_idx]
start_time  <- start_vec[time_idx];  len_time  <- len_vec[time_idx]

# Design matrix for the original scenario (fitted scenario, restricted to the subset with baseline data)
X_orig_cf <- as.matrix(cbind(`(Intercept)` = 1, df_model[idx_cf, fix_names[-1], drop = FALSE]))
# Design matrix for the counterfactual scenario
X_cf <- as.matrix(cbind(`(Intercept)` = 1, df_model_cf_climate[, fix_names[-1], drop = FALSE]))

graph_idx <- df_model_cf_climate$graph_idx
year_idx  <- df_model_cf_climate$year_idx
n_obs_cf <- nrow(df_model_cf_climate)

pred_orig_cf <- matrix(NA, nrow = n_samp, ncol = n_obs_cf)
pred_cf      <- matrix(NA, nrow = n_samp, ncol = n_obs_cf)

for (s in seq_len(n_samp)) {
  latent <- samples[[s]]$latent
  beta       <- latent[start_fixed:(start_fixed + len_fixed - 1)]
  space_eff  <- latent[start_space:(start_space + len_space - 1)]
  time_eff   <- latent[start_time:(start_time + len_time - 1)]
  
  eta_orig_cf <- X_orig_cf %*% beta + space_eff[graph_idx] + time_eff[year_idx]
  eta_cf      <- X_cf %*% beta + space_eff[graph_idx] + time_eff[year_idx]
  
  pred_orig_cf[s, ] <- 1 / (1 + exp(-eta_orig_cf))
  pred_cf[s, ]      <- 1 / (1 + exp(-eta_cf))
}

# Posterior mean
fitted_rate <- colMeans(pred_orig_cf)
cf_rate     <- colMeans(pred_cf)

# Posterior difference samples
diff_abs_samples <- (pred_cf - pred_orig_cf) * 100
diff_abs_mean <- colMeans(diff_abs_samples)
diff_abs_lower <- apply(diff_abs_samples, 2, quantile, 0.025)
diff_abs_upper <- apply(diff_abs_samples, 2, quantile, 0.975)

# Relative change
diff_rel <- ifelse(fitted_rate > 0,
                   (cf_rate - fitted_rate) / fitted_rate * 100,
                   NA_real_)

# Uncertainty of the counterfactual rate itself
cf_rate_lower <- apply(pred_cf, 2, quantile, 0.025)
cf_rate_upper <- apply(pred_cf, 2, quantile, 0.975)

# Significance
p_lower  <- colMeans(diff_abs_samples < 0)
p_higher <- colMeans(diff_abs_samples > 0)
p_bilateral <- 2 * pmin(p_lower, p_higher)

# 5.6 Observation-level data frame
obs_rate_cf <- df_model_cf_climate$resistant_sample / df_model_cf_climate$total_sample

df_compare_cf_climate <- df_model_cf_climate %>%
  mutate(
    observed_rate = obs_rate_cf,
    fitted_rate   = fitted_rate,
    cf_rate       = cf_rate,
    cf_rate_lower = cf_rate_lower,
    cf_rate_upper = cf_rate_upper,
    diff_abs      = diff_abs_mean,
    diff_rel      = diff_rel,
    diff_abs_lower = diff_abs_lower,
    diff_abs_upper = diff_abs_upper,
    p_cf_lt_fitted  = p_lower,
    p_cf_gt_fitted  = p_higher,
    p_bilateral     = p_bilateral,
    significant_05 = ifelse(p_bilateral < 0.05, "Yes", "No"),
    country = INLA_location,
    year    = year
  )

# 5.7 Country-level weighted summary
country_summary_cf_climate <- df_compare_cf_climate %>%
  group_by(country) %>%
  summarise(
    n_obs         = n(),
    total_samples = sum(total_sample),
    w_fitted      = sum(fitted_rate * total_sample) / sum(total_sample),
    w_cf          = sum(cf_rate * total_sample) / sum(total_sample),
    .groups = "drop"
  ) %>%
  mutate(
    diff_abs = (w_cf - w_fitted) * 100,
    diff_rel = ifelse(w_fitted > 0,
                      (w_cf - w_fitted) / w_fitted * 100,
                      NA_real_)
  ) %>%
  rename(INLA_location = country)

# Country-level posterior significance
country_names <- unique(df_compare_cf_climate$country)
w <- df_compare_cf_climate$total_sample

country_post_climate <- lapply(country_names, function(cntry) {
  idx <- which(df_compare_cf_climate$country == cntry)
  wt <- w[idx] / sum(w[idx])
  diff_samp <- (pred_cf[, idx, drop = FALSE] %*% wt) -
    (pred_orig_cf[, idx, drop = FALSE] %*% wt)
  diff_samp <- diff_samp * 100
  
  data.frame(
    INLA_location = cntry,
    diff_mean     = mean(diff_samp),
    diff_lower    = quantile(diff_samp, 0.025),
    diff_upper    = quantile(diff_samp, 0.975),
    p_bilateral   = 2 * min(mean(diff_samp < 0), mean(diff_samp > 0)),
    stringsAsFactors = FALSE
  )
})
country_sig_climate <- bind_rows(country_post_climate) %>%
  mutate(significant_05 = ifelse(p_bilateral < 0.05, "Yes", "No"))

country_weighted_cf_climate <- left_join(country_summary_cf_climate, country_sig_climate, by = "INLA_location")

# 5.8 Draw maps (PDF)
world_sf_map <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(continent != "Antarctica")
map_data_cf <- world_sf_map %>%
  left_join(country_weighted_cf_climate, by = c("admin" = "INLA_location"))

# Absolute change
breaks_abs <- c(-Inf, -3, -2, -1, 0, Inf)
labels_abs <- c("< -3", "-3 to -2", "-2 to -1", "-1 to 0", "> 0")
map_data_cf <- map_data_cf %>%
  mutate(
    diff_bin_abs = factor(
      ifelse(is.na(diff_abs), "No data",
             as.character(cut(diff_abs, breaks = breaks_abs, labels = labels_abs,
                              right = TRUE, include.lowest = TRUE))),
      levels = c(labels_abs, "No data")
    )
  )

# Change: color for the "> 0" group set to light yellow #FFFFB2
colors_abs <- c("#053061", "#2166AC", "#92C5DE", "#E6F0FF", "#FFFFB2", "grey95")
names(colors_abs) <- c(labels_abs, "No data")

p_abs <- ggplot(map_data_cf) +
  geom_sf(aes(fill = diff_bin_abs), color = "grey40", size = 0.5) +
  scale_fill_manual(
    values = colors_abs,
    name   = "Attributable change (pp)",
    guide  = guide_legend(title.position = "left", direction = "horizontal", nrow = 1)
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid      = element_blank(),
    axis.text       = element_blank(),
    axis.ticks      = element_blank()
  )

ggsave(file.path(output_dir, "world_map_absolute_change_climate.pdf"),
       p_abs, width = 14, height = 7, device = "pdf")

# Relative change
breaks_rel <- c(-Inf, -60, -50, -40, -30, -20, -10, 0, Inf)
labels_rel <- c("< -60", "-60 to -50", "-50 to -40", "-40 to -30",
                "-30 to -20", "-20 to -10", "-10 to 0", "> 0")
map_data_cf <- map_data_cf %>%
  mutate(
    diff_bin_rel = factor(
      ifelse(is.na(diff_rel), "No data",
             as.character(cut(diff_rel, breaks = breaks_rel, labels = labels_rel,
                              right = TRUE, include.lowest = TRUE))),
      levels = c(labels_rel, "No data")
    )
  )

# Use a blue gradient for the 7 negative bins, and light yellow for "> 0"
blue_palette <- colorRampPalette(c("#053061", "#E6F0FF"))(7)
color_rel <- c(blue_palette, "#FFFFB2", "grey95")
names(color_rel) <- c(labels_rel, "No data")

p_rel <- ggplot(map_data_cf) +
  geom_sf(aes(fill = diff_bin_rel), color = "grey40", size = 0.5) +
  scale_fill_manual(
    values = color_rel,
    name   = "Attributable change (%)",
    guide  = guide_legend(title.position = "left", direction = "horizontal", nrow = 1)
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid      = element_blank(),
    axis.text       = element_blank(),
    axis.ticks      = element_blank()
  )

ggsave(file.path(output_dir, "world_map_relative_change_climate.pdf"),
       p_rel, width = 14, height = 7, device = "pdf")

# 5.9 Grouped bar chart by income group (climate baseline counterfactual)
cat("\n--- Generating grouped bar chart by income group (climate baseline) ---\n")

# Define income group levels (HIC and LMIC only)
income_levels <- c("HIC", "LMIC")
df_model_cf_climate$Income <- factor(df_model_cf_climate$Income, levels = income_levels)

# Initialize result lists
income_summary_climate <- list()
sig_data_climate_list <- list()

for (inc in income_levels) {
  idx_inc <- which(df_model_cf_climate$Income == inc)
  if (length(idx_inc) == 0) {
    cat(sprintf("Warning: income group %s has no observations in the climate baseline data, skipped\n", inc))
    next
  }
  
  w_inc <- df_model_cf_climate$total_sample[idx_inc]
  fitted_samp <- (pred_orig_cf[, idx_inc, drop = FALSE] %*% w_inc) / sum(w_inc) * 100
  cf_samp <- (pred_cf[, idx_inc, drop = FALSE] %*% w_inc) / sum(w_inc) * 100
  
  fitted_mean <- mean(fitted_samp)
  cf_mean <- mean(cf_samp)
  fitted_lower <- quantile(fitted_samp, 0.025)
  fitted_upper <- quantile(fitted_samp, 0.975)
  cf_lower <- quantile(cf_samp, 0.025)
  cf_upper <- quantile(cf_samp, 0.975)
  
  # Posterior of the difference
  diff_samp <- cf_samp - fitted_samp
  p_post <- 2 * min(mean(diff_samp < 0), mean(diff_samp > 0))
  sig_label <- ifelse(p_post < 0.001, "***",
                      ifelse(p_post < 0.01, "**",
                             ifelse(p_post < 0.05, "*", "ns")))
  
  income_summary_climate[[inc]] <- data.frame(
    Income = inc,
    Scenario = c("Fitted", "Counterfactual"),
    mean = c(fitted_mean, cf_mean),
    lower = c(fitted_lower, cf_lower),
    upper = c(fitted_upper, cf_upper)
  )
  
  y_max <- max(c(fitted_upper, cf_upper))
  sig_data_climate_list[[inc]] <- data.frame(
    Income = inc,
    x_start = as.numeric(factor(inc, levels = income_levels)) - 0.4,
    x_end = as.numeric(factor(inc, levels = income_levels)) + 0.4,
    y_pos = y_max + 0.5,
    label = sig_label,
    p_post = p_post
  )
}

# Merge data
df_income_clim <- bind_rows(income_summary_climate)
df_income_clim$Scenario <- factor(df_income_clim$Scenario, levels = c("Fitted", "Counterfactual"))
df_income_clim$Income <- factor(df_income_clim$Income, levels = income_levels)

sig_data_clim <- bind_rows(sig_data_climate_list)

# Plot
p_income_clim <- ggplot(df_income_clim, aes(x = Income, y = mean, fill = Scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7,
           color = "grey30") +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                position = position_dodge(width = 0.8), width = 0.2,
                linewidth = 0.7) +
  geom_segment(data = sig_data_clim,
               aes(x = x_start, xend = x_end, y = y_pos, yend = y_pos),
               inherit.aes = FALSE,
               color = "black", linewidth = 0.5) +
  geom_text(data = sig_data_clim,
            aes(x = (x_start + x_end) / 2, y = y_pos + 0.1, label = label),
            inherit.aes = FALSE,
            size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Fitted" = "#4C72B0", "Counterfactual" = "#DD8452"),
                    name = "Scenario") +
  labs(x = NULL, y = "Weighted resistance rate (%)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 1),
    panel.border = element_blank(),
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.title.y = element_text(margin = margin(r = 10))
  )

ggsave(file.path(output_dir, "income_comparison_climate.pdf"),
       p_income_clim, width = 6, height = 6, device = "pdf")

# Save income-group statistics (for text output)
income_stats_climate <- sig_data_clim %>%
  left_join(df_income_clim %>% pivot_wider(names_from = Scenario, values_from = c(mean, lower, upper)), by = "Income")

cat("\n===== Climate baseline counterfactual analysis completed =====\n")

# =============================================================================
# 6. Counterfactual analysis 2: halving azole usage
# =============================================================================
cat("\n========== Azole halving counterfactual analysis ==========\n")

target_var_raw <- "azole_new_kgha"
orig_mean <- mean(df[[target_var_raw]], na.rm = TRUE)
orig_sd   <- sd(df[[target_var_raw]], na.rm = TRUE)

# Build the counterfactual covariate matrix (azole halving only)
df_model_cf_azole <- df_model
df_model_cf_azole[[target_var_raw]] <- (df[[target_var_raw]] * 0.5 - orig_mean) / orig_sd

# Get fixed-effect names
fix_names <- rownames(res_cf$summary.fixed)   # res_cf defined above
beta_names <- fix_names

# Design matrix
X_orig <- as.matrix(cbind(`(Intercept)` = 1, df_model[, fix_names[-1], drop = FALSE]))
X_cf   <- as.matrix(cbind(`(Intercept)` = 1, df_model_cf_azole[, fix_names[-1], drop = FALSE]))
stopifnot(all(colnames(X_orig) == colnames(X_cf)))

# Locate the Predictor
contents <- res_cf$misc$configs$contents
tag_char <- as.character(contents$tag)
pred_idx <- which(tag_char == "Predictor")
pred_start <- contents$start[pred_idx]
pred_len   <- contents$length[pred_idx]

# Posterior sampling
n_samp <- 1000
set.seed(2025)
samples <- inla.posterior.sample(n = n_samp, res_cf, seed = 2025)

n_obs <- nrow(df_model)
prob_orig_mat <- matrix(NA, nrow = n_samp, ncol = n_obs)
prob_cf_mat   <- matrix(NA, nrow = n_samp, ncol = n_obs)

for (s in seq_len(n_samp)) {
  latent <- samples[[s]]$latent
  
  beta <- sapply(beta_names, function(nm) {
    idx <- which(tag_char == nm)
    latent[contents$start[idx]]
  })
  names(beta) <- beta_names
  
  eta_orig <- latent[pred_start:(pred_start + pred_len - 1)]
  fixed_orig <- as.vector(X_orig %*% beta)
  random_part <- eta_orig - fixed_orig
  
  fixed_cf <- as.vector(X_cf %*% beta)
  eta_cf   <- fixed_cf + random_part
  
  prob_orig_mat[s, ] <- plogis(eta_orig)
  prob_cf_mat[s, ]   <- plogis(eta_cf)
}

# Posterior mean
prob_orig_mean <- colMeans(prob_orig_mat)
prob_cf_mean   <- colMeans(prob_cf_mat)

# Absolute and relative changes
diff_abs <- (prob_cf_mean - prob_orig_mean) * 100
diff_rel <- ifelse(prob_orig_mean > 0,
                   (prob_cf_mean - prob_orig_mean) / prob_orig_mean * 100,
                   NA_real_)

# 95% CI of the counterfactual rate itself
cf_quant <- apply(prob_cf_mat, 2, quantile, probs = c(0.025, 0.975))
cf_rate_lower <- cf_quant[1, ]
cf_rate_upper <- cf_quant[2, ]

# Posterior difference samples
diff_abs_samples <- (prob_cf_mat - prob_orig_mat) * 100
p_lower  <- colMeans(diff_abs_samples < 0)
p_higher <- colMeans(diff_abs_samples > 0)
p_bilateral <- 2 * pmin(p_lower, p_higher)

diff_abs_lower <- apply(diff_abs_samples, 2, quantile, 0.025)
diff_abs_upper <- apply(diff_abs_samples, 2, quantile, 0.975)

# Observation-level data frame
df_compare_azole <- df_model %>%
  mutate(
    country         = INLA_location,
    year            = year,
    total_sample    = total_sample,
    observed_rate   = resistant_sample / total_sample,
    fitted_rate     = prob_orig_mean,
    cf_rate         = prob_cf_mean,
    cf_rate_lower   = cf_rate_lower,
    cf_rate_upper   = cf_rate_upper,
    diff_abs        = diff_abs,
    diff_rel        = diff_rel,
    diff_abs_lower  = diff_abs_lower,
    diff_abs_upper  = diff_abs_upper,
    p_cf_lt_fitted  = p_lower,
    p_cf_gt_fitted  = p_higher,
    p_bilateral     = p_bilateral,
    significant_05  = ifelse(p_bilateral < 0.05, "Yes", "No")
  )

# Country-level weighted summary
country_weighted_azole <- df_compare_azole %>%
  filter(!is.na(diff_rel)) %>%
  group_by(country) %>%
  summarise(
    n_obs                = n(),
    total_samples        = sum(total_sample),
    weight_mean_diff_abs = sum(diff_abs * total_sample) / sum(total_sample),
    weight_mean_diff_rel = sum(diff_rel * total_sample) / sum(total_sample),
    .groups = "drop"
  ) %>%
  rename(INLA_location = country)

# Draw maps (PDF)
world_sf_map <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(continent != "Antarctica")
map_data_abs <- world_sf_map %>%
  left_join(country_weighted_azole, by = c("admin" = "INLA_location"))

breaks_abs <- c(-Inf, -2.5, -1.5, -1, -0.5, -0.2, -0.1, 0, Inf)
labels_abs <- c("< -2.5", "-2.5 to -1.5", "-1.5 to -1", "-1 to -0.5",
                "-0.5 to -0.2", "-0.2 to -0.1", "-0.1 to 0", "≥ 0")
map_data_abs <- map_data_abs %>%
  mutate(
    diff_bin = factor(
      ifelse(is.na(weight_mean_diff_abs),
             "No data",
             as.character(cut(weight_mean_diff_abs,
                              breaks = breaks_abs, labels = labels_abs,
                              right = TRUE, include.lowest = TRUE))),
      levels = c(labels_abs, "No data"))
  )

# Change: color for the "≥ 0" group set to light yellow #FFFFB2
bin_colors_abs <- c("#053061","#2166AC","#4393C3","#92C5DE",
                    "#D1E5F0","#E6F0FF","#FFF2AC","#FFFFB2","grey95")
names(bin_colors_abs) <- c(labels_abs, "No data")

p_map_abs <- ggplot(map_data_abs) +
  geom_sf(aes(fill = diff_bin), color = "grey40", size = 0.5) +
  scale_fill_manual(values = bin_colors_abs,
                    name = "Absolute change\n(percentage points)",
                    guide = guide_legend(title.position = "left", direction = "horizontal", nrow = 1)) +
  theme_minimal() +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())

ggsave(file.path(output_dir, "world_map_absolute_change_azole.pdf"),
       p_map_abs, width = 14, height = 7, device = "pdf")

# Relative change map
map_data_rel <- map_data_abs

breaks_rel <- c(-Inf, -40, -30, -20, -10, -5, -1, 0, Inf)
labels_rel <- c("< -40%", "-40 to -30%", "-30 to -20%", "-20 to -10%",
                "-10 to -5%", "-5 to -1%", "-1 to 0%", "≥ 0%")
map_data_rel <- map_data_rel %>%
  mutate(
    diff_rel_bin = factor(
      ifelse(is.na(weight_mean_diff_rel),
             "No data",
             as.character(cut(weight_mean_diff_rel,
                              breaks = breaks_rel, labels = labels_rel,
                              right = TRUE, include.lowest = TRUE))),
      levels = c(labels_rel, "No data"))
  )

# Use a blue gradient for the 7 negative bins, and light yellow for "≥ 0%"
blue_palette <- c("#053061","#2166AC","#4393C3","#92C5DE","#D1E5F0","#E6F0FF")
bin_colors_rel <- c(blue_palette[1:7], "#FFFFB2", "grey95")
names(bin_colors_rel) <- c(labels_rel, "No data")

p_map_rel <- ggplot(map_data_rel) +
  geom_sf(aes(fill = diff_rel_bin), color = "grey40", size = 0.5) +
  scale_fill_manual(values = bin_colors_rel,
                    name = "Relative change (%)",
                    guide = guide_legend(title.position = "left", direction = "horizontal", nrow = 1)) +
  theme_minimal() +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())

ggsave(file.path(output_dir, "world_map_relative_change_azole.pdf"),
       p_map_rel, width = 14, height = 7, device = "pdf")

# Grouped bar chart by income group (azole halving counterfactual)
cat("\n--- Generating grouped bar chart by income group (azole halving) ---\n")

# Set Income as a factor
df_model$Income <- factor(df_model$Income, levels = income_levels)

income_summary_azole <- list()
sig_data_azole_list <- list()

for (inc in income_levels) {
  idx_inc <- which(df_model$Income == inc)
  if (length(idx_inc) == 0) {
    cat(sprintf("Warning: income group %s has no observations in the azole data, skipped\n", inc))
    next
  }
  
  w_inc <- df_model$total_sample[idx_inc]
  fitted_samp <- (prob_orig_mat[, idx_inc, drop = FALSE] %*% w_inc) / sum(w_inc) * 100
  cf_samp <- (prob_cf_mat[, idx_inc, drop = FALSE] %*% w_inc) / sum(w_inc) * 100
  
  fitted_mean <- mean(fitted_samp)
  cf_mean <- mean(cf_samp)
  fitted_lower <- quantile(fitted_samp, 0.025)
  fitted_upper <- quantile(fitted_samp, 0.975)
  cf_lower <- quantile(cf_samp, 0.025)
  cf_upper <- quantile(cf_samp, 0.975)
  
  diff_samp <- cf_samp - fitted_samp
  p_post <- 2 * min(mean(diff_samp < 0), mean(diff_samp > 0))
  sig_label <- ifelse(p_post < 0.001, "***",
                      ifelse(p_post < 0.01, "**",
                             ifelse(p_post < 0.05, "*", "ns")))
  
  income_summary_azole[[inc]] <- data.frame(
    Income = inc,
    Scenario = c("Fitted", "Counterfactual"),
    mean = c(fitted_mean, cf_mean),
    lower = c(fitted_lower, cf_lower),
    upper = c(fitted_upper, cf_upper)
  )
  
  y_max <- max(c(fitted_upper, cf_upper))
  sig_data_azole_list[[inc]] <- data.frame(
    Income = inc,
    x_start = as.numeric(factor(inc, levels = income_levels)) - 0.4,
    x_end = as.numeric(factor(inc, levels = income_levels)) + 0.4,
    y_pos = y_max + 0.5,
    label = sig_label,
    p_post = p_post
  )
}

df_income_azole <- bind_rows(income_summary_azole)
df_income_azole$Scenario <- factor(df_income_azole$Scenario, levels = c("Fitted", "Counterfactual"))
df_income_azole$Income <- factor(df_income_azole$Income, levels = income_levels)

sig_data_azole <- bind_rows(sig_data_azole_list)

p_income_azole <- ggplot(df_income_azole, aes(x = Income, y = mean, fill = Scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7,
           color = "grey30") +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                position = position_dodge(width = 0.8), width = 0.2,
                linewidth = 0.7) +
  geom_segment(data = sig_data_azole,
               aes(x = x_start, xend = x_end, y = y_pos, yend = y_pos),
               inherit.aes = FALSE,
               color = "black", linewidth = 0.5) +
  geom_text(data = sig_data_azole,
            aes(x = (x_start + x_end) / 2, y = y_pos + 0.1, label = label),
            inherit.aes = FALSE,
            size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Fitted" = "#4C72B0", "Counterfactual" = "#DD8452"),
                    name = "Scenario") +
  labs(x = NULL, y = "Weighted resistance rate (%)") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 1),
    panel.border = element_blank(),
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.title.y = element_text(margin = margin(r = 10))
  )

ggsave(file.path(output_dir, "income_comparison_azole.pdf"),
       p_income_azole, width = 6, height = 6, device = "pdf")

# Save income-group statistics
income_stats_azole <- sig_data_azole %>%
  left_join(df_income_azole %>% pivot_wider(names_from = Scenario, values_from = c(mean, lower, upper)), by = "Income")

cat("\n===== Azole halving counterfactual analysis completed =====\n")

# =============================================================================
# 7. Write statistical test results to a text file (posterior-based, by income group)
# =============================================================================
format_pval <- function(p) {
  ifelse(p < 0.0001, sprintf("%.2e", p), sprintf("%.4f", p))
}

stat_file <- file.path(output_dir, "counterfactual_statistical_test_results.txt")
sink(stat_file)
cat("Statistical test results: counterfactual vs fitted by income group (Bayesian posterior)\n")
cat("========================================================================================\n\n")

cat("--- 1. Climate baseline counterfactual ---\n")
for (inc in income_levels) {
  if (!inc %in% df_income_clim$Income) {
    cat(sprintf("Income group %s: no data\n\n", inc))
    next
  }
  sub <- df_income_clim %>% filter(Income == inc)
  fitted <- sub %>% filter(Scenario == "Fitted")
  cf <- sub %>% filter(Scenario == "Counterfactual")
  sig <- sig_data_clim %>% filter(Income == inc)
  cat(sprintf("Income group: %s\n", inc))
  cat(sprintf("  Fitted scenario: %.4f%% (95%% CI: %.4f%% - %.4f%%)\n",
              fitted$mean, fitted$lower, fitted$upper))
  cat(sprintf("  Counterfactual scenario: %.4f%% (95%% CI: %.4f%% - %.4f%%)\n",
              cf$mean, cf$lower, cf$upper))
  cat(sprintf("  Difference (CF - Fitted): %.4f percentage points\n", cf$mean - fitted$mean))
  cat(sprintf("  Posterior p-value (two-sided): %s\n", format_pval(sig$p_post)))
  cat(sprintf("  Significance: %s\n\n", sig$label))
}

cat("--- 2. Azole halving counterfactual ---\n")
for (inc in income_levels) {
  if (!inc %in% df_income_azole$Income) {
    cat(sprintf("Income group %s: no data\n\n", inc))
    next
  }
  sub <- df_income_azole %>% filter(Income == inc)
  fitted <- sub %>% filter(Scenario == "Fitted")
  cf <- sub %>% filter(Scenario == "Counterfactual")
  sig <- sig_data_azole %>% filter(Income == inc)
  cat(sprintf("Income group: %s\n", inc))
  cat(sprintf("  Fitted scenario: %.4f%% (95%% CI: %.4f%% - %.4f%%)\n",
              fitted$mean, fitted$lower, fitted$upper))
  cat(sprintf("  Counterfactual scenario: %.4f%% (95%% CI: %.4f%% - %.4f%%)\n",
              cf$mean, cf$lower, cf$upper))
  cat(sprintf("  Difference (CF - Fitted): %.4f percentage points\n", cf$mean - fitted$mean))
  cat(sprintf("  Posterior p-value (two-sided): %s\n", format_pval(sig$p_post)))
  cat(sprintf("  Significance: %s\n\n", sig$label))
}
sink()

# Print posterior p-values to the console (by income group)
cat("\nPosterior p-values by income group (console output):\n")
cat("Climate baseline counterfactual:\n")
for (inc in income_levels) {
  if (inc %in% sig_data_clim$Income) {
    sig <- sig_data_clim %>% filter(Income == inc)
    cat(sprintf("  %s: p = %s\n", inc, format_pval(sig$p_post)))
  }
}
cat("Azole halving counterfactual:\n")
for (inc in income_levels) {
  if (inc %in% sig_data_azole$Income) {
    sig <- sig_data_azole %>% filter(Income == inc)
    cat(sprintf("  %s: p = %s\n", inc, format_pval(sig$p_post)))
  }
}

cat("\nAll results saved to:", output_dir, "\n")