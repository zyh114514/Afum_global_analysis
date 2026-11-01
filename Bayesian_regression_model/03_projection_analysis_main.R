# =============================================================================
# Final future projection script
# (forced fix of Turkey name, 2100 maps, line plots with 95% CI)
# All inputs, operations, and outputs are in the current working directory.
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
library(scales)
library(RColorBrewer)
library(patchwork)

# ---------- Paths ----------
input_file   <- "resistance_merged_factors_with_socioeconomics.xlsx"
output_dir   <- "."
ind_file     <- "merged_indicators_v5_projection_new.xlsx"

ssp_list <- c("ssp126", "ssp245", "ssp370", "ssp585")

# ---------- Country name normalization (force-fix Turkey) ----------
fix_country_name <- function(x) {
  x <- gsub("Türkiye|Turkiye", "Turkey", x, ignore.case = TRUE)
  x <- ifelse(x == "Islamic Republic of Iran" | x == "Iran", "Iran", x)
  x <- ifelse(x == "United States of America" | x == "United States", "United States of America", x)
  x <- ifelse(x == "Republic of Korea" | x == "Korea, Republic of" | x == "South Korea", "South Korea", x)
  return(x)
}

# ---------- 1. Read historical data ----------
df_raw <- read_excel(input_file)
colnames(df_raw) <- make.names(colnames(df_raw), unique = TRUE)
if ("Location_INLA" %in% colnames(df_raw)) {
  df_raw <- rename(df_raw, INLA_location = Location_INLA)
} else if (!"INLA_location" %in% colnames(df_raw)) {
  stop("Country column not found in the data")
}

clim_vars <- c("Coldest_Quarter_Temp", "Temperature_annual_range_celsius",
               "Annual_mean_precipitation_mm", "Coefficient_of_precipitation_variation")
other_vars <- c("Total_Antifungal_J02D01BADID",
                "Total_pesticides_per_cropland_area_kgha",
                "azole_new_kgha",
                "GDP_per_capita_current_USD",
                "Urbanization_rate",
                "Databank_factor_PC1")
fixed_vars <- c(clim_vars, other_vars)

df <- df_raw %>%
  transmute(
    INLA_location   = as.character(INLA_location),
    year            = as.integer(Year),
    total_sample    = as.integer(Total.sample),
    resistant_sample = as.integer(Total.resistant.sample),
    across(all_of(fixed_vars))
  ) %>%
  mutate(INLA_location = fix_country_name(INLA_location)) %>%
  na.omit()

stopifnot(nrow(df) > 0, all(df$total_sample > 0))
stopifnot(all(df$resistant_sample >= 0 & df$resistant_sample <= df$total_sample))

# Check for zero-variance variables
sd_check <- sapply(df[fixed_vars], sd, na.rm = TRUE)
zero_sd_vars <- names(sd_check)[is.na(sd_check) | sd_check == 0]
if (length(zero_sd_vars) > 0) {
  warning("Removing constant variables: ", paste(zero_sd_vars, collapse = ", "))
  fixed_vars <- setdiff(fixed_vars, zero_sd_vars)
  clim_vars <- intersect(clim_vars, fixed_vars)
  other_vars <- intersect(other_vars, fixed_vars)
}
if (length(fixed_vars) == 0) stop("No valid fixed-effect variables.")

# ---------- 2. Standardization ----------
clim_mean <- sapply(df[clim_vars], mean)
clim_sd   <- sapply(df[clim_vars], sd)
df_model <- df
df_model[clim_vars] <- scale(df[clim_vars], center = clim_mean, scale = clim_sd)

other_mean <- sapply(df[other_vars], mean)
other_sd   <- sapply(df[other_vars], sd)
df_model[other_vars] <- scale(df[other_vars], center = other_mean, scale = other_sd)

# ---------- 3. Spatial adjacency graph (KNN) ----------
world <- ne_countries(scale = "medium", returnclass = "sf")
world <- world %>% mutate(admin = fix_country_name(admin))

unique_countries <- sort(unique(df_model$INLA_location))
world_sub <- world[match(unique_countries, world$admin), ]

if (any(is.na(world_sub$admin))) {
  missing <- unique_countries[is.na(match(unique_countries, world$admin))]
  stop("The following countries were not found in the map: ", paste(missing, collapse = ", "))
}

cat("Turkey-related names in the map:\n")
print(world$admin[grepl("Turk", world$admin, ignore.case = TRUE)])
cat("Turkey name in the historical data:", unique(df$INLA_location[grepl("Turk", df$INLA_location, ignore.case = TRUE)]), "\n")

world_sp <- as_Spatial(world_sub)
coords <- coordinates(world_sp)
n <- nrow(world_sub)
cat("Number of spatial units:", n, "\n")
dmat <- spDists(coords)
diag(dmat) <- Inf

k_candidates <- 1:10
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
  cat("conditions met.\n")
  selected_k <- k
  selected_graph <- M_try
  break
}
if (is.null(selected_k)) stop("No connected graph found.")
cat("Final selected K =", selected_k, "\n")

adj_list <- lapply(seq_len(n), function(i) setdiff(which(selected_graph[i, ] > 0), i))
class(adj_list) <- "nb"
stopifnot(all(lengths(adj_list) > 0))

tmp_graph <- tempfile(fileext = ".graph")
nb2INLA(tmp_graph, adj_list)
g <- inla.read.graph(tmp_graph)
unlink(tmp_graph)

country_map <- data.frame(INLA_location = world_sub$admin, graph_idx = seq_len(n))
df_model <- left_join(df_model, country_map, by = "INLA_location")
stopifnot(!any(is.na(df_model$graph_idx)))

min_year <- min(df_model$year)
df_model$year_idx <- df_model$year - min_year + 1

# ---------- 4. Model fitting ----------
space_term <- paste0(
  "f(graph_idx, model = \"bym\", graph = g, ",
  "hyper = list(prec.unstruct = list(prior = \"pc.prec\", param = c(1, 0.05)), ",
  "prec.spatial   = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)
time_term <- paste0(
  "f(year_idx, model = \"rw1\", ",
  "hyper = list(prec = list(prior = \"pc.prec\", param = c(1, 0.05))))"
)

formula_str <- paste0("resistant_sample ~ ", paste(fixed_vars, collapse = " + "),
                      " + ", space_term, " + ", time_term)
cat("Fitting model...\n")
res <- inla(as.formula(formula_str), data = df_model, family = "binomial",
            Ntrials = df_model$total_sample,
            control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
            control.predictor = list(compute = TRUE, link = 1),
            control.fixed = list(prec.intercept = 0.001),
            verbose = FALSE)
cat("Model DIC:", res$dic$dic, "\n")

# ---------- 5. Posterior samples ----------
contents <- res$misc$configs$contents
tag_char <- as.character(contents$tag)
start_vec <- contents$start; len_vec <- contents$length
pred_idx  <- which(tag_char == "Predictor")
space_idx <- which(tag_char == "graph_idx")
time_idx  <- which(tag_char == "year_idx")
fixed_idx <- seq_along(tag_char)[-c(pred_idx, space_idx, time_idx)]
fix_names <- rownames(res$summary.fixed)
stopifnot(length(fixed_idx) == length(fix_names))
start_fixed <- start_vec[fixed_idx[1]]; len_fixed <- sum(len_vec[fixed_idx])
start_space <- start_vec[space_idx]; len_space <- len_vec[space_idx]
start_time  <- start_vec[time_idx];  len_time  <- len_vec[time_idx]

n_samp <- 1000
set.seed(2025)
samples <- inla.posterior.sample(n = n_samp, res, seed = 2025)

# ---------- 6. Non-climate variable baseline ----------
if (!file.exists(ind_file)) stop("External indicator file does not exist: ", ind_file)
ext_raw <- read_excel(ind_file)
colnames(ext_raw)[1:2] <- c("Location", "Year")

# Force-fix Turkey name
ext_raw <- ext_raw %>%
  mutate(Location = fix_country_name(Location))

# Fallback: if the external file lacks azole_new_kgha, try the old name column
if (!"azole_new_kgha" %in% colnames(ext_raw)) {
  if ("FungicidesBactericides_Triazolesdiazoles_per_cropland_area_kgha" %in% colnames(ext_raw)) {
    ext_raw$azole_new_kgha <- ext_raw$FungicidesBactericides_Triazolesdiazoles_per_cropland_area_kgha
    message("azole_new_kgha not found in the external file; using the old column instead.")
  } else {
    warning("Neither azole_new_kgha nor the old azole column was found in the external file; the azole baseline will use the historical weighted mean.")
  }
}

ext_raw <- ext_raw %>%
  mutate(INLA_location = Location) %>%
  filter(INLA_location %in% unique(df_model$INLA_location)) %>%
  select(-Location)

vars_ext <- intersect(other_vars, colnames(ext_raw))
if (length(vars_ext) == 0) stop("No matching variables in the external file.")

# External indicator means over 2014-2024
ext_mean_raw <- ext_raw %>%
  group_by(INLA_location) %>%
  summarise(across(all_of(vars_ext), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

hist_weighted_raw <- df %>%
  group_by(INLA_location) %>%
  summarise(across(all_of(other_vars), ~ weighted.mean(.x, total_sample, na.rm = TRUE)), .groups = "drop")

base_nonclim_raw <- hist_weighted_raw
if (nrow(ext_mean_raw) > 0) {
  for (v in vars_ext) {
    idx <- match(ext_mean_raw$INLA_location, base_nonclim_raw$INLA_location)
    base_nonclim_raw[[v]][idx] <- ext_mean_raw[[v]]
  }
}

base_nonclim_std <- base_nonclim_raw
for (v in other_vars) {
  base_nonclim_std[[v]] <- (base_nonclim_raw[[v]] - other_mean[v]) / other_sd[v]
}

baseline_info <- df_model %>%
  group_by(INLA_location) %>%
  slice_max(year) %>%
  slice(1) %>%
  ungroup() %>%
  select(INLA_location, all_of(clim_vars), graph_idx, year_idx)

baseline_data <- baseline_info %>%
  left_join(base_nonclim_std, by = "INLA_location") %>%
  select(INLA_location, all_of(fixed_vars), graph_idx, year_idx)

stopifnot(nrow(baseline_data) == length(unique(baseline_data$INLA_location)))

base_covariates <- baseline_data %>%
  select(INLA_location, all_of(other_vars)) %>%
  distinct(INLA_location, .keep_all = TRUE)

azole_var <- "azole_new_kgha"
azole_mean <- other_mean[azole_var]
azole_sd   <- other_sd[azole_var]
azole_raw <- base_nonclim_raw %>% select(INLA_location, azole_raw = all_of(azole_var))

# ---------- 6.5 Historical fit (2014-2024) to compute the historical baseline fitted value ----------
hist_clim_raw <- ext_raw %>%
  filter(Year >= 2014 & Year <= 2024) %>%
  select(INLA_location, Year, all_of(clim_vars)) %>%
  filter(INLA_location %in% baseline_data$INLA_location)

hist_clim_std <- hist_clim_raw
for (v in clim_vars) {
  hist_clim_std[[v]] <- (hist_clim_raw[[v]] - clim_mean[v]) / clim_sd[v]
}

hist_data <- hist_clim_std %>%
  rename(year = Year) %>%
  left_join(base_nonclim_std, by = "INLA_location") %>%
  left_join(country_map, by = "INLA_location") %>%
  filter(!is.na(graph_idx)) %>%
  mutate(year_idx = year - min_year + 1) %>%
  select(INLA_location, year, all_of(fixed_vars), graph_idx, year_idx) %>%
  na.omit()

stopifnot(nrow(hist_data) > 0)

# Historical fitted predictions (time effect fixed to the last historical year, consistent with future predictions)
last_t_idx <- max(baseline_data$year_idx)
X_hist <- as.matrix(cbind(`(Intercept)` = 1, hist_data[, fix_names[-1], drop = FALSE]))
pred_hist <- matrix(NA, n_samp, nrow(hist_data))
for (s in seq_len(n_samp)) {
  latent <- samples[[s]]$latent
  beta <- latent[start_fixed:(start_fixed + len_fixed - 1)]
  spat <- latent[start_space:(start_space + len_space - 1)]
  time <- latent[start_time:(start_time + len_time - 1)]
  pred_hist[s,] <- plogis(X_hist %*% beta + spat[hist_data$graph_idx] + time[last_t_idx])
}

# Historical baseline fitted values: average of country-year fitted values over 2014-2024
hist_countries <- sort(unique(hist_data$INLA_location))
hist_base_samples <- matrix(NA, n_samp, length(hist_countries))
for (s in seq_len(n_samp)) {
  for (i in seq_along(hist_countries)) {
    idx <- which(hist_data$INLA_location == hist_countries[i])
    hist_base_samples[s, i] <- mean(pred_hist[s, idx], na.rm = TRUE)
  }
}
colnames(hist_base_samples) <- hist_countries

# ---------- 7. Color binning ----------
# Absolute change (percentage points): unchanged
breaks_abs <- c(-Inf, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1, Inf)
labels_abs <- c("≤ -1", "-1 to -0.5", "-0.5 to -0.2", "-0.2 to -0.1", "-0.1 to 0",
                "0 to 0.1", "0.1 to 0.2", "0.2 to 0.5", "0.5 to 1", "> 1")

# Relative change (%): updated to match the uploaded PDF figure
breaks_rel <- c(-Inf, -50, -30, -15, -5, 0, 5, 15, 30, 50, Inf)
labels_rel <- c("< -50", "-50 to -30", "-30 to -15", "-15 to -5", "-5 to 0",
                "0 to 5", "5 to 15", "15 to 30", "30 to 50", "> 50")

gen_colors <- function(n) {
  if (n <= 11) rev(brewer.pal(n, "RdBu"))
  else colorRampPalette(rev(brewer.pal(11, "RdBu")))(n)
}
colors_rel <- gen_colors(length(labels_rel))
colors_abs <- gen_colors(length(labels_abs))

world_sf_map <- world %>% filter(admin != "Antarctica")

# ---------- 8. Loop over scenarios for prediction ----------
all_fut_change <- list()
global_rate_samples <- list()
global_rate_azole_samples <- list()

maps_abs_climate <- list()
maps_rel_climate <- list()
maps_abs_azole <- list()
maps_rel_azole <- list()

for (ssp in ssp_list) {
  cat("\n========== ", ssp, " ==========\n")
  temp_file <- paste0("temperature_processed_", ssp, ".xlsx")
  precip_file <- paste0("precipitation_processed_", ssp, ".xlsx")
  if (!file.exists(temp_file) | !file.exists(precip_file)) {
    warning("Missing file: ", temp_file, " or ", precip_file)
    next
  }
  
  fut_temp <- read_excel(temp_file)
  fut_prec <- read_excel(precip_file)
  
  # Force-fix Turkey name in the future files
  fut_temp <- fut_temp %>% mutate(country = fix_country_name(country))
  fut_prec <- fut_prec %>% mutate(country = fix_country_name(country))
  
  future_clim <- fut_temp %>%
    left_join(fut_prec, by = c("country", "year")) %>%
    rename(
      temp_coldest_quarter = coldest_quarter_temp,
      temp_range = temp_range,
      precip = pr_median,
      precip_cv = cv_median
    ) %>%
    filter(year >= 2025) %>%
    select(country, year, temp_coldest_quarter, temp_range, precip, precip_cv) %>%
    mutate(INLA_location = country) %>%
    filter(INLA_location %in% baseline_data$INLA_location) %>%
    select(-country)
  
  cat("  Number of countries in the future data:", length(unique(future_clim$INLA_location)), "\n")
  cat("  Includes Turkey:", "Turkey" %in% unique(future_clim$INLA_location), "\n")
  
  future_clim <- future_clim %>%
    mutate(
      Coldest_Quarter_Temp = (temp_coldest_quarter - clim_mean["Coldest_Quarter_Temp"]) / clim_sd["Coldest_Quarter_Temp"],
      Temperature_annual_range_celsius = (temp_range - clim_mean["Temperature_annual_range_celsius"]) / clim_sd["Temperature_annual_range_celsius"],
      Annual_mean_precipitation_mm = (precip - clim_mean["Annual_mean_precipitation_mm"]) / clim_sd["Annual_mean_precipitation_mm"],
      Coefficient_of_precipitation_variation = (precip_cv - clim_mean["Coefficient_of_precipitation_variation"]) / clim_sd["Coefficient_of_precipitation_variation"]
    ) %>%
    select(INLA_location, year, Coldest_Quarter_Temp, Temperature_annual_range_celsius,
           Annual_mean_precipitation_mm, Coefficient_of_precipitation_variation)
  
  # Climate-only scenario
  future_data_climate <- future_clim %>%
    left_join(base_covariates, by = "INLA_location", relationship = "many-to-one") %>%
    left_join(country_map, by = "INLA_location", relationship = "many-to-one") %>%
    filter(!is.na(graph_idx))
  
  # Azole-reduction scenario
  future_data_azole <- future_data_climate %>%
    left_join(azole_raw, by = "INLA_location") %>%
    mutate(
      reduction_frac = (year - 2025) / (2100 - 2025) * 0.5,
      azole_val = azole_raw * (1 - reduction_frac),
      !!azole_var := (azole_val - azole_mean) / azole_sd
    ) %>%
    select(-azole_raw, -azole_val, -reduction_frac) %>%
    filter(!is.na(graph_idx))
  
  X_base <- as.matrix(cbind(`(Intercept)` = 1, baseline_data[, fix_names[-1], drop = FALSE]))
  X_clim <- as.matrix(cbind(`(Intercept)` = 1, future_data_climate[, fix_names[-1], drop = FALSE]))
  X_azole <- as.matrix(cbind(`(Intercept)` = 1, future_data_azole[, fix_names[-1], drop = FALSE]))
  
  pred_base <- matrix(NA, n_samp, nrow(baseline_data))
  pred_clim <- matrix(NA, n_samp, nrow(future_data_climate))
  pred_azole <- matrix(NA, n_samp, nrow(future_data_azole))
  last_t_idx <- max(baseline_data$year_idx)
  
  for (s in seq_len(n_samp)) {
    latent <- samples[[s]]$latent
    beta <- latent[start_fixed:(start_fixed + len_fixed - 1)]
    spat <- latent[start_space:(start_space + len_space - 1)]
    time <- latent[start_time:(start_time + len_time - 1)]
    pred_base[s,] <- plogis(X_base %*% beta + spat[baseline_data$graph_idx] + time[baseline_data$year_idx])
    pred_clim[s,] <- plogis(X_clim %*% beta + spat[future_data_climate$graph_idx] + time[last_t_idx])
    pred_azole[s,] <- plogis(X_azole %*% beta + spat[future_data_azole$graph_idx] + time[last_t_idx])
  }
  
  # Climate scenario change (relative to 2014-2024 historical baseline fitted values)
  delta_abs_clim <- matrix(NA, n_samp, nrow(future_data_climate))
  delta_rel_clim <- matrix(NA, n_samp, nrow(future_data_climate))
  for (s in seq_len(n_samp)) {
    hist_base_s <- hist_base_samples[s, match(future_data_climate$INLA_location, hist_countries)]
    delta_abs_clim[s, ] <- pred_clim[s, ] - hist_base_s
    delta_rel_clim[s, ] <- ifelse(hist_base_s > 0, delta_abs_clim[s, ] / hist_base_s * 100, NA)
  }
  
  # Azole scenario change (relative to 2014-2024 historical baseline fitted values)
  delta_abs_azole <- matrix(NA, n_samp, nrow(future_data_azole))
  delta_rel_azole <- matrix(NA, n_samp, nrow(future_data_azole))
  for (s in seq_len(n_samp)) {
    hist_base_s <- hist_base_samples[s, match(future_data_azole$INLA_location, hist_countries)]
    delta_abs_azole[s, ] <- pred_azole[s, ] - hist_base_s
    delta_rel_azole[s, ] <- ifelse(hist_base_s > 0, delta_abs_azole[s, ] / hist_base_s * 100, NA)
  }
  
  fut_summary_climate <- data.frame(
    INLA_location = future_data_climate$INLA_location,
    year = future_data_climate$year,
    rate_fut = colMeans(pred_clim, na.rm = TRUE),
    abs_change = colMeans(delta_abs_clim, na.rm = TRUE),
    abs_lower = apply(delta_abs_clim, 2, quantile, 0.025, na.rm = TRUE),
    abs_upper = apply(delta_abs_clim, 2, quantile, 0.975, na.rm = TRUE),
    rel_change = colMeans(delta_rel_clim, na.rm = TRUE),
    rel_lower = apply(delta_rel_clim, 2, quantile, 0.025, na.rm = TRUE),
    rel_upper = apply(delta_rel_clim, 2, quantile, 0.975, na.rm = TRUE),
    ssp = ssp, scenario = "climate_only"
  )
  
  fut_summary_azole_df <- data.frame(
    INLA_location = future_data_azole$INLA_location,
    year = future_data_azole$year,
    rate_fut = colMeans(pred_azole, na.rm = TRUE),
    abs_change = colMeans(delta_abs_azole, na.rm = TRUE),
    abs_lower = apply(delta_abs_azole, 2, quantile, 0.025, na.rm = TRUE),
    abs_upper = apply(delta_abs_azole, 2, quantile, 0.975, na.rm = TRUE),
    rel_change = colMeans(delta_rel_azole, na.rm = TRUE),
    rel_lower = apply(delta_rel_azole, 2, quantile, 0.025, na.rm = TRUE),
    rel_upper = apply(delta_rel_azole, 2, quantile, 0.975, na.rm = TRUE),
    ssp = ssp, scenario = "azole_tapered"
  )
  
  all_fut_change[[ssp]] <- bind_rows(fut_summary_climate, fut_summary_azole_df)
  
  years_u <- sort(unique(future_data_climate$year))
  global_rate_clim <- matrix(NA, n_samp, length(years_u))
  global_rate_az <- matrix(NA, n_samp, length(years_u))
  for (j in seq_along(years_u)) {
    idx <- which(future_data_climate$year == years_u[j])
    global_rate_clim[, j] <- rowMeans(pred_clim[, idx, drop = FALSE], na.rm = TRUE)
    idx_az <- which(future_data_azole$year == years_u[j])
    global_rate_az[, j] <- rowMeans(pred_azole[, idx_az, drop = FALSE], na.rm = TRUE)
  }
  colnames(global_rate_clim) <- years_u
  colnames(global_rate_az) <- years_u
  global_rate_samples[[ssp]] <- global_rate_clim
  global_rate_azole_samples[[ssp]] <- global_rate_az
  
  # Map generation (year 2100)
  make_map <- function(df, yr, var, scenario_label, brks, labs, cols) {
    sub <- df %>% filter(year == yr) %>% rename(map_var = !!var)
    map_df <- world_sf_map %>%
      left_join(sub, by = c("admin" = "INLA_location")) %>%
      mutate(bin = cut(map_var, breaks = brks, labels = labs, include.lowest = TRUE),
             bin = factor(bin, levels = labs))
    
    ggplot(map_df) +
      geom_sf(aes(fill = bin), color = "grey40", size = 0.5) +
      scale_fill_manual(
        values = setNames(cols, labs),
        limits = labs, drop = FALSE,
        na.value = "grey95",
        name = scenario_label,
        guide = guide_legend(nrow = 4)
      ) +
      theme_minimal() +
      theme(
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "bottom",
        legend.key.width = unit(1.2, "cm"),
        legend.key.height = unit(0.5, "cm")
      ) +
      ggtitle(paste0(ssp, " (", yr, ") - ", scenario_label))
  }
  
  p1 <- make_map(fut_summary_climate, 2100, "abs_change", "Climate only", breaks_abs, labels_abs, colors_abs)
  p2 <- make_map(fut_summary_climate, 2100, "rel_change", "Climate only", breaks_rel, labels_rel, colors_rel)
  p3 <- make_map(fut_summary_azole_df, 2100, "abs_change", "Azole tapered", breaks_abs, labels_abs, colors_abs)
  p4 <- make_map(fut_summary_azole_df, 2100, "rel_change", "Azole tapered", breaks_rel, labels_rel, colors_rel)
  
  ggsave(file.path(output_dir, paste0("map_", ssp, "_abs_2100.png")), p1, width = 12, height = 7, dpi = 200)
  ggsave(file.path(output_dir, paste0("map_", ssp, "_rel_2100.png")), p2, width = 12, height = 7, dpi = 200)
  ggsave(file.path(output_dir, paste0("map_", ssp, "_azole_abs_2100.png")), p3, width = 12, height = 7, dpi = 200)
  ggsave(file.path(output_dir, paste0("map_", ssp, "_azole_rel_2100.png")), p4, width = 12, height = 7, dpi = 200)
  
  maps_abs_climate[[ssp]] <- p1
  maps_rel_climate[[ssp]] <- p2
  maps_abs_azole[[ssp]] <- p3
  maps_rel_azole[[ssp]] <- p4
  
  cat(ssp, "completed\n")
}

# ---------- 9. Combine maps (output PDF) ----------
ordered_abs <- unlist(lapply(ssp_list, function(s) list(maps_abs_climate[[s]], maps_abs_azole[[s]])), recursive = FALSE)
ordered_rel <- unlist(lapply(ssp_list, function(s) list(maps_rel_climate[[s]], maps_rel_azole[[s]])), recursive = FALSE)

combined_abs <- wrap_plots(ordered_abs, ncol = 2, guides = "collect") +
  plot_annotation(title = "Left: Climate only   |   Right: Azole reduction") &
  theme(legend.position = "bottom")
ggsave(file.path(output_dir, "map_combined_abs_2100.pdf"), combined_abs,
       width = 14, height = 16, device = "pdf")

combined_rel <- wrap_plots(ordered_rel, ncol = 2, guides = "collect") +
  plot_annotation(title = "Left: Climate only   |   Right: Azole reduction") &
  theme(legend.position = "bottom")
ggsave(file.path(output_dir, "map_combined_rel_2100.pdf"), combined_rel,
       width = 14, height = 16, device = "pdf")

# ---------- 10. Line plots (95% CI, resistance rate, 2025-2100 only) ----------
scenario_colors <- c(
  "ssp126.climate_only" = "#1b9e77",
  "ssp126.azole_tapered" = "#a1dab4",
  "ssp245.climate_only" = "#7570b3",
  "ssp245.azole_tapered" = "#b3b3d9",
  "ssp370.climate_only" = "#d7191c",
  "ssp370.azole_tapered" = "#f4a582",
  "ssp585.climate_only" = "#e6ab02",
  "ssp585.azole_tapered" = "#ffd966"
)

label_map <- c(
  "ssp126.climate_only" = "SSP126 Climate only",
  "ssp126.azole_tapered" = "SSP126 Azole tapered",
  "ssp245.climate_only" = "SSP245 Climate only",
  "ssp245.azole_tapered" = "SSP245 Azole tapered",
  "ssp370.climate_only" = "SSP370 Climate only",
  "ssp370.azole_tapered" = "SSP370 Azole tapered",
  "ssp585.climate_only" = "SSP585 Climate only",
  "ssp585.azole_tapered" = "SSP585 Azole tapered"
)

prepare_trend <- function(samp_list, scenario_label) {
  lapply(names(samp_list), function(scn) {
    mat <- samp_list[[scn]]
    data.frame(
      ssp = scn,
      scenario = scenario_label,
      year = as.numeric(colnames(mat)),
      mean = colMeans(mat, na.rm = TRUE),
      lower = apply(mat, 2, quantile, 0.025, na.rm = TRUE),
      upper = apply(mat, 2, quantile, 0.975, na.rm = TRUE)
    )
  }) %>% bind_rows()
}

trend_future <- bind_rows(
  prepare_trend(global_rate_samples, "climate_only"),
  prepare_trend(global_rate_azole_samples, "azole_tapered")
) %>% mutate(group = paste(ssp, scenario, sep = "."))

plot_trend <- function(df, ylab, filename) {
  p <- ggplot(df, aes(x = year, y = mean, color = group, group = group)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey75", alpha = 0.25, color = NA) +
    geom_line(size = 0.9) +
    scale_color_manual(values = scenario_colors, labels = label_map, name = NULL) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(y = ylab) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      axis.line = element_blank(),
      plot.title = element_blank(),
      plot.margin = margin(40, 40, 40, 40),
      legend.position = "bottom",
      legend.text = element_text(size = 8),
      legend.title = element_blank(),
      legend.key.size = unit(0.6, "cm")
    )
  ggsave(file.path(output_dir, filename), p, width = 6, height = 5.5, dpi = 200)
}

plot_trend(trend_future, "Resistance rate", "trend_abs_all_ssp.png")

# ---------- 11. Export 2100 table ----------
reverse_map <- c(
  "Iran" = "Iran",
  "South Korea" = "South Korea",
  "Turkey" = "Turkiye",
  "United States of America" = "United States"
)

pred_2100 <- bind_rows(all_fut_change) %>%
  filter(year == 2100) %>%
  mutate(
    Country = ifelse(INLA_location %in% names(reverse_map),
                     reverse_map[INLA_location],
                     INLA_location),
    ssp_label = toupper(ssp),
    model = ifelse(
      scenario == "climate_only",
      ssp_label,
      paste0(ssp_label, " + agricultural azole reduction")
    )
  ) %>%
  select(Country, model, abs_change, abs_lower, abs_upper,
         rel_change, rel_lower, rel_upper)

write_xlsx(pred_2100, file.path(output_dir, "prediction_2100_all_ssp.xlsx"))
cat("\n2100 projections by country saved to:", output_dir, "\n")