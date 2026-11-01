# =============================================================================
# Preprocess future temperature and precipitation projections from the Climate
# Change Knowledge Portal (CCKP) to support the downstream resistance projection
# analysis.
# Part 1 converts the first-column ISO3 codes in the temperature workbooks to
# country names, keeps only the target country list, and writes one
# _country.xlsx file per SSP scenario.
# Part 2 reads the monthly precipitation JSON files, aggregates them into annual
# precipitation totals and the within-year coefficient of variation, computes
# multi-model ensemble statistics (median, p10, p90) per country-year-scenario,
# and writes one Excel file per SSP scenario.
# All inputs, operations, and outputs are in the current working directory.
# =============================================================================

# ---------- 1. Load required packages ----------
# Run first if not installed:
# install.packages(c("readxl","writexl","countrycode","dplyr","tidyr","jsonlite"))
library(readxl)
library(writexl)
library(countrycode)
library(dplyr)
library(tidyr)
library(jsonlite)

# ---------- 2. Target country list (47 countries) ----------
target_countries <- c(
  "Argentina", "Australia", "Austria", "Azerbaijan", "Belgium", "Benin", "Brazil",
  "Burkina Faso", "Canada", "Chile", "China", "Colombia", "Denmark", "France", "Germany",
  "Greece", "Hungary", "India", "Iran", "Ireland", "Italy",
  "Japan", "Kenya", "Kuwait", "Malaysia", "Mexico", "Netherlands", "New Zealand",
  "Nigeria", "Norway", "Pakistan", "Paraguay",
  "Peru", "Poland", "Portugal", "Romania", "Singapore", "Slovenia",
  "South Korea", "Spain", "Sudan", "Sweden", "Switzerland", "Thailand",
  "Turkiye", "United Kingdom", "United States", "Vietnam"
)

# ---------- 3. Unified country-name mapping ----------
# countrycode may return Turkey / Türkiye, Korea, Republic of, etc. across versions;
# normalize them to the spellings used in target_countries.
name_map <- c(
  "Turkey"                     = "Turkiye",
  "Türkiye"                    = "Turkiye",
  "Korea, Republic of"         = "South Korea",
  "Republic of Korea"          = "South Korea",
  "Korea, South"               = "South Korea",
  "Iran, Islamic Republic of"  = "Iran",
  "Iran (Islamic Republic of)" = "Iran",
  "Islamic Republic of Iran"   = "Iran",
  "United States of America"   = "United States",
  "Viet Nam"                   = "Vietnam",
  "United Kingdom of Great Britain and Northern Ireland" = "United Kingdom"
)

# =============================================================================
# Part 1: Temperature workbooks (ISO3 -> country name, filter to target list)
# =============================================================================

# ---------- 4. Temperature input files ----------
files <- c(
  "temperature_processed_ssp126_v2.xlsx",
  "temperature_processed_ssp245_v2.xlsx",
  "temperature_processed_ssp370_v2.xlsx",
  "temperature_processed_ssp585_v2.xlsx"
)

# ---------- 5. Process a single file ----------
process_one <- function(fname) {
  in_file  <- fname
  out_file <- sub("\\.xlsx$", "_country.xlsx", fname)
  
  cat("\n>>> Processing:", fname, "\n")
  
  df <- read_excel(in_file)
  col1 <- names(df)[1]              # name of the first column
  
  # Clean ISO3 codes
  iso <- toupper(trimws(as.character(df[[1]])))
  
  # ISO3 -> English country name
  nm <- countrycode(iso, origin = "iso3c",
                    destination = "country.name", warn = TRUE)
  
  # Normalize names (values not in name_map are left unchanged)
  idx <- match(nm, names(name_map))
  hit <- !is.na(idx)
  nm[hit] <- name_map[idx[hit]]
  
  # Report rows whose ISO3 could not be mapped
  bad <- unique(iso[is.na(nm)])
  if (length(bad) > 0) {
    cat("  [INFO] The following ISO3 codes could not be mapped to country names:\n   ",
        paste(bad, collapse = ", "), "\n")
  }
  
  df[[1]] <- nm
  
  # Keep only target countries
  df_keep <- df %>% filter(.data[[col1]] %in% target_countries)
  
  # Report target countries missing from this file
  missing_c <- setdiff(target_countries, unique(df_keep[[col1]]))
  if (length(missing_c) > 0) {
    cat("  [INFO] The following target countries were not found in this file:\n   ",
        paste(missing_c, collapse = ", "), "\n")
  }
  
  # Write output
  write_xlsx(df_keep, path = out_file)
  cat("  ✔ Output:", basename(out_file),
      "(", nrow(df_keep), "rows /", length(unique(df_keep[[col1]])), "countries)\n")
}

# ---------- 6. Batch execution ----------
for (f in files) {
  if (!file.exists(f)) {
    cat("[WARNING] File does not exist, skipped:", f, "\n")
    next
  }
  process_one(f)
}

# =============================================================================
# Part 2: Precipitation JSON files (annual total and within-year CV, ensemble)
# =============================================================================

# ---------- 7. Build ISO3 -> country name mapping from a temperature file ----------
temp_file <- list.files(pattern = "^cmip6_tas_.*\\.xlsx$", full.names = TRUE)[1]
if (is.na(temp_file)) stop("No temperature file was found; cannot build the country-code mapping.")

raw_temp <- read_excel(temp_file, col_types = "text")
# The temperature file has code and name in its first two columns
colnames(raw_temp)[1:2] <- c("code", "name")
iso_to_name <- raw_temp %>%
  select(code, name) %>%
  distinct() %>%
  filter(!is.na(code), !is.na(name)) %>%
  pull(name, name = code)   # named vector: key = ISO3 code, value = full country name

# ---------- 8. Read and process all precipitation JSON files ----------
json_files <- list.files(pattern = "^cmip6_pr_.*_monthly\\.json$", full.names = TRUE)
cat("Found", length(json_files), "precipitation JSON files\n")

all_precip <- list()

for (f in json_files) {
  fname <- basename(f)
  
  # Parse filename: cmip6_pr_{model}_{scenario}_monthly.json
  core <- sub("^cmip6_pr_", "", fname)
  core <- sub("_monthly\\.json$", "", core)
  parts <- strsplit(core, "_")[[1]]
  if (length(parts) < 2) next
  scenario <- parts[length(parts)]   # last field is the scenario
  model    <- paste(parts[1:(length(parts)-1)], collapse = "-")  # merge preceding fields into model name
  
  cat("  ", fname, "→ model:", model, ", scenario:", scenario, "\n")
  
  # Read JSON
  raw_json <- fromJSON(f, simplifyVector = TRUE)
  country_data <- raw_json$data   # named list: key = country code, value = time-series key-value pairs
  
  # Loop over countries
  records <- list()
  for (iso in names(country_data)) {
    ts <- country_data[[iso]]   # time series, e.g., {"2015-01":26.47,...}
    if (length(ts) == 0) next
    
    # Extract year-month and precipitation values
    ym <- names(ts)
    values <- as.numeric(unlist(ts))
    years <- as.integer(sub("-.*", "", ym))
    months <- as.integer(sub(".*-", "", ym))
    
    # Full country name
    country_name <- iso_to_name[iso]
    if (is.na(country_name)) next  # skip if unmapped
    
    # Apply name normalization
    country_name <- ifelse(country_name %in% names(name_map),
                           name_map[country_name],
                           country_name)
    
    # Whether this is a target country
    if (!country_name %in% target_countries) next
    
    df <- data.frame(
      country = country_name,
      year    = years,
      month   = months,
      pr      = values,
      model   = model,
      scenario = scenario,
      stringsAsFactors = FALSE
    )
    records[[length(records) + 1]] <- df
  }
  
  if (length(records) > 0) {
    all_precip[[length(all_precip) + 1]] <- bind_rows(records)
  }
}

precip_all <- bind_rows(all_precip)
cat("Merged raw record count:", nrow(precip_all), "\n")

# ---------- 9. Restrict to 2027-2100 ----------
precip_all <- precip_all %>% filter(year >= 2025)

# ---------- 10. Compute annual precipitation and within-year CV ----------
# Aggregate by country-year-model-scenario
annual_stats <- precip_all %>%
  group_by(country, year, model, scenario) %>%
  summarise(
    annual_pr = sum(pr, na.rm = TRUE),                         # annual precipitation
    pr_cv     = sd(pr, na.rm = TRUE) / mean(pr, na.rm = TRUE), # within-year coefficient of variation
    .groups = "drop"
  )

# ---------- 11. Multi-model ensemble statistics (median/p10/p90) ----------
# For each (country, year, scenario), summarize annual_pr and pr_cv across models
ensemble_stats <- annual_stats %>%
  group_by(country, year, scenario) %>%
  summarise(
    # Annual precipitation
    pr_median = median(annual_pr, na.rm = TRUE),
    pr_p10    = quantile(annual_pr, probs = 0.10, na.rm = TRUE),
    pr_p90    = quantile(annual_pr, probs = 0.90, na.rm = TRUE),
    # Within-year coefficient of variation
    cv_median = median(pr_cv, na.rm = TRUE),
    cv_p10    = quantile(pr_cv, probs = 0.10, na.rm = TRUE),
    cv_p90    = quantile(pr_cv, probs = 0.90, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(country, scenario, year)

# ---------- 12. Split by scenario and write Excel files ----------
scenarios <- unique(ensemble_stats$scenario)
for (scen in scenarios) {
  df_scen <- ensemble_stats %>%
    filter(scenario == scen) %>%
    select(-scenario)
  
  out_file <- paste0("precipitation_processed_", scen, ".xlsx")
  write_xlsx(df_scen, out_file)
  cat("Output:", out_file, "(", nrow(df_scen), "rows )\n")
}

cat("Precipitation data processing completed!\n")