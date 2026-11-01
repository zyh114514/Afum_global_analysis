# =============================================================================
# PCA for socioeconomic & infrastructure factors (columns 10-21)
# Input:  merged_indicators_v4_pretreatment1.xlsx
# Output: PCA_results.xlsx (loadings, scores, eigenvalues),
#         scree_plot.png, biplot.png
# All input, processing, and output are done in the current working directory.
# =============================================================================

# ------------------------- 1. Packages -------------------------
packages_needed <- c("readxl", "openxlsx", "factoextra", "ggplot2")
packages_to_install <- packages_needed[!(packages_needed %in% installed.packages()[,"Package"])]
if(length(packages_to_install)) install.packages(packages_to_install, repos = "https://cloud.r-project.org")
lapply(packages_needed, library, character.only = TRUE)

# ------------------------- 2. Load data -------------------------
input_path <- "merged_indicators_v4_pretreatment1.xlsx"
df <- read_excel(input_path)
cat("Data loaded. Rows:", nrow(df), "Columns:", ncol(df), "\n")

# ------------------------- 3. Select columns 10-21 -------------------------
# Adjust if your column indexing differs (e.g., if there are non-numeric columns)
# Assuming columns 10 to 21 are exactly the factors.
factor_data <- df[, 10:21]
factor_names <- colnames(factor_data)
cat("Factors used:", factor_names, "\n")

# Check for missing values and constant columns
if(any(is.na(factor_data))) {
  warning("Missing values detected. PCA may fail. Consider imputation first.")
}
constant_cols <- which(apply(factor_data, 2, sd, na.rm = TRUE) == 0)
if(length(constant_cols) > 0) {
  warning("Constant columns removed: ", paste(factor_names[constant_cols], collapse = ", "))
  factor_data <- factor_data[, -constant_cols]
}

# ------------------------- 4. Perform PCA (scaled) -------------------------
pca <- prcomp(factor_data, center = TRUE, scale. = TRUE)
summary(pca)

# ------------------------- 5. Extract results -------------------------
# Loadings (rotation matrix)
loadings <- as.data.frame(pca$rotation)
loadings <- cbind(Variable = rownames(loadings), loadings)
rownames(loadings) <- NULL

# Scores (match original row order)
scores <- as.data.frame(pca$x)
# Add an ID column if you want to keep row alignment, or simply write as is.
# Scores are in the same order as input rows.

# Eigenvalues and variance explained
eig <- get_eig(pca)
eig_table <- eig
colnames(eig_table) <- c("Eigenvalue", "Variance_Percent", "Cumulative_Variance_Percent")

# ------------------------- 6. Plots and save -------------------------
# Scree plot
scree_plot <- fviz_eig(pca, addlabels = TRUE, main = "Scree Plot")
ggsave("scree_plot.png",
       scree_plot, width = 8, height = 6, dpi = 150)
cat("Scree plot saved.\n")

# Biplot with variable names
biplot_plot <- fviz_pca_biplot(pca, repel = TRUE,
                               col.var = "steelblue", # Variables color
                               col.ind = "gray50",   # Individuals color
                               title = "PCA Biplot",
                               label = "var",        # Show variable labels
                               addEllipses = FALSE)
ggsave("biplot.png",
       biplot_plot, width = 10, height = 8, dpi = 150)
cat("Biplot saved.\n")

# Alternative base R biplot (uncomment if needed)
# png("biplot_base.png", width = 1000, height = 800)
# biplot(pca, scale = 0, cex = 0.7, col = c("grey70", "blue"))
# dev.off()

# ------------------------- 7. Write results to xlsx -------------------------
output_path <- "PCA_results.xlsx"

wb <- createWorkbook()
addWorksheet(wb, "Loadings")
addWorksheet(wb, "Scores")
addWorksheet(wb, "Eigenvalues")

writeData(wb, "Loadings", loadings, startCol = 1, startRow = 1, colNames = TRUE)
writeData(wb, "Scores", scores, startCol = 1, startRow = 1, colNames = TRUE)
writeData(wb, "Eigenvalues", eig_table, startCol = 1, startRow = 1, colNames = TRUE, rowNames = TRUE)

# Optional: add a metadata sheet
addWorksheet(wb, "Info")
writeData(wb, "Info", data.frame(
  Input_File = basename(input_path),
  Columns_Used = paste(factor_names, collapse = ", "),
  Method = "PCA (scaled, correlation matrix)",
  Date = Sys.Date()
), startCol = 1, startRow = 1)

saveWorkbook(wb, output_path, overwrite = TRUE)
cat("PCA results saved to:", output_path, "\n")