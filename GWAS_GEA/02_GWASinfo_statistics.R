# ============================================================
# Complete analysis pipeline (MAF >= 0.01 sites only)
# including Factor merging and gene_id assignment
# ============================================================
# Changes:
#   - Step 2: Factor merging no longer depends on position; merges across sites and analyses
#   - Step 6 (new): add gene_id via the GTF using protein_id mapping
#   - Immediately after loading GWAS data, convert numeric chromosomes to RefSeq accessions
# All inputs, operations, and outputs are in the current working directory.
# ============================================================

library(readxl)
library(dplyr)
library(writexl)
library(stringr)
library(ggplot2)

# ---- Chromosome mapping (numeric -> RefSeq accession) ----
chr_mapping <- c("1" = "NC_007194.1", "2" = "NC_007195.1", "3" = "NC_007196.1",
                 "4" = "NC_007197.1", "5" = "NC_007198.1", "6" = "NC_007199.1",
                 "7" = "NC_007200.1", "8" = "NC_007201.1")

# ============================================================
# Step 1: Load GWAS data, MAF summary and plot
# ============================================================

# 1.1 Read GWAS data (keep Factor and MAF columns) and immediately convert
# numeric chromosomes to RefSeq accessions
gwas_raw <- read_excel("FarmCPU_collection.xlsx") %>%
  mutate(
    chromosome = as.character(chromosome),
    position   = as.numeric(position),
    MAF        = as.numeric(MAF)
  ) %>%
  # New: convert numeric chromosomes to RefSeq accessions
  mutate(chromosome = chr_mapping[chromosome]) %>%
  select(chromosome, position, matches("_P$"), Factor, MAF)

# ---- MAF summary table ----
maf_summary <- gwas_raw %>%
  mutate(maf_group = ifelse(MAF < 0.05, "MAF<0.05", "MAF>=0.05")) %>%
  group_by(chromosome, maf_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = maf_group, values_from = count, values_fill = 0)

write_xlsx(maf_summary, "MAF_summary_by_chromosome.xlsx")

# ---- MAF distribution histogram ----
p <- ggplot(gwas_raw, aes(x = MAF)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white") +
  facet_wrap(~ chromosome, scales = "free_y") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed") +
  labs(title = "MAF distribution per chromosome",
       x = "Minor Allele Frequency", y = "Number of loci") +
  theme_minimal()

ggsave("MAF_histogram_by_chromosome.pdf", plot = p, width = 12, height = 8)

# ---- Filter: keep only sites with MAF >= 0.01 ----
gwas_data <- gwas_raw %>%
  filter(MAF >= 0.01)

# ============================================================
# Step 2: Annotate GWAS sites with genes, extract protein IDs, merge Factor
# ============================================================

# 2.1 Read and process the GTF file (CDS only)
gtf_data <- read.delim("genomic.gtf", header = FALSE, sep = "\t",
                       comment.char = "#", quote = "",   # do not parse quotes
                       col.names = c("seqname", "source", "feature", "start", "end",
                                     "score", "strand", "frame", "attribute")) %>%
  filter(feature == "CDS") %>%
  mutate(
    start     = as.numeric(start),
    end       = as.numeric(end),
    attribute = as.character(attribute)
  ) %>%
  select(seqname, start, end, attribute)

# 2.2 Interval matching (+/-1 kb), extract protein IDs, and merge Factor
matched <- gwas_data %>%
  inner_join(gtf_data, by = c("chromosome" = "seqname"), relationship = "many-to-many") %>%
  filter(position >= start - 1000 & position <= end + 1000) %>%
  mutate(
    attribute = str_extract(attribute, "(?<=protein_id\\s)[^;]+"),
    attribute = str_remove_all(attribute, "[\'\"]")
  ) %>%
  select(attribute, start, end, chromosome, position, matches("_P$"), Factor, MAF)

# ---------- Gene-level Factor merging ----------
gene_factor <- matched %>%
  group_by(attribute, start, end, chromosome) %>%
  summarise(
    Factor_merged = paste(unique(na.omit(Factor)), collapse = ","),
    .groups = "drop"
  )

result <- matched %>%
  left_join(gene_factor, by = c("attribute", "start", "end", "chromosome")) %>%
  mutate(Factor = Factor_merged) %>%
  select(-Factor_merged) %>%
  distinct()

# 2.3 Save Step 1 output
write_xlsx(result, "Af_allsample_GWAS_annotation.xlsx")

# ============================================================
# Step 3: Merge eggNOG functional annotation
# ============================================================

# 3.1 Read Step 1 output and clean remaining quotes in attribute
file_a <- read_excel("Af_allsample_GWAS_annotation.xlsx") %>%
  mutate(attribute = as.character(attribute),
         attribute = str_remove_all(attribute, "[\'\"]"))

# 3.2 Read the eggNOG file and extract protein IDs
file_b <- read_excel("out.emapper.annotations.xlsx") %>%
  select(-evalue, -score) %>%
  mutate(query = as.character(query)) %>%
  mutate(query = str_extract(query, "XP_\\d+\\.\\d+"))

# 3.3 Merge on protein ID
merged_data <- file_a %>%
  inner_join(file_b, by = c("attribute" = "query"), relationship = "many-to-many") %>%
  distinct()

# 3.4 Save Step 2 output
write_xlsx(merged_data, "Af_allsample_GWAS_annotation_eggnog.xlsx")

# ============================================================
# Step 4: Add snpEff effect annotation
# ============================================================

# 4.1 Read Step 2 output
gwas_eggnog <- read_excel("Af_allsample_GWAS_annotation_eggnog.xlsx") %>%
  mutate(
    chromosome = as.character(chromosome),
    position   = as.numeric(position)
  )

# 4.2 Read the snpEff annotation file (keep only CHROM, POS, EFFECTS)
snpeff <- read.table("snpEff_info.txt", header = TRUE, sep = "\t", comment.char = "#",
                     stringsAsFactors = FALSE) %>%
  select(CHROM = 1, POS = 2, EFFECTS = 3) %>%
  mutate(
    CHROM = as.character(CHROM),
    POS   = as.numeric(POS)
  ) %>%
  distinct(CHROM, POS, .keep_all = TRUE)

# 4.3 Left-join to add the EFFECTS column
result_final <- gwas_eggnog %>%
  left_join(snpeff, by = c("chromosome" = "CHROM", "position" = "POS"))

# ============================================================
# Step 5: Deduplicate and convert chromosome numbering
# ============================================================

# 5.1 Deduplicate based on attribute, start, end, Factor
result_final <- result_final %>%
  distinct(attribute, start, end, Factor, .keep_all = TRUE)

# 5.2 Convert chromosome names from RefSeq accessions to numeric 1-8
# (Note: Step 1 already converted to RefSeq, so this condition is not satisfied
# and chromosome values remain unchanged in practice)
result_final <- result_final %>%
  mutate(chromosome = ifelse(chromosome %in% names(chr_mapping),
                             chr_mapping[chromosome],
                             chromosome))

# ============================================================
# Step 6: Add gene_id via the GTF
# ============================================================

# 6.1 Build a protein_id -> gene_id mapping table (using all rows in the GTF)
gtf_all <- read.delim("genomic.gtf", header = FALSE, sep = "\t",
                      comment.char = "#", quote = "",
                      col.names = c("seqname", "source", "feature", "start", "end",
                                    "score", "strand", "frame", "attribute"))

gene_map <- gtf_all %>%
  mutate(
    gene_id    = str_extract(attribute, 'gene_id "([^"]+)"') %>% 
      str_remove_all('gene_id "|"'),
    protein_id = str_extract(attribute, 'protein_id "([^"]+)"') %>% 
      str_remove_all('protein_id "|"')
  ) %>%
  filter(!is.na(protein_id) & protein_id != "") %>%
  select(protein_id, gene_id) %>%
  distinct() %>%
  group_by(protein_id) %>% slice(1) %>% ungroup()

# 6.2 Add gene_id to result_final
result_final <- result_final %>%
  left_join(gene_map, by = c("attribute" = "protein_id")) %>%
  relocate(gene_id, .after = attribute)

# ============================================================
# Step 7: Save the final files
# ============================================================

# Save the full result (with position and MAF, and gene_id)
write_xlsx(result_final, "Af_allsample_GWAS_annotation_eggnog_snpEff.xlsx")

# Build the gene list (drop position and MAF, one row per gene, with gene_id)
significant_genes <- result_final %>%
  select(-position, -MAF) %>%
  distinct(attribute, .keep_all = TRUE)

write_xlsx(significant_genes, "significant_genes.xlsx")

# ---- Completion messages ----
message("All pipeline steps completed! Files generated:")
message("1. MAF_summary_by_chromosome.xlsx (MAF summary table)")
message("2. MAF_histogram_by_chromosome.pdf (MAF distribution histogram)")
message("3. Af_allsample_GWAS_annotation_eggnog_snpEff.xlsx (full annotation with gene_id)")
message("4. significant_genes.xlsx (final gene list with gene_id)")