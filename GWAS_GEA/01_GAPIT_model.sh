#!/bin/sh

# GWAS pipeline for Aspergillus fumigatus.
# Part 1 covers VCF -> PLINK -> HapMap format conversion via PLINK2 and TASSEL
# (most conversion commands are kept commented out because the intermediate
# files were already produced in earlier runs).
# Part 2 converts the VCF to PLINK binary format and applies a genotype
# missingness filter.
# Part 3 runs GAPIT GWAS with the Blink and FarmCPU models.
# All inputs, operations, and outputs are in the current working directory.

# ======================================================================
# Part 1: VCF -> PLINK -> HapMap conversion
# ======================================================================

# Convert vcf file to plink file
#~/software/plink2 \
#	--vcf A_fumigatus.s7.vcf.gz \
#	--make-bed \
#	--out A_fumigatus_gemma \
#	--allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

# Convert to ped file
#~/software/plink2 --bfile Af_gemma_maf --export ped --out Af_gemma_maf --allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

# Convert filtered ped to vcf file
#~/software/plink2 --pedmap Af_gemma_maf --export vcf --out Af_gemma_maf --allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

# Convert to hmp file using tassel
#run_pipeline.pl -Xmx5g -vcf Af_gemma_maf.vcf -export Af_gapit_maf -exportType Hapmap
gzip Af_gapit_maf.hmp.txt

# ======================================================================
# Part 2: VCF -> PLINK binary with genotype missingness filter
# ======================================================================

# convert vcf 2 bed
~/software/plink2 \
	--vcf A_fumigatus.s6.vcf.gz \
	--make-bed \
	--out A_fumigatus_s6 \
	--allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

~/software/plink2 \
	--bfile A_fumigatus_s6 \
	--geno 0.05 \
	--make-bed \
	--out Af_genofilter \
	--allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

# ======================================================================
# Part 3: GAPIT GWAS (Blink and FarmCPU)
# ======================================================================

Rscript - << 'END_R_SCRIPT'
library(GAPIT)
library(data.table)

set.seed(42)

myY <- fread("Af_phenotype_GAPIT.txt", sep = "\t", header = TRUE)
myG <- fread("Af_maf.hmp.txt", sep = "\t", header = FALSE)
myCV <- fread("Af_Q_GAPIT.txt", sep = "\t", header = TRUE)

GWAS_result <- GAPIT(
  Y = myY[,c(1,2)],
  G = myG,
  model = c("Blink","FarmCPU"),
  PCA.total = 10,
  SNP.MAF = 0.01,
  CV = myCV,
  Geno.View.output = FALSE,
  file.output = TRUE
)
END_R_SCRIPT