#!/bin/sh

# Population structure analysis with ADMIXTURE. This script converts the final
# filtered SNP VCF into PLINK binary format, performs LD pruning
# (--indep-pairwise 10 10 0.2) to remove dependent loci, and then runs
# ADMIXTURE for ancestral cluster numbers K = 2 to 15 with cross-validation.

# ======================================================================
# Step 1: Convert VCF to PLINK bed/bim/fam
# ======================================================================

# ADMIXTURE

# convert vcf 2 ped/bed
~/software/plink2 --vcf A_fumigatus.s6.vcf.gz --make-bed --out all --allow-extra-chr --keep-allele-order --set-missing-var-ids @:#

# ======================================================================
# Step 2: LD pruning
# ======================================================================

# LD filter
# separate dependent loci
~/software/plink2 --bfile all --set-all-var-ids @:# --indep-pairwise 10 10 0.2
# check loci no
echo "excluded loci no:"
wc -l plink2.prune.out
echo "remained loci no:"
wc -l plink2.prune.in

# filter
~/software/plink2 --bfile all --set-all-var-ids @:# --exclude plink2.prune.out --make-bed --out A_fumigatus.adm.snp

# ======================================================================
# Step 3: Run ADMIXTURE for K = 2 to 15
# ======================================================================

# ADMIXTURE
for i in $(seq 2 15); do
    ~/software/admixture_linux-1.3.0/admixture -j16 --cv --seed 42 A_fumigatus.adm.snp.bed $i > A_fumigatus_adm_$i.log
done