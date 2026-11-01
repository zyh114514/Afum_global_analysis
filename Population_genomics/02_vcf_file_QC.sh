#!/bin/sh

# End-to-end joint variant calling pipeline for Aspergillus fumigatus. This
# script consolidates per-sample gVCFs into a GenomicsDB workspace, queries
# the database with GATK SelectVariants, performs joint genotyping with
# GATK GenotypeGVCFs, and applies sequential hard filtration: VariantFiltration
# for SNP/Indel, followed by indel removal, PASS filtering, biallelic selection,
# depth/genotype-quality filtering, chromosome renaming, and MAF/depth/
# missingness filtering via bcftools.

# ======================================================================
# Step 1: Combine all gVCF files into a GenomicsDB workspace
# ======================================================================

ls *.g.vcf > gvcf_list.txt

# Create output directory
output_dir_vcf="../combine_vcf"
if [ ! -d "$output_dir_vcf" ]; then
    mkdir -p "$output_dir_vcf"
fi

# Create temp directory
temp_dir="../temp"
if [ ! -d "$temp_dir" ]; then
    mkdir -p "$temp_dir"
fi

# Set path of java jdk (local version)
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# Set path of reference genome
REF_GENOME_Vcalling="/home/zhangyuhang/globaf/Aspergillus_fumigatus_Af293/GCF_000002655.1/GCF_000002655.1_ASM265v1_genomic.fna"

# Set output combined gvcf file name
OUTPUT="${output_dir_vcf}/A_fumigatus.g.vcf"

# Set path of gvcf list file
GVCF_LIST="gvcf_list.txt"

 # Run GATK CombineGVCFs
java -Xms64g -Xmx64g -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar GenomicsDBImport \
    -R $REF_GENOME_Vcalling \
    $(xargs -a $GVCF_LIST -I {} echo "-V {}") \
    --genomicsdb-workspace-path my_database \
    --tmp-dir ../temp \
    --intervals whole_genome.bed \
    --max-num-intervals-to-import-in-parallel 10 \
    --batch-size 50 \
    --reader-threads 8 \

# Check if command succeeded
if [ $? -eq 0 ] ; then
    echo "Processing complete in combining gvcfs"
else
    echo "Error processing sample in combining gvcfs"
fi

# ======================================================================
# Step 2: Query the GenomicsDB workspace and export a combined gVCF
# ======================================================================

# Set path of java jdk (local version)
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# Set path of reference genome
REF_GENOME_Vcalling="/home/zhangyuhang/globaf/Aspergillus_fumigatus_Af293/GCF_000002655.1/GCF_000002655.1_ASM265v1_genomic.fna"

# Set sample name
INPUT_GVCF="A_fumigatus"

# Run GATK SelectVariants to query variants and generate vcf file
java -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar SelectVariants \
    -R $REF_GENOME_Vcalling \
    -V gendb://my_database \
    -L whole_genome.bed \
    -O "../combine_vcf/${INPUT_GVCF}.g.vcf.gz"

# Check if command succeeded
if [ $? -eq 0 ] ; then
    echo "Processing complete in SNP seperation"
else
    echo "Error processing sample in SNP seperation"
fi

# ======================================================================
# Step 3: Joint genotyping with GATK GenotypeGVCFs
# ======================================================================

# gvcf group calling

# Set path of java jdk (local version)
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# Set path of reference genome
REF_GENOME_Vcalling="/home/zhangyuhang/globaf/Aspergillus_fumigatus_Af293/GCF_000002655.1/GCF_000002655.1_ASM265v1_genomic.fna"

# Set sample name
INPUT_GVCF="A_fumigatus"

# Run GATK GenotypeGVCFs
java -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar GenotypeGVCFs \
    -R ${REF_GENOME_Vcalling} \
    -V "${INPUT_GVCF}.g.vcf.gz" \
    -O "${INPUT_GVCF}.HC.vcf.gz"

# Check if command succeeded
if [ $? -eq 0 ] ; then
    echo "Processing complete in converting gvcf to vcf"
else
    echo "Error processing sample in converting gvcf to vcf"
fi

# ======================================================================
# Step 4: First hard filtration of low-quality variants (SNP and Indel)
# ======================================================================

# Filtrate low quality variants via hard filtration

# Set path of java jdk (local version)
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# Set sample name
INPUT_GVCF="A_fumigatus"

# Run GATK VariantFiltration for SNP
java -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar VariantFiltration \
    -V "${INPUT_GVCF}.snp.vcf.gz" \
    --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0" \
    --filter-name "Filter" \
    -O "${INPUT_GVCF}.clean.snp.vcf.gz"

# Check if command succeeded
if [ $? -eq 0 ] ; then
    echo "Processing complete in SNP filtration"
else
    echo "Error processing sample in SNP filtration"
fi

# Run GATK VariantFiltration for indel
# Ref. Xiao Meng Ct
java -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar VariantFiltration \
    -V "${INPUT_GVCF}.indel.vcf.gz" \
    --filter-expression "QD < 2.0 || QUAL < 30 || FS > 200" \
    --filter-name "Filter" \
    -O "${INPUT_GVCF}.clean.indel.vcf.gz"

# Check if command succeeded
if [ $? -eq 0 ] ; then
    echo "Processing complete in indel filtration"
else
    echo "Error processing sample in indel filtration"
fi

# Generate filtration report
# NOTE: filtered VCFs are read directly in compressed form (zcat) so that the
# downstream Step 5 can still consume A_fumigatus.clean.snp.vcf.gz
FILTER_REPORT="filter_report.txt"
> "$FILTER_REPORT"

echo "SNP" >> $FILTER_REPORT
echo "No. of passed variants" >> "$FILTER_REPORT"
zcat ${INPUT_GVCF}.clean.snp.vcf.gz | grep PASS | wc -l >> "$FILTER_REPORT"
echo "No. of filtered variants" >> "$FILTER_REPORT"
zcat ${INPUT_GVCF}.clean.snp.vcf.gz | grep Filter | wc -l >> "$FILTER_REPORT"
echo "" >> "$FILTER_REPORT"

echo "Indel" >> $FILTER_REPORT
echo "No. of passed variants" >> "$FILTER_REPORT"
zcat ${INPUT_GVCF}.clean.indel.vcf.gz | grep PASS | wc -l >> "$FILTER_REPORT"
echo "No. of filtered variants" >> "$FILTER_REPORT"
zcat ${INPUT_GVCF}.clean.indel.vcf.gz | grep Filter | wc -l >> "$FILTER_REPORT"

# ======================================================================
# Step 5: Second hard filtration (bcftools version)
# ======================================================================

# Final filtrate low quality variants via hard filtration (bcftools version)

# ============================================================
# Step 5.1: Remove indels
# ============================================================
bcftools view --exclude-types indels \
    A_fumigatus.clean.snp.vcf.gz \
    -Oz -o A_fumigatus.s1.vcf.gz

echo "Passed mutants (s1):"
bcftools view A_fumigatus.s1.vcf.gz | grep -v "^#" | grep PASS | wc -l
echo "Approx. total mutants (s1):"
bcftools view A_fumigatus.s1.vcf.gz | grep -v "^#" | wc -l

# ============================================================
# Step 5.2: Remove non-pass (filtered) variants
# (keep only FILTER="PASS" or FILTER=".")
# ============================================================
bcftools view -f PASS,. \
    A_fumigatus.s1.vcf.gz \
    -Oz -o A_fumigatus.s2.vcf.gz

echo "Passed mutants (s2, all PASS now):"
bcftools view A_fumigatus.s2.vcf.gz | grep -v "^#" | wc -l
echo "Approx. total mutants (s1):"
bcftools view A_fumigatus.s1.vcf.gz | grep -v "^#" | wc -l

# ============================================================
# Step 5.3: Keep only biallelic SNPs
# ============================================================
bcftools view --min-alleles 2 --max-alleles 2 --exclude-types indels \
    A_fumigatus.s2.vcf.gz \
    -Oz -o A_fumigatus.s3.vcf.gz

echo "s3 loci amount:"
bcftools view A_fumigatus.s3.vcf.gz | grep -v "^#" | wc -l

# ============================================================
# Step 5.4: Hard filtration (minDP 5, no minGQ)
# ============================================================
# Set genotypes to missing if DP < 5
bcftools filter -e 'FMT/DP<5' -S . \
    A_fumigatus.s3.vcf.gz \
    -Oz -o A_fumigatus.s4.vcf.gz

echo "s4 loci amount:"
bcftools view A_fumigatus.s4.vcf.gz | grep -v "^#" | wc -l

# ============================================================
# Step 5.5: Rename chromosomes to match NCBI Af293 reference
# ============================================================
# Make sure chr_map.txt has correct separator (tab or single space)
bcftools annotate --rename-chrs chr_map.txt \
    A_fumigatus.s4.vcf.gz \
    -Oz -o A_fumigatus.s5.snp.vcf.gz

echo "s5 (chr renamed) stats:"
bcftools stats A_fumigatus.s5.snp.vcf.gz > vcf_stats_s5.txt

# ============================================================
# Step 5.6: MAF filtering (threshold = 0.0001, meanDP >=20, missing <=10%)
# ============================================================
# Fill necessary INFO tags if missing (AF, MAF, AN, etc.)
bcftools +fill-tags \
    A_fumigatus.s5.snp.vcf.gz \
    -- -t AF,MAF,AN,F_MISSING \
    -Oz -o A_fumigatus.s5.tagged.vcf.gz

# Apply site-level filters: MAF >= 0.0001, mean depth >=20, missing rate <= 0.1
bcftools view -i 'INFO/MAF>=0.0001 && MEAN(FMT/DP)>=20 && F_MISSING<=0.1' \
    A_fumigatus.s5.tagged.vcf.gz \
    -Oz -o A_fumigatus.s6.snp.vcf.gz

echo "after MAF filtration (0.0001):"
bcftools view A_fumigatus.s6.snp.vcf.gz | grep -v "^#" | wc -l

bcftools stats A_fumigatus.s6.snp.vcf.gz > vcf_stats_s6.txt

# Optional: remove intermediate tagged file
rm -f A_fumigatus.s5.tagged.vcf.gz

echo ""
echo "All done. Final files:"
echo "  A_fumigatus.s5.snp.vcf.gz, vcf_stats_s5.txt"
echo "  A_fumigatus.s6.snp.vcf.gz, vcf_stats_s6.txt"