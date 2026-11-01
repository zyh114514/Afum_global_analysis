#!/bin/sh

# Define input VCF path
VCF="/home/zhangyuhang/globaf/260506_new_variant_calling/variantProcessing/combine_vcf/A_fumigatus.s6.vcf.gz"

# Sample lists for the three continents (one sample ID per line, no header)
POPS="asia_oceania europe america"

for POP in $POPS; do
    # Automatically convert to PLINK two-column format (FID=0, IID=original ID)
    awk '{print "0", $1}' "${POP}.txt" > "${POP}_2col.txt"

    # Compute LD for this continental subpopulation
    plink2 \
      --vcf "$VCF" \
      --keep "${POP}_2col.txt" \
      --r2-unphased \
      --ld-window-kb 1000 \
      --ld-window-r2 0 \
      --maf 0.05 \
      --out "ld_${POP}"

    # Remove the temporary file for this population
    rm -f "${POP}_2col.txt"
done