#!/bin/sh

# Phylogenetic tree construction pipeline. This script converts the final
# filtered SNP VCF into PHYLIP format via vcf2phylip, then infers a maximum
# likelihood tree with IQ-TREE (GTR+F model, 1000 ultrafast bootstrap
# replicates with BNNI optimization, parsimony starting tree).

# ======================================================================
# Step 1: Convert VCF to PHYLIP format
# ======================================================================

# convert vcf to phylip

bcftools index -t A_fumigatus.phylo.maf0.001.snp.vcf.gz

python vcf2phylip.py --help
python vcf2phylip.py -i A_fumigatus.phylo.maf0.001.snp.vcf.gz --output-folder .

# ======================================================================
# Step 2: Generate phylogenetic tree via IQ-TREE
# ======================================================================

# generate phylogenetic tree via iqtree

~/software/iqtree-3.0.1-Linux/bin/iqtree3 -s A_fumigatus.phylo.maf0.001.snp.min4.phy -m GTR+F -B 1000 --bnni -t PARS -T AUTO --seed 114514