#!/bin/sh
#SBATCH -p HighPerformanceNode
#SBATCH -N 1
#SBATCH -n 1

plink2 --vcf A_fumigatus.s6.vcf.gz \
	--make-bed --allow-extra-chr --set-missing-var-ids @:# --keep-allele-order --out gcta_input

~/software/gcta-1.94.1-linux-kernel-4-x86_64/gcta64 --bfile gcta_input \
       --make-grm \
       --autosome \
       --autosome-num 29 \
       --out grm_result

~/software/gcta-1.94.1-linux-kernel-4-x86_64/gcta64 --grm grm_result \
       --pca 20 \
       --out pca_result
