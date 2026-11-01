This repository contains the analysis code supporting the study *"Climate change and agricultural azole use as potential drivers of* Aspergillus fumigatus*"*. The scripts cover whole-genome sequencing (WGS) variant calling, population genomics, GWAS/annotation, and Bayesian spatiotemporal regression (INLA) with counterfactual and future projection analyses.

## Code

### Bayesian_regression_model/
Bayesian spatiotemporal regression (INLA) linking country-year azole resistance to climate, agricultural azole use, and socio-economic covariates, together with two counterfactual experiments and SSP-based future projections.

- 00_governance_indicators_PCA.R — Performs PCA on socioeconomic and infrastructure indicators to derive a single composite factor, saving loadings, scores, eigenvalues, a scree plot, and a biplot.
- 01_main_model.R — Compares three temperature indicators (annual mean, hottest quarter, coldest quarter) in a binomial INLA model with BYM spatial and RW1 temporal random effects; reports DIC/WAIC differences, fixed-effect ORs, hyperparameters, VIF, and condition indices.
- 02_counterfactual_analysis.R — Fits the main INLA regression and runs two counterfactual experiments (climate set to the 1960–1989 baseline; agricultural azole use halved), producing country-level maps and income-group comparisons of the attributable change.
- 03_projection_analysis_data_pretreatment.R — Preprocesses future climate projections from the Climate Change Knowledge Portal (CCKP): converts ISO3 codes to country names in the temperature workbooks and aggregates monthly precipitation JSON files into annual totals and within-year coefficients of variation with multi-model ensemble statistics per SSP.
- 03_projection_analysis_main.R — Projects resistance under SSP126/245/370/585 for both a climate-only and a climate-plus-tapered-azole-reduction scenario; outputs 2100 maps, 2025–2100 trend lines with 95% CI, and a country-level 2100 summary table.

### Population_genomics/
WGS processing and population-level analyses of *A. fumigatus* isolates, from raw FASTQ to a final analysis-ready SNP VCF, followed by phylogenetics, population structure, FST / π / LD, and clade-level mutation frequencies.

- 01_group_vcf_calling.sh — Per-sample WGS pipeline: fastp → bwa-mem2 → Picard `AddOrReplaceReadGroups` / `MarkDuplicates` → pysam sort → PanDepth and samtools QC → GATK HaplotypeCaller gVCF.
- 02_vcf_file_QC.sh — Joint genotyping via GenomicsDBImport → SelectVariants → GenotypeGVCFs, followed by GATK `VariantFiltration` and bcftools hard filtration (PASS, biallelic, DP/GQ, MAF) to produce the final SNP VCF.
- 03_phylogenetic_tree.sh — Converts the final VCF to PHYLIP with vcf2phylip and infers a maximum-likelihood tree with IQ-TREE 3 (GTR+F, 1,000 UFBoot + BNNI, parsimony start).
- 04_ADMIXTURE.sh — Converts the VCF to PLINK binary format, performs LD pruning (`--indep-pairwise 10 10 0.2`), and runs ADMIXTURE for K = 2–15 with cross-validation.
- 05_PCA.sh — Conduct PCA on VCF via GCTA.
- 06_resistace_mutation_statistics.sh — Extracts *cyp51A* hotspot resistance mutations (G54, L98H, Y121F, S363P, G448S) via SnpEff and the *msh6* G233A substitution, and reports carrier frequencies per clade.
- - 07_FST_calculation.sh — Pairwise Weir–Cockerham FST among asia_oceania, europe, and america via 100 subsampling replicates; summarizes windowed mean FST per pair.
- 07_PI_calculation.sh — Windowed nucleotide diversity (π) per subpopulation via repeated subsampling, summarized as windowed means across replicates.
- 07_LDdecay_calculation.sh — Pairwise LD (r²) per continental subpopulation with PLINK2 (unphased r², 1 Mb window, MAF ≥ 0.05).


### GWAS_GEA/
Genome-wide association of SNP markers with azole resistance, and functional annotation of the resulting significant hits.

- 01_GAPIT_model.sh — Converts the VCF to PLINK/HapMap formats and runs GAPIT with the Blink and FarmCPU models (10 PCs, SNP MAF 0.01, external Q-matrix).
- 02_GWASinfo_statistics.R — Annotates GAPIT hits with nearby CDS features from the GTF (±3 kb), eggNOG functional annotations, snpEff effect predictions, and gene IDs; outputs the full annotation table and the final significant-gene list.
