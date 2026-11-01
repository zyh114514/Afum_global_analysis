#!/bin/sh

# End-to-end WGS processing pipeline for Aspergillus fumigatus. Starting from raw
# paired-end FASTQ files, this script performs quality control (fastp), alignment
# (bwa-mem2), read-group assignment and duplicate marking (Picard), BAM sorting
# (pysam), QC statistics (samtools, PanDepth), and variant calling (GATK
# HaplotypeCaller for SNP/Indel). Intermediate files are removed after each step,
# and each stage is intended to be run and manually checked in sequence.

# ======================================================================

# Global settings

process_samples() {
    local file_suffix="$1"
    sample_log="sample_log.txt"

    # Empty output file
    > "$sample_log"

    # Find and process files with the given suffix
    find . -type f \( -name "*${file_suffix}" \) | \
    while read -r file; do
        # Extract the sample name without the path and suffix
        sample_name=$(basename "$file" "${file_suffix}" | sed 's/\_[12]$//')
        # Write the unique sample name to the sample log
        echo "$sample_name" >> "$sample_log"
    done

    # Remove repeated rows
    sort "$sample_log" | uniq > tmp_sample_log && mv tmp_sample_log "$sample_log"

    # Print result
    echo "The unique sample names have been written to $sample_log."
    echo "The sample log is shown:"
    cat "$sample_log"
}

# Define sample log
sample_log="sample_log.txt"

# Set path of reference genome
REF_GENOME="/home/zhangyuhang/globaf/Aspergillus_fumigatus_Af293/GCF_000002655.1/GCF_000002655.1_ASM265v1_genomic.fna"

# Set path of java jdk (local version)
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# ======================================================================

# Step 1
# This script is for executing fastq Candida WGS raw data to complete basic quality control, i.e., filtration, poly-G removing and report generation

# Script and file should be under the same path
# Execute by: 
#   dos2unix script_name.sh
#   bash script_name.sh
# Output:
#   fastp_output <- all compressed output clean fastq file (sample_name_[12].clean.fastq.gz)
# Manual check: See through sample_report.html and remove low-quality or weird sample, and get marked in sra_result.xlsx file
# Time: 1 min per sample (fast)

# Create sample log with specific suffix
process_samples ".fastq.gz"

# Create output directory
output_dir_fastp="../fastp_output"
if [ ! -d "$output_dir_fastp" ]; then
    mkdir "$output_dir_fastp"
fi

# Read sample name and process
while IFS= read -r name; 
do
    # Create file name
    R1_file="${name}_1.fastq.gz"
    R2_file="${name}_2.fastq.gz"

    # Check if both R1 and R2 file exist
    if [[ -f "$R1_file" && -f "$R2_file" ]]; then

        # Run fastp with R1 and R2 files, output in fastp_output file
        time fastp -c \
            -i $R1_file \
            -o "${output_dir_fastp}/${name}_1.clean.fastq.gz" \
            -I $R2_file \
            -O "${output_dir_fastp}/${name}_2.clean.fastq.gz" \
            --html "${output_dir_fastp}/${name}_report.html" \
            --json "${output_dir_fastp}/${name}_report.json"

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete for sample: $name"
        else
            echo "Error processing sample: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Print completion message
echo "Processing complete for all raw fastq samples listed in $sample_log."

# Remove raw sra file
cd ../raw_sra
#m *.sra
cd -
echo "All raw sra file was removed"

# Change directory
cd "$output_dir_fastp"

# ======================================================================

# Step 2
# This script is for aligning clean fastq file with reference genome by bwa-mem2, then transfer output SAM file to BAM via samtools view

# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output:
#   bwa_mem2_output <- all output bam file (sample_name.bam)
# Manual check: Use samtools view -h sample.bam | head -n 15 to go through header and several reads

# Create sample log with specific suffix
process_samples ".clean.fastq.gz"

# Create output directory
output_dir_bam="../bwa_mem2_output"
if [ ! -d "$output_dir_bam" ]; then
    mkdir -p "$output_dir_bam"
fi

# Read sample name and process
while IFS= read -r name; 
do
    # Create file name
    R1_file="${name}_1.clean.fastq.gz"
    R2_file="${name}_2.clean.fastq.gz"

    # Check if both R1 and R2 file exist
    if [[ -f "$R1_file" && -f "$R2_file" ]]; then
        
        # Run bwa_mem2 with R1 and R2 files
        time bwa-mem2 mem -t 40 "$REF_GENOME" "${R1_file}" "${R2_file}" | samtools view -@ 30 -S -b - > "${output_dir_bam}/${name}.bam"

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete for sample: $name"
        else
            echo "Error processing sample: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Print completion message
echo "Processing complete for all clean fastq samples listed in $sample_log."

# Remove clean fastq file
cd ${output_dir_fastp}
rm *.clean.fastq.gz
cd -
echo "All clean fastq file was removed"

# Change directoy
cd "$output_dir_bam"

# ======================================================================

# Step 2.5
# This script is to add read group for bam file
# Pre-check that read group info do exist in fastq files

# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output: all output bam file with read group (sample_name.bam)
# Time: 2 min per sample (fast)

# Create sample log with specific suffix
process_samples ".bam"

# Create output directory
output_dir_rg="../add_rg_output"
if [ ! -d "$output_dir_rg" ]; then
    mkdir -p "$output_dir_rg"
fi

# Read sample name and process
while IFS= read -r name; 
do
    bam_file="${name}.bam"
    
    if [[ -f "$bam_file" ]]; then
        # Locate compressed FASTQ (handles both R1/R2) [1,6](@ref)
        fastq_gz=$(find ../fastq_output -type f -name "${name}*.fastq.gz" | head -n 1)
        
        if [[ -z "$fastq_gz" ]]; then
            echo "Error: No FASTQ.gz found for $name"
            continue
        fi
        
        # Extract read group ID from compressed FASTQ [6,7](@ref)
        read_group_id=$(zcat "$fastq_gz" | head -n 1 | sed 's/^@//; s/ .*//' | tr ' ' '_')
        
        # Add read group with Picard [1](@ref)
        java -jar /home/zhangyuhang/software/picard.jar AddOrReplaceReadGroups \
            -I "$bam_file" \
            -O "${output_dir_rg}/${name}.rg.bam" \
            -RGID "$read_group_id" \
            -RGPU "$read_group_id" \
            -RGLB "lib1" \
            -RGPL "ILLUMINA" \
            -RGSM "$name" \
            -CREATE_INDEX true

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete for sample: $name"
        else
            echo "Error processing sample: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Print completion message
echo "Processing complete for all raw bam samples listed in $sample_log."

# Remove raw bam file
cd ${output_dir_bam}
rm *.bam
cd -
echo "All raw bam file was removed"

# Remove raw fastq file
cd ../fastq_output
rm *.fastq.gz
cd -
echo "All raw fastq file was removed"


# Change directoy
cd "$output_dir_rg"

# ======================================================================

# Step 3
# This script is for sorting bam file with pysam. Python is invoked 

# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output:
#   pysam_sort_output <- all output sorted bam file (sample_name.sorted.bam)
# Time: 1.5 min per sample (fast)

# Create sample log with specific suffix
process_samples ".rg.bam"

# Create output directory
output_dir_pysam="../pysam_sort_output"
if [ ! -d "$output_dir_pysam" ]; then
    mkdir -p "$output_dir_pysam"
fi

# Export the output directory as an environment variable
export output_dir_pysam

# Here document containing Python script to sort BAM files using pysam
python << 'END_PYTHON_SCRIPT'
import os
import sys
import pysam

# Use the environment variable for the output directory
output_dir_pysam = os.getenv('output_dir_pysam')

# Check if the output directory is set
if not output_dir_pysam:
    print('Error: The output directory is not set.', file=sys.stderr)
    sys.exit(1)

# Get the path to the sample_log file
sample_log_path = os.getenv('sample_log', 'sample_log.txt')

# Check if the sample_log file exists
if not os.path.isfile(sample_log_path):
    print('Error: The sample log file does not exist:', sample_log_path, file=sys.stderr)
    sys.exit(1)

# Process each sample name listed in sample_log.txt
with open(sample_log_path, 'r') as log_file:
    for line in log_file:
        sample_name = line.strip()
        bam_file = f"{sample_name}.rg.bam"
        sorted_bam = os.path.join(output_dir_pysam, f"{sample_name}.sorted.bam")

        # Sort the BAM file using pysam
        try:
            pysam.sort("-o", sorted_bam, bam_file)
            print(f'Successfully sorted {bam_file} into {sorted_bam}')
        except Exception as e:
            print(f'Failed to sort {bam_file}: {e}', file=sys.stderr)
END_PYTHON_SCRIPT

# Print the completion message
echo "Processing complete for all bam samples with read group listed in $sample_log."

# Remove add_rg bam file
cd ${output_dir_rg}
rm *.rg.bam
cd -
echo "All add_rg bam file was removed"

# Change directoy
cd "$output_dir_pysam"

# ======================================================================

# Step 4
# This script is to mark PCR duplicates via picard MarkDuplicates, not to remove them
# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output:
#   markdup_output <- all output duplicate-marked sorted bam file (sample_name.markdup.bam)
# Time: 2 min per sample (fast)

# Create sample log with specific suffix
process_samples ".sorted.bam"

# Create output directory
output_dir_markdup="../markdup_output"
if [ ! -d "$output_dir_markdup" ]; then
    mkdir -p "$output_dir_markdup"
fi

# Read sample name and process
while IFS= read -r name; 
do
    # Create file name
    sorted_bam_file="${name}.sorted.bam"

    # Check if both R1 and R2 file exist
    if [[ -f "$sorted_bam_file" ]]; then
        
        # Run picard MarkDuplicates 
        java -jar /home/zhangyuhang/software/picard.jar MarkDuplicates \
            -I "${sorted_bam_file}" \
            -O "${output_dir_markdup}/${name}.markdup.bam" \
            -M "${output_dir_markdup}/${name}.markdup_metrics.txt" 

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete for sample: $name"
        else
            echo "Error processing sample: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Print completion message
echo "Processing complete for all sorted bam samples listed in $sample_log."

# Remove sorted bam file
cd ${output_dir_pysam}
rm *.sorted.bam
cd -
echo "All sorted bam file was removed"

# Change directory
cd "$output_dir_markdup"

# ======================================================================

# Step 4.5
# This script is to create index file (.bai) for duplicate-marked sorted BAM file, and generate quality control statistics log
# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output: All output index file (sample_name.bai)

# Create sample log with specific suffix
process_samples ".markdup.bam"

# Create output directory for qc stat file under the same path
output_dir_bamstat="bamstat"
if [ ! -d "$output_dir_bamstat" ]; then
    mkdir -p "$output_dir_bamstat"
fi
output_dir_pandepth="pandepth"
if [ ! -d "$output_dir_pandepth" ]; then
    mkdir -p "$output_dir_pandepth"
fi

# Read sample name and process
while IFS= read -r name; 
do
    # Create file name
    markdup_bam_file="${name}.markdup.bam"

    # Check if both R1 and R2 file exist
    if [[ -f "$markdup_bam_file" ]]; then
        
        # Run samtools index
        samtools index "${markdup_bam_file}"

       # Create quality statistics log
        bam_stat_log="${output_dir_bamstat}/bam_stat_${name}.txt"
        > "${bam_stat_log}"

        # Run samtools idxstats
        echo -e "sample_name:${name}\n\nsamtools idxstats result:" >> "${bam_stat_log}"
        samtools idxstats "${markdup_bam_file}" >> "${bam_stat_log}"

        # Run samtools flagstat
        echo -e "\nsamtools flagstat result:" >> "${bam_stat_log}"
        samtools flagstat "${markdup_bam_file}" >> "${bam_stat_log}"

        # Run PanDepth for 100000 window size
        /home/zhangyuhang/software/pandepth/PanDepth-2.25-Linux-x86_64/pandepth -i "${markdup_bam_file}" -w 100000 -o "${markdup_bam_file}"
        gunzip "${markdup_bam_file}.win.stat.gz"
        # Rename pandepth output file
        mv "${markdup_bam_file}.win.stat" "pandepth_${name}.txt"
        # Move output file to subdir
        mv "pandepth_${name}.txt" ${output_dir_pandepth}

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete in bam qc stat for sample: $name"
        else
            echo "Error processing sample in bam qc stat: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Print completion message
echo "Processing complete for all markdup bam samples listed in $sample_log."

# ======================================================================

# Step 5
# This script is to call variants in well-pretreated bam file, SNP&Indel calling generated gvcf file could be merged further
# Tools: GATK HaplotypeCaller----SNP & Indel
# Script and file should be under the same path
# Execute by:
#   dos2unix script_name.sh
#   bash script_name.sh
# Output: gvcf_output <- all output call-variant file
#         Download and save gvcf file, which is the end of the first step analysis (congratulations!) 
# Time: 1 h per sample (very very very slow)

# Create output directory
output_dir_gvcf="../snpindel_output"
if [ ! -d "$output_dir_gvcf" ]; then
    mkdir -p "$output_dir_gvcf"
fi

# Read sample name and process
while IFS= read -r name; 
do
    # Create file name
    markdup_bam_file="${name}.markdup.bam"

    # Check if both R1 and R2 file exist
    if [[ -f "${markdup_bam_file}" ]]; then
        
        # Run GATK Haplotype caller in multi-sample mode
        java -jar /home/zhangyuhang/software/gatk-4.6.0.0/gatk-package-4.6.0.0-local.jar HaplotypeCaller \
            -R $REF_GENOME \
            -I $markdup_bam_file \
            --emit-ref-confidence GVCF \
            -ploidy 1 \
            -O $output_dir_gvcf/${name}.g.vcf

        # Check if command succeeded
        if [ $? -eq 0 ] ; then
            echo "Processing complete in SNP & Indel calling for sample: $name"
        else
            echo "Error processing sample in SNP & Indel calling: $name"
        fi

    else
        echo "Warning: One or both files for sample ${name} not found."
    fi
done < "$sample_log"

# Remove markdup bam file
cd ${output_dir_markdup}
rm *.markdup.bam
cd -
echo "All markdup bam file was removed"

# Print completion message
echo "Variant calling complete for all samples listed in $sample_log, congratulations!"