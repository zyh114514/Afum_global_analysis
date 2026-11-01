#!/bin/sh

# ==================== Paths and parameters ====================
RAW_VCF="/home/zhangyuhang/globaf/variantProcessing/snpindel/combine_vcf/SNPqc/A_fumigatus.s7.vcf.gz"
SUBPOP_DIR="/home/zhangyuhang/globaf/260506_new_variant_calling/PopGenomics/selection_parameters/subpopulation"
OUTDIR="/home/zhangyuhang/globaf/260506_new_variant_calling/PopGenomics/selection_parameters/260825_pisubsampling_witho"

# ==================== Subpopulation definition ====================
POPS=(asia_oceania europe america)

declare -A POP_SOURCES
POP_SOURCES[asia_oceania]="asia oceania"
POP_SOURCES[europe]="europe"
POP_SOURCES[america]="america"

# ==================== Computation parameters ====================
N_REPS=100
SAMPLE_SIZE=195
WIN_SIZE=100000
WIN_STEP=100000
MIN_NVAR=0
MIN_REPS=1

mkdir -p "$OUTDIR"

# ==================== Tool check ====================
[[ $(command -v vcftools) ]] || { exit 1; }
[[ $(command -v bgzip)    ]] || { exit 1; }

# ==================== 1. Extract all sample names from the VCF ====================
if command -v bcftools >/dev/null 2>&1; then
    bcftools query -l "$RAW_VCF" | tr -d '\r' | sort > "$OUTDIR/all_samples.txt"
else
    zcat -f "$RAW_VCF" | awk '/^#CHROM/{for(i=10;i<=NF;i++) print $i; exit}' \
        | tr -d '\r' | sort > "$OUTDIR/all_samples.txt"
fi

# ==================== 2. Build sample lists for each subpopulation ====================
mkdir -p "$OUTDIR/poplists"
for p in "${POPS[@]}"; do
    src_list="${POP_SOURCES[$p]}"
    raw="$OUTDIR/poplists/${p}.raw"
    : > "$raw"

    for src in $src_list; do
        listfile="$SUBPOP_DIR/${src}.txt"
        [[ -f "$listfile" ]] || { exit 1; }
        tr -d '\r' < "$listfile" | sed '/^[[:space:]]*$/d' >> "$raw"
    done

    sort -u "$raw" -o "$raw"
    comm -12 "$OUTDIR/all_samples.txt" "$raw" > "$OUTDIR/poplists/${p}.txt"

    n=$(wc -l < "$OUTDIR/poplists/${p}.txt")
    (( n >= 2 )) || { exit 1; }
done

# ==================== 3. Random subsampling function ====================
subsample () {
    awk -v s="$3" 'BEGIN{srand(s)} {print rand()"\t"$0}' "$1" \
        | sort -k1,1n | head -n "$2" | cut -f2- > "$4"
}

# ==================== 4. Compute pi for each subpopulation ====================
for p in "${POPS[@]}"; do
    n_total=$(wc -l < "$OUTDIR/poplists/${p}.txt")
    group_out="$OUTDIR/pi_${p}"
    mkdir -p "$group_out/reps" "$group_out/group_vcf"

    # Determine the subsampling strategy
    if [[ $n_total -lt $SAMPLE_SIZE ]]; then
        eff=1
        actual_sample=$n_total
    elif [[ $n_total -eq $SAMPLE_SIZE ]]; then
        eff=1
        actual_sample=$SAMPLE_SIZE
    else
        eff=$N_REPS
        actual_sample=$SAMPLE_SIZE
    fi

    # Generate the subset VCF for this subpopulation
    vcftools --gzvcf "$RAW_VCF" --keep "$OUTDIR/poplists/${p}.txt" \
        --recode --recode-INFO-all --stdout 2> "$group_out/group_subset.log" \
        | bgzip -c > "$group_out/group_vcf/group.vcf.gz"
    tabix -p vcf "$group_out/group_vcf/group.vcf.gz" 2>/dev/null || true

    # Repeated subsampling and windowed pi computation
    for rep in $(seq 1 "$eff"); do
        repn=$(printf %04d "$rep")
        sublist="$group_out/reps/sub_${repn}.txt"

        if [[ $n_total -gt $actual_sample ]]; then
            subsample "$OUTDIR/poplists/${p}.txt" "$actual_sample" $((rep*10000+7)) "$sublist"
        else
            cp "$OUTDIR/poplists/${p}.txt" "$sublist"
        fi

        out="$group_out/reps/rep_${repn}"
        vcftools --gzvcf "$group_out/group_vcf/group.vcf.gz" \
            --keep "$sublist" \
            --window-pi "$WIN_SIZE" \
            --window-pi-step "$WIN_STEP" \
            --out "$out" 2>> "$group_out/vcftools.log"
    done
    rm -f "$group_out/reps"/sub_*.txt

    # ==================== 5. Summarize windowed pi ====================
    summary="$OUTDIR/${p}.window_mean_pi.txt"
    tmp="$summary.tmp"
    files=("$group_out"/reps/*.windowed.pi)
    [[ -f ${files[0]} ]] || { continue; }

    cat "${files[@]}" | awk -v minvar="$MIN_NVAR" -v minreps="$MIN_REPS" '
        function isnum(x){ return x ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/ }
        $1=="CHROM" || $1=="" { next }
        {
            key=$1"\t"$2"\t"$3
            nv[key]=$4+0
            if (isnum($5)) { pi=$5+0; spi[key]+=pi; sqpi[key]+=pi*pi; cpi[key]++ }
        }
        END {
            print "CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tN_REPS_PI\tMEAN_PI\tSD_PI"
            for (k in cpi) {
                if (nv[k] < minvar) continue
                if (cpi[k] < minreps) continue
                n=cpi[k]
                mean=spi[k]/n
                sd=(n>1) ? sprintf("%.6f", sqrt((sqpi[k]-n*mean*mean)/(n-1))) : "NA"
                printf "%s\t%d\t%d\t%.6f\t%s\t%.6f\n", k, nv[k], n, mean, sd, mean
            }
        }' > "$tmp"

    { head -n1 "$tmp"; tail -n +2 "$tmp" | sort -k1,1V -k2,2n; } > "$summary"
    rm -f "$tmp"
done