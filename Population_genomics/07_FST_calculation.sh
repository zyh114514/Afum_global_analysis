#!/bin/sh

# ==================== Input/output paths ====================
RAW_VCF="/home/zhangyuhang/globaf/variantProcessing/snpindel/combine_vcf/SNPqc/A_fumigatus.s7.vcf.gz"
SUBPOP_DIR="/home/zhangyuhang/globaf/260506_new_variant_calling/PopGenomics/selection_parameters/subpopulation"
OUTDIR="/home/zhangyuhang/globaf/260506_new_variant_calling/PopGenomics/selection_parameters/260825_FSTsubsampling_witho"

# ==================== Subpopulation definition ====================
# Three subpopulations under comparison; asia_oceania is a merged subpopulation
POPS=(asia_oceania europe america)

# Source list file name(s) for each subpopulation (without .txt), space-separated
# asia_oceania merges the asia and oceania files
declare -A POP_SOURCES
POP_SOURCES[asia_oceania]="asia oceania"
POP_SOURCES[europe]="europe"
POP_SOURCES[america]="america"

# ==================== Parameters ====================
N_REPS=100
WIN_SIZE=100000
WIN_STEP=100000
MIN_NVAR=0
MIN_REPS=1

mkdir -p "$OUTDIR"

# ==================== Tool check ====================
[[ $(command -v vcftools) ]] || { exit 1; }
[[ $(command -v bgzip)    ]] || { exit 1; }

# ==================== 1. Extract sample names from the VCF ====================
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
    : > "$raw"   # Clear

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

# ==================== 4. Pairwise comparisons: repeated subsampling and FST ====================
for ((i=0; i<${#POPS[@]}-1; i++)); do
for ((j=i+1; j<${#POPS[@]}; j++)); do
    p1=${POPS[i]}; p2=${POPS[j]}
    n1=$(wc -l < "$OUTDIR/poplists/$p1.txt")
    n2=$(wc -l < "$OUTDIR/poplists/$p2.txt")
    n=$(( n1 < n2 ? n1 : n2 ))
    pair="${p1}_vs_${p2}"
    pd="$OUTDIR/$pair"
    mkdir -p "$pd/reps" "$pd/pair_vcf"

    # Build a subset VCF containing only individuals from the two subpopulations
    cat "$OUTDIR/poplists/$p1.txt" "$OUTDIR/poplists/$p2.txt" > "$pd/pair_samples.txt"
    vcftools --gzvcf "$RAW_VCF" --keep "$pd/pair_samples.txt" \
        --recode --recode-INFO-all --stdout 2> "$pd/pair_subset.log" \
        | bgzip -c > "$pd/pair_vcf/pair.vcf.gz"
    tabix -p vcf "$pd/pair_vcf/pair.vcf.gz" 2>/dev/null || true

    # When sample sizes are equal, compute only once
    eff=$N_REPS; [[ $n1 -eq $n2 ]] && eff=1

    for rep in $(seq 1 "$eff"); do
        repn=$(printf %04d "$rep")

        # Draw samples
        if [[ $n1 -gt $n ]]; then
            subsample "$OUTDIR/poplists/$p1.txt" "$n" $((rep*10000+1)) "$pd/reps/sub1_${repn}.txt"
        else
            cp "$OUTDIR/poplists/$p1.txt" "$pd/reps/sub1_${repn}.txt"
        fi
        if [[ $n2 -gt $n ]]; then
            subsample "$OUTDIR/poplists/$p2.txt" "$n" $((rep*10000+2)) "$pd/reps/sub2_${repn}.txt"
        else
            cp "$OUTDIR/poplists/$p2.txt" "$pd/reps/sub2_${repn}.txt"
        fi

        # Compute FST
        out="$pd/reps/rep_${repn}"
        vcftools --gzvcf "$pd/pair_vcf/pair.vcf.gz" \
            --weir-fst-pop "$pd/reps/sub1_${repn}.txt" \
            --weir-fst-pop "$pd/reps/sub2_${repn}.txt" \
            --fst-window-size "$WIN_SIZE" \
            --fst-window-step "$WIN_STEP" \
            --out "$out" 2>> "$pd/vcftools.log"
    done
    rm -f "$pd/reps"/sub*.txt
done
done

# ==================== 5. Summarize results ====================
for ((i=0; i<${#POPS[@]}-1; i++)); do
for ((j=i+1; j<${#POPS[@]}; j++)); do
    pair="${POPS[i]}_vs_${POPS[j]}"
    pd="$OUTDIR/$pair"
    summary="$OUTDIR/${pair}.window_mean_fst.txt"
    tmp="$summary.tmp"

    files=("$pd"/reps/*.windowed.weir.fst)
    [[ -f ${files[0]} ]] || { continue; }

    cat "${files[@]}" | awk -v minvar="$MIN_NVAR" -v minreps="$MIN_REPS" '
        function isnum(x){ return x ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/ }
        $1=="CHROM" || $1=="" { next }
        {
            key=$1"\t"$2"\t"$3
            nv[key]=$4+0
            if (isnum($5)) { w=$5+0; sw[key]+=w; sqw[key]+=w*w; cw[key]++ }
            if (isnum($6)) { sm[key]+=$6+0; cm[key]++ }
        }
        END {
            print "CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tN_REPS_WFST\tMEAN_WEIGHTED_FST\tSD_WEIGHTED_FST\tMEAN_MEAN_FST"
            for (k in cw) {
                if (nv[k] < minvar)  continue
                if (cw[k] < minreps) continue
                n=cw[k]
                mean=sw[k]/n
                sd=(n>1) ? sprintf("%.6f", sqrt((sqw[k]-n*mean*mean)/(n-1))) : "NA"
                mm=(k in cm) ? sm[k]/cm[k] : "NA"
                printf "%s\t%d\t%d\t%.6f\t%s\t%.6f\n", k, nv[k], n, mean, sd, mm
            }
        }' > "$tmp"

    { head -n1 "$tmp"; tail -n +2 "$tmp" | sort -k1,1V -k2,2n; } > "$summary"
    rm -f "$tmp"
done
done