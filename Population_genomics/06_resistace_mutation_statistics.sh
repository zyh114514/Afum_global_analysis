#!/bin/bash

# Extraction and clade-level statistics of cyp51A hotspot resistance mutations
# and the msh6 G233A substitution in Aspergillus fumigatus. Part 1 annotates
# the cyp51A coding region with SnpEff and aggregates allele-level HGVS.p
# calls (G54, L98H, Y121F, S363P, G448S) per clade; Part 2 extracts the msh6
# G233A site (NC_007197.1:2148956, C>G) from the full VCF and summarizes
# carrier counts per clade.

# ============================================================
# cyp51A hotspot resistance mutation extraction
# (allele-level + clade-level statistics)
# Inputs:
#   A_fumigatus.s6.vcf.gz                full VCF
#   cyp51A_coding_snps.HC.vcf.gz         manually extracted cyp51A region
#   all_samples.txt                      1358 valid sample names, one per line
#   clade_samples.tsv                    two columns: clade, sample (clade1~clade5)
# Outputs:
#   cyp51A_coding_snps.HC.snpEff.vcf.gz      SnpEff-annotated region VCF
#   cyp51A_hotspot_mutations_report.HC.txt   site x clade summary
#   cyp51A_hotspot_mutations_detail.HC.txt   site x clade x HGVS.p detail
# ============================================================
set -euo pipefail

# ---------- Java environment ----------
export JAVA_HOME=/home/zhangyuhang/software/jdk-22.0.1
export PATH=${JAVA_HOME}/bin:$PATH
java -version

# ---------- Shared paths and parameters ----------
INPUT="A_fumigatus.s6.vcf.gz"
SAMPLES_FILE="all_samples.txt"
CLADE_FILE="clade_samples.tsv"

if [ ! -f "${INPUT}.tbi" ] && [ ! -f "${INPUT}.csi" ]; then
  tabix -p vcf "$INPUT"
fi

N_TOTAL=$(wc -l < "$SAMPLES_FILE" | tr -d ' ')

# ============================================================
# Part 1: cyp51A hotspot mutations
# ============================================================

# ---------- Paths and parameters ----------
RAW_VCF="cyp51A_coding_snps.HC.vcf.gz"
ANNOT_VCF="cyp51A_coding_snps.HC.snpEff.vcf.gz"
REPORT="cyp51A_hotspot_mutations_report.HC.txt"
DETAIL="cyp51A_hotspot_mutations_detail.HC.txt"

SNPEFF_JAR="$HOME/software/snpEff/snpEff.jar"
SNPEFF_CONFIG="$HOME/software/snpEff/snpEff.config"
SNPEFF_DB="Aspergillus_fumigatus"

# ---------- 1. Annotate the region VCF with SnpEff ----------
zcat "$RAW_VCF" | \
  java -Xmx20g -jar "$SNPEFF_JAR" \
    -c "$SNPEFF_CONFIG" "$SNPEFF_DB" - | \
  bgzip > "$ANNOT_VCF"
tabix -p vcf "$ANNOT_VCF"
N_ANNOT=$(bcftools view -H "$ANNOT_VCF" | wc -l)

# ---------- 2. Parse ANN and compute allele-level, clade-level statistics ----------
rm -f "$REPORT" "$DETAIL"

bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN[\t%SAMPLE\t%GT]\n' \
  "$ANNOT_VCF" | \
awk -v samples_file="$SAMPLES_FILE" \
    -v clade_file="$CLADE_FILE" \
    -v report="$REPORT" \
    -v detail="$DETAIL" '
  BEGIN {
    FS = "\t"

    # ---------- Target sites ----------
    n_sites = split("G54 L98H Y121F S363P G448S", site_order, " ")
    site_regex["G54"]   = "^p\\.(Gly54|G54)"
    site_regex["L98H"]  = "^p\\.(Leu98|L98)"
    site_regex["Y121F"] = "^p\\.(Tyr121|Y121)"
    site_regex["S363P"] = "^p\\.(Ser363|S363)"
    site_regex["G448S"] = "^p\\.(Gly448|G448)"

    # ---------- Clade order ----------
    n_clades = split("clade1 clade2 clade3 clade4 clade5 outlier", clade_order, " ")

    # ---------- Read all_samples.txt ----------
    while ((getline line < samples_file) > 0) {
      sub(/\r$/, "", line)
      if (line == "") continue
      valid[line] = 1
    }
    close(samples_file)

    # ---------- Read clade_samples.tsv ----------
    while ((getline line < clade_file) > 0) {
      sub(/\r$/, "", line)
      if (line == "") continue
      n = split(line, f, "\t")
      if (n < 2) continue
      clade  = f[1]
      sample = f[2]
      if (sample in valid) sample_clade[sample] = clade
    }
    close(clade_file)
  }

  {
    # ---------- Step 1: build ALT index -> multiple HGVS.p mapping ----------
    n_alts = split($4, alt_bases, ",")
    delete hgvsp_by_alt

    n_entries = split($5, entries, ",")
    for (e = 1; e <= n_entries; e++) {
      split(entries[e], f, "\\|")
      ann_alt = f[1]
      hgvsp   = f[11]
      if (hgvsp == "") continue
      for (k = 1; k <= n_alts; k++) {
        if (alt_bases[k] == ann_alt) {
          hgvsp_by_alt[k, hgvsp] = 1
          break
        }
      }
    }

    # Whether this record contains any target site
    has_target = 0
    for (key in hgvsp_by_alt) {
      split(key, kp, SUBSEP)
      for (site in site_regex) {
        if (kp[2] ~ site_regex[site]) has_target = 1
      }
    }
    if (!has_target) next

    # ---------- Step 2: look up HGVS.p by ALT index from sample GT ----------
    for (i = 6; i <= NF; i += 2) {
      sample = $i
      gt     = $(i + 1)

      if (!(sample in valid)) continue
      seen[sample] = 1
      if (gt == "" || gt == "." || gt == "./." || gt == ".|.") continue

      n_alleles = split(gt, alleles, /[\/|]/)
      for (a = 1; a <= n_alleles; a++) {
        idx = alleles[a]
        if (idx == "0" || idx == ".") continue

        for (key in hgvsp_by_alt) {
          split(key, kp, SUBSEP)
          if (kp[1] != idx) continue
          hgvsp = kp[2]
          for (site in site_regex) {
            if (hgvsp ~ site_regex[site]) {
              hgvsp_set[site, hgvsp] = 1
              carriers[site, sample] = 1
              carriers_hgvsp[site, hgvsp, sample] = 1
            }
          }
        }
      }
    }
  }

  END {
    # ---------- Assign valid samples without a clade to outlier ----------
    for (s in seen) {
      if (!(s in sample_clade)) sample_clade[s] = "outlier"
    }

    # ---------- Number of valid samples per clade (denominator) ----------
    for (s in seen) {
      clade_n[sample_clade[s]]++
    }

    # ---------- Aggregate sample-level results to clade level ----------
    for (k in carriers) {
      split(k, p, SUBSEP)
      site = p[1]; sample = p[2]
      if (!(sample in sample_clade)) continue
      carriers_clade[site, sample_clade[sample], sample] = 1
    }
    for (k in carriers_hgvsp) {
      split(k, p, SUBSEP)
      site = p[1]; hgvsp = p[2]; sample = p[3]
      if (!(sample in sample_clade)) continue
      carriers_hgvsp_clade[site, hgvsp, sample_clade[sample], sample] = 1
    }

    # ---------- Summary report: site x clade ----------
    print "Loci\tclade\tno_of_alteration_type\tstrain_no\tstrain_no_in_clade\tpoportion(%)" > report
    for (i = 1; i <= n_sites; i++) {
      site = site_order[i]
      for (c = 1; c <= n_clades; c++) {
        clade = clade_order[c]

        # Number of distinct HGVS.p types for this site in this clade
        ntypes = 0
        for (k in hgvsp_set) {
          split(k, p, SUBSEP)
          if (p[1] != site) continue
          hgvsp = p[2]
          for (ch in carriers_hgvsp_clade) {
            split(ch, cp, SUBSEP)
            if (cp[1] == site && cp[2] == hgvsp && cp[3] == clade) {
              ntypes++
              break
            }
          }
        }

        # Number of carrier strains for this site in this clade
        ncar = 0
        for (ch in carriers_clade) {
          split(ch, cp, SUBSEP)
          if (cp[1] == site && cp[2] == clade) ncar++
        }

        n_c = (clade in clade_n) ? clade_n[clade] : 0
        pct = (n_c > 0) ? 100 * ncar / n_c : 0
        printf "%s\t%s\t%d\t%d\t%d\t%.2f\n", site, clade, ntypes, ncar, n_c, pct >> report
      }
    }

    # ---------- Detail report: site x clade x HGVS.p ----------
    print "Loci\tclade\tno_of_alteration_type\tstrain_no\tstrain_no_in_clade\tpoportion(%)" > detail
    for (i = 1; i <= n_sites; i++) {
      site = site_order[i]
      for (c = 1; c <= n_clades; c++) {
        clade = clade_order[c]
        for (k in hgvsp_set) {
          split(k, p, SUBSEP)
          if (p[1] != site) continue
          hgvsp = p[2]

          cnt = 0
          for (ch in carriers_hgvsp_clade) {
            split(ch, cp, SUBSEP)
            if (cp[1] == site && cp[2] == hgvsp && cp[3] == clade) cnt++
          }
          if (cnt == 0) continue

          n_c = (clade in clade_n) ? clade_n[clade] : 0
          pct = (n_c > 0) ? 100 * cnt / n_c : 0
          printf "%s\t%s\t%s\t%d\t%d\t%.2f\n", site, clade, hgvsp, cnt, n_c, pct >> detail
        }
      }
    }
  }
'

# ============================================================
# Part 2: msh6 G233A (POS=2148956, C>G) site-specific extraction
# Inputs:
#   A_fumigatus.s6.vcf.gz                full VCF
#   all_samples.txt                      1358 valid sample names
#   clade_samples.tsv                    two columns: clade, sample
# Output:
#   msh6_G233A_report.HC.txt             site x clade summary
# ============================================================

# ---------- Paths and parameters ----------
CHROM="NC_007197.1"
TARGET_POS=2148956  # Actual coordinate of G233A
START=2145969
END=2149849

# Output file
MSH6_REPORT="msh6_G233A_report.HC.txt"

# ---------- 1. Extract the msh6 region ----------
MSH6_RAW_VCF="msh6_region_temp.vcf.gz"
bcftools view -r "${CHROM}:${START}-${END}" -Oz -o "$MSH6_RAW_VCF" "$INPUT"
tabix -p vcf "$MSH6_RAW_VCF"

# ---------- 2. Extract the target site and compute statistics ----------
rm -f "$MSH6_REPORT"

bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE\t%GT]\n' \
  "$MSH6_RAW_VCF" | \
awk -v pos="$TARGET_POS" \
    -v samples_file="$SAMPLES_FILE" \
    -v clade_file="$CLADE_FILE" \
    -v report="$MSH6_REPORT" '
  BEGIN {
    FS = "\t"
    # Read valid samples
    while ((getline line < samples_file) > 0) {
      sub(/\r$/, "", line)
      if (line != "") valid[line] = 1
    }
    close(samples_file)
    # Read clade assignments
    while ((getline line < clade_file) > 0) {
      sub(/\r$/, "", line)
      if (line == "") continue
      n = split(line, f, "\t")
      if (n >= 2) {
        if (f[2] in valid) sample_clade[f[2]] = f[1]
      }
    }
    close(clade_file)

    n_clades = split("clade1 clade2 clade3 clade4 clade5 outlier", clade_order, " ")
    print "Loci\tclade\tno_of_alteration_type\tstrain_no\tstrain_no_in_clade\tpoportion(%)" > report
  }

  {
    # Exact match on position and alleles
    if ($2 != pos || $3 != "C") next
    
    # Check whether ALT contains G and find its index (multi-allelic safe)
    n_alts = split($4, alts, ",")
    target_idx = -1
    for (i = 1; i <= n_alts; i++) {
      if (alts[i] == "G") { target_idx = i; break }
    }
    if (target_idx == -1) next

    # Iterate over samples
    for (i = 5; i <= NF; i += 2) {
      sample = $i
      gt = $(i + 1)
      
      if (!(sample in valid)) continue
      seen[sample] = 1

      if (gt == "" || gt == "." || gt == "./." || gt == ".|.") continue

      # Check whether GT contains the target ALT index
      n_alleles = split(gt, alleles, /[\/|]/)
      is_carrier = 0
      for (a = 1; a <= n_alleles; a++) {
        if (alleles[a] == target_idx) { is_carrier = 1; break }
      }

      if (is_carrier) {
        carriers[sample] = 1
      }
    }
  }

  END {
    # Assign samples without a clade to outlier
    for (s in seen) {
      if (!(s in sample_clade)) sample_clade[s] = "outlier"
    }

    # Count total samples and carriers per clade
    for (s in seen) {
      clade = sample_clade[s]
      clade_n[clade]++
      if (s in carriers) {
        clade_carriers[clade]++
      }
    }

    # Write report
    for (c = 1; c <= n_clades; c++) {
      clade = clade_order[c]
      n_c = (clade in clade_n) ? clade_n[clade] : 0
      n_car = (clade in clade_carriers) ? clade_carriers[clade] : 0
      pct = (n_c > 0) ? 100 * n_car / n_c : 0
      printf "G233A\t%s\t%d\t%d\t%.2f\n", clade, n_car, n_c, pct >> report
    }
  }
'

# Clean up temporary files
rm -f "$MSH6_RAW_VCF" "${MSH6_RAW_VCF}.tbi"