#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

###############################################################################
# The main subprocess of the postprocessing script. For each variant
# ID, collects its matches and aggregates them into compact
# annotations for further incorporation into the original VCF.
###############################################################################

id=$1

predicates=(
    "filtering_out1.csv"
    "filtering_out2.csv"
    "filtering_out3.csv"
    "keeping0.csv"
    "keeping1.csv"
    "keeping2.csv"
    "keeping3.csv"
    "prioritised1.csv"
    "prioritised2.csv"
    "prioritised3.csv"
    "intronic.csv"
    "intergenic.csv"
    "nonintergenic.csv"
    "affects_cds.csv"
    "affects_noncoding_rna1.csv"
    "affects_noncoding_rna2.csv"
    "affects_noncoding_rna3.csv"
    "splice_altering.csv"
    "copy_gain.csv"
    "gene_inversion.csv"
    "dup_partial.csv"
    "denovo.csv"
    "possible_denovo.csv"
    "recessive.csv"
    "affects_utr.csv"
    "affects_only_promoter.csv"
    "affects_tad_boundary.csv"
    "lof_strong.csv"
    "lof_moderate.csv"
    "lof_prom_utr.csv"
    "lof_intron.csv"
    "lof_mobile_ins.csv"
    "lof_translocation.csv"
    "prioritise_clinvar_path.csv"
    "prioritise_clinvar_path_equivalent.csv"
    "prioritise_clinvar_path_related.csv"
    "prioritise_lof_high.csv"
    "prioritise_lof_mod.csv"
    "prioritise_lof_mendeliome.csv"
    "prioritise_lof_my_panel.csv"
    "prioritise_lof_any.csv"
    "prioritise_str_path.csv"
    "prioritise_str_novel.csv"
    "set.csv"
)
pred_list=$(IFS="|"; echo "${predicates[*]}")

# Extract the original Sniffles ID of the variant
VAR_ID=$(echo "${id}" | sed -E 's/.*(Sniffles)/\1/')
# Unique matching families
identical=$(awk -v id="${id}" -F"\t" '$1==id&&$2~/LRS/&&substr($2,0,8)!=substr(id,0,8){print substr($2,0,8)}' identical_variants.csv | sort | uniq | wc -l)
equivalent=$(awk -v id="${id}" -F"\t" '$1==id&&$2~/LRS/&&substr($2,0,8)!=substr(id,0,8){print substr($2,0,8)}' equivalent_variants.csv | sort | uniq | wc -l)
related=$(awk -v id="${id}" -F"\t" '$1==id&&$2~/LRS/&&substr($2,0,8)!=substr(id,0,8){print substr($2,0,8)}' related_variants.csv | sort | uniq | wc -l)
# Combine annotations into one chunk
ANNOT=$(
    # Get all predicates containing the ID together with the match
    grep -RH "${id}" |
    # Remove matches not from the requested list of predicates
    grep -E "${pred_list}" |
    # Put the matches in the same order as in the "predicates" list
    awk -v order="${predicates[*]}" '
    BEGIN {
        split(order, arr, " ")
        for (i in arr) pos[arr[i]] = i
    }
    {
        split($0, parts, ":")
        f = parts[1]
        if (f in pos) {
            print pos[f], $0
        }
    }' | sort -k1,1n | cut -d' ' -f2- |
    # Print only the annotation (filename) when there's only one column or "affects_tad_boundary"
    awk -F':' '
    {
      n = split($2, arr, "\t")
      if ((n == 1 && $1!="set.csv") || $1=="affects_tad_boundary.csv") {
        print $1
      } else
        print $0
    }
    ' |
    # filtering_out: AF and ID for gnomAD
    awk -F'\t' '{ if ($0 ~ /filtering_out/ && $1 ~ /gnomAD/) print $1"("$3","$4")"; else print $0 }' |
    # filtering_out: AF and ID for CoLoRSdb
    awk -F'\t' '{ if ($0 ~ /filtering_out/ && $1 ~ /CoLoRSdb/) print $1"("$3","$4")"; else print $0 }' |
    # filtering_out: only reason for "Ordinary intergenic"
    awk -F'\t' '{ if ($0 ~ /filtering_out/ && $1 ~ /intergenic/) print $1; else print $0 }' |
    # filtering_out: matching variant for ClinVar
    awk -F'\t' '{ if ($0 ~ /filtering_out/ && $1 ~ /ClinVar/) print $1"("$3")"; else print $0 }' |
    # filtering_out: number of families for in3fam
    awk -v count="${identical}" -F'\t' '{ if ($0 ~ /filtering_out1/ && $1 ~ /cohort/) print $1"("count")"; else print $0 }' |
    awk -v count="${equivalent}" -F'\t' '{ if ($0 ~ /filtering_out2/ && $1 ~ /cohort/) print $1"("count")"; else print $0 }' |
    awk -v count="${related}" -F'\t' '{ if ($0 ~ /filtering_out3/ && $1 ~ /cohort/) print $1"("count")"; else print $0 }' |
    # filtering_out: number of individuals for 1KG
    awk -F'\t' '
      $0 ~ /filtering_out1/ && $1 ~ /1000G/ {
        unique1[$4] = 1
        next
      }
      $0 ~ /filtering_out2/ && $1 ~ /1000G/ {
        unique2[$4] = 1
        next
      }
      $0 ~ /filtering_out3/ && $1 ~ /1000G/ {
        unique3[$4] = 1
        next
      }
      {
        print
      }
      END {
        count1 = 0
        for (val in unique1) count1++
        count2 = 0
        for (val in unique2) count2++
        count3 = 0
        for (val in unique3) count3++
        if (count1 > 2) print "filtering_out1.csv:1KG""("count1")"
        if (count2 > 2) print "filtering_out2.csv:1KG""("count2")"
        if (count3 > 2) print "filtering_out3.csv:1KG""("count3")"
      }
    ' |
    # Only print the gene for intronic, splice_altering, affects_cds, affects_utr, affects_only_promoter, nonintergenic, lof_intron, lof_strong, lof_moderate, lof_any, lof_prom_utr, lof_mobile_ins, lof_translocation, copy_gain, gene_inversion, dup_partial, affects_noncoding_rna1, affects_noncoding_rna2, affects_noncoding_rna3
    awk -F'\t' '{ if ($0 ~ /intronic/ || $0 ~ /splice_altering/ || $0 ~ /affects_cds/ || $0 ~ /affects_utr/ || $0 ~ /affects_only_promoter/ || $0 ~ /nonintergenic/ || $0 ~ /lof_intron/ || $0 ~ /lof_strong/ || $0 ~ /lof_moderate/ || $0 ~ /lof_any/ || $0 ~ /lof_prom_utr/ || $0 ~ /lof_mobile_ins/ || $0 ~ /lof_translocation/ || $0 ~ /copy_gain/ || $0 ~ /gene_inversion/ || $0 ~ /dup_partial/ || $0 ~ /affects_noncoding_rna1/ || $0 ~ /affects_noncoding_rna2/ || $0 ~ /affects_noncoding_rna3/) print $1; else print $0 }' |
    # Remove trailing spaces
    sed 's/[[:space:]]*$//' |
    # Group matches by filename, using "/" as a separator and preserving the order
    awk -F: '{
        if (!( $1 in matches )) order[++count] = $1; matches[$1] = matches[$1] "/" $2 }
        END { for (i = 1; i <= count; i++) print order[i] ":" substr(matches[order[i]], 2) }' |
    # If the line is just "file.csv:", output "file.csv:true"; if a predicate has no matches, set it to "false"
    awk -v preds="${predicates[*]}" -F: '
      {
        if (NF == 2 && $2 ~ /^[[:space:]]*$/) {
          seen[$1] = 1
          print $1 ":true"
        } else {
          seen[$1] = 1
          print
        }
      }
      END {
        n = split(preds, arr, " ")
        for (i = 1; i <= n; i++) {
          pfile = arr[i]
          sub(/\.csv$/, "", pfile)
          if (!(arr[i] in seen)) {
            print pfile ":false"
          }
        }
      }
    ' |
    tr '\t' '|' |
    # Remove the .csv extension from predicate names
    sed 's/.csv//' |
    # Concatenate the output
    tr '\n' ';'
    )
# Write variant's ID and annotations
paste -d '\t' <(echo "${VAR_ID}") <(echo "${ANNOT}") |
    # Clean up
    sed 's/;$//' |
    awk '
      BEGIN {
        map["filtering_out"] = "fo"
        map["Ordinary "] = "ord_"
        map["intronic"] = "intr"
        map["intergenic"] = "intg"
        map["Common in 1000G-ONT"] = "1KG"
        map["Common in gnomAD"] = "gnomAD"
        map["Common in CoLoRSdb"] = "CoLoRSdb"
        map["In at least three families from the cohort"] = "in3fam"
      }
      {
        line = $0
        for (k in map)
          gsub(k, map[k], line)
        print line
      }'
