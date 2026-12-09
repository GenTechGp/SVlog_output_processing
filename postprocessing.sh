#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# This script adds SVlog annotations to VCF files by variant ID. The
# produced VCF file will be written to the same directory as the SVlog
# files.
###############################################################################

# in: directory containing output .csv predicates
# VCF: original VCF file
# lib: SVlog's lib.dl
# out: where to write the output
for arg in "$@"; do
    case $arg in
    in=*) in="${arg#*=}" ;;
    VCF=*) VCF="${arg#*=}" ;;
    lib=*) lib="${arg#*=}" ;;
    out=*) out="${arg#*=}" ;;
  esac
done

for p in "${in}" "${VCF}" "${lib}" "${out}"; do
    [[ "${p}" == /* ]] || { echo "Error: path must be absolute: ${p}" >&2; exit 1; }
done

###############################################################################

postprocessing_subprocess="$(pwd)/postprocessing_subprocess.sh"

# File listing all analysed variants by ID
IDs=set.csv

cd "${in}"

predicates_short=(
    "fo1.csv"
    "fo2.csv"
    "fo3.csv"
    "keeping0.csv"
    "keeping1.csv"
    "keeping2.csv"
    "keeping3.csv"
    "prioritised1.csv"
    "prioritised2.csv"
    "prioritised3.csv"
    "intr.csv"
    "intg.csv"
    "nonintg.csv"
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

cat "${IDs}" | xargs -P "${PBS_NCPUS:-1}" -I {} bash "${postprocessing_subprocess}" {} > "${out}"/output.tab

cd "${out}"

# Add annotations for each matching variant
gunzip -c "${VCF}" |
    awk 'BEGIN {
      FS=OFS="\t"
      while ((getline < "output.tab") > 0) {
        id = $1
        if (sub(/_.+$/, "", id)) id = "0_" id
        ann[id] = $2
      }
    }
    /^#/ { print; next }
    {
      if ($3 in ann) {
        if ($8 == ".") $8 = ann[$3]
        else $8 = $8 ";" ann[$3]
      }
      print
    }' |
    awk -F"\t" -v OFS="\t" '{
        if ($0 !~ /^#/) $8 = gensub(/ /, "_", "g", $8); print
    }' |
    # Replace ":" with "=" in all new INFO fields
    awk 'BEGIN{FS=OFS="\t"} { if (!/^#/) {$8 = gensub(":", "=", "g", $8)} print }' > output.vcf

# Extract all INFO fields from lib.dl and only include those in the
# header that are listed in "predicates", in the right order
SVLOG="${lib}"
pattern=$(printf "%s|" "${predicates_short[@]%.csv}")
grep "^##INFO" "${SVLOG}" |
    awk -v pat="$pattern" '
        BEGIN {
          n = split(pat, a, "|")
          for (i = 1; i <= n; i++) order[a[i]] = i
        }
        {
          if (match($0, /ID=([^,]+)/, arr)) {
            id = arr[1]
            if (id in order) {
              # Append line to array of matching lines for this ID order
              lines[order[id]] = lines[order[id]] ? lines[order[id]] "\n" $0 : $0
            }
          }
        }
        END {
          for (i = 1; i <= length(order); i++) {
            if (i in lines) {
              # Print each line in order for IDs that appear in input
              split(lines[i], lns, "\n")
              for (j in lns) print lns[j]
            }
          }
        }
    ' > SVlog_header.txt

module load bcftools/1.21 >/dev/null 2>&1
bcftools reheader -h <(bcftools view -h output.vcf | grep -v "##bcftools_view" | sed '/^#CHROM/{e cat SVlog_header.txt
}') -o output_with_header.vcf output.vcf

bcftools view output_with_header.vcf -Oz -o output_with_header.vcf.gz
bcftools index -f --tbi output_with_header.vcf.gz
