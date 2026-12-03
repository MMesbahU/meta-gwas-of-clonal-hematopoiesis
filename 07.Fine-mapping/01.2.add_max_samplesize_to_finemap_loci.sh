#!/usr/bin/env bash

# bash ~/05.add_max_samplesize_to_finemap_loci.sh /home/jupyter/workspace/rw-migration-aou-rw-424d5361/aou_v7/finemap/input/gwama_loci_interval/ 

file_dir=${1}

cd ${file_dir}

# For each finemap_loci_500kb.* file, append a max sample size column.
# The max is taken from the last column of the matching lead_snp_p5e8_eaf0.01.*
# file, over all rows whose chr+pos fall inside the locus window (columns 2-3).
set -euo pipefail

# script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# cd "$script_dir"

shopt -s nullglob
for loci_file in finemap_loci_500kb.*; do
    # finemap_loci_500kb.<lead_snp_file_name>
    lead_file="${loci_file#finemap_loci_500kb.}"

    if [[ ! -f "$lead_file" ]]; then
        echo "WARNING: no matching lead SNP file for ${loci_file} (expected ${lead_file}), skipping" >&2
        continue
    fi

    out_file="${loci_file%.tsv}.max_n.tsv"
    echo "Processing ${loci_file} + ${lead_file} -> ${out_file}"

    awk -F'\t' -v OFS='\t' '
        FNR == NR {
            n[++count] = $NF
            chr[count] = $1
            pos[count] = $2
            next
        }
        {
            max_n = "NA"
            for (i = 1; i <= count; i++) {
                if (chr[i] == $1 && pos[i] >= $2 && pos[i] <= $3) {
                    if (max_n == "NA" || n[i] > max_n) max_n = n[i]
                }
            }
            print $0, max_n
        }
    ' "$lead_file" "$loci_file" > "$out_file"
done
