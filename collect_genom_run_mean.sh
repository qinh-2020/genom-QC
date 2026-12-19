#!/usr/bin/env bash
set -euo pipefail

OUTFILE="mean_output.tsv"

FILES=( *combined_germline_qc.tsv )

if [[ ${#FILES[@]} -eq 0 ]]; then
    echo "No matching TSV files found"
    exit 1
fi

header=$(head -n1 "${FILES[0]}" | tr -d '\r')

IFS=$'\t' read -r -a cols <<< "$header"

keep_idx=()
keep_names=()

for i in "${!cols[@]}"; do
    colname=$(echo "${cols[$i]}" | tr -d '\r' | tr '[:upper:]' '[:lower:]')

    if [[ "$colname" != "sampleid" && "$colname" != "sample" ]]; then
        keep_idx+=($((i+1)))
        keep_names+=("${cols[$i]}")
    fi
done

printf "file" > "$OUTFILE"
for name in "${keep_names[@]}"; do
    printf "\t%s" "$name" >> "$OUTFILE"
done
printf "\n" >> "$OUTFILE"

for f in "${FILES[@]}"; do
    echo "Processing $f"

    awk -F'\t' -v fname="$f" -v idx_list="$(IFS=,; echo "${keep_idx[*]}")" '
    BEGIN {
        n = split(idx_list, idx, ",")
        for (i=1; i<=n; i++) {
            sum[i]=0
            count[i]=0
        }
    }

    NR==1 { next }

    {
        for (i=1; i<=n; i++) {
            col = idx[i]
            val = $col

            gsub(/\r/, "", val)
            gsub(/^[ \t]+|[ \t]+$/, "", val)

            if (val ~ /^[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/) {
                sum[i] += val
                count[i]++
            }
        }
    }

    END {
        printf "%s", fname
        for (i=1; i<=n; i++) {
            if (count[i] > 0) {
                printf "\t%.2f", sum[i]/count[i]
            } else {
                printf "\tNA"
            }
        }
        printf "\n"
    }
    ' "$f" >> "$OUTFILE"

done

echo "Done → $OUTFILE"
