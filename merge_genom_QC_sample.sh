#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 INPUT_DIR [OUTPUT_FILE] [--recursive]" >&2
  exit 1
}

[[ $# -ge 1 ]] || usage
input_dir=$1
shift
output_file="merged_combined_germline_qc.tsv"
recursive=false
for arg in "$@"; do
  case "$arg" in
    --recursive) recursive=true ;;
    --*) usage ;;
    *) output_file=$arg ;;
  esac
done
[[ -d "$input_dir" ]] || { echo "Not a directory: $input_dir" >&2; exit 1; }
input_dir=$(cd "$input_dir" && pwd)
[[ "$output_file" = /* ]] || output_file="$PWD/$output_file"
mkdir -p "$(dirname "$output_file")"
output_file=$(cd "$(dirname "$output_file")" && pwd)/$(basename "$output_file")

if $recursive; then
  mapfile -d '' files < <(find "$input_dir" -type f -name '*_combined_germline_qc.tsv' -print0 | sort -z)
else
  mapfile -d '' files < <(find "$input_dir" -maxdepth 1 -type f -name '*_combined_germline_qc.tsv' -print0 | sort -z)
fi

selected=()
for f in "${files[@]}"; do
  [[ "$f" == "$output_file" ]] || selected+=("$f")
done
((${#selected[@]})) || { echo "No matching TSV files found" >&2; exit 1; }

header=$(head -n 1 "${selected[0]}")
for f in "${selected[@]}"; do
  [[ "$(head -n 1 "$f")" == "$header" ]] || {
    echo "Header mismatch: $f" >&2
    exit 1
  }
done

tmp=$(mktemp "${output_file}.tmp.XXXXXXXX")
trap 'rm -f "$tmp"' EXIT
printf '%s\n' "$header" > "$tmp"
for f in "${selected[@]}"; do
  tail -n +2 "$f" >> "$tmp"
done
mv -f "$tmp" "$output_file"
trap - EXIT
echo "Merged ${#selected[@]} files into $output_file"
echo "Sample rows: $(($(wc -l < "$output_file") - 1))"

