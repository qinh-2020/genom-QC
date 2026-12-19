#!/usr/bin/env python3

import argparse
import csv
import gzip
from pathlib import Path


def read_dragen_csv(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        for row in reader:
            if not row:
                continue
            rows.append([x.strip() for x in row])
    return rows


def find_metric(rows, section=None, metric=None):
    """
    Expected DRAGEN CSV layout:
    section, rg/sample, metric, value, percent

    Returns:
        (value, percent)
    """
    for row in rows:
        row_section = row[0] if len(row) > 0 else ""
        row_metric = row[2] if len(row) > 2 else ""
        value = row[3] if len(row) > 3 else "NA"
        percent = row[4] if len(row) > 4 else "NA"

        if section is not None and row_section != section:
            continue
        if metric is not None and row_metric != metric:
            continue
        return value, percent

    return "NA", "NA"


def find_insert_sizes(rows):
    """
    Insert size metrics are usually in mapping_metrics.csv.
    This version is robust to DRAGEN naming differences.

    It looks for any metric containing 'insert' and tries to detect:
      - mean
      - median

    If only generic insert_size-like rows exist, it assigns the first one
    to mean and the second one to median.
    """
    mean_val = "NA"
    median_val = "NA"

    generic_insert_values = []

    for row in rows:
        if len(row) < 4:
            continue

        metric = row[2].strip().lower() if len(row) > 2 else ""
        value = row[3].strip()

        if "insert" not in metric:
            continue

        if "mean" in metric or "avg" in metric or "average" in metric:
            mean_val = value
        elif "median" in metric:
            median_val = value
        else:
            generic_insert_values.append(value)

    if mean_val == "NA" and len(generic_insert_values) >= 1:
        mean_val = generic_insert_values[0]

    if median_val == "NA" and len(generic_insert_values) >= 2:
        median_val = generic_insert_values[1]

    return mean_val, median_val


def detect_sample_name(mapping_file, fallback=None):
    rows = read_dragen_csv(mapping_file)

    for row in rows:
        if len(row) >= 2 and row[0] == "MAPPING/ALIGNING PER RG" and row[1]:
            return row[1]

    if fallback:
        return fallback

    name = Path(mapping_file).name
    suffix = ".GRCh38.dragen.mapping_metrics.csv"
    if name.endswith(suffix):
        return name[:-len(suffix)]
    return Path(mapping_file).stem


def count_vcf_records(path, exclude_dragen_ref=False):
    """Count non-header VCF records, optionally excluding DRAGEN:REF records."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return sum(
            1
            for line in fh
            if not line.startswith("#")
            and (not exclude_dragen_ref or "DRAGEN:REF" not in line)
        )


def write_tsv(out_file, row_dict):
    with open(out_file, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(row_dict.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(row_dict)


def main():
    parser = argparse.ArgumentParser(
        description="Collect selected DRAGEN WGS QC metrics into a one-line TSV."
    )
    parser.add_argument("--mapping", required=True, help="*.GRCh38.dragen.mapping_metrics.csv")
    parser.add_argument("--coverage", required=True, help="*.GRCh38.dragen.wgs_coverage_metrics.csv")
    parser.add_argument("--gc", required=True, help="*.GRCh38.dragen.gc_metrics.csv")
    parser.add_argument("--cnv", required=True, help="*.GRCh38.dragen.cnv_metrics.csv")
    parser.add_argument("--cnv-vcf", required=True, help="*.GRCh38.dragen.cnv.vcf.gz")
    parser.add_argument("--cnv-sv-vcf", required=True, help="*.GRCh38.dragen.cnv_sv.vcf.gz")
    parser.add_argument("--sv", required=True, help="*.GRCh38.dragen.sv_metrics.csv")
    parser.add_argument("--vc", required=True, help="*.GRCh38.dragen.vc_metrics.csv")
    parser.add_argument("-o", "--out", required=True, help="Output TSV")
    parser.add_argument("--sample", default=None, help="Optional sample name override")
    args = parser.parse_args()

    mapping_rows = read_dragen_csv(args.mapping)
    coverage_rows = read_dragen_csv(args.coverage)
    gc_rows = read_dragen_csv(args.gc)
    cnv_rows = read_dragen_csv(args.cnv)
    sv_rows = read_dragen_csv(args.sv)
    vc_rows = read_dragen_csv(args.vc)

    sample = args.sample or detect_sample_name(args.mapping)

    total_input_reads, _ = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Total input reads"
    )

    _, q30_bases_pct = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Q30 bases"
    )

    _, mapped_reads_pct = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Mapped reads"
    )

    _, properly_paired_reads_pct = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Properly paired reads"
    )

    _, duplicate_marked_reads_pct = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Number of duplicate marked reads"
    )

    _, mapq40_pct = find_metric(
        mapping_rows, "MAPPING/ALIGNING SUMMARY", "Reads with MAPQ [40:inf)"
    )

    insert_size_mean, insert_size_median = find_insert_sizes(mapping_rows)

    mean_depth, _ = find_metric(
        coverage_rows, "COVERAGE SUMMARY", "Average alignment coverage over genome"
    )

    at_dropout, _ = find_metric(
        gc_rows, "GC METRICS SUMMARY", "AT Dropout"
    )

    gc_dropout, _ = find_metric(
        gc_rows, "GC METRICS SUMMARY", "GC Dropout"
    )

    number_of_segments, _ = find_metric(
        cnv_rows, "CNV SUMMARY", "Number of segments"
    )

    total_cnv = count_vcf_records(args.cnv_vcf, exclude_dragen_ref=True)
    total_cnv_sv = count_vcf_records(args.cnv_sv_vcf)

    sv_pass, _ = find_metric(
        sv_rows, "SV SUMMARY", "Total number of structural variants (PASS)"
    )

    total_variants_prefilter, _ = find_metric(
        vc_rows, "VARIANT CALLER PREFILTER", "Total"
    )

    titv_ratio_prefilter, _ = find_metric(
        vc_rows, "VARIANT CALLER PREFILTER", "Ti/Tv ratio"
    )

    total_variants_postfilter, _ = find_metric(
        vc_rows, "VARIANT CALLER POSTFILTER", "Total"
    )

    titv_ratio_postfilter, _ = find_metric(
        vc_rows, "VARIANT CALLER POSTFILTER", "Ti/Tv ratio"
    )

    out = {
        "sample": sample,
        "total_input_reads": total_input_reads,
        "q30_bases_pct": q30_bases_pct,
        "mapped_reads_pct": mapped_reads_pct,
        "properly_paired_reads_pct": properly_paired_reads_pct,
        "duplicate_marked_reads_pct": duplicate_marked_reads_pct,
        "mapq40_pct": mapq40_pct,
        "insert_size_mean": insert_size_mean,
        "insert_size_median": insert_size_median,
        "mean_depth": mean_depth,
        "at_dropout": at_dropout,
        "gc_dropout": gc_dropout,
        "number_of_segments": number_of_segments,
        "total_structural_variants_pass": sv_pass,
        "total_variants_prefilter": total_variants_prefilter,
        "titv_ratio_prefilter": titv_ratio_prefilter,
        "total_variants_postfilter": total_variants_postfilter,
        "titv_ratio_postfilter": titv_ratio_postfilter,
        "total_cnv": total_cnv,
        "total_cnv_sv": total_cnv_sv,
    }

    write_tsv(args.out, out)


if __name__ == "__main__":
    main()

