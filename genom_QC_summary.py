#!/usr/bin/env python3
"""Collect DRAGEN files and generate per-sample and combined germline QC summaries.
Standalone replacement for collector + Snakemake + QC metric extractor.
Skip samples without complete DRAGEN QC inputs; avoid empty run directories.
"""
from __future__ import annotations
import argparse
import csv
import gzip
import os
import re
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import os

SOURCE_ROOT = Path(
    os.environ.get("GENOM_SOURCE_ROOT", "/drift/genom")
)

DESTINATION_ROOT = Path(
    os.environ.get("GENOM_DESTINATION_ROOT", "/drift/genom/genome_QC")
)

SUFFIXES = ('.gc_metrics.csv','.mapping_metrics.csv','.wgs_coverage_metrics.csv',
            '.cnv_metrics.csv','.sv_metrics.csv','.vc_metrics.csv',
            '.cnv.vcf.gz','.cnv_sv.vcf.gz')

def read_unique_samples(samplesheet: Path) -> list[tuple[str, str]]:
    if not samplesheet.is_file():
        raise FileNotFoundError(f'SampleSheet not found: {samplesheet}')
    samples = []
    seen = set()
    with samplesheet.open(encoding='utf-8-sig', newline='') as handle:
        next(handle, None)
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f'No CSV header found after first line: {samplesheet}')
        missing = {'Sample_ID', 'Internal_Ref'} - set(reader.fieldnames)
        if missing:
            raise ValueError('Missing required SampleSheet column(s): ' + ', '.join(sorted(missing)))
        for line_number, row in enumerate(reader, start=3):
            sample_id = (row.get('Sample_ID') or '').strip()
            internal_ref = (row.get('Internal_Ref') or '').strip()
            if not sample_id or not internal_ref:
                print(f'WARNING: Skipping row {line_number}: Sample_ID or Internal_Ref is empty.', file=sys.stderr)
                continue
            pair = (sample_id, internal_ref)
            if pair not in seen:
                seen.add(pair)
                samples.append(pair)
    return samples


def collect(samplesheet: Path) -> int:
    samples = read_unique_samples(samplesheet)
    if not samples:
        print(f'WARNING: No valid samples found in {samplesheet}', file=sys.stderr)
        return 0

    run_name = re.sub(r'_SampleSheet\.csv', '', samplesheet.name)
    destination_dir = DESTINATION_ROOT / run_name
    destination_dir.mkdir(parents=True, exist_ok=True)
    copied = existing = missing = 0

    for sample_id, internal_ref in samples:
        source_dir = SOURCE_ROOT / internal_ref
        if not source_dir.is_dir():
            print(f'WARNING: Source directory does not exist for {sample_id}: {source_dir}', file=sys.stderr)
            missing += len(SUFFIXES)
            continue

        # List once per sample; like the originals, do not descend into subfolders.
        files = [path for path in source_dir.iterdir() if path.is_file()]
        for suffix in SUFFIXES:
            candidates = sorted(path for path in files if path.name.endswith(suffix))
            if suffix in ('.cnv.vcf.gz', '.cnv_sv.vcf.gz'):
                matches = [path for path in candidates if sample_id in path.name]
            else:
                try:
                    pattern = re.compile(sample_id)
                    matches = [path for path in candidates if pattern.search(str(path))]
                except re.error:
                    print(f'WARNING: Invalid regex Sample_ID {sample_id!r}; using literal matching.', file=sys.stderr)
                    matches = [path for path in candidates if sample_id in str(path)]

            if not matches:
                print(f'WARNING: No {suffix} file found for Sample_ID {sample_id} in {source_dir}', file=sys.stderr)
                missing += 1
                continue

            for source_file in matches:
                destination = destination_dir / source_file.name
                if destination.exists():
                    print(f'WARNING: Destination already exists; not overwritten: {destination}')
                    existing += 1
                    continue
                shutil.copy2(source_file, destination)
                copied += 1
                print(f'Copied: {source_file} -> {destination}')

    print(f'Finished. Copied: {copied}. Existing: {existing}. Missing matches: {missing}. Output: {destination_dir}')
    return 0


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


def generate_sample_summary(args):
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


def run(samplesheet: Path, force: bool) -> int:
    samples = read_unique_samples(samplesheet)
    if not samples:
        print(f'WARNING: No valid samples in {samplesheet}', file=sys.stderr)
        return 0

    run_name = re.sub(r'_SampleSheet\.csv$', '', samplesheet.name)
    qc_dir = DESTINATION_ROOT / run_name
    suffixes = {
        'mapping': '.mapping_metrics.csv',
        'coverage': '.wgs_coverage_metrics.csv',
        'gc': '.gc_metrics.csv',
        'cnv': '.cnv_metrics.csv',
        'cnv_vcf': '.cnv.vcf.gz',
        'cnv_sv_vcf': '.cnv_sv.vcf.gz',
        'sv': '.sv_metrics.csv',
        'vc': '.vc_metrics.csv',
    }
    outputs = []
    skipped = 0
    failures = 0
    copied = 0

    # Check the original DRAGEN directory before creating the output folder.
    # A sample is eligible only if all eight required files share a prefix.
    for sample_id, internal_ref in samples:
        source_dir = SOURCE_ROOT / internal_ref
        if not source_dir.is_dir():
            print(f'WARNING: Skipping {sample_id}: directory missing: {source_dir}', file=sys.stderr)
            skipped += 1
            continue

        mapping_candidates = sorted(source_dir.glob(
            f'{glob_escape(sample_id)}*.GRCh38.dragen.mapping_metrics.csv'
        ))
        complete_sets = []
        for mapping in mapping_candidates:
            prefix = mapping.name.removesuffix('.mapping_metrics.csv')
            paths = {key: source_dir / (prefix + suffix)
                     for key, suffix in suffixes.items()}
            missing = [key for key, path in paths.items() if not path.is_file()]
            if missing:
                print(f'WARNING: Skipping incomplete QC for {sample_id} ({prefix}): '
                      f'missing {", ".join(missing)}', file=sys.stderr)
                continue
            complete_sets.append((prefix, paths))

        if not complete_sets:
            print(f'WARNING: Skipping {sample_id}: no complete DRAGEN QC metrics '
                  f'found in {source_dir}', file=sys.stderr)
            skipped += 1
            continue

        for prefix, source_paths in complete_sets:
            try:
                qc_dir.mkdir(parents=True, exist_ok=True)
                paths = {}
                for key, source in source_paths.items():
                    destination = qc_dir / source.name
                    if not destination.exists():
                        shutil.copy2(source, destination)
                        copied += 1
                        print(f'Copied: {source} -> {destination}')
                    paths[key] = destination

                output = qc_dir / (prefix.removesuffix('.GRCh38.dragen') +
                                   '.germline_qc_summary.tsv')
                if force or not output.exists() or any(
                    output.stat().st_mtime < path.stat().st_mtime
                    for path in paths.values()
                ):
                    args = SimpleNamespace(**{key: str(path) for key, path in paths.items()},
                                           out=str(output), sample=None)
                    generate_sample_summary(args)
                    print(f'Generated: {output}')
                else:
                    print(f'Skipped current QC summary: {output}')
                outputs.append(output)
            except (OSError, ValueError, csv.Error, EOFError) as error:
                failures += 1
                print(f'ERROR: Failed QC for {sample_id} ({prefix}): {error}',
                      file=sys.stderr)

    if not outputs:
        print(f'WARNING: No samples with complete QC metrics in {samplesheet}; '
              'no combined summary generated.', file=sys.stderr)
        return 1 if failures else 0

    combined = qc_dir / f'{run_name}_combined_germline_qc.tsv'
    temp = combined.with_name(combined.name + f'.tmp.{os.getpid()}')
    try:
        with temp.open('w', encoding='utf-8', newline='') as target:
            for index, output in enumerate(dict.fromkeys(outputs)):
                with output.open('r', encoding='utf-8') as source:
                    for line_number, line in enumerate(source):
                        if index and line_number == 0:
                            continue
                        target.write(line)
        temp.replace(combined)
    finally:
        temp.unlink(missing_ok=True)
    print(f'Combined QC summary: {combined}')
    print(f'Finished. Summaries: {len(outputs)}; skipped samples: {skipped}; '
          f'failed summaries: {failures}; copied files: {copied}')
    return 1 if failures else 0


def glob_escape(value: str) -> str:
    # glob metacharacters in sample identifiers must be literal.
    return ''.join('[[]' if c == '[' else '[?]' if c == '?' else '[*]' if c == '*' else c for c in value)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('samplesheet', type=Path)
    parser.add_argument('--force', action='store_true', help='Recalculate QC summaries even when current')
    args = parser.parse_args()
    try:
        return run(args.samplesheet.resolve(strict=True), args.force)
    except (OSError, ValueError, csv.Error) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1

if __name__ == '__main__':
    raise SystemExit(main())

