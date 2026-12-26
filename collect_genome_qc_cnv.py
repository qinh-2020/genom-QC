#!/usr/bin/env python3
"""Collect DRAGEN genome QC metrics and CNV/CNV-SV VCFs from a SampleSheet.

Both file types are copied to /drift/genom/genome_QC/<run_name>/.
Existing files are never overwritten.
"""
from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from pathlib import Path

SOURCE_ROOT = Path('/drift/genom')
DESTINATION_ROOT = Path('/drift/genom/genome_QC')
SUFFIXES = (
    '.gc_metrics.csv',
    '.mapping_metrics.csv',
    '.wgs_coverage_metrics.csv',
    '.cnv_metrics.csv',
    '.sv_metrics.csv',
    '.vc_metrics.csv',
    '.cnv.vcf.gz',
    '.cnv_sv.vcf.gz',
)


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


def main() -> int:
    parser = argparse.ArgumentParser(description='Collect DRAGEN genome metrics CSVs and CNV/CNV-SV VCFs into the same run folder.')
    parser.add_argument('samplesheet', type=Path, help='Path to Illumina SampleSheet CSV')
    args = parser.parse_args()
    try:
        return collect(args.samplesheet)
    except (OSError, ValueError, csv.Error) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())

