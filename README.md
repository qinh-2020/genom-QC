# genom — germline WGS QC

Scripts that collect QC metrics from DRAGEN germline whole-genome output (GRCh38). They produce one TSV row per sample, combine samples into a per-run table, and aggregate across runs.

The scripts only read existing DRAGEN files. They do not launch DRAGEN.

## Scripts

| Script | Purpose |
| --- | --- |
| [collect_dragen_germline_qc.py](collect_dragen_germline_qc.py) | Builds a one-row QC TSV for a single sample from eight DRAGEN files |
| [snakemake_dragen_germline_qc.smk](snakemake_dragen_germline_qc.smk) | Runs the single-sample collector for every sample in the working directory |
| [genom_QC_summary.py](genom_QC_summary.py) | Processes a full run from a SampleSheet: copies inputs, writes per-sample TSVs and a combined run TSV |
| [automatic-genom-QC.sh](automatic-genom-QC.sh) | Batch wrapper that finds new `GENOM-*_SampleSheet.csv` files and runs `genom_QC_summary.py` on each (suitable for cron) |
| [merge_genom_QC_sample.sh](merge_genom_QC_sample.sh) | Concatenates several combined run TSVs into a single table |
| [calculate_genom_run_mean.sh](calculate_genom_run_mean.sh) | Computes per-run column means from combined run TSVs |

## Requirements

- Linux with Bash, GNU `find`/`sort`, `awk` and `flock`
- Python 3.9+ (standard library only)
- Snakemake, only for the `.smk` workflow
- Read access to `/drift/genom/` and write access to `/drift/genom/genome_QC/` and `/arkiv/fastq-archive/2026/logfiles/` for the run-level scripts

## Input files

Every sample needs these eight DRAGEN outputs, all sharing the prefix `<sample>.GRCh38.dragen`:

```
<sample>.GRCh38.dragen.mapping_metrics.csv
<sample>.GRCh38.dragen.wgs_coverage_metrics.csv
<sample>.GRCh38.dragen.gc_metrics.csv
<sample>.GRCh38.dragen.cnv_metrics.csv
<sample>.GRCh38.dragen.sv_metrics.csv
<sample>.GRCh38.dragen.vc_metrics.csv
<sample>.GRCh38.dragen.cnv.vcf.gz
<sample>.GRCh38.dragen.cnv_sv.vcf.gz
```

## Output columns

Each per-sample `<sample>.germline_qc_summary.tsv` contains one header line and one data row:

| Column | Source |
| --- | --- |
| `sample` | First read-group name in `MAPPING/ALIGNING PER RG`; otherwise the filename prefix |
| `total_input_reads` | mapping_metrics: Total input reads |
| `q30_bases_pct` | mapping_metrics: Q30 bases (%) |
| `mapped_reads_pct` | mapping_metrics: Mapped reads (%) |
| `properly_paired_reads_pct` | mapping_metrics: Properly paired reads (%) |
| `duplicate_marked_reads_pct` | mapping_metrics: Number of duplicate marked reads (%) |
| `mapq40_pct` | mapping_metrics: Reads with MAPQ [40:inf) (%) |
| `insert_size_mean`, `insert_size_median` | mapping_metrics: first metrics whose name contains "insert" |
| `mean_depth` | wgs_coverage_metrics: Average alignment coverage over genome |
| `at_dropout`, `gc_dropout` | gc_metrics: AT Dropout, GC Dropout |
| `number_of_segments` | cnv_metrics: Number of segments |
| `total_structural_variants_pass` | sv_metrics: Total number of structural variants (PASS) |
| `total_variants_prefilter`, `titv_ratio_prefilter` | vc_metrics: VARIANT CALLER PREFILTER |
| `total_variants_postfilter`, `titv_ratio_postfilter` | vc_metrics: VARIANT CALLER POSTFILTER |
| `total_cnv` | Records in `cnv.vcf.gz`, excluding `DRAGEN:REF` records |
| `total_cnv_sv` | All records in `cnv_sv.vcf.gz` |

A metric that is not found is written as `NA`.

## Usage

### One sample

```bash
p=SAMPLE.GRCh38.dragen
python collect_dragen_germline_qc.py \
  --mapping "$p.mapping_metrics.csv" --coverage "$p.wgs_coverage_metrics.csv" \
  --gc "$p.gc_metrics.csv" --cnv "$p.cnv_metrics.csv" \
  --sv "$p.sv_metrics.csv" --vc "$p.vc_metrics.csv" \
  --cnv-vcf "$p.cnv.vcf.gz" --cnv-sv-vcf "$p.cnv_sv.vcf.gz" \
  -o SAMPLE.germline_qc_summary.tsv
```

Use `--sample NAME` to override the detected sample name.

### All samples in a directory (Snakemake)

Run this from the directory that holds the DRAGEN files:

```bash
snakemake -n -s /udvikling/users/qin/scripts/drift_QC/genom/snakemake_dragen_germline_qc.smk --cores 4   # preview
snakemake    -s /udvikling/users/qin/scripts/drift_QC/genom/snakemake_dragen_germline_qc.smk --cores 4
```

The workflow finds samples from `*.GRCh38.dragen.mapping_metrics.csv`. For each sample it writes `<sample>.germline_qc_summary.tsv` and then a `<sample>.dna_qc.completed` marker.

### One run from a SampleSheet

```bash
python genom_QC_summary.py /path/to/GENOM-RUN_SampleSheet.csv [--force]
```

1. The script skips the first line of the SampleSheet. Line two must be a CSV header containing `Sample_ID` and `Internal_Ref`.
2. For each sample it searches `/drift/genom/<Internal_Ref>/` (top level only) for `<Sample_ID>*.GRCh38.dragen.mapping_metrics.csv`. A prefix is used only if all eight files are present. Incomplete samples are skipped with a warning.
3. It copies the inputs to `/drift/genom/genome_QC/<run>/`, where `<run>` is the SampleSheet name without `_SampleSheet.csv`. Copies that already exist are reused and never overwritten.
4. It writes `<sample>.germline_qc_summary.tsv` for each sample. A summary is regenerated only if it is missing, older than its inputs, or `--force` is given.
5. It writes `<run>_combined_germline_qc.tsv` with one header and one row per sample.

The exit status is 1 if any sample failed. It is 0 if samples were only skipped, including the case where no combined file is written.

### Batch processing (cron)

```bash
./automatic-genom-QC.sh --dry-run                      # preview what would run
./automatic-genom-QC.sh                                # default folder /arkiv/fastq-archive/2026
./automatic-genom-QC.sh --folder /path/to/runs --jobs 4
./automatic-genom-QC.sh --force                        # reprocess everything
```

- Searches up to four directory levels for `GENOM-*_SampleSheet.csv`.
- Skips a folder that contains `.genom_dragen_QC.completed`. The marker is written after a SampleSheet finishes successfully. Several SampleSheets in the same folder share one marker.
- `--force` ignores the markers and passes `--force` on to `genom_QC_summary.py`.
- `--jobs N` runs up to N SampleSheets in parallel.
- Uses a lock on `/tmp/automatic-genom-QC.lock`, so overlapping runs exit immediately.
- Logs go to `/arkiv/fastq-archive/2026/logfiles/`, even when `--folder` is used. Each run writes a main log, one log per SampleSheet and a list of the selected SampleSheets.
- Puts `/fast/miniforge3/bin` first on `PATH` and calls `genom_QC_summary.py` from this folder.

### Across runs

Merge the combined run tables into one sample-level table:

```bash
./merge_genom_QC_sample.sh /drift/genom/genome_QC all_samples.tsv --recursive
```

This merges the `*_combined_germline_qc.tsv` files in sorted order and keeps a single header. It stops with an error if the headers differ. The default output is `merged_combined_germline_qc.tsv`. Duplicate rows are not removed.

Compute run means:

```bash
cd /dir/with/combined/tsvs && /udvikling/users/qin/scripts/drift_QC/genom/calculate_genom_run_mean.sh
```

This reads `*combined_germline_qc.tsv` in the current directory and writes `mean_output.tsv`, with one row per file. The `sample` and `sampleid` columns are left out. Each mean is rounded to two decimals, or `NA` if the column has no numeric values. Keep merged files out of this directory, because they also match the pattern.

## Notes

- Hard-coded paths: `/drift/genom`, `/drift/genom/genome_QC`, `/arkiv/fastq-archive/2026` and the script location `/udvikling/users/qin/scripts/drift_QC/genom/`, which is used by the Snakemake file and the batch wrapper. Update these if the scripts move.
- `genom_QC_summary.py` contains its own copy of the collector logic, so changes to `collect_dragen_germline_qc.py` must be made in both files.
- A short `Sample_ID` can match more than one prefix in the same `Internal_Ref` directory, and every complete match is processed.
- A completion marker means the step ran. It does not mean the sample passed QC. Check warnings and sample counts in the logs.
