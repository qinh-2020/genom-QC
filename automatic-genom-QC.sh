#!/usr/bin/env bash
set -uo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"

BASE_DIR="${GENOM_BASE_DIR:-/arkiv/fastq-archive/2026}"
QC_SCRIPT="${SCRIPT_DIR}/genom_QC_summary.py"

MARKER_NAME=".genom_dragen_QC.completed"
FORCE=0
JOBS=1
DRY_RUN=0
SEARCH_DIR=""

usage() {
    cat <<USAGE
Usage: $(basename "$0") [--folder DIRECTORY] [--force] [--jobs N] [--dry-run]

  --folder DIRECTORY  Search this directory for GENOM-*_SampleSheet.csv files
                      (default: $BASE_DIR)
  --force             Reprocess all matching SampleSheets, even completed ones;
                      recalculate QC summaries.
  --jobs N            Run up to N SampleSheets in parallel (default: 1).
  --dry-run           Preview selected SampleSheets without writing or running QC.
  -h, --help          Show this help.
USAGE
}
while (($#)); do
    case "$1" in
        --folder) if (($# < 2)); then echo 'ERROR: --folder requires a directory' >&2; exit 2; fi
                  SEARCH_DIR="$2"; shift 2 ;;
        --force) FORCE=1; shift ;;
        --dry-run) DRY_RUN=1; shift ;;
        --jobs) if (($# < 2)) || [[ ! "$2" =~ ^[1-9][0-9]*$ ]]; then echo "ERROR: --jobs requires a positive integer" >&2; exit 2; fi
                JOBS="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "ERROR: Unknown argument: $1" >&2; usage >&2; exit 2 ;;
    esac
done
SEARCH_DIR="${SEARCH_DIR:-$BASE_DIR}"
if [[ ! -d "$SEARCH_DIR" ]]; then
    echo "ERROR: Directory does not exist: $SEARCH_DIR" >&2
    exit 1
fi
SEARCH_DIR=$(cd -- "$SEARCH_DIR" && pwd -P) || exit 1

# Preview selection before creating logs, acquiring locks, or running QC.
if ((DRY_RUN)); then
    mapfile -d '' -t sheets < <(find "$SEARCH_DIR" -maxdepth 4 -type f \
        -name 'GENOM-*_SampleSheet.csv' -print0 | sort -z)
    selected=()
    for samplesheet in "${sheets[@]}"; do
        marker_file="$(dirname "$samplesheet")/$MARKER_NAME"
        if ((FORCE)) || [[ ! -e "$marker_file" ]]; then
            selected+=("$samplesheet")
        fi
    done
    printf 'DRY RUN: folder=%s force=%s jobs=%s\n' "$SEARCH_DIR" "$FORCE" "$JOBS"
    printf 'Found %s SampleSheet(s); selected %s for processing.\n' "${#sheets[@]}" "${#selected[@]}"
    for samplesheet in "${selected[@]}"; do
        printf 'WOULD RUN: %s\n' "$samplesheet"
    done
    printf 'No QC executed; no files, markers, or logs changed.\n'
    exit 0
fi

export PATH="/fast/miniforge3/bin:$PATH"
# Prevent overlapping cron/manual batch runs.
LOCK_FILE="${GENOM_LOCK_FILE:-/tmp/automatic-genom-QC.lock}"
exec 9>"$LOCK_FILE"
if ! flock -n 9; then
    echo 'ERROR: Another automatic-genom-QC batch is already running.' >&2
    exit 1
fi

LOG_DIR="$BASE_DIR/logfiles"
mkdir -p -- "$LOG_DIR" || exit 1
FILEDATE=$(date +%Y-%m-%d_%H-%M-%S)
LOGFILE="$LOG_DIR/automatic-genom-QC.$FILEDATE.$$.log"
ARCHIVE_FILE="$LOG_DIR/$(date +%Y.%m.%d-%H.%M.%S)_filelist_genome-QC.$$.txt"
logprint() {
    printf '%s: %s\n' "$(date +'%Y-%m-%d_%H:%M:%S')" "$*" | tee -a "$LOGFILE"
}

if [[ ! -f "$QC_SCRIPT" ]]; then
    logprint "ERROR: QC script not found: $QC_SCRIPT"
    exit 1
fi

# Collect the list first; do not use a shared temporary filename.
mapfile -d '' -t sheets < <(find "$SEARCH_DIR" -maxdepth 4 -type f \
    -name 'GENOM-*_SampleSheet.csv' -print0 | sort -z)
selected=()
for samplesheet in "${sheets[@]}"; do
    marker_file="$(dirname "$samplesheet")/$MARKER_NAME"
    if ((FORCE)) || [[ ! -e "$marker_file" ]]; then
        selected+=("$samplesheet")
    fi
done

if ((${#selected[@]} == 0)); then
    logprint "No SampleSheets require processing in $SEARCH_DIR (force=$FORCE)."
    exit 0
fi
printf '%s\n' "${selected[@]}" > "$ARCHIVE_FILE"
logprint "Selected ${#selected[@]} SampleSheet(s) from $SEARCH_DIR (force=$FORCE)."
# Each worker writes to a separate log, avoiding concurrent writes to the main log.
# Wait in submission order, keeping at most JOBS workers active.
run_one() {
    local samplesheet="$1" index="$2" marker_file marker_tmp status
    local worker_log="$LOG_DIR/automatic-genom-QC.$FILEDATE.$$.$index.log"
    marker_file="$(dirname "$samplesheet")/$MARKER_NAME"
    printf 'Starting QC: %s\n' "$samplesheet" > "$worker_log"
    if ((FORCE)); then
        python3 "$QC_SCRIPT" --force "$samplesheet" >> "$worker_log" 2>&1
        status=$?
    else
        python3 "$QC_SCRIPT" "$samplesheet" >> "$worker_log" 2>&1
        status=$?
    fi
    if ((status != 0)); then
        printf 'ERROR: QC failed (exit %s): %s\n' "$status" "$samplesheet" >> "$worker_log"
        return "$status"
    fi
    marker_tmp="${marker_file}.tmp.$$.$index"
    if { printf 'Completed: %s\n' "$(date +'%Y-%m-%d %H:%M:%S')"
         printf 'SampleSheet: %s\n' "$samplesheet"
         printf 'QC script: %s\n' "$QC_SCRIPT"
         printf 'Force: %s\n' "$FORCE"; } > "$marker_tmp" && mv -f -- "$marker_tmp" "$marker_file"; then
        printf 'QC completed: %s\n' "$samplesheet" >> "$worker_log"
    else
        rm -f -- "$marker_tmp"
        printf 'ERROR: Could not write completion marker: %s\n' "$marker_file" >> "$worker_log"
        return 1
    fi
}

logprint "Parallel jobs: $JOBS"
pids=()
failures=0
index=0
for samplesheet in "${selected[@]}"; do
    run_one "$samplesheet" "$index" &
    pids+=("$!")
    ((index+=1))
    if ((${#pids[@]} >= JOBS)); then
        if ! wait "${pids[0]}"; then ((failures+=1)); fi
        pids=("${pids[@]:1}")
    fi
done
for pid in "${pids[@]}"; do
    if ! wait "$pid"; then ((failures+=1)); fi
done
logprint "Finished. Selected: ${#selected[@]}; failed: $failures. Worker logs: $LOG_DIR/automatic-genom-QC.$FILEDATE.$$.N.log"
((failures == 0))

