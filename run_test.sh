#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"

TEST_ROOT="/udvikling/users/qin/scripts/drift_QC_test/genom"

export GENOM_BASE_DIR="$TEST_ROOT/input"
export GENOM_SOURCE_ROOT="$TEST_ROOT/dragen"
export GENOM_DESTINATION_ROOT="$TEST_ROOT/output"
export GENOM_LOCK_FILE="$TEST_ROOT/automatic-genom-QC.lock"

mkdir -p \
    "$GENOM_BASE_DIR" \
    "$GENOM_SOURCE_ROOT" \
    "$GENOM_DESTINATION_ROOT"

echo "Running genom QC development test"
echo "Input: $GENOM_BASE_DIR"
echo "Source: $GENOM_SOURCE_ROOT"
echo "Output: $GENOM_DESTINATION_ROOT"

bash "$SCRIPT_DIR/automatic-genom-QC.sh" \
    --folder "$GENOM_BASE_DIR" \
    "$@"
