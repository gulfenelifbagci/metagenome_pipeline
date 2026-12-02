#!/bin/bash
# submit.sh - submit any pipeline step for any project
#
# Usage:   bash submit.sh CONFIG SCRIPT [extra sbatch options]
# Examples:
#   bash submit.sh config/pigeon.config scripts/02_assembly_free/humann_array.slurm
#   bash submit.sh config/pigeon.config scripts/02_assembly_free/humann_array.slurm --array=4,6
#   DRY=1 bash submit.sh config/pigeon.config scripts/00_input/md5_check.slurm   # only show, don't submit

set -euo pipefail

if [ $# -lt 2 ]; then
    echo "Usage: bash submit.sh CONFIG SCRIPT [extra sbatch options]"
    exit 1
fi

CONFIG=$(realpath "$1")            # full path, so it still works after we cd
SCRIPT=$(realpath "$2")
shift 2                            # what is left in "$@" = extra sbatch options
source "$CONFIG"

# ---- which stage? -> which logs folder ----
case "$(basename "$(dirname "$SCRIPT")")" in
    00_input|01_preprocessing) STAGE=preprocessing ;;
    02_assembly_free)          STAGE=assembly_free ;;
    03_assembly_based)         STAGE=assembly_based ;;
    *) echo "Unknown script folder: $SCRIPT"; exit 1 ;;
esac
LOGS=$BASE/$STAGE/logs
mkdir -p "$LOGS"

# ---- per-sample (array) job or single job? decided by the file name ----
NAME=$(basename "$SCRIPT" .slurm)
ARRAY=()
if [[ $NAME == *_array ]]; then
    LOG="$LOGS/${NAME}_%A_%a"                          # one log per sample
    if [[ " $* " != *" --array"* ]]; then              # user gave no --array -> all samples
        N=$(grep -cv '^[[:space:]]*$' "$SAMPLE_SHEET")
        ARRAY=(--array=1-$N)
    fi
else
    LOG="$LOGS/${NAME}_%j"                             # single job
fi

CMD=(sbatch -J "$NAME" -p "$PARTITION" -N 1 -n 1 -c "$CORES" -t "$TIME"
     -o "$LOG.out" -e "$LOG.err"
     ${ARRAY[@]+"${ARRAY[@]}"} "$@" "$SCRIPT" "$CONFIG")

echo "Project: $PROJECT   Stage: $STAGE"
echo "Command: ${CMD[*]}"

cd "$BASE"                          # TRUBA only accepts sbatch from scratch
if [ "${DRY:-0}" = "1" ]; then
    echo "(DRY run - nothing submitted)"
else
    "${CMD[@]}"
fi
