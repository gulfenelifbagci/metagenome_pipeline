#!/bin/bash
# md5_check.slurm - check delivered fastq files against the sequencing company's MD5 files
#   For data from a sequencing provider: one <name>.md5 per <name>.fastq.gz in $RAW_DIR/md5/
#   (Public ENA downloads -> use combine_runs.slurm instead.)
#   Checks EVERY delivered fastq (also samples later excluded), because it checks the delivery.
# Submit:  bash submit.sh config/pigeon.config scripts/00_input/md5_check.slurm

set -euo pipefail
source "$1"                                   # project config, passed by submit.sh

OUT=$BASE/preprocessing/stats/md5_check_results.tsv
mkdir -p "$(dirname "$OUT")"
cd "$RAW_DIR"

# Check one fastq: compare our checksum with the company's
check_one() {
    f="$1"
    base="${f%.fastq.gz}"                                       # name without .fastq.gz
    expected=$(awk '{print $1}' "md5/${base}.md5" 2>/dev/null)  # company's checksum
    actual=$(md5sum "$f" | awk '{print $1}')                    # checksum of our copy
    if   [ -z "$expected" ];          then status="NO_MD5"
    elif [ "$expected" = "$actual" ]; then status="OK"
    else                                   status="FAILED"
    fi
    printf '%s\t%s\t%s\t%s\n' "$status" "$f" "$expected" "$actual"
}
export -f check_one

# 8 files at a time (disk speed is the limit, not CPU), sorted by file name
ls *.fastq.gz | xargs -P 8 -I{} bash -c 'check_one "$1"' _ {} | sort -k2 > "$OUT"

echo "Results: $OUT"
echo "Summary (count, status):"
cut -f1 "$OUT" | sort | uniq -c
