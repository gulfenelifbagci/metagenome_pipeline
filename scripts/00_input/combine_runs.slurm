#!/bin/bash
# combine_runs.slurm - for PUBLIC ENA data split into several runs per sample
#   1. MD5-checks every downloaded run against the ENA file report
#   2. joins all runs of each sample into one _1 and one _2 file
#   3. counts reads to confirm _1 and _2 still match
#   4. writes the sample sheet (sample R1 R2) used by every later step
#   Never overwrites a combined file that already exists (delete it first to redo).
#   (Data from a sequencing provider -> use md5_check.slurm instead.)
# Submit:  bash submit.sh config/human_PRJEB19090.config scripts/00_input/combine_runs.slurm

set -euo pipefail
source "$1"                                   # project config, passed by submit.sh
mkdir -p "$RAW_DIR"

# ---- 1. MD5 check ------------------------------------------------------------
# ENA table: col 3 = ftp links, col 4 = md5s, both ";"-separated (R1;R2)
cd "$RUNS_DIR"
tail -n +2 "$ENA_TABLE" | awk -F'\t' '{
  n = split($3, url, ";"); split($4, md5, ";")
  for (i = 1; i <= n; i++) { f = url[i]; sub(/.*\//, "", f); print md5[i] "  " f }
}' > md5_expected.txt
echo "== MD5 check (every line should end with OK) =="
md5sum -c md5_expected.txt

# ---- 2. Combine runs per sample ------------------------------------------------
SUBJECTS=$(tail -n +2 "$ENA_TABLE" | cut -f2 | sort -uV)      # unique sample aliases
echo "== Samples: $(echo "$SUBJECTS" | wc -l) =="

for S in $SUBJECTS; do
  if [ -s "$RAW_DIR/${S}_1.fastq.gz" ] && [ -s "$RAW_DIR/${S}_2.fastq.gz" ]; then
    echo "$S already combined - skipped"
    continue
  fi
  # all runs of this sample, SORTED, so _1 and _2 are joined in the same order
  RUNLIST=$(awk -F'\t' -v s="$S" '$2 == s {print $1}' "$ENA_TABLE" | sort)
  echo "$S <- $(echo $RUNLIST)"
  cat $(for r in $RUNLIST; do echo "$RUNS_DIR/${r}_1.fastq.gz"; done) > "$RAW_DIR/${S}_1.fastq.gz"
  cat $(for r in $RUNLIST; do echo "$RUNS_DIR/${r}_2.fastq.gz"; done) > "$RAW_DIR/${S}_2.fastq.gz"
done

# ---- 3. Read counts (FASTQ = 4 lines per read; _1 and _2 must be equal) -------
echo "== Read counts: sample  R1  R2 =="
for S in $SUBJECTS; do
  R1=$(( $(zcat "$RAW_DIR/${S}_1.fastq.gz" | wc -l) / 4 ))
  R2=$(( $(zcat "$RAW_DIR/${S}_2.fastq.gz" | wc -l) / 4 ))
  echo "$S  $R1  $R2"
done

# ---- 4. Sample sheet -----------------------------------------------------------
if [ -s "$SAMPLE_SHEET" ]; then
  echo "Sample sheet exists, not overwritten: $SAMPLE_SHEET"
else
  for S in $SUBJECTS; do echo "$S ${S}_1.fastq.gz ${S}_2.fastq.gz"; done > "$SAMPLE_SHEET"
  echo "Sample sheet written: $SAMPLE_SHEET"
fi
echo "Finished."
