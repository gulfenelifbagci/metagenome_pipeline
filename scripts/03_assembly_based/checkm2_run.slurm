#!/bin/bash
# checkm2_run.slurm - completeness + contamination of every DAS Tool bin (single job, loops samples)
#   output: binning/8_checkm2/<S>/quality_report.tsv
#           binning/8_checkm2/all_quality_report.tsv  (all samples, with a Sample column)
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/checkm2_run.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate checkm2_env; set -u

BIN=$BASE/assembly_based/results/binning
OUT=$BIN/8_checkm2
DB=$DB_DIR/checkm2/CheckM2_database/uniref100.KO.1.dmnd
T=$SLURM_CPUS_PER_TASK
SAMPLES=$(awk '{print $1}' "$SAMPLE_SHEET")
mkdir -p "$OUT"

# ---- 1. CheckM2 per sample ----
for S in $SAMPLES; do
  BINS=$BIN/7_dastool/$S/${S}_DASTool_bins
  if ! ls "$BINS"/*.fa >/dev/null 2>&1; then echo "$S: no DAS Tool bins, skipped"; continue; fi
  if [ -s "$OUT/$S/quality_report.tsv" ]; then echo "$S: already done, skipped"; continue; fi
  checkm2 predict -i "$BINS" -x fa -o "$OUT/$S" --database_path "$DB" --threads "$T" --force
  echo "$S: $(tail -n +2 "$OUT/$S/quality_report.tsv" | wc -l) bins checked"
done

# ---- 2. one combined table ----
ALL=$OUT/all_quality_report.tsv
: > "$ALL"
for S in $SAMPLES; do
  f=$OUT/$S/quality_report.tsv
  [ -s "$f" ] || continue
  [ -s "$ALL" ] || head -1 "$f" | sed 's/^/Sample\t/' > "$ALL"
  tail -n +2 "$f" | sed "s/^/$S\t/" >> "$ALL"
done

# ---- 3. overview (HQ: >=90/<=5, MQ: >=50/<10) ----
awk -F'\t' 'NR>1 { n[$1]++
    if ($3>=90 && $4<=5) hq[$1]++; else if ($3>=50 && $4<10) mq[$1]++; else lq[$1]++ }
  END { printf "%-8s %5s %4s %4s %4s\n", "Sample", "bins", "HQ", "MQ", "low"
        for (s in n) { printf "%-8s %5d %4d %4d %4d\n", s, n[s], hq[s], mq[s], lq[s]; T+=n[s]; H+=hq[s]; M+=mq[s]; L+=lq[s] }
        printf "%-8s %5d %4d %4d %4d\n", "TOTAL", T, H, M, L }' "$ALL"
echo "Done: CheckM2"
