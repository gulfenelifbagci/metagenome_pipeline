#!/bin/bash
#SBATCH --mem-per-cpu=3400
# gtdbtk_run.slurm - GTDB-Tk (R232) taxonomy of all HQ + MQ MAGs (single job)
#   output: binning/10_gtdbtk/gtdbtk.bac120.summary.tsv (+ gtdbtk.ar53.summary.tsv if archaea)
# MEMORY: pplacer needs ~150 GB. The --mem-per-cpu line above stays active (submit.sh does not
# set memory), so submit with -c 56: 56 x 3400 MB = ~190 GB, fits a debug node.
# (-c 64 would ask 217 GB and may not fit.)
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/gtdbtk_run.slurm -c 56

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate gtdbtk_env; set -u
echo "GTDBTK_DATA_PATH = $GTDBTK_DATA_PATH"

BIN=$BASE/assembly_based/results/binning
MAGS=$BIN/9_MAGs_filtered
OUT=$BIN/10_gtdbtk
T=$SLURM_CPUS_PER_TASK
mkdir -p "$OUT/tmp"

# batch file: path <tab> genome ID (file name without .fa)
for f in "$MAGS"/HQ/*.fa "$MAGS"/MQ/*.fa; do
  if [ -e "$f" ]; then printf "%s\t%s\n" "$f" "$(basename "$f" .fa)"; fi
done > "$OUT/batchfile.tsv"
echo "MAGs in batch file: $(wc -l < "$OUT/batchfile.tsv")"

gtdbtk classify_wf --batchfile "$OUT/batchfile.tsv" --out_dir "$OUT" \
       --cpus "$T" --pplacer_cpus 8 --tmpdir "$OUT/tmp"
rm -rf "$OUT/tmp"

for f in "$OUT/gtdbtk.bac120.summary.tsv" "$OUT/gtdbtk.ar53.summary.tsv"; do
  [ -s "$f" ] || continue
  echo "$(basename "$f"):"
  awk -F'\t' 'NR>1 { n++; if ($2 ~ /;s__$/) novel++; else named++ }
              END  { printf "  MAGs: %d | species named: %d | no species match: %d\n", n, named, novel }' "$f"
done
echo "Done: GTDB-Tk"
