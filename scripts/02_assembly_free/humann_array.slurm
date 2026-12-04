#!/bin/bash
# humann_array.slurm - HUMAnN 3.9 functional profile, one sample per array task
#   input : dehosted reads (R1+R2 joined; HUMAnN does not use pairing)
#           + the sample's MetaPhlAn profile (skips HUMAnN's own taxonomic step)
#   output: $BASE/assembly_free/results/humann/<S>/<S>_genefamilies.tsv, _pathabundance.tsv, _pathcoverage.tsv
#
# 4-hour limit on debug: the job can simply be SUBMITTED AGAIN for the samples that hit
# TIMEOUT. --resume skips the steps HUMAnN already finished. This only works WITHOUT
# --remove-temp-output: then HUMAnN keeps its work in <S>/<S>_humann_temp (fixed name),
# which the next run finds. (With --remove-temp-output it makes a new random-named
# folder every run, and every resubmission starts from zero; tested 2026-12-03.)
# A step that was cut off (often DIAMOND) restarts from the beginning, so more cores
# (CORES=64) is the main way to fit into 4 h. The temp folder is deleted by this script
# once the sample has finished.
#   rerun only samples 4 and 6:  bash submit.sh CONFIG scripts/02_assembly_free/humann_array.slurm --array=4,6
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/humann_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u

IN=$PREP_DIR/dehosted_reads
MPA=$BASE/assembly_free/results/metaphlan
OUT=$BASE/assembly_free/results/humann
mkdir -p "$OUT/joined_reads"
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
echo "Sample: $S  |  Node: $(hostname)  |  Cores: $SLURM_CPUS_PER_TASK  |  memory-use: $HUMANN_MEMORY"
mkdir -p "$OUT/$S"
diamond --version; which glpsol      # stop early if a helper program is missing

if [ -s "$OUT/$S/${S}_pathabundance.tsv" ]; then
  echo "Already finished: $S"; exit 0
fi

# 1. join R1 + R2 (kept until the sample is finished, so a resubmitted job can reuse it)
JOINED=$OUT/joined_reads/${S}.fq.gz
if [ ! -s "$JOINED" ]; then
  cat "$IN/${S}_R1.dehost.fq.gz" "$IN/${S}_R2.dehost.fq.gz" > "$JOINED.tmp"
  mv "$JOINED.tmp" "$JOINED"
fi

if [ -d "$OUT/$S/${S}_humann_temp" ]; then
  echo "Temp folder found -> resuming finished steps"
else
  echo "No temp folder yet -> starting from scratch"
fi

# 2. HUMAnN; --resume continues from the temp folder of an earlier, unfinished run
humann --input "$JOINED" \
  --output "$OUT/$S" \
  --output-basename "$S" \
  --taxonomic-profile "$MPA/${S}_profile.txt" \
  --threads "$SLURM_CPUS_PER_TASK" \
  --memory-use "$HUMANN_MEMORY" \
  --resume \
  --o-log "$OUT/$S/${S}_humann.log"

# 3. finished: delete the temp folder (incl. random-named leftovers of older runs)
#    and the joined copy (the originals stay in dehosted_reads)
rm -rf "$OUT/$S/${S}_humann_temp" "$OUT/$S/${S}"_humann_temp_*
rm -f "$JOINED"
echo "Done: $S"
