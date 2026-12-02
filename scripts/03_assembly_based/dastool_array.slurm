#!/bin/bash
# dastool_array.slurm - DAS Tool picks the best bin per genome from MetaBAT2/MaxBin2/CONCOCT
#   output: binning/7_dastool/<S>/<S>_DASTool_bins/*.fa (+ summary)
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/dastool_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate dastool_env; set -u            # DAS Tool 1.1.7

BIN=$BASE/assembly_based/results/binning
T=$SLURM_CPUS_PER_TASK
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
CONTIGS=$BIN/1_filtered_contigs/$S.contigs.ge2kb.fasta
OUT=$BIN/7_dastool/$S
echo "Sample: $S  |  Node: $(hostname)  |  Cores: $T"
rm -rf "$OUT"; mkdir -p "$OUT"

# ---- 1. contig -> bin tables (MaxBin2 writes .fasta, the others .fa) ----
Fasta_to_Contig2Bin.sh -i "$BIN/4_metabat2/$S"     -e fa    > "$OUT/metabat2.contigs2bin.tsv"
Fasta_to_Contig2Bin.sh -i "$BIN/5_maxbin2/$S"      -e fasta > "$OUT/maxbin2.contigs2bin.tsv"
Fasta_to_Contig2Bin.sh -i "$BIN/6_concoct/$S/bins" -e fa    > "$OUT/concoct.contigs2bin.tsv"

# an empty table (binner found nothing) cannot be read by DAS Tool -> pass only non-empty ones
TABLES=""; LABELS=""
for tool in metabat2 maxbin2 concoct; do
  f=$OUT/$tool.contigs2bin.tsv
  if [ -s "$f" ]; then
    TABLES="$TABLES,$f"; LABELS="$LABELS,$tool"
    echo "  $tool: $(cut -f2 "$f" | sort -u | wc -l) bins"
  else
    echo "  $tool: no bins, left out"
  fi
done
TABLES=${TABLES#,}; LABELS=${LABELS#,}

# ---- 2. DAS Tool (repo settings). No bin above 0.5 = a result for tiny samples, not a crash ----
DAS_Tool -i "$TABLES" -l "$LABELS" -c "$CONTIGS" -o "$OUT/$S" \
         --threads "$T" --search_engine diamond --score_threshold 0.5 --write_bins \
  || echo "WARNING: DAS Tool kept no bins for $S"
echo "DAS Tool bins: $(ls "$OUT/${S}_DASTool_bins"/*.fa 2>/dev/null | wc -l)"
echo "Done: $S"
