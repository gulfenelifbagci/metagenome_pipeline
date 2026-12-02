#!/bin/bash
# assembly_array.slurm - per-sample de novo assembly, one sample per array task
#   1. metaSPAdes  contigs from the sample's dehosted read pairs
#   2. metaQUAST   assembly statistics (contigs, N50, total length), reference-free
#   3. clean-up    delete metaSPAdes' large intermediate folders
#   output: $BASE/assembly_based/results/assemblies/<S>/contigs.fasta
#           $BASE/assembly_based/results/quast_reports/<S>/
# 4-hour limit on debug: if a sample hits TIMEOUT, just submit it again
# (e.g. --array=3). metaSPAdes continues from its last checkpoint (--restart-from last).
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/assembly_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate assembly_env; set -u           # SPAdes 4.3.0, QUAST 5.3.0

IN=$PREP_DIR/dehosted_reads
ASM=$BASE/assembly_based/results/assemblies
QC=$BASE/assembly_based/results/quast_reports
T=$SLURM_CPUS_PER_TASK
mkdir -p "$ASM" "$QC"
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
echo "Sample: $S  |  Node: $(hostname)  |  Cores: $T"

# ---- 1. metaSPAdes (-m 100 = memory limit in GB) ----
if [ -s "$ASM/$S/contigs.fasta" ]; then
  echo "contigs.fasta already exists for $S, skipping metaSPAdes"
elif [ -s "$ASM/$S/params.txt" ]; then
  echo "Unfinished run found -> continuing from the last checkpoint"
  metaspades.py --restart-from last -o "$ASM/$S" -t "$T" -m 100
else
  rm -rf "$ASM/$S"
  metaspades.py -1 "$IN/${S}_R1.dehost.fq.gz" -2 "$IN/${S}_R2.dehost.fq.gz" \
    -o "$ASM/$S" -t "$T" -m 100
fi

# ---- 2. metaQUAST: -m 500 = count contigs >= 500 bp; --max-ref-number 0 = no reference download
metaquast.py "$ASM/$S/contigs.fasta" -o "$QC/$S" -m 500 --threads "$T" --max-ref-number 0

# ---- 3. Clean-up (K21/K33/K55, tmp, corrected = many GB of working files) ----
rm -rf "$ASM/$S"/K* "$ASM/$S/tmp" "$ASM/$S/corrected"
echo "Done: $S"
