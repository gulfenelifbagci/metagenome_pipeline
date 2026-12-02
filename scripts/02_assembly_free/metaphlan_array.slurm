#!/bin/bash
# metaphlan_array.slurm - MetaPhlAn 4 taxonomic profile, one sample per array task
#   input : $PREP_DIR/dehosted_reads/<S>_R1/R2.dehost.fq.gz
#   output: $BASE/assembly_free/results/metaphlan/<S>_profile.txt (+ <S>.bowtie2.bz2)
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/metaphlan_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u        # MetaPhlAn 4.1.1 + HUMAnN 3.9

IN=$PREP_DIR/dehosted_reads
OUT=$BASE/assembly_free/results/metaphlan
mkdir -p "$OUT"
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
echo "Sample: $S  |  Node: $(hostname)  |  Cores: $SLURM_CPUS_PER_TASK"

rm -f "$OUT/${S}.bowtie2.bz2"   # MetaPhlAn refuses to overwrite a leftover from a failed run

metaphlan "$IN/${S}_R1.dehost.fq.gz,$IN/${S}_R2.dehost.fq.gz" \
  --input_type fastq \
  --bowtie2db "$DB_DIR/metaphlan" --index "$METAPHLAN_INDEX" \
  --nproc "$SLURM_CPUS_PER_TASK" \
  --bowtie2out "$OUT/${S}.bowtie2.bz2" \
  --sample_id "$S" \
  -o "$OUT/${S}_profile.txt"
echo "Done: $S"
