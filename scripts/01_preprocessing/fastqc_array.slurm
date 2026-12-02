#!/bin/bash
# fastqc_array.slurm - read quality control, one sample per array task, at three stages:
#   raw       $RAW_DIR/<R1>,<R2> (from the sample sheet)        before trimming
#   trimmed   $PREP_DIR/trimmed/<S>_R1/R2.trimmed.fq.gz          after trimming
#   dehosted  $PREP_DIR/dehosted_reads/<S>_R1/R2.dehost.fq.gz    after host removal
# A stage whose files do not exist yet is skipped -> run once before preprocessing
# (raw only) and again afterwards (all three stages).
# output: $PREP_DIR/qc/<stage>/<file>_fastqc.html + .zip  -> then multiqc.slurm
# FastQC uses one thread per file, so ask for few cores:
# Submit:  bash submit.sh config/pigeon.config scripts/01_preprocessing/fastqc_array.slurm -c 8

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate preprocessing; set -u          # FastQC 0.13.0 + MultiQC 1.35

QC=$PREP_DIR/qc
read -r S RAW1 RAW2 < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_SHEET")
echo "Sample: $S  |  Node: $(hostname)"
fastqc --version

for STAGE in raw trimmed dehosted; do
  case $STAGE in
    raw)      R1=$RAW_DIR/$RAW1;                              R2=$RAW_DIR/$RAW2 ;;
    trimmed)  R1=$PREP_DIR/trimmed/${S}_R1.trimmed.fq.gz;     R2=$PREP_DIR/trimmed/${S}_R2.trimmed.fq.gz ;;
    dehosted) R1=$PREP_DIR/dehosted_reads/${S}_R1.dehost.fq.gz; R2=$PREP_DIR/dehosted_reads/${S}_R2.dehost.fq.gz ;;
  esac
  if [ -s "$R1" ] && [ -s "$R2" ]; then
    mkdir -p "$QC/$STAGE"
    fastqc -t 2 -q --outdir "$QC/$STAGE" "$R1" "$R2"    # -t 2 = R1 and R2 at the same time
    echo "$STAGE: done"
  else
    echo "$STAGE: files not found, skipped"
  fi
done
echo "Done: $S"
