#!/bin/bash
# multiqc.slurm - combine the FastQC reports into one HTML page per stage
#   $PREP_DIR/qc/<stage>/  ->  $PREP_DIR/qc/multiqc_<stage>.html   (raw, trimmed, dehosted)
#   + fastp reports (TRIMMER=fastp)  ->  $PREP_DIR/qc/multiqc_fastp.html
# Run after fastqc_array.slurm has finished. Single job, light work:
# Submit:  bash submit.sh config/pigeon.config scripts/01_preprocessing/multiqc.slurm -c 4

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate preprocessing; set -u

QC=$PREP_DIR/qc
multiqc --version
for STAGE in raw trimmed dehosted; do
  if ls "$QC/$STAGE"/*_fastqc.zip >/dev/null 2>&1; then
    multiqc "$QC/$STAGE" -o "$QC" -n "multiqc_$STAGE" --force
  else
    echo "$STAGE: no FastQC reports, skipped"
  fi
done
if [ "$TRIMMER" = fastp ] && ls "$PREP_DIR/fastp_reports"/*.json >/dev/null 2>&1; then
  multiqc "$PREP_DIR/fastp_reports" -o "$QC" -n multiqc_fastp --force
fi

# one table with the read counts of all samples (from preprocess_array.slurm)
if ls "$PREP_DIR/stats"/*_read_counts.tsv >/dev/null 2>&1; then
  { head -1 "$(ls "$PREP_DIR/stats"/*_read_counts.tsv | head -1)"
    for f in "$PREP_DIR/stats"/*_read_counts.tsv; do sed -n 2p "$f"; done; } \
    > "$PREP_DIR/stats/read_counts_all.tsv"
  echo "Read counts: $PREP_DIR/stats/read_counts_all.tsv"
fi
ls -lh "$QC"/*.html
