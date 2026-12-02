#!/bin/bash
# binning_array.slurm - three binners on one sample's contigs, multi-sample coverage
#   4_metabat2/<S>/  MetaBAT2  (TNF + depth table)
#   5_maxbin2/<S>/   MaxBin2   (marker genes + one abundance file per sample)
#   6_concoct/<S>/   CONCOCT   (10 kb pieces + coverage from the BAMs)
# A binner that already finished (.done file) is skipped on a re-run.
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/binning_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
use_env()   { set +u; conda activate "$1"; set -u; }   # conda scripts trip over "set -u"
leave_env() { set +u; conda deactivate;    set -u; }

BIN=$BASE/assembly_based/results/binning
T=$SLURM_CPUS_PER_TASK
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
CONTIGS=$BIN/1_filtered_contigs/$S.contigs.ge2kb.fasta
DEPTH=$BIN/3_coverage/${S}_depth.txt
echo "Sample: $S  |  Node: $(hostname)  |  Cores: $T"

# ---- MetaBAT2 (-m 2000 as in the repo; no --unbinned, DAS Tool would read it as a bin) ----
MB=$BIN/4_metabat2/$S
if [ -f "$MB/.done" ]; then echo "MetaBAT2 already done"; else
  use_env binning_env
  rm -rf "$MB"; mkdir -p "$MB"
  metabat2 -i "$CONTIGS" -a "$DEPTH" -o "$MB/$S.metabat" -m 2000 -t "$T"
  touch "$MB/.done"; leave_env
fi
echo "MetaBAT2 bins: $(ls "$MB"/*.fa 2>/dev/null | wc -l)"

# ---- MaxBin2: one abundance file per sample (depth columns 4,6,8,...; 5,7,9,... = variances) ----
MX=$BIN/5_maxbin2/$S
if [ -f "$MX/.done" ]; then echo "MaxBin2 already done"; else
  use_env binning_env
  rm -rf "$MX"; mkdir -p "$MX/abund"
  NCOL=$(head -1 "$DEPTH" | awk -F'\t' '{print NF}')
  for ((c=4; c<=NCOL; c+=2)); do
    NAME=$(head -1 "$DEPTH" | cut -f$c | sed 's/\.sorted$//')
    tail -n +2 "$DEPTH" | cut -f1,$c > "$MX/abund/$NAME.txt"
  done
  ls "$MX"/abund/*.txt > "$MX/abund_list.txt"
  # very small samples may have too few marker genes -> no bins; not an error for the job
  run_MaxBin.pl -contig "$CONTIGS" -abund_list "$MX/abund_list.txt" -out "$MX/$S.maxbin" -thread "$T" \
    || echo "WARNING: MaxBin2 produced no bins for $S"
  touch "$MX/.done"; leave_env
fi
echo "MaxBin2 bins: $(ls "$MX"/*.fasta 2>/dev/null | wc -l)"

# ---- CONCOCT ----
CC=$BIN/6_concoct/$S
if [ -f "$CC/.done" ]; then echo "CONCOCT already done"; else
  use_env concoct_env
  rm -rf "$CC"; mkdir -p "$CC/bins"
  cut_up_fasta.py "$CONTIGS" -c 10000 -o 0 --merge_last -b "$CC/contigs_10K.bed" > "$CC/contigs_10K.fa"
  concoct_coverage_table.py "$CC/contigs_10K.bed" "$BIN/2_mapping/$S"/*.sorted.bam > "$CC/coverage_table.tsv"
  concoct --composition_file "$CC/contigs_10K.fa" --coverage_file "$CC/coverage_table.tsv" \
          -b "$CC/concoct_output/" -t "$T"
  merge_cutup_clustering.py "$CC/concoct_output/clustering_gt1000.csv" > "$CC/concoct_output/clustering_merged.csv"
  extract_fasta_bins.py "$CONTIGS" "$CC/concoct_output/clustering_merged.csv" --output_path "$CC/bins"
  touch "$CC/.done"; leave_env
fi
echo "CONCOCT bins: $(ls "$CC"/bins/*.fa 2>/dev/null | wc -l)"
echo "Done: $S"
