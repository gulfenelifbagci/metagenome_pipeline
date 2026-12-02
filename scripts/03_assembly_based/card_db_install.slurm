#!/bin/bash
# card_db_install.slurm - one-time CARD database as a DIAMOND index (contig-level ARG branch)
#   protein_fasta_protein_homolog_model.fasta = genes that give resistance by being present
#   (variant models need point mutations, which a DIAMOND search cannot judge)
#   aro_index.tsv = ARO number -> gene family, drug class, mechanism
# Positive control: AMRFinderPlus test proteins (known ARGs) must hit CARD.
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/card_db_install.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate card_env; set -u              # prodigal + diamond

DB=$DB_DIR/card
T=$SLURM_CPUS_PER_TASK
mkdir -p "$DB"; cd "$DB"

wget --tries=10 --timeout=120 -O card-data.tar.bz2 https://card.mcmaster.ca/latest/data
tar -xjf card-data.tar.bz2
rm card-data.tar.bz2
echo "CARD version: $(grep -o '"_version": *"[^"]*"' card.json | head -1)   downloaded: $(date +%F)"

diamond --version
diamond makedb --in protein_fasta_protein_homolog_model.fasta -d CARD --threads "$T"
echo "CARD proteins in index: $(grep -c '^>' protein_fasta_protein_homolog_model.fasta)"

TEST=$(dirname "$CONDA_BASE")/amrfinder_test/test_prot.fa
if [ -s "$TEST" ]; then
  diamond blastp -q "$TEST" -d CARD.dmnd -o test_hits.tsv --threads "$T" \
          --id 70 --evalue 1e-5 --max-target-seqs 1 --outfmt 6 qseqid sseqid pident evalue
  echo "Positive control: $(cut -f1 test_hits.tsv | sort -u | wc -l) of $(grep -c '^>' "$TEST") test proteins hit CARD"
  rm test_hits.tsv
else
  echo "Test file $TEST not found - positive control skipped"
fi
echo "Done: CARD database ready"
