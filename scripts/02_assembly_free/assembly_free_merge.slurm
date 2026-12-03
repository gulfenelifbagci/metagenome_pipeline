#!/bin/bash
# assembly_free_merge.slurm - one table per result type, all samples together (input for R)
#   MetaPhlAn -> results/metaphlan/merged_abundance_table.txt (all levels)
#                results/metaphlan/merged_species_table.txt   (species only, short s__ names)
#   HUMAnN    -> results/humann/merged/pathabundance.tsv, pathcoverage.tsv,
#                pathabundance_relab.tsv (+ _stratified / _unstratified)
# Same commands that produced the human tables used by 04_visualization/human_visualization.R.
# Safe to rerun: merged files are never read back in as samples.
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/assembly_free_merge.slurm -c 4

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u

MPA=$BASE/assembly_free/results/metaphlan
HUM=$BASE/assembly_free/results/humann
MERGED=$HUM/merged
mkdir -p "$MERGED"

# ---- MetaPhlAn ----
# *_profile.txt matches only per-sample profiles, never the merged_*.txt files
merge_metaphlan_tables.py "$MPA"/*_profile.txt > "$MPA/merged_abundance_table.txt"
# species rows = the last level is s__ (no | after it); names shortened to "s__Genus_species"
grep -E "^clade_name|s__[^|]*$" "$MPA/merged_abundance_table.txt" \
  | sed 's/^.*s__/s__/' > "$MPA/merged_species_table.txt"
echo "MetaPhlAn species rows: $(($(wc -l < "$MPA/merged_species_table.txt") - 1))"

# ---- HUMAnN ----
# "_pathabundance.tsv" is only in per-sample names (S13_pathabundance.tsv),
# not in merged/pathabundance*.tsv, so a rerun does not join old merged tables again
for T in pathabundance pathcoverage; do
  humann_join_tables -i "$HUM" -o "$MERGED/$T.tsv" --file_name "_$T.tsv" --search-subdirectories
done
humann_renorm_table -i "$MERGED/pathabundance.tsv" -o "$MERGED/pathabundance_relab.tsv" --units relab
humann_split_stratified_table -i "$MERGED/pathabundance_relab.tsv" -o "$MERGED"

echo "Samples in pathabundance table: $(($(head -1 "$MERGED/pathabundance.tsv" | tr '\t' '\n' | wc -l) - 1))"
ls -lh "$MPA"/merged_*.txt "$MERGED"/*.tsv
echo "Done: merged tables"
