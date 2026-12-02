#!/bin/bash
# assembly_free_merge.slurm - one table per result type, all samples together (input for R)
#   MetaPhlAn: merged_abundance_table.txt (all levels), merged_species_table.txt (species only)
#   HUMAnN   : genefamilies / pathabundance / pathcoverage joined, plus relative abundance
#              (relab) and the unstratified version (community totals, without species split)
# Run after metaphlan_array and humann_array are complete.
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/assembly_free_merge.slurm -c 4

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u

MPA=$BASE/assembly_free/results/metaphlan
HUM=$BASE/assembly_free/results/humann

# ---- MetaPhlAn ----
merge_metaphlan_tables.py "$MPA"/*_profile.txt > "$MPA/merged_abundance_table.txt"
# species rows only: contain "s__" but no strain level "t__" (+ keep the header line)
grep -E "clade_name|s__" "$MPA/merged_abundance_table.txt" | grep -v "t__" > "$MPA/merged_species_table.txt"
echo "MetaPhlAn species rows: $(($(wc -l < "$MPA/merged_species_table.txt") - 1))"

# ---- HUMAnN ----
for T in genefamilies pathabundance pathcoverage; do
  humann_join_tables -i "$HUM" -o "$HUM/$T.tsv" --file_name "$T" --search-subdirectories
done
humann_renorm_table -i "$HUM/pathabundance.tsv" -o "$HUM/pathabundance_relab.tsv" --units relab
humann_renorm_table -i "$HUM/genefamilies.tsv"  -o "$HUM/genefamilies_relab.tsv"  --units relab
humann_split_stratified_table -i "$HUM/pathabundance_relab.tsv" -o "$HUM"
humann_split_stratified_table -i "$HUM/genefamilies_relab.tsv"  -o "$HUM"
ls -lh "$MPA"/merged_*.txt "$HUM"/*.tsv
echo "Done: merged tables"
