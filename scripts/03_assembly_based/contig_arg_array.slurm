#!/bin/bash
# contig_arg_array.slurm - contig-level ARGs, one sample per array task
#   ALL metaSPAdes contigs (no length filter) -> Prodigal -p meta -> DIAMOND blastp vs CARD
#   (--id 70 --evalue 1e-5 --max-target-seqs 1, repo settings) -> hits labelled from aro_index.tsv
#   output: $BASE/assembly_based/results/contig_args/<S>/<S>.card_hits.tsv (+ proteins, genes, raw hits)
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/contig_arg_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate card_env; set -u

ASM=$BASE/assembly_based/results/assemblies
CARD=$DB_DIR/card
T=$SLURM_CPUS_PER_TASK
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
OUT=$BASE/assembly_based/results/contig_args/$S
mkdir -p "$OUT"
echo "Sample: $S  |  Node: $(hostname)  |  Contigs: $(grep -c '^>' "$ASM/$S/contigs.fasta")"

# ---- 1. Prodigal (one core; skipped if done) ----
if [ ! -s "$OUT/$S.proteins.faa" ]; then
  prodigal -i "$ASM/$S/contigs.fasta" -a "$OUT/$S.proteins.faa.tmp" -d "$OUT/$S.genes.fna" \
           -f gff -o "$OUT/$S.genes.gff" -p meta -q
  mv "$OUT/$S.proteins.faa.tmp" "$OUT/$S.proteins.faa"
fi
echo "Proteins: $(grep -c '^>' "$OUT/$S.proteins.faa")"

# ---- 2. DIAMOND vs CARD ----
diamond blastp -q "$OUT/$S.proteins.faa" -d "$CARD/CARD.dmnd" -o "$OUT/$S.blastp.tsv" \
        --threads "$T" --id 70 --evalue 1e-5 --max-target-seqs 1 --max-hsps 1 \
        --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore

# ---- 3. label hits (CARD name: gb|CAQ00120.1|ARO:3001022|TEM-156); coverage = % of CARD protein ----
awk -F'\t' -v OFS='\t' -v S="$S" '
  FNR==NR { if (FNR==1) { for(i=1;i<=NF;i++) h[$i]=i; next }
            fam[$1]=$(h["AMR Gene Family"]); drug[$1]=$(h["Drug Class"]); mech[$1]=$(h["Resistance Mechanism"]); next }
  FNR==1  { print "Sample","Protein","Contig","Gene","ARO","Identity","CARD_coverage","Evalue","Gene_family","Drug_class","Mechanism" }
  { split($2, p, "|"); contig=$1; sub(/_[0-9]+$/, "", contig)
    print S, $1, contig, p[4], p[3], $3, sprintf("%.1f", 100*$4/$6), $7, fam[p[3]], drug[p[3]], mech[p[3]] }
' "$CARD/aro_index.tsv" "$OUT/$S.blastp.tsv" > "$OUT/$S.card_hits.tsv"

awk -F'\t' 'NR>1 { n++; if ($7>=80) full++; g[$4]++ }
            END { k=0; for (x in g) k++; printf "ARG hits: %d | >=80%% of CARD gene: %d | different genes: %d\n", n, full, k }' "$OUT/$S.card_hits.tsv"
echo "Done: $S"
