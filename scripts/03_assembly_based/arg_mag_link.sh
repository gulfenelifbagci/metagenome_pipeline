#!/bin/bash
# arg_mag_link.sh - link the two ARG branches (LOGIN NODE, light work)
#   For every contig-level CARD hit: is its contig part of an HQ/MQ MAG, and which species?
#   input : contig_args/<S>/<S>.card_hits.tsv (combined here into contig_args/all_card_hits.tsv)
#           binning/9_MAGs_filtered/{HQ,MQ}/*.fa, binning/mag_master_catalog.tsv
#   output: binning/contig2mag.tsv, contig_args/all_card_hits_linked.tsv
# Location of each hit:  in_MAG | unbinned_2kb (>= 2 kb, no HQ/MQ MAG) | short_contig (< 2 kb, never binned)
# Contig names repeat between samples (every assembly has a NODE_1) -> key = sample + contig.
# Run:  bash scripts/03_assembly_based/arg_mag_link.sh config/pigeon.config

set -euo pipefail
source "$1"

RES=$BASE/assembly_based/results
BIN=$RES/binning
MAGS=$BIN/9_MAGs_filtered
CAT=$BIN/mag_master_catalog.tsv
HITS=$RES/contig_args/all_card_hits.tsv
C2M=$BIN/contig2mag.tsv
OUT=$RES/contig_args/all_card_hits_linked.tsv


# ---- 0. all samples' CARD hits in one table (one header) ----
first=1
for S in $(awk '{print $1}' "$SAMPLE_SHEET"); do
  f=$RES/contig_args/$S/$S.card_hits.tsv
  [ -s "$f" ] || continue
  if [ $first = 1 ]; then head -1 "$f"; first=0; fi
  tail -n +2 "$f"
done > "$HITS"

for f in $CAT $HITS; do
  [ -s $f ] || { echo "ERROR: missing input $f"; exit 1; }
done

# ---- 1. Contig -> MAG table, from the MAG FASTA headers ----
for TIER in HQ MQ; do
  for f in $MAGS/$TIER/*.fa; do
    M=$(basename $f .fa)
    grep '^>' $f | sed 's/^>//; s/[[:space:]].*//' | awk -v m="$M" '{ print m "\t" $1 }'
  done
done > $C2M.tmp

# add sample, tier and taxonomy from the catalog (found by column name)
awk -F'\t' -v OFS='\t' '
  FNR==NR { if (FNR==1) { for (i=1;i<=NF;i++) h[$i]=i; next }
            m=$(h["MAG_ID"]); s[m]=$(h["Sample"]); t[m]=$(h["Tier"]); p[m]=$(h["Phylum"]); g[m]=$(h["Genus"]); sp[m]=$(h["Species"]); next }
  FNR==1  { print "Sample","Contig","MAG_ID","Tier","Phylum","Genus","Species" }
  { if (!($1 in s)) { print "ERROR: MAG " $1 " not in catalog" > "/dev/stderr"; exit 1 }
    print s[$1], $2, $1, t[$1], p[$1], g[$1], sp[$1] }
' $CAT $C2M.tmp > $C2M
rm $C2M.tmp
echo "Contigs in MAGs: $(($(wc -l < $C2M) - 1))"

# ---- 2. Add location, MAG and species to every CARD hit ----
awk -F'\t' -v OFS='\t' '
  FNR==NR { if (FNR>1) mag[$1 SUBSEP $2] = $3 OFS $4 OFS $6 OFS $7; next }
  FNR==1  { for (i=1;i<=NF;i++) h[$i]=i
            print $0, "Contig_length", "Location", "MAG_ID", "MAG_tier", "MAG_genus", "MAG_species"; next }
  { c=$(h["Contig"]); len=0
    if (match(c, /length_[0-9]+/)) len = substr(c, RSTART+7, RLENGTH-7) + 0     # NODE_5_length_8123_cov_... -> 8123
    k=$(h["Sample"]) SUBSEP c
    if (k in mag)        print $0, len, "in_MAG", mag[k]
    else if (len >= 2000) print $0, len, "unbinned_2kb", "-", "-", "-", "-"
    else                 print $0, len, "short_contig", "-", "-", "-", "-" }
' $C2M $HITS > $OUT

# ---- 3. Overview ----
# columns found by name: Sample, CARD_coverage, Location
awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  { s=$(h["Sample"]); loc=$(h["Location"]); whole=($(h["CARD_coverage"])>=80)
    if (!(s in seen)) { seen[s]=1; order[++ns]=s }
    n[s,loc]++; tot[s]++; all[loc]++; if (whole) { wall[loc]++; wtot++ }; N++ }
  END {
    printf "%-6s %6s %8s %14s %14s\n", "Sample", "hits", "in_MAG", "unbinned_2kb", "short_contig"
    for (i=1;i<=ns;i++) { s=order[i]
      printf "%-6s %6d %8d %14d %14d\n", s, tot[s], n[s,"in_MAG"], n[s,"unbinned_2kb"], n[s,"short_contig"] }
    printf "%-6s %6d %8d %14d %14d\n", "ALL", N, all["in_MAG"], all["unbinned_2kb"], all["short_contig"]
    printf "%-6s %6d %8d %14d %14d   (whole genes, CARD coverage >= 80%%)\n", "WHOLE", wtot, wall["in_MAG"], wall["unbinned_2kb"], wall["short_contig"] }
' $OUT

echo
echo "ARG hits in MAGs, by genus (number of hits):"
awk -F'\t' 'NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next } $(h["Location"])=="in_MAG" { print $(h["MAG_genus"]) }' $OUT |
  sort | uniq -c | sort -rn | head -15

echo
echo "Done: $OUT"
