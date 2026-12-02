#!/bin/bash
# amrfinder_run.slurm - MAG-level ARGs: Prodigal + AMRFinderPlus for all HQ + MQ MAGs (single job)
#   input : binning/9_MAGs_filtered/{HQ,MQ}/*.fa, 10_gtdbtk summary (for --organism)
#   output: binning/11_prodigal/<MAG>.faa/.gff, binning/12_amrfinder/<MAG>.tsv + all_amrfinder.tsv
# A MAG whose output exists is skipped, so the job can simply be resubmitted.
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/amrfinder_run.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate amrfinder_env; set -u

BIN=$BASE/assembly_based/results/binning
MAGS=$BIN/9_MAGs_filtered
GTDB=$BIN/10_gtdbtk/gtdbtk.bac120.summary.tsv
PROD=$BIN/11_prodigal
AMR=$BIN/12_amrfinder
DB=$DB_DIR/amrfinderplus/latest
T=$SLURM_CPUS_PER_TASK
mkdir -p "$PROD" "$AMR"
amrfinder --database "$DB" --database_version

for TIER in HQ MQ; do
  for f in "$MAGS/$TIER"/*.fa; do
    [ -e "$f" ] || continue
    M=$(basename "$f" .fa)
    if [ -s "$AMR/$M.tsv" ]; then echo "skip $M (done)"; continue; fi

    # 1. Prodigal -p single (one genome; trains on this MAG); remove the stop "*"
    prodigal -i "$f" -a "$PROD/$M.faa.tmp" -f gff -o "$PROD/$M.gff" -p single -q
    sed 's/\*$//' "$PROD/$M.faa.tmp" > "$PROD/$M.faa"; rm "$PROD/$M.faa.tmp"

    # 2. --organism only for species with known resistance point mutations
    TAX=$(awk -F'\t' -v m="$M" '$1==m {print $2}' "$GTDB")
    ORG=""
    case "$TAX" in
      *"s__Escherichia coli"*)              ORG=Escherichia ;;
      *"g__Salmonella;"*)                   ORG=Salmonella ;;
      *"s__Klebsiella pneumoniae"*)         ORG=Klebsiella_pneumoniae ;;
      *"s__Enterococcus faecalis"*)         ORG=Enterococcus_faecalis ;;
      *"s__Enterococcus_B faecium"*|*"s__Enterococcus faecium"*) ORG=Enterococcus_faecium ;;
      *"s__Clostridioides difficile"*)      ORG=Clostridioides_difficile ;;
      *"g__Campylobacter"*)                 ORG=Campylobacter ;;
    esac
    ORGOPT=""; [ -n "$ORG" ] && ORGOPT="--organism $ORG"

    # 3. combined mode: proteins + DNA + gene positions
    amrfinder --database "$DB" -p "$PROD/$M.faa" -n "$f" -g "$PROD/$M.gff" --annotation_format prodigal \
              --plus $ORGOPT --name "$M" --threads "$T" -o "$AMR/$M.tsv.tmp"
    mv "$AMR/$M.tsv.tmp" "$AMR/$M.tsv"
    echo "$TIER  $M  ${ORG:-no organism}  hits: $(($(wc -l < "$AMR/$M.tsv") - 1))"
  done
done

# 4. all MAGs in one table, tier as first column
first=1
for TIER in HQ MQ; do
  for f in "$MAGS/$TIER"/*.fa; do
    [ -e "$f" ] || continue
    M=$(basename "$f" .fa)
    if [ $first = 1 ]; then head -1 "$AMR/$M.tsv" | sed 's/^/Tier\t/'; first=0; fi
    tail -n +2 "$AMR/$M.tsv" | sed "s/^/$TIER\t/"
  done
done > "$AMR/all_amrfinder.tsv"
echo "MAGs processed: $(ls "$AMR"/*.tsv | grep -vc all_amrfinder)"
echo "Done: AMRFinderPlus"
