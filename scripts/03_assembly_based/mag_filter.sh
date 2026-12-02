#!/bin/bash
# mag_filter.sh - choose MAGs from the CheckM2 results (LOGIN NODE, light work)
#   HQ : completeness >= 90 and contamination <= 5
#   MQ : completeness >= 50 and contamination < 10   (MIMAG medium quality)
#   output: binning/9_MAGs_filtered/{HQ,MQ}/<Sample>_<bin>.fa + MAG_list.tsv
# Run:  bash scripts/03_assembly_based/mag_filter.sh config/pigeon.config

set -euo pipefail
source "$1"

BIN=$BASE/assembly_based/results/binning
ALL=$BIN/8_checkm2/all_quality_report.tsv
OUT=$BIN/9_MAGs_filtered
[ -s "$ALL" ] || { echo "ERROR: missing $ALL (run checkm2_run first)"; exit 1; }

rm -rf "$OUT"                     # always rebuilt from the CheckM2 table
mkdir -p "$OUT/HQ" "$OUT/MQ"
LIST=$OUT/MAG_list.tsv
printf "MAG_ID\tTier\t%s\n" "$(head -1 "$ALL")" > "$LIST"

# columns: 1 Sample, 2 Name, 3 Completeness, 4 Contamination, 5.. rest
tail -n +2 "$ALL" | while IFS=$'\t' read -r S NAME COMP CONT REST; do
  TIER=$(awk -v c="$COMP" -v k="$CONT" 'BEGIN{ if (c>=90 && k<=5) print "HQ"; else if (c>=50 && k<10) print "MQ"; else print "low" }')
  [ "$TIER" = "low" ] && continue
  SRC=$BIN/7_dastool/$S/${S}_DASTool_bins/$NAME.fa
  [ -f "$SRC" ] || { echo "ERROR: bin file not found: $SRC"; exit 1; }
  ID=${S}_${NAME}                 # sample in front -> unique names across samples
  cp "$SRC" "$OUT/$TIER/$ID.fa"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$ID" "$TIER" "$S" "$NAME" "$COMP" "$CONT" "$REST" >> "$LIST"
done
echo "HQ MAGs: $(ls "$OUT"/HQ/*.fa 2>/dev/null | wc -l)"
echo "MQ MAGs: $(ls "$OUT"/MQ/*.fa 2>/dev/null | wc -l)"
echo "Done: MAG filtering"
