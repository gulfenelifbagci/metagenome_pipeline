#!/bin/bash
# preprocess_array.slurm - one sample per array task:
#   1. trimming      TRIMMER in config: fastp (auto adapters, poly-G) or trimmomatic (adapter file)
#   2. host removal  minimap2 -ax sr vs HOST_INDEX; keep pairs where BOTH reads are unmapped
#   3. read counts   -> $PREP_DIR/stats/<S>_read_counts.tsv
# Output used by all later steps: $PREP_DIR/dehosted_reads/<S>_R1.dehost.fq.gz, _R2...
# Submit:  bash submit.sh config/pigeon.config scripts/01_preprocessing/preprocess_array.slurm

set -euo pipefail
source "$1"                                            # project config, passed by submit.sh
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate preprocessing                           # fastp + trimmomatic + minimap2 + samtools

TRIM=$PREP_DIR/trimmed
REPORTS=$PREP_DIR/${TRIMMER}_reports                   # fastp_reports or trimmomatic_reports
DEHOST=$PREP_DIR/dehosted_reads
STATS=$PREP_DIR/stats
mkdir -p "$TRIM" "$REPORTS" "$DEHOST" "$STATS"
T=$SLURM_CPUS_PER_TASK

# Which sample is this task? (line number in the sample sheet = array task number)
read -r S R1 R2 < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_SHEET")
echo "Task $SLURM_ARRAY_TASK_ID -> $S | trimmer: $TRIMMER | node: $(hostname) | cores: $T"

OUT1=$TRIM/${S}_R1.trimmed.fq.gz
OUT2=$TRIM/${S}_R2.trimmed.fq.gz
rm -f "$TRIM/${S}"_R[12].*.fq.gz                        # leftovers of an interrupted run

# ---- 1) Trimming ---------------------------------------------------------------
case "$TRIMMER" in
  fastp)
    fastp --version 2>&1
    fastp \
      -i "$RAW_DIR/$R1" -I "$RAW_DIR/$R2" -o "$OUT1" -O "$OUT2" \
      --detect_adapter_for_pe \
      --trim_poly_g \
      --cut_right --cut_window_size 4 --cut_mean_quality 20 \
      --length_required 50 \
      --thread 16 \
      --json "$REPORTS/${S}.fastp.json" --html "$REPORTS/${S}.fastp.html" --report_title "$S"
    # raw and trimmed PAIRS from fastp's json report (it counts reads, so /2)
    read -r RAWP TRIMP < <(python3 -c '
import json, sys
j = json.load(open(sys.argv[1]))["summary"]
print(j["before_filtering"]["total_reads"] // 2, j["after_filtering"]["total_reads"] // 2)
' "$REPORTS/${S}.fastp.json")
    ;;
  trimmomatic)
    ADAPTER_FILE=$CONDA_PREFIX/share/trimmomatic/adapters/$ADAPTERS
    test -f "$ADAPTER_FILE" || { echo "Adapter file not found: $ADAPTER_FILE"; exit 1; }
    trimmomatic -version
    export _JAVA_OPTIONS="-Xmx32g"                     # Java heap; default was too small
    trimmomatic PE -threads 16 -summary "$REPORTS/${S}.summary.txt" \
      "$RAW_DIR/$R1" "$RAW_DIR/$R2" \
      "$OUT1" "$TRIM/${S}_R1.unpaired.fq.gz" \
      "$OUT2" "$TRIM/${S}_R2.unpaired.fq.gz" \
      ILLUMINACLIP:"$ADAPTER_FILE":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
    RAWP=$(awk -F': ' '/^Input Read Pairs/     {print $2}' "$REPORTS/${S}.summary.txt")
    TRIMP=$(awk -F': ' '/^Both Surviving Reads/ {print $2}' "$REPORTS/${S}.summary.txt")
    ;;
  *)
    echo "Unknown TRIMMER '$TRIMMER' in config (use fastp or trimmomatic)"; exit 1 ;;
esac

# ---- 2) Host removal -----------------------------------------------------------
# -f 12 = read AND mate unmapped; -F 256 = no secondary alignments
# -n = no /1 /2 added to names; -c 6 = gzip level; singletons/other reads discarded
minimap2 -ax sr -t "$T" "$HOST_INDEX" "$OUT1" "$OUT2" \
  | samtools fastq -@ 4 -f 12 -F 256 -n -c 6 \
      -1 "$DEHOST/${S}_R1.dehost.fq.gz" -2 "$DEHOST/${S}_R2.dehost.fq.gz" \
      -0 /dev/null -s /dev/null -

# ---- 3) Read counts (pairs) ----------------------------------------------------
CLEAN=$(( $(zcat "$DEHOST/${S}_R1.dehost.fq.gz" | wc -l) / 4 ))
HOSTPCT=$(awk -v t="$TRIMP" -v c="$CLEAN" 'BEGIN {printf "%.2f", (t-c)/t*100}')
printf "sample\traw_pairs\ttrimmed_pairs\tnonhost_pairs\thost_pct\n%s\t%s\t%s\t%s\t%s\n" \
    "$S" "$RAWP" "$TRIMP" "$CLEAN" "$HOSTPCT" > "$STATS/${S}_read_counts.tsv"
cat "$STATS/${S}_read_counts.tsv"
echo "Done: $S"
