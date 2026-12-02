#!/bin/bash
# mapping_array.slurm - MULTI-SAMPLE coverage for binning, one assembly per array task
#   3. keep contigs >= 2 kb
#   4. map the reads of ALL samples onto this sample's contigs (one BAM per sample)
#   5. depth table with one coverage column per sample (input for MetaBAT2 / MaxBin2)
# BAMs are kept: CONCOCT builds its own coverage table from them.
# A finished BAM (.bai exists) is skipped, so a resubmitted job continues where it stopped.
#   output: $BASE/assembly_based/results/binning/{1_filtered_contigs, 2_mapping/<S>, 3_coverage}
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/mapping_array.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate binning_env; set -u     # bowtie2, samtools, MetaBAT2 (jgi), libboost=1.85

READS=$PREP_DIR/dehosted_reads
ASM=$BASE/assembly_based/results/assemblies
BIN=$BASE/assembly_based/results/binning
FILT=$BIN/1_filtered_contigs; MAP=$BIN/2_mapping; COV=$BIN/3_coverage
T=$SLURM_CPUS_PER_TASK
mkdir -p "$FILT" "$MAP" "$COV"
S=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print $1}' "$SAMPLE_SHEET")
echo "Contigs of: $S  |  Node: $(hostname)  |  Cores: $T"

# ---- 3. Filter contigs >= 2000 bp ----
CONTIGS=$FILT/$S.contigs.ge2kb.fasta
awk 'BEGIN{RS=">"; ORS=""} NR>1 {
       n=split($0, L, "\n"); h=L[1]; s="";
       for (i=2; i<=n; i++) s = s L[i];
       if (length(s) >= 2000) { gsub(/ /, "_", h); print ">" h "\n" s "\n" }
     }' "$ASM/$S/contigs.fasta" > "$CONTIGS"
echo "Contigs >= 2 kb: $(grep -c '>' "$CONTIGS")"

# ---- 4a. Bowtie2 index of the filtered contigs ----
mkdir -p "$MAP/$S/index"
bowtie2-build --threads "$T" "$CONTIGS" "$MAP/$S/index/$S" > "$MAP/$S/index/build.log" 2>&1

# ---- 4b. Map every sample's reads onto these contigs ----
for R in $(awk '{print $1}' "$SAMPLE_SHEET"); do
  OUT=$MAP/$S/${S}__reads_${R}.sorted.bam
  if [ -s "$OUT.bai" ]; then echo "  $R already mapped, skipping"; continue; fi
  bowtie2 --sensitive --no-unal -p "$T" -x "$MAP/$S/index/$S" \
          -1 "$READS/${R}_R1.dehost.fq.gz" -2 "$READS/${R}_R2.dehost.fq.gz" \
          2> "$MAP/$S/${R}.bowtie2.log" \
    | samtools sort -@ 8 -m 2G -o "$OUT.tmp.bam" -
  mv "$OUT.tmp.bam" "$OUT"
  samtools index "$OUT"
  echo "  $R: $(grep 'overall alignment rate' "$MAP/$S/${R}.bowtie2.log")"
done

# ---- 5. Depth table ----
jgi_summarize_bam_contig_depths --outputDepth "$COV/${S}_depth.txt" "$MAP/$S"/*.sorted.bam
echo "Done: $S"
