#!/bin/bash
# host_index.slurm - build the minimap2 index of the host genome (run once per host)
#   input : $HOST_FASTA  (plain or gzipped FASTA, e.g. downloaded from NCBI)
#   output: $HOST_INDEX  (.mmi), built with -x sr = the same preset used for mapping
#   Never overwrites an existing index (delete it by hand first if you really want to rebuild).
# Submit:  bash submit.sh config/pigeon.config scripts/01_preprocessing/host_index.slurm -c 8

set -euo pipefail
source "$1"                                    # project config, passed by submit.sh
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate preprocessing                   # has minimap2

if [ -s "$HOST_INDEX" ]; then
  echo "Index already exists, nothing done:"
  ls -lh "$HOST_INDEX"
  exit 0
fi
test -s "$HOST_FASTA" || { echo "Host FASTA not found: $HOST_FASTA"; exit 1; }
mkdir -p "$(dirname "$HOST_INDEX")"

minimap2 --version
minimap2 -x sr -t "$SLURM_CPUS_PER_TASK" -d "$HOST_INDEX.tmp" "$HOST_FASTA"
mv "$HOST_INDEX.tmp" "$HOST_INDEX"             # only a finished index gets the real name

ls -lh "$HOST_INDEX"
echo "Index done."
