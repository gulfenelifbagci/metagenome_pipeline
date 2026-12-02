#!/bin/bash
# metaphlan_db_install.slurm - one-time download of the MetaPhlAn database (shared by all projects)
#   MetaPhlAn 4.1.1 needs mpa_vJun23_CHOCOPhlAnSGB_202403 (a plain --install fetches a newer,
#   incompatible version). Runs as a job: unpacking on the login node gets killed.
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/metaphlan_db_install.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u

DB=$DB_DIR/metaphlan
mkdir -p "$DB"
metaphlan --install --index "$METAPHLAN_INDEX" --bowtie2db "$DB" --nproc "$SLURM_CPUS_PER_TASK"
echo "Finished. Contents:"; ls -lh "$DB"
