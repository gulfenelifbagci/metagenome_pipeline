#!/bin/bash
# amrfinder_db_install.slurm - one-time AMRFinderPlus database -> $DB_DIR/amrfinderplus/latest
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/amrfinder_db_install.slurm -c 8

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate amrfinder_env; set -u         # AMRFinderPlus 4.2.7

DB=$DB_DIR/amrfinderplus
mkdir -p "$DB"
amrfinder --version
amrfinder_update --database "$DB"
ls -l "$DB"
amrfinder --database "$DB/latest" --database_version
echo "Done: AMRFinderPlus database ready"
