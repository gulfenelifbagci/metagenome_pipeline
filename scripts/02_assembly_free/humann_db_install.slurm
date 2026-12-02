#!/bin/bash
# humann_db_install.slurm - one-time download of the HUMAnN 3.9 databases (shared by all projects)
#   ChocoPhlAn v201901_v31, UniRef90 v201901b (DIAMOND), utility mapping; config updated.
# Submit:  bash submit.sh config/pigeon.config scripts/02_assembly_free/humann_db_install.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate biobakery_env; set -u

DB=$DB_DIR/humann
mkdir -p "$DB"
echo "== ChocoPhlAn ==";      humann_databases --download chocophlan full "$DB" --update-config yes
echo "== UniRef90 ==";        humann_databases --download uniref uniref90_diamond "$DB" --update-config yes
echo "== Utility mapping =="; humann_databases --download utility_mapping full "$DB" --update-config yes
echo "== HUMAnN config ==";   humann_config --print
du -sh "$DB"/*
