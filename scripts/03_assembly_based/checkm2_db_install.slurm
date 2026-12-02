#!/bin/bash
# checkm2_db_install.slurm - one-time CheckM2 database (v3, Zenodo 14897628) + test run
#   "checkm2 database --download" timed out (Zenodo slow), so wget with retries is used.
#   checkm2_env needs scikit-learn=1.6.1 (models were pickled with 1.6.1).
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/checkm2_db_install.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"
set +u; conda activate checkm2_env; set -u

DB=$DB_DIR/checkm2
mkdir -p "$DB"
URL=https://zenodo.org/api/records/14897628/files/checkm2_database.tar.gz/content
TGZ=$DB/checkm2_database.tar.gz
wget --tries=20 --timeout=120 --waitretry=30 --continue -O "$TGZ" "$URL"
echo "07c10655620843b517d0df0c160d911f  $TGZ" | md5sum -c -
tar -xzf "$TGZ" -C "$DB"
rm "$TGZ"

DMND=$(find "$DB" -name "*.dmnd" | head -1)
echo "Database file: $DMND"; ls -lh "$DMND"
checkm2 database --setdblocation "$DMND"
checkm2 testrun --database_path "$DMND" --threads "$SLURM_CPUS_PER_TASK"
echo "Done: CheckM2 database ready"
