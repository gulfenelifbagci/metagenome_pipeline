#!/bin/bash
# gtdbtk_db_extract.slurm - one-time GTDB-Tk R232 database setup, part 2
#   Part 1 (login node, before this job):
#     cd $DB_DIR/gtdbtk && nohup wget -c <GTDB R232 data URL> &   (~100 GB gtdbtk_r232_data.tar.gz)
#   This job: md5 check -> unpack -> store GTDBTK_DATA_PATH in gtdbtk_env -> check_install
# Submit:  bash submit.sh config/pigeon.config scripts/03_assembly_based/gtdbtk_db_extract.slurm

set -euo pipefail
source "$1"
source "$CONDA_BASE/etc/profile.d/conda.sh"

DB=$DB_DIR/gtdbtk
TGZ=$DB/gtdbtk_r232_data.tar.gz
echo "25a59e0352b1fd150c589f56559767d4  $TGZ" | md5sum -c -
tar -xzf "$TGZ" -C "$DB"

DATA=$(dirname "$(find "$DB" -maxdepth 3 -type d -name taxonomy | head -1)")
echo "GTDB-Tk data folder: $DATA"
conda env config vars set -n gtdbtk_env GTDBTK_DATA_PATH="$DATA"
set +u; conda activate gtdbtk_env; set -u
echo "GTDBTK_DATA_PATH = $GTDBTK_DATA_PATH"
gtdbtk check_install
rm "$TGZ"                         # only reached if everything above worked
echo "Done: GTDB-Tk database ready"
