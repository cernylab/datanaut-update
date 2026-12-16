#!/bin/bash
# Example deployment of the weekly update: the settings of run_datasets_update.sh for one
# machine. Copy it next to a checkout of this repository and adjust the paths:
#
#   BASE/run_weekly.sh      this file
#   BASE/scripts/           this repository
#   BASE/venv/              Python with gemmi and Biopython
#   BASE/dnatco/dnatco.sh   wrapper of the standalone DNATCO (see README.md)
#   BASE/ccd/components.cif.gz, BASE/boot/ (bootstrap inputs), BASE/store/, BASE/work/,
#   BASE/logs/, BASE/tmp/   (created as needed)
#
#   run_weekly.sh                     weekly run on the list of changed entries
#   run_weekly.sh --bootstrap [IDS]   first release (BOOT_* files; IDS changed since them)
#
# Example cron line (the list of changed entries is ready on Thursday morning):
#   0 14 * * 4  /path/to/BASE/run_weekly.sh
# If WAIT_FOR_PATTERN is set and a matching process (e.g. the DNATCO processing that
# writes the server files) is running, this waits for it (up to MAX_WAIT_H hours, then
# goes on: entries without a server file yet get the standalone DNATCO, i.e. no base pairs).
set -euo pipefail
D=$(cd "$(dirname "$0")" && pwd)

PDB=/path/to/pdb                          # PDB mirror: cif/ and validation_reports/
DNATCO_DB=/path/to/dnatco_db/RCSB_v5.0    # DNATCO server extended mmCIFs

export RELEASES_DIR=/path/to/www/releases # published dated releases + latest
export WORK_DIR=$D/work                   # releases are built here (not visible on the web)
export LOCK_FILE=$D/run.lock
export LOG_DIR=$D/logs                    # logs/<date>/ of each run (not published)
export STORE_DIR=$D/store
export CHANGED_IDS_FILE=/path/to/changed_ids.txt   # new and modified NA entries, one per line
export JOBS=16
export PY=$D/venv/bin/python3
export PY_BIO=$D/venv/bin/python3
export MODEL_CIF_TEMPLATES="$PDB/cif/{middle}/{pdb_id}.cif.gz"
export VALIDATION_XML_TEMPLATES="$PDB/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.xml.gz"
export VALIDATION_CIF_TEMPLATES="$PDB/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.cif.gz"
export SERVER_EXT_TEMPLATES="$DNATCO_DB/{prefix}/{middle}/{id8}_dnatco_extended.cif.gz,$DNATCO_DB/{prefix}/{middle}/{pdb_id}_dnatco_extended.cif.gz"
export DNATCO=$D/dnatco/dnatco.sh
export CCD_FILE=$D/ccd/components.cif.gz
export TMP_DIR=$D/tmp
export BOOT_JSONS=$D/boot/rcsb_NA_graphQL.json.gz
export BOOT_CLUSTERS="$D/boot/clusters_{type}.csv.gz"
export BOOT_METHODS=""                       # optional, see README.md
export BOOT_VALENCE_DIR=""                   # optional, see README.md
# summary reports of the PDB-wide lists in releases/<date>/report/ (needs Rscript)
export REPORT_SCRIPT=$D/scripts/report/make_reports.sh

MAX_WAIT_H=${MAX_WAIT_H:-12}
# extended regexp matched against full command lines (pgrep -f); empty = do not wait
WAIT_FOR_PATTERN=${WAIT_FOR_PATTERN-'(^|[ /])(RUN_)?update_v5\.0( |$)'}

mkdir -p "$D/logs" "$TMP_DIR"
LOG="$D/logs/run_weekly_$(date +%Y%m).log"
waited=0
while [ -n "$WAIT_FOR_PATTERN" ] && pgrep -f "$WAIT_FOR_PATTERN" > /dev/null; do
  if [ "$waited" -eq 0 ]; then
    echo "[$(date '+%F %T')] the DNATCO update is running, waiting for it to finish" >> "$LOG"
  fi
  if [ "$waited" -ge $((MAX_WAIT_H * 60)) ]; then
    echo "[$(date '+%F %T')] WARNING: the DNATCO update still runs after ${MAX_WAIT_H} h; going on" >> "$LOG"
    break
  fi
  sleep 60; waited=$((waited + 1))
done
if [ "$waited" -gt 0 ]; then
  echo "[$(date '+%F %T')] waited ${waited} min for the DNATCO update" >> "$LOG"
fi
exec "$D/scripts/run_datasets_update.sh" "$@" >> "$LOG" 2>&1
