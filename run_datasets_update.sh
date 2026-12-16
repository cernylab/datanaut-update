#!/bin/bash
# Weekly update of the data for the dataset evaluation (part A of the workflow).
#
#   run_datasets_update.sh [CHANGED_IDS]       weekly run (default: CHANGED_IDS_FILE below)
#   run_datasets_update.sh --bootstrap [IDS]   first release, built from the BOOT_* files (README.md); IDS:
#                                              entries new or changed since the BOOT_* snapshot
#                                              (their metadata and clusters are updated first)
#
# A weekly run whose list of changed IDs is identical to that of the latest release does
# nothing (the DNATCO processing has not produced a new list yet).
#
# A new release is built in RELEASES_DIR/<date>/ from the previous one (RELEASES_DIR/latest)
# and the PDB IDs changed since then (new and modified entries, one per line). Steps:
#   1. RCSB metadata of the changed entries; obsolete entries      update_metadata.py
#   2. sequence clusters (obsolete + changed removed, changed added) update_clusters.py
#   3. chain classification, per-entry NtC / base pairs / valence  update_entry_tables.py
#   4. UCQS of the changed entries and of those with a new, changed  validation_tracker.py,
#      or overdue validation report (+ UCQS_RESCORE_FILE), merged;    ucqs_scores.py, release_tables.py
#      validation_missing.txt
#   5. eligibility / problem-chain categories                       update_eligibility.py
#   6. PDB-wide NtC / pairs / valence tables, verified PDB lists     release_tables.py aggregate
#   7. checks; RELEASE file
#   8. optional (REPORT_SCRIPT): summary reports of the PDB-wide RNA/DNA/hybrid lists in
#      report/ of the release (report/make_reports.sh); a failure is only a warning
#   then RELEASES_DIR/latest -> the new release; only the newest KEEP_RELEASES dated
#   releases are kept (users' pipelines always take latest)
# The per-entry stores (NtC, pairs, valence, standalone DNATCO files) are kept in STORE_DIR
# and updated in place. Any failing step stops the run; latest is then left unchanged.
set -euo pipefail

# =============================================================================
# PARAMETERS  (each can also be set in the environment, e.g. JOBS=8 ./run_datasets_update.sh)
# =============================================================================
HERE=$(cd "$(dirname "$0")" && pwd)
param() { [ -n "${!1+x}" ] || printf -v "$1" '%s' "$2"; }     # default unless set in the environment
param RELEASES_DIR /path/to/out/releases   # dated releases + latest
# a release is built in WORK_DIR/<date>.tmp and moved to RELEASES_DIR when complete (same
# file system for an atomic move; outside a published RELEASES_DIR, so unfinished releases
# are not visible); the lock file likewise
param WORK_DIR "$RELEASES_DIR"
param LOCK_FILE "$RELEASES_DIR/.lock"
# logs of each run in LOG_DIR/<date>/ (not in the release, which may be published); kept
param LOG_DIR "$WORK_DIR/logs"
param STORE_DIR /path/to/out/store         # per-entry stores
# validation reports the UCQS were computed from, entries without a report (validation_tracker.py)
param VALIDATION_STATE "$STORE_DIR/validation_state.tsv.gz"
# entries still without a validation report this many days after release: UCQS from the penalty values
param NO_REPORT_DAYS 28
param CHANGED_IDS_FILE /path/to/changed_ids.txt                   # from the DNATCO processing
param JOBS 32
param PY python3                      # gemmi
param PY_BIO python3                     # Biopython >= 1.80
# data sources of the steps (placeholders {prefix} {middle} {pdb_id})
param MODEL_CIF_TEMPLATES '/path/to/pdb/cif/{middle}/{pdb_id}.cif.gz'
param VALIDATION_XML_TEMPLATES '/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.xml.gz'
param VALIDATION_CIF_TEMPLATES '/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.cif.gz'
param SERVER_EXT_TEMPLATES '/path/to/dnatco_db/RCSB_v5.0/{prefix}/{middle}/{pdb_id}_dnatco_extended.cif.gz'
param DNATCO /path/to/dnatco/dnatco.sh
param CCD_FILE /path/to/components.cif.gz
param TMP_DIR /path/to/tmp                                            # scratch for standalone DNATCO runs
param EXCLUDED_ENTRIES "$HERE/data/excluded_entries.txt"
# a release must not lose more than this fraction of lines in a table (sanity check)
param MAX_SHRINK 0.02
# dated releases kept (the newest ones, latest included; about 100 MB each); 0 = all
param KEEP_RELEASES 52
# step 8: script making the summary reports (report/make_reports.sh RELEASE_DIR OUT_DIR;
# needs Rscript); empty = no reports
param REPORT_SCRIPT ""
# entries whose UCQS is recomputed in the next run in addition to those of the tracker (one
# PDB ID per line; e.g. after a change of the scoring rules); renamed to <file>.done.<date>
# when that release is published
param UCQS_RESCORE_FILE "$STORE_DIR/ucqs_rescore.txt"
# bootstrap: the first release is built from these (see README.md, "Bootstrap"): the RCSB
# metadata JSON(s) and the cluster files (required); optionally an existing chain
# classification table and per-entry valence statistics, which seed the valence store
# (file times kept, so they are reused instead of running the standalone DNATCO for every
# entry); empty = none
param BOOT_JSONS /path/to/rcsb_NA_graphQL.json.gz
param BOOT_CLUSTERS '/path/to/clusters_{type}.csv.gz'
param BOOT_METHODS ""
param BOOT_VALENCE_DIR ""
# =============================================================================

ts() { date '+%F %T'; }
die() { echo "[$(ts)] ERROR: $*" >&2; exit 1; }

BOOT=0
[ "${1:-}" = "--bootstrap" ] && { BOOT=1; shift; }
if [ $BOOT = 1 ]; then CHANGED=${1:-}; else CHANGED=${1:-$CHANGED_IDS_FILE}; fi

mkdir -p "$RELEASES_DIR" "$STORE_DIR" "$WORK_DIR"
exec 9>"$LOCK_FILE"
flock -n 9 || die "another run is in progress ($LOCK_FILE)"

DATE=$(date +%F)
NEW="$RELEASES_DIR/$DATE"
PREV=""
[ -e "$RELEASES_DIR/latest" ] && PREV=$(readlink -f "$RELEASES_DIR/latest")
[ $BOOT = 0 ] && [ -z "$PREV" ] && die "no previous release (run with --bootstrap first)"
[ $BOOT = 0 ] && [ ! -s "$CHANGED" ] && die "no changed IDs in $CHANGED"
if [ $BOOT = 0 ] && cmp -s "$CHANGED" "$PREV/changed.txt"; then
  echo "[$(ts)] $CHANGED is the list of the latest release ($(basename "$PREV")); nothing to do"
  exit 0
fi
[ "$NEW" = "$PREV" ] && die "release $DATE already exists and is latest"
[ $BOOT = 1 ] && [ -n "$CHANGED" ] && [ ! -s "$CHANGED" ] && die "no IDs in $CHANGED"
W="$WORK_DIR/$DATE.tmp"
L="$LOG_DIR/$DATE"
rm -rf "$W"; mkdir -p "$W" "$L"
exec > >(tee -a "$L/run.log") 2>&1
set -E   # the ERR trap also in functions
trap 'echo "[$(ts)] ERROR: the command at line $LINENO of $(basename "$0") failed; the step logs are in $L" >&2' ERR
echo "[$(ts)] release $DATE, previous: ${PREV:-none}, bootstrap: $BOOT"

STORES=(--set "NTC_DIR=$STORE_DIR/NtC" --set "PAIRS_DIR=$STORE_DIR/pairs" --set "VALENCE_DIR=$STORE_DIR/valence")
SRC=(--set "MODEL_CIF_TEMPLATES=$MODEL_CIF_TEMPLATES")

gz() { case $1 in *.gz) cp "$1" "$2" ;; *) gzip -c "$1" > "$2" ;; esac; }
# steps 1-2: metadata and clusters of the entries in $1, from $2 (metadata) and $3 (clusters)
update_metadata_clusters() {
  echo "[$(ts)] 1. metadata ($(wc -l < "$1") changed entries)"
  $PY "$HERE/update_metadata.py" --changed "$1" --json-in "$2" \
      --json-out "$W/rcsb_NA_graphQL.json.gz" --obsolete-out "$W/obsolete.txt" 2> "$L/1_metadata.log"
  echo "[$(ts)] 2. clusters"
  # changed entries are removed and added again (new sequences), obsolete ones removed
  cat "$W/obsolete.txt" "$1" > "$L/clusters_remove.txt"
  $PY_BIO "$HERE/update_clusters.py" -a "$1" --remove "$L/clusters_remove.txt" -n "$JOBS" \
      --json "$W/rcsb_NA_graphQL.json.gz" --clusters-in "$3" \
      --clusters-out "$W/clusters_{type}.csv.gz" 2> "$L/2_clusters.log"
}

if [ $BOOT = 1 ]; then
  echo "[$(ts)] bootstrap: metadata and clusters from the BOOT_* files"
  mkdir -p "$W/boot"
  $PY - "$BOOT_JSONS" "$W/boot/rcsb_NA_graphQL.json.gz" <<'EOF'
import sys, json, gzip
fns, out = sys.argv[1].split(","), sys.argv[2]
entries = {}
for fn in fns:
    with (gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)) as f:
        for b in json.load(f):
            for r in b["data"]["entries"]:
                if r: entries.setdefault(r["rcsb_id"].lower(), r)
with gzip.open(out, "wt") as f:
    json.dump([{"data": {"entries": list(entries.values())}}], f, separators=(",", ":"))
EOF
  for t in RNA DNA; do gz "${BOOT_CLUSTERS/\{type\}/$t}" "$W/boot/clusters_$t.csv.gz"; done
  if [ -n "$CHANGED" ]; then
    # entries new or changed since the snapshot of the BOOT_* files
    cp "$CHANGED" "$W/boot/changed_since_boot.txt"
    update_metadata_clusters "$W/boot/changed_since_boot.txt" "$W/boot/rcsb_NA_graphQL.json.gz" \
        "$W/boot/clusters_{type}.csv.gz"
  else
    mv "$W/boot/rcsb_NA_graphQL.json.gz" "$W/boot/clusters_RNA.csv.gz" "$W/boot/clusters_DNA.csv.gz" "$W/"
    : > "$W/obsolete.txt"
  fi
  # all entries of the metadata are "changed"
  $PY -c 'import sys, json, gzip
print("".join(r["rcsb_id"].lower() + "\n" for b in json.load(gzip.open(sys.argv[1], "rt"))
              for r in b["data"]["entries"] if r), end="")' "$W/rcsb_NA_graphQL.json.gz" > "$W/changed.txt"
  rm -rf "$W/boot"
  # without BOOT_METHODS the classification table is built from scratch in step 3
  if [ -n "$BOOT_METHODS" ]; then gz "$BOOT_METHODS" "$W/pdbid_chain_type_methods.prev.csv.gz"; fi
  mkdir -p "$STORE_DIR/valence"
  if [ -n "$BOOT_VALENCE_DIR" ] && [ -d "$BOOT_VALENCE_DIR" ]; then
    echo "[$(ts)] bootstrap: seeding the valence store from $BOOT_VALENCE_DIR (statistics only)"
    (cd "$BOOT_VALENCE_DIR" && find . -mindepth 4 -maxdepth 4 -name '*_valence_stats.csv' \
       -exec cp -p --parents -t "$STORE_DIR/valence/" {} +) 2> "$L/0_seed_valence.log" || true
  fi
  echo "  $(find "$STORE_DIR/valence" -name '*_valence_stats.csv' | wc -l) valence statistics in the store"
  CH="$W/changed.txt"
else
  cp "$CHANGED" "$W/changed.txt"; CH="$W/changed.txt"
  update_metadata_clusters "$CH" "$PREV/rcsb_NA_graphQL.json.gz" "$PREV/clusters_{type}.csv.gz"
  cp "$PREV/pdbid_chain_type_methods.csv.gz" "$W/pdbid_chain_type_methods.prev.csv.gz"
fi

echo "[$(ts)] 3. per-entry tables"
$PY "$HERE/update_entry_tables.py" -j "$JOBS" --remove "$W/obsolete.txt" "$CH" "${STORES[@]}" "${SRC[@]}" \
    --set "SERVER_EXT_TEMPLATES=$SERVER_EXT_TEMPLATES" --set "DNATCO=$DNATCO" --set "TMP_DIR=$TMP_DIR" \
    --set "STANDALONE_EXT_TEMPLATE=$STORE_DIR/RCSB_v5.0_standalone/{prefix}/{middle}/{pdb_id}_dnatco_extended.cif.gz" \
    --set "METHODS_TABLE_IN=$W/pdbid_chain_type_methods.prev.csv.gz" \
    --set "METHODS_TABLE_OUT=$W/pdbid_chain_type_methods.csv.gz" 2> "$L/3_entry_tables.log"
rm -f "$W/pdbid_chain_type_methods.prev.csv.gz"

echo "[$(ts)] 4. UCQS"
# entries to score: the changed ones plus those whose validation report is new, changed or
# gone, or overdue (validation_tracker.py); the new validation state is installed in the
# store only when the release is published (end of this script)
VSRC=(--set "VALIDATION_XML_TEMPLATES=$VALIDATION_XML_TEMPLATES" --set "VALIDATION_CIF_TEMPLATES=$VALIDATION_CIF_TEMPLATES")
$PY "$HERE/validation_tracker.py" scan --state "$VALIDATION_STATE" --entries "$W/rcsb_NA_graphQL.json.gz" \
    --changed "$CH" --remove "$W/obsolete.txt" --scan-out "$L/validation_scan.tsv.gz" \
    --ids-out "$L/ucqs_ids.txt" --no-report-ok-out "$L/ucqs_no_report_ok.txt" \
    "${SRC[@]}" "${VSRC[@]}" --set "NO_REPORT_DAYS=$NO_REPORT_DAYS" 2> "$L/4_ucqs.log"
if [ -s "$UCQS_RESCORE_FILE" ]; then
  # entries obsolete or no longer in the metadata are not rescored
  zcat -f "$W/rcsb_NA_graphQL.json.gz" | grep -o '"rcsb_id": *"[^"]*"' | sed 's/.*"\([^"]*\)"$/\1/' \
    | tr 'A-Z' 'a-z' | sort -u > "$L/na_entries.txt"
  tr 'A-Z' 'a-z' < "$UCQS_RESCORE_FILE" | awk '{print $1}' | sort -u | comm -12 - "$L/na_entries.txt" \
    | sort -u - "$L/ucqs_ids.txt" > "$L/ucqs_ids.tmp" && mv "$L/ucqs_ids.tmp" "$L/ucqs_ids.txt"
  echo "UCQS rescore list $UCQS_RESCORE_FILE: $(wc -l < "$UCQS_RESCORE_FILE") entries added" >> "$L/4_ucqs.log"
fi
$PY "$HERE/ucqs_scores.py" -j "$JOBS" -o "$W/ucqs_changed.csv.gz" --status "$L/ucqs_status.csv" \
    --no-report-ok "$L/ucqs_no_report_ok.txt" "$L/ucqs_ids.txt" "${SRC[@]}" "${VSRC[@]}" \
    --set "CCD_FILE=$CCD_FILE" 2>> "$L/4_ucqs.log"
$PY "$HERE/release_tables.py" merge-ucqs "$W/ucqs_changed.csv.gz" --changed "$L/ucqs_ids.txt" --remove "$W/obsolete.txt" \
    --set "UCQS_IN=${PREV:-/nonexistent}/ucqs.csv.gz" --set "UCQS_OUT=$W/ucqs.csv.gz" 2>> "$L/4_ucqs.log"
$PY "$HERE/validation_tracker.py" record --state "$VALIDATION_STATE" --scan "$L/validation_scan.tsv.gz" \
    --status "$L/ucqs_status.csv" --state-out "$L/validation_state.new.tsv.gz" \
    --list-out "$W/validation_missing.txt" 2>> "$L/4_ucqs.log"
grep -E "^validation reports|entries to score|entries scored|^\(Warning\)|^validation state|^UCQS rescore" "$L/4_ucqs.log" | sed 's/^/  /' || true
rm -f "$W/ucqs_changed.csv.gz"

echo "[$(ts)] 5. eligibility"
if [ $BOOT = 1 ]; then EL=(--all); else EL=("$CH" --remove "$W/obsolete.txt"); fi
$PY "$HERE/update_eligibility.py" "${EL[@]}" -j "$JOBS" "${SRC[@]}" \
    --set "METHODS_TABLE=$W/pdbid_chain_type_methods.csv.gz" --set "METADATA_JSONS=$W/rcsb_NA_graphQL.json.gz" \
    --set "EXCLUDED_ENTRIES=$EXCLUDED_ENTRIES" \
    --set "ELIGIBILITY_IN=${PREV:-/nonexistent}/eligible_chains.csv.gz" \
    --set "ELIGIBILITY_OUT=$W/eligible_chains.csv.gz" 2> "$L/5_eligibility.log"

echo "[$(ts)] 6. release tables"
$PY "$HERE/release_tables.py" aggregate "${STORES[@]}" \
    --set "METHODS_TABLE=$W/pdbid_chain_type_methods.csv.gz" \
    --set "NTC_OUT=$W/ntc_stats.csv.gz" --set "PAIRS_OUT=$W/pairs_stats.csv.gz" \
    --set "VALENCE_OUT=$W/valence_stats.csv.gz" --set "PARTNERS_OUT=$W/partners.csv.gz" \
    --set "PDB_LIST_OUT=$W/PDB_{set}_pdbid_chain.csv" \
    2> "$L/6_release_tables.log"

echo "[$(ts)] 7. checks"
rows() { case $1 in *.gz) zcat "$1" | wc -l ;; *) wc -l < "$1" ;; esac; }
for f in rcsb_NA_graphQL.json.gz clusters_RNA.csv.gz clusters_DNA.csv.gz pdbid_chain_type_methods.csv.gz \
         ucqs.csv.gz eligible_chains.csv.gz ntc_stats.csv.gz pairs_stats.csv.gz valence_stats.csv.gz partners.csv.gz \
         PDB_RNA_pdbid_chain.csv PDB_DNA_pdbid_chain.csv; do
  [ -s "$W/$f" ] || die "$f missing or empty"
  if [ -n "$PREV" ] && [ -f "$PREV/$f" ] && [ "$f" != rcsb_NA_graphQL.json.gz ]; then
    n=$(rows "$W/$f"); o=$(rows "$PREV/$f")
    awk -v n="$n" -v o="$o" -v m="$MAX_SHRINK" 'BEGIN { exit !(n >= o * (1 - m)) }' \
      || die "$f shrank from $o to $n lines"
  fi
done
{
  echo "release: $DATE"
  echo "previous: $(basename "${PREV:-none}")"
  echo "changed_entries: $(wc -l < "$CH")"
  echo "obsolete_entries: $(wc -l < "$W/obsolete.txt")"
  for t in RNA DNA hybrid; do echo "PDB_${t}_chains: $(wc -l < "$W/PDB_${t}_pdbid_chain.csv")"; done
  echo "entries_without_validation_report: $(($(wc -l < "$W/validation_missing.txt") - 1))"
  echo "scripts: $(cd "$HERE" && sha256sum *.py lib/*.py | sha256sum | cut -c1-16)"
} > "$W/RELEASE"

if [ -n "$REPORT_SCRIPT" ]; then
  echo "[$(ts)] 8. reports"
  if ! PY="$PY" "$REPORT_SCRIPT" "$W" "$W/report" > "$L/8_report.log" 2>&1; then
    echo "[$(ts)] WARNING: the reports failed (see $L/8_report.log); release published without report/"
    rm -rf "$W/report"
  fi
fi

rm -rf "$NEW"; mv "$W" "$NEW"
ln -sfn "$DATE" "$RELEASES_DIR/latest.tmp" && mv -T "$RELEASES_DIR/latest.tmp" "$RELEASES_DIR/latest"
mv "$L/validation_state.new.tsv.gz" "$VALIDATION_STATE"
[ -s "$UCQS_RESCORE_FILE" ] && mv "$UCQS_RESCORE_FILE" "$UCQS_RESCORE_FILE.done.$DATE"
# keep the newest KEEP_RELEASES releases (dated names sort chronologically)
if [ "$KEEP_RELEASES" -gt 0 ]; then
  ls -d "$RELEASES_DIR"/????-??-?? | sort -r | tail -n +$((KEEP_RELEASES + 1)) | while read -r d; do
    [ "$d" = "$NEW" ] || rm -rf "$d"
  done
fi
echo "[$(ts)] done: latest -> $DATE"
cat "$NEW/RELEASE"
