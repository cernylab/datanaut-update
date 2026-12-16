#!/bin/bash
# Summary reports of the whole PDB for one data release: the PDB-wide RNA, DNA and DNA/RNA
# hybrid chain lists of the release (PDB_{RNA,DNA,hybrid}_pdbid_chain.csv) evaluated with
# the per-dataset report (the plots and summary statistics of the datanaut-nf pipeline).
#
#   make_reports.sh RELEASE_DIR [OUT_DIR]      OUT_DIR default: RELEASE_DIR/report
#
# Writes to OUT_DIR, for each list PDB_<set>: PDB_<set>.pdf (summary plots),
# PDB_<set>_summary_*.csv (statistics of the plotted values) and PDB_<set>_list_summary.csv
# (counts: data found, eligibility, pairing, partners). The per-chain tables made on the
# way (copies of release rows) are not kept. OUT_DIR is replaced only when all reports are
# complete. Needs python3 (standard library only) and Rscript with cairo.
#
# Files (copies from datanaut-nf/bin, keep in step with it):
#   extract_dataset.py       per-dataset input files of the plot template from the release
#   plot_dataset.R_template  plots and summary CSVs (DATASET = the dataset name, via sed)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PY:-python3}
RSCRIPT=${RSCRIPT:-Rscript}
SETS=${REPORT_SETS:-"RNA DNA hybrid"}
# one thread for R's BLAS/OpenMP: the multithreaded default takes all cores (on our server 10x
# the CPU time for no gain); the server also serves the web
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}

REL=$(cd "${1:?usage: make_reports.sh RELEASE_DIR [OUT_DIR]}" && pwd)
OUT=${2:-$REL/report}
ts() { date '+%F %T'; }

OUT=${OUT%/}
mkdir -p "$(dirname "$OUT")"
TMP=$(mktemp -d "$OUT.tmp.XXXXXX")   # next to OUT: same file system for the final move
trap 'rm -rf "$TMP"' EXIT
cd "$TMP"
for s in $SETS; do
  n=PDB_$s
  list=$REL/${n}_pdbid_chain.csv
  [ -s "$list" ] || { echo "[$(ts)] $n: no $list, skipped"; continue; }
  echo "[$(ts)] $n: $(wc -l < "$list") chains"
  mkdir "$n"
  ( cd "$n"
    "$PY" "$HERE/extract_dataset.py" "$n" "$list" "$REL" 2> "${n}_extract.log" \
      || { cat "${n}_extract.log" >&2; exit 1; }
    sed "s/DATASET/$n/g" "$HERE/plot_dataset.R_template" > plot.R
    "$RSCRIPT" --no-restore --no-save plot.R > "${n}_plot.Rout" 2>&1 \
      || { tail -20 "${n}_plot.Rout" >&2; exit 1; }
    [ -s "$n.pdf" ] || { echo "$n.pdf not created" >&2; exit 1; }
  )
  mkdir -p out
  mv "$n/$n.pdf" "$n/${n}"_summary_*.csv "$n/${n}_list_summary.csv" out/
done
[ -n "$(ls out 2>/dev/null)" ] || { echo "no report made" >&2; exit 1; }
cp "$REL/RELEASE" out/
chmod 755 out; chmod 644 out/*
rm -rf "$OUT"; mv out "$OUT"
echo "[$(ts)] reports in $OUT: $(ls "$OUT" | grep -c '\.pdf$') PDFs"
