#!/usr/bin/env python3
"""
PDB-wide tables of a data release (what the datanaut-nf Nextflow pipeline downloads), built from the
outputs of the other update steps:

  merge-ucqs   the UCQS rows of the changed entries (ucqs_scores.py output) replace those
               of the previous release; obsolete entries are dropped  -> UCQS_OUT
  aggregate    the per-entry NtC, base-pair, base-pair partner and valence tables of all
               entries of the chain classification table, concatenated -> NTC_OUT, PAIRS_OUT,
               PARTNERS_OUT, VALENCE_OUT; the verified PDB chain lists (chains classified as RNA, DNA,
               DNA/RNA hybrid)                                        -> PDB_LIST_OUT

Usage:
  release_tables.py merge-ucqs NEW_ROWS.csv[.gz] --changed IDS [--remove obsolete.txt]
  release_tables.py aggregate
Parameters: --set NAME=VALUE (see PARAMETERS).
"""

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import pdbid as pdbid_util  # noqa: E402
from gzio import open_text, atomic_text  # noqa: E402
import params  # noqa: E402

# =============================================================================
# PARAMETERS  (placeholders {prefix} {middle} {pdb_id}; .gz files compressed)
# =============================================================================

UCQS_IN = "/path/to/out/ucqs.csv.gz"           # previous release
UCQS_OUT = "/path/to/out/ucqs.csv.gz"
METHODS_TABLE = "/path/to/out/pdbid_chain_type_methods.csv.gz"
NTC_DIR = "/path/to/out/NtC"                   # per-entry stores
PAIRS_DIR = "/path/to/out/pairs"
VALENCE_DIR = "/path/to/out/valence"
NTC_OUT = "/path/to/out/ntc_stats.csv.gz"
PAIRS_OUT = "/path/to/out/pairs_stats.csv.gz"
VALENCE_OUT = "/path/to/out/valence_stats.csv.gz"
PARTNERS_OUT = "/path/to/out/partners.csv.gz"
# {set} = RNA, DNA, hybrid
PDB_LIST_OUT = "/path/to/out/PDB_{set}_pdbid_chain.csv"

# =============================================================================


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def read_ids(fn):
    if not fn:
        return set()
    with open_text(fn) as f:
        return {pdbid_util.display_id(l.split()[0]) for l in f if l.strip()}


def merge_ucqs(new_rows_fn, changed, remove):
    csv.field_size_limit(sys.maxsize)
    with open_text(new_rows_fn) as f:
        r = csv.reader(f)
        header = next(r)
        new = [row for row in r if row]
    kept = []
    if os.path.exists(UCQS_IN):
        with open_text(UCQS_IN) as f:
            r = csv.reader(f)
            old_header = next(r)
            if old_header != header:
                sys.exit(f"header of {UCQS_IN} differs from {new_rows_fn}")
            drop = changed | remove
            kept = [row for row in r if row and row[0] not in drop]
    rows = sorted(kept + new, key=lambda x: (x[0], x[1]))
    with atomic_text(UCQS_OUT) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    log(f"UCQS: {len(kept)} rows kept, {len(new)} new, {len(rows)} written to {UCQS_OUT}")


def aggregate():
    csv.field_size_limit(sys.maxsize)
    entries, sets = [], {"RNA": [], "DNA": [], "hybrid": []}
    with open_text(METHODS_TABLE) as f:
        for r in csv.DictReader(f):
            if not entries or entries[-1] != r["pdbid"]:
                entries.append(r["pdbid"])
            t = {"RNA": "RNA", "DNA": "DNA"}.get(r["NA_type"], "hybrid" if "RNA" in r["NA_type"] else None)
            if t:
                sets[t].append((r["pdbid"], r["authchain"]))
    entries = sorted(set(entries))
    for name, base, suffix, out in (("NtC", NTC_DIR, "_NtC.csv", NTC_OUT),
                                    ("pairs", PAIRS_DIR, "_pairs.csv", PAIRS_OUT),
                                    ("valence", VALENCE_DIR, "_valence_stats.csv", VALENCE_OUT),
                                    ("partners", PAIRS_DIR, "_partners.csv", PARTNERS_OUT)):
        n = missing = 0
        header = None
        with atomic_text(out) as fo:
            for p in entries:
                parts = pdbid_util.parts(p)
                fn = os.path.join(base, parts["prefix"], parts["middle"], parts["pdb_id"], parts["pdb_id"] + suffix)
                if not os.path.exists(fn):
                    missing += 1
                    continue
                with open(fn) as fi:
                    h = fi.readline()
                    if header is None:
                        header = h
                        fo.write(h)
                    elif h != header:
                        log(f"(Warning) {fn}: different header, skipped")
                        continue
                    for line in fi:
                        fo.write(line)
                        n += 1
        log(f"{name}: {n} rows from {len(entries) - missing} entries ({missing} without a table) -> {out}")
    for t, chains in sets.items():
        with atomic_text(PDB_LIST_OUT.format(set=t)) as f:
            f.write("".join(f"{p} {c}\n" for p, c in sorted(set(chains))))
        log(f"PDB {t} set: {len(set(chains))} chains -> {PDB_LIST_OUT.format(set=t)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("merge-ucqs", "aggregate"))
    ap.add_argument("new_rows", nargs="?")
    ap.add_argument("--changed")
    ap.add_argument("--remove")
    params.add_argument(ap)
    args = ap.parse_args()
    params.apply(globals(), args.set)
    if args.mode == "merge-ucqs":
        if not args.new_rows:
            ap.error("merge-ucqs needs the file with the new rows")
        merge_ucqs(args.new_rows, read_ids(args.changed), read_ids(args.remove))
    else:
        aggregate()


if __name__ == "__main__":
    main()
