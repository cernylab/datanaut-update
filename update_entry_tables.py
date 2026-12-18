#!/usr/bin/env python3
"""
Per-entry tables for the dataset evaluation, for the entries changed since the
last update (new and modified) - one script for RNA and DNA chains:

  1. extended mmCIF: the DNATCO server file (SERVER_EXT_TEMPLATES); entries without
     it get one from the standalone DNATCO (STANDALONE_EXT_TEMPLATE; NtC classes and
     valence categories, but no base pairs - the standalone tool does not run FR3D);
  2. chain classification ("methods" rows: NA type, method, residue counts,
     phosphate/sugar/base completeness, DNATCO status, sequences;
     lib/identify_na_chains.py), merged into METHODS_TABLE (rows of the processed
     and of the removed entries are replaced);
  3. NtC assignment and confal per chain (lib/parse_ntc_conformations.py) ->
     NTC_DIR/<prefix>/<middle>/<pdb_id>/<pdb_id>_NtC.csv;
  4. base pairs per chain (lib/parse_base_pairs.py; server files only) ->
     PAIRS_DIR/<prefix>/<middle>/<pdb_id>/<pdb_id>_pairs.csv, and the partner chains of
     the chains with inter-chain pairs -> <pdb_id>_partners.csv (same directory);
  5. valence geometry per chain: from the standalone DNATCO
     (--anglesLengthsByResidueJson), stored in VALENCE_DIR/<prefix>/<middle>/<pdb_id>/
     (<pdb_id>_angles_lengths_by_residue.json.gz and <pdb_id>_valence_stats.csv);
     existing results are reused unless the extended mmCIF is newer.

Validation metrics (resolution, RSCC/Q-score, fraction unobserved) and the UCQS
come from ucqs_scores.py.

Ported from earlier project scripts (fill_missing_entries.sh, get_valence_data_single);
differences: the listed entries are always recomputed (except valence, see 5),
classic and extended PDB IDs are handled (<prefix>/<middle> layout, lib/pdbid.py),
all locations are parameters.

Usage:
  update_entry_tables.py [-j JOBS] [--remove obsolete.txt] IDS
IDS: changed PDB IDs, one per line.
"""

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import traceback
from collections import defaultdict
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "lib"))
import pdbid as pdbid_util  # noqa: E402
from gzio import open_text, atomic_text  # noqa: E402
import params  # noqa: E402  (--set NAME=VALUE overrides of the PARAMETERS)
import identify_na_chains  # noqa: E402
import parse_ntc_conformations  # noqa: E402
import parse_base_pairs  # noqa: E402

# =============================================================================
# PARAMETERS  (placeholders: {prefix} 0000/0001, {middle} eh/bc, {pdb_id} 1ehz/0001abcd;
#              files ending with .gz are read/written compressed)
# =============================================================================

# DNATCO server extended mmCIF (NtC classes, base pairs)
SERVER_EXT_TEMPLATES = ["/path/to/dnatco_db/RCSB_v5.0/{prefix}/{middle}/{pdb_id}_dnatco_extended.cif.gz"]
# where the standalone DNATCO extended mmCIF is written/read for entries without a server file
STANDALONE_EXT_TEMPLATE = "/path/to/out/RCSB_v5.0_standalone/{prefix}/{middle}/{pdb_id}_dnatco_extended.cif.gz"
# PDB mirror mmCIF
MODEL_CIF_TEMPLATES = ["/path/to/pdb/cif/{middle}/{pdb_id}.cif.gz"]
# standalone DNATCO
DNATCO = "/path/to/dnatco/dnatco.sh"
# per-entry output directories (layout <prefix>/<middle>/<pdb_id>/)
NTC_DIR = "/path/to/out/NtC"
PAIRS_DIR = "/path/to/out/pairs"
VALENCE_DIR = "/path/to/out/valence"
# PDB-wide chain classification table: read, updated rows of the processed entries, written
METHODS_TABLE_IN = "/path/to/pdbid_chain_type_methods.csv"
METHODS_TABLE_OUT = "/path/to/out/pdbid_chain_type_methods.csv.gz"
# scratch space for the standalone DNATCO runs
TMP_DIR = "/path/to/tmp"
# the standalone DNATCO can need much memory for large ribosomes: fewer parallel runs
DNATCO_JOBS_DIVISOR = 4
# exit with an error (the weekly driver then stops) if more entries than this fail
MAX_ERROR_FRACTION = 0.05

# =============================================================================

METHODS_HEADER = ["pdbid", "chain", "authchain", "NA_type", "method", "DNA_count", "RNA_count",
                  "phosphate_fraction", "sugar_fraction", "base_fraction",
                  "dnatco_status", "NA_sequence", "NA_sequence_full"]


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def entry_dir(base, pdbid):
    p = pdbid_util.parts(pdbid)
    return os.path.join(base, p["prefix"], p["middle"], p["pdb_id"])


def model_cif(pdbid):
    return pdbid_util.find_file(MODEL_CIF_TEMPLATES, pdbid)


def run_dnatco(pdbid, cif_gz, outdir, option):
    """Standalone DNATCO on cif_gz with one output option; returns the output directory or None."""
    os.makedirs(TMP_DIR, exist_ok=True)
    t = tempfile.mkdtemp(prefix="dnatco_", dir=TMP_DIR)
    try:
        cif = os.path.join(t, pdbid + ".cif")
        with gzip.open(cif_gz, "rb") as fi, open(cif, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        os.makedirs(outdir, exist_ok=True)
        r = subprocess.run([DNATCO, "--coords", cif, "--prefix", pdbid, "--outputDir", outdir, option],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode != 0:
            log(f"{pdbid}: standalone DNATCO {option} failed: {r.stdout[-500:]}")
            return None
        return outdir
    finally:
        shutil.rmtree(t, ignore_errors=True)


# ---------------------------------------------------------------- 1. extended mmCIF

def not_empty(path):
    """False for an empty (or unreadable) file, also when gzip-compressed: the DNATCO server
    leaves empty extended mmCIFs for some failed entries (e.g. 6g4w, 9cdb in Dec 2025)."""
    try:
        with (gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")) as f:
            return f.read(1) != b""
    except (OSError, EOFError):
        return False


def extended_cif(pdbid, make=True):
    """(path, 'server' | 'standalone') or (None, None)."""
    f = pdbid_util.find_file(SERVER_EXT_TEMPLATES, pdbid)
    if f and not_empty(f):
        return f, "server"
    if f:
        log(f"{pdbid}: empty DNATCO server file {f}, using the standalone DNATCO")
    sa = pdbid_util.path(STANDALONE_EXT_TEMPLATE, pdbid)
    m = model_cif(pdbid)
    if os.path.exists(sa) and (m is None or os.path.getmtime(sa) >= os.path.getmtime(m)):
        return sa, "standalone"
    if not make or m is None:
        return None, None
    t = tempfile.mkdtemp(prefix="dnatco_ext_", dir=TMP_DIR)
    try:
        if run_dnatco(pdbid, m, t, "--extendedCIF") is None:
            return None, None
        out = os.path.join(t, pdbid + "_extended.cif")
        if not os.path.exists(out) or os.path.getsize(out) == 0:
            log(f"{pdbid}: standalone DNATCO produced no extended mmCIF")
            return None, None
        os.makedirs(os.path.dirname(sa), exist_ok=True)
        with open(out, "rb") as fi, gzip.open(sa + ".tmp", "wb") as fo:
            shutil.copyfileobj(fi, fo)
        os.replace(sa + ".tmp", sa)
        return sa, "standalone"
    finally:
        shutil.rmtree(t, ignore_errors=True)


# ---------------------------------------------------------------- base-pair partners

def write_partners(ext, pdbid):
    """<pdb_id>_partners.csv: for each chain with base pairs to other chains (model 1) its
    partner chains and the number of pairs with each (from _ndb_base_pair_list). Returns the number of rows."""
    import gemmi
    from collections import Counter
    block = gemmi.cif.read(ext).sole_block()
    auth = {}
    for r in block.find("_atom_site.", ["label_asym_id", "auth_asym_id", "pdbx_PDB_model_num"]):
        if r.str(2) == "1":
            auth.setdefault(r.str(0), r.str(1))
    partners = defaultdict(Counter)
    for r in block.find("_ndb_base_pair_list.", ["PDB_model_number", "asym_id_1", "asym_id_2"]):
        if r.str(0) != "1" or r.str(1) == r.str(2):
            continue
        partners[r.str(1)][r.str(2)] += 1
        partners[r.str(2)][r.str(1)] += 1
    out = os.path.join(entry_dir(PAIRS_DIR, pdbid), pdbid + "_partners.csv")
    if os.path.exists(out):
        os.remove(out)
    if not partners:
        return 0
    with atomic_text(out) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdbid", "model", "chain", "authchain", "partner_chains", "partner_authchains", "partner_pairs"])
        for a in sorted(partners):
            ps = sorted(partners[a])
            w.writerow([pdbid, 1, a, auth.get(a, a), " ".join(ps), " ".join(auth.get(p, p) for p in ps),
                        " ".join(str(partners[a][p]) for p in ps)])
    return len(partners)


# ---------------------------------------------------------------- 2.-4. methods, NtC, pairs

def entry_tables(pdbid):
    """methods rows + NtC and pairs files of one entry; returns (pdbid, rows, messages)."""
    msgs = []
    try:
        ext, kind = extended_cif(pdbid)
        # identify_na_chains reads the extended file if given, else the model mmCIF
        # (and then marks the chains dnatco-failed)
        identify_na_chains.configure([ext] if ext else ["/nonexistent"], MODEL_CIF_TEMPLATES)
        rows = []
        for r in identify_na_chains.analyze_structure(pdbid):
            r = list(r)
            if kind == "standalone":
                r[10] = "standalone"
            for i in (7, 8, 9):
                r[i] = f"{r[i]:.3f}"
            rows.append([str(x) for x in r])
        if ext is None:
            msgs.append("no extended mmCIF")
            return pdbid, rows, msgs
        for base in (NTC_DIR, PAIRS_DIR):          # stale files of a modified entry
            for f in (os.path.join(entry_dir(base, pdbid), pdbid + "_NtC.csv"),
                      os.path.join(entry_dir(base, pdbid), pdbid + "_pairs.csv")):
                if os.path.exists(f):
                    os.remove(f)
        if not parse_ntc_conformations.parse_ntc_data(ext, NTC_DIR):
            msgs.append("no NtC data")
        if kind == "server":
            if not parse_base_pairs.parse_base_pair_data(ext, PAIRS_DIR):
                msgs.append("no base pair data")
            write_partners(ext, pdbid)
        else:
            msgs.append("standalone DNATCO (no base pairs)")
        return pdbid, rows, msgs
    except Exception:
        return pdbid, [], ["error: " + traceback.format_exc()]


# ---------------------------------------------------------------- 5. valence

def valence_stats(json_path, pdbid, csv_path):
    """Per-chain counts of the ProSco categories and NA-VAL tiers."""
    with open_text(json_path) as f:
        data = json.load(f)
    blank = lambda: {"authChain": "", "common": 0, "rare": 0, "ambiguous": 0, "unique": 0,
                     "preferred": 0, "allowed": 0, "of_concern": 0, "total_prosco": 0, "total_naval": 0}
    chains = defaultdict(lambda: {"angle": blank(), "length": blank()})
    for key, kind in (("angles", "angle"), ("lengths", "length")):
        for item in data.get(key, []):
            if item.get("model", 0) != 1:
                continue
            d = chains[item.get("chain", "")][kind]
            if not d["authChain"]:
                d["authChain"] = item.get("authChain", "")
            for det in item.get("details", []):
                pg = (det.get("pGroup") or "").lower()
                nv = (det.get("naval_tier") or "").lower()
                if pg in ("common", "rare", "ambiguous", "unique"):
                    d[pg] += 1
                    d["total_prosco"] += 1
                if nv in ("preferred", "allowed", "of concern"):
                    d[nv.replace(" ", "_")] += 1
                    d["total_naval"] += 1
    with atomic_text(csv_path) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pdbid", "model", "chain", "authChain", "count_common", "count_rare", "count_ambiguous",
                    "count_unique", "count_preferred", "count_allowed", "count_of_concern", "pct_common",
                    "pct_rare", "pct_ambiguous", "pct_unique", "pct_preferred", "pct_allowed",
                    "pct_of_concern", "type"])
        for chain in sorted(chains):
            for kind in ("angle", "length"):
                d = chains[chain][kind]
                tp, tn = d["total_prosco"] or 1, d["total_naval"] or 1
                w.writerow([pdbid, 1, chain, d["authChain"], d["common"], d["rare"], d["ambiguous"],
                            d["unique"], d["preferred"], d["allowed"], d["of_concern"],
                            round(d["common"] / tp * 100, 2), round(d["rare"] / tp * 100, 2),
                            round(d["ambiguous"] / tp * 100, 2), round(d["unique"] / tp * 100, 2),
                            round(d["preferred"] / tn * 100, 2), round(d["allowed"] / tn * 100, 2),
                            round(d["of_concern"] / tn * 100, 2), kind])


def entry_valence(pdbid):
    try:
        ext, _ = extended_cif(pdbid, make=False)
        if ext is None:
            return pdbid, ["valence: no extended mmCIF"]
        d = entry_dir(VALENCE_DIR, pdbid)
        stats = os.path.join(d, pdbid + "_valence_stats.csv")
        if os.path.exists(stats) and os.path.getmtime(stats) >= os.path.getmtime(ext):
            return pdbid, ["valence: up to date"]
        if run_dnatco(pdbid, ext, d, "--anglesLengthsByResidueJson") is None:
            return pdbid, ["valence: standalone DNATCO failed"]
        js = os.path.join(d, pdbid + "_angles_lengths_by_residue.json")
        if not os.path.exists(js):
            return pdbid, ["valence: no JSON produced"]
        with open(js, "rb") as fi, gzip.open(js + ".gz.tmp", "wb") as fo:
            shutil.copyfileobj(fi, fo)
        os.replace(js + ".gz.tmp", js + ".gz")
        os.remove(js)
        valence_stats(js + ".gz", pdbid, stats)
        return pdbid, ["valence: computed"]
    except Exception:
        return pdbid, ["valence error: " + traceback.format_exc()]


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids")
    ap.add_argument("-j", "--jobs", type=int, default=8)
    ap.add_argument("--remove", help="PDB IDs whose rows are removed from the methods table (obsolete)")
    ap.add_argument("--no-valence", action="store_true")
    params.add_argument(ap)
    args = ap.parse_args()
    params.apply(globals(), args.set)

    with open_text(args.ids) as f:
        ids = list(dict.fromkeys(pdbid_util.display_id(l.split()[0]) for l in f if l.strip()))
    remove = set()
    if args.remove:
        with open_text(args.remove) as f:
            remove = {pdbid_util.display_id(l.split()[0]) for l in f if l.strip()}
    log(f"{len(ids)} entries to process, {len(remove)} to remove")

    new_rows, problems = {}, defaultdict(list)
    # ProcessPoolExecutor with "fork": the workers inherit the parameters set above (the
    # default of Python >= 3.14 is forkserver); a killed worker (e.g. out of memory) stops
    # the run with BrokenProcessPool, where multiprocessing.Pool would wait forever
    fork = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(args.jobs, mp_context=fork) as pool:
        for fut in as_completed([pool.submit(entry_tables, p) for p in ids]):
            pdbid, rows, msgs = fut.result()
            new_rows[pdbid] = rows
            problems[pdbid] += msgs
    if not args.no_valence:
        with ProcessPoolExecutor(max(1, args.jobs // DNATCO_JOBS_DIVISOR), mp_context=fork) as vpool:
            for fut in as_completed([vpool.submit(entry_valence, p) for p in ids]):
                pdbid, msgs = fut.result()
                problems[pdbid] += msgs

    # methods table: replace the rows of the processed and removed entries
    kept = []
    if os.path.exists(METHODS_TABLE_IN):
        with open_text(METHODS_TABLE_IN) as f:
            r = csv.reader(f)
            head = next(r)
            if head != METHODS_HEADER:
                log("(Warning) unexpected header in " + METHODS_TABLE_IN)
            csv.field_size_limit(sys.maxsize)
            drop = set(new_rows) | remove
            kept = [row for row in r if row and row[0] not in drop]
    with atomic_text(METHODS_TABLE_OUT) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(METHODS_HEADER)
        w.writerows(kept)
        for pdbid in ids:
            w.writerows(new_rows.get(pdbid, []))
    log(f"methods table: {len(kept)} rows kept, {sum(len(v) for v in new_rows.values())} rows "
        f"of {len(new_rows)} entries written to {METHODS_TABLE_OUT}")
    summary = defaultdict(int)
    for pdbid in ids:
        for m in problems[pdbid]:
            summary[m.split(":")[0] if m.startswith(("error", "valence error")) else m] += 1
            if "error" in m:
                log(f"{pdbid}: {m}")
    for k, v in sorted(summary.items()):
        log(f"  {k}: {v} entries")
    failed = sum(1 for p in ids if any("error" in m for m in problems[p]))
    if ids and failed > MAX_ERROR_FRACTION * len(ids):
        log(f"FAILED: errors for {failed} of {len(ids)} entries (more than {MAX_ERROR_FRACTION:.0%})")
        sys.exit(1)


if __name__ == "__main__":
    main()
