#!/usr/bin/env python3
"""
Eligibility of the RNA and DNA chains of the PDB (port of an earlier
project script, eligible_chains.py):
whether a chain can be used (e.g. as a reference-set candidate) and if not, why. The
reasons are also the "problem chain" categories of the dataset reports.

A chain is not eligible (reason, checked in this order) if
  excluded_entry          its entry is in EXCLUDED_ENTRIES (e.g. wrong connectivity)
  not_in_current_PDB      its entry is not in the PDB mirror (obsolete/withdrawn)
  L_enantiomer_majority   most of its residues are mirror-image (L-RNA/L-DNA linking)
  no_nucleotide_monomer   it has no modeled nucleotide monomer at all (e.g. UNK peptides
                          in entities typed as RNA)            [new category]
  P_trace                 sugar_fraction < MIN_SUGAR (methods table)
  abasic                  base_fraction < MIN_BASE (methods table)
  short_reference         fewer than MIN_RUN consecutive modeled nucleotides (model 1)

Chains evaluated: those of the chain classification table plus those of the entities
typed RNA/DNA in the RCSB metadata (NA_type "RNA (RCSB)" / "DNA (RCSB)" for chains not in
the classification table, i.e. mirror-image chains and chains without nucleotide monomers).

Differences to eligible_chains.py: all chains are
evaluated (that script evaluated only reference-set candidates: X-ray/cryo-EM, scored,
<= 3.5 A - the selection can still restrict to those); no_nucleotide_monomer is reported
separately (it was part of short_reference); a modeled_nt column; weekly mode.

Usage:
  update_eligibility.py --all                       everything from the methods table
  update_eligibility.py IDS [--remove obsolete.txt] recompute the rows of the changed
                                                    entries in the existing table
Output columns: pdbid, chain (auth), NA_type, eligible, reason, modeled_nt,
max_consecutive_nt
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

import gemmi

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import pdbid as pdbid_util  # noqa: E402
from gzio import open_text, atomic_text  # noqa: E402
import params  # noqa: E402  (--set NAME=VALUE overrides of the PARAMETERS)

# =============================================================================
# PARAMETERS  (placeholders {prefix} {middle} {pdb_id}; .gz files compressed)
# =============================================================================

MODEL_CIF_TEMPLATES = ["/path/to/pdb/cif/{middle}/{pdb_id}.cif.gz"]
EXCLUDED_ENTRIES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "excluded_entries.txt")
# chain classification table (update_entry_tables.py)
METHODS_TABLE = "/path/to/out/pdbid_chain_type_methods.csv.gz"
# RCSB metadata (update_metadata.py): the chains of entities typed RNA/DNA by RCSB are
# evaluated too - the classification table has no rows for mirror-image (L-) chains and
# chains without nucleotide monomers, which are exactly two of the categories below
METADATA_JSONS = ["/path/to/out/rcsb_NA_graphQL.json.gz"]
# eligibility table: read (weekly mode) and written
ELIGIBILITY_IN = "/path/to/out/eligible_chains.csv.gz"
ELIGIBILITY_OUT = "/path/to/out/eligible_chains.csv.gz"

MIN_SUGAR = 0.1      # sugar_fraction below: P-trace chain
MIN_BASE = 0.5       # base_fraction below: abasic chain
MIN_RUN = 6          # minimum consecutive modeled nucleotides
NA_TYPES = {"RNA LINKING", "RNA OH 3 PRIME TERMINUS", "RNA OH 5 PRIME TERMINUS",
            "DNA LINKING", "DNA OH 3 PRIME TERMINUS", "DNA OH 5 PRIME TERMINUS"}

# =============================================================================

HEADER = ["pdbid", "chain", "NA_type", "eligible", "reason", "modeled_nt", "max_consecutive_nt"]


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def maxrun(item):
    """{auth chain: (modeled_nt, max_consecutive_nt, L_majority)}; {} if the entry is not in the mirror."""
    pdbid, chains = item
    path = pdbid_util.find_file(MODEL_CIF_TEMPLATES, pdbid)
    if path is None:
        return pdbid, {}
    try:
        blk = gemmi.cif.read(path).sole_block()
        types = {r.str(0): r.str(1).upper() for r in blk.find("_chem_comp.", ["id", "type"])}
        st = gemmi.read_structure(path)
    except Exception as e:
        log(f"cannot read {pdbid}: {e}")
        return pdbid, {}
    out = {}
    for ch in chains:
        c = st[0].find_chain(ch)
        poly = c.get_polymer() if c else []
        seqs = sorted({r.label_seq for r in poly
                       if r.label_seq is not None and types.get(r.name, "") in NA_TYPES})
        best = run = 0
        prev = None
        for s in seqs:
            run = run + 1 if prev is not None and s == prev + 1 else 1
            best, prev = max(best, run), s
        n_l = sum(1 for r in poly if types.get(r.name, "").startswith("L-"))
        out[ch] = (len(seqs), best, n_l > len(seqs))
    return pdbid, out


def read_methods(wanted=None):
    """{(pdbid, auth chain): (NA_type, sugar_fraction, base_fraction)} (all entries or the wanted ones)."""
    csv.field_size_limit(sys.maxsize)
    out = {}
    with open_text(METHODS_TABLE) as f:
        for r in csv.DictReader(f):
            if wanted is not None and r["pdbid"] not in wanted:
                continue
            try:
                out[(r["pdbid"], r["authchain"])] = (r["NA_type"], float(r["sugar_fraction"]), float(r["base_fraction"]))
            except ValueError:
                out[(r["pdbid"], r["authchain"])] = (r["NA_type"], None, None)
    return out


def read_metadata_chains(wanted=None):
    """{(pdbid, auth chain): (RCSB type + ' (RCSB)', None, None)} for entities typed RNA/DNA by RCSB."""
    import json
    out = {}
    for fn in METADATA_JSONS:
        if not os.path.exists(fn):
            log(f"(Warning) metadata {fn} not found, only the classification table is used")
            continue
        with open_text(fn) as f:
            blocks = json.load(f)
        for block in blocks:
            for rec in block["data"]["entries"]:
                if rec is None:
                    continue
                p = pdbid_util.display_id(rec["rcsb_id"])
                if wanted is not None and p not in wanted:
                    continue
                for poly in rec["polymer_entities"] or []:
                    t = poly["entity_poly"]["rcsb_entity_polymer_type"]
                    if t in ("RNA", "DNA"):
                        for c in poly["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]:
                            out.setdefault((p, c), (t + " (RCSB)", None, None))
    return out


def evaluate(chains, jobs):
    excluded = set()
    with open_text(EXCLUDED_ENTRIES) as f:
        for l in f:
            p = l.split("#")[0].strip()
            if p:
                excluded.add(pdbid_util.display_id(p))
    by_entry = defaultdict(set)
    for p, c in chains:
        by_entry[p].add(c)
    runs = {}
    with ProcessPoolExecutor(jobs) as ex:
        for p, d in ex.map(maxrun, by_entry.items(), chunksize=4):
            for c, v in d.items():
                runs[(p, c)] = v
    rows = []
    for k in sorted(chains):
        na_type, sugar, base = chains[k]
        run = runs.get(k)
        if k[0] in excluded:
            why = "excluded_entry"
        elif run is None:
            why = "not_in_current_PDB"
        elif run[2]:
            why = "L_enantiomer_majority"
        elif run[0] == 0:
            why = "no_nucleotide_monomer"
        elif sugar is not None and sugar < MIN_SUGAR:
            why = "P_trace"
        elif base is not None and base < MIN_BASE:
            why = "abasic"
        elif run[1] < MIN_RUN:
            why = "short_reference"
        else:
            why = ""
        rows.append([k[0], k[1], na_type, 0 if why else 1, why,
                     run[0] if run else "", run[1] if run else ""])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="?", help="changed PDB IDs (weekly mode)")
    ap.add_argument("--all", action="store_true", help="evaluate all chains of the methods table")
    ap.add_argument("--remove", help="PDB IDs to drop (obsolete)")
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count())
    params.add_argument(ap)
    args = ap.parse_args()
    params.apply(globals(), args.set)
    if not args.all and not args.ids:
        ap.error("give IDS or --all")

    remove = set()
    if args.remove:
        with open_text(args.remove) as f:
            remove = {pdbid_util.display_id(l.split()[0]) for l in f if l.strip()}
    kept = []
    if args.all:
        chains = read_metadata_chains()
        chains.update(read_methods())          # classification-table values take precedence
    else:
        with open_text(args.ids) as f:
            changed = {pdbid_util.display_id(l.split()[0]) for l in f if l.strip()}
        chains = read_metadata_chains(changed)
        chains.update(read_methods(changed))
        if os.path.exists(ELIGIBILITY_IN):
            with open_text(ELIGIBILITY_IN) as f:
                r = csv.reader(f)
                next(r)
                kept = [row for row in r if row and row[0] not in changed and row[0] not in remove]
    chains = {k: v for k, v in chains.items() if k[0] not in remove}
    rows = evaluate(chains, args.jobs)
    all_rows = sorted(kept + [[str(x) for x in r] for r in rows], key=lambda r: (r[0], r[1]))
    with atomic_text(ELIGIBILITY_OUT) as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(all_rows)
    n = Counter(r[4] or "eligible" for r in rows)
    log(f"evaluated {len(rows)} chains ({dict(n)}); {len(kept)} rows kept; "
        f"{len(all_rows)} rows written to {ELIGIBILITY_OUT}")


if __name__ == "__main__":
    main()
