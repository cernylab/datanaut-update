#!/usr/bin/env python3
"""
Weekly update of the RCSB metadata JSON (input of update_clusters.py and of the
later steps) for all entries with an RNA or DNA polymer.

  1. read the PDB IDs changed since the last update (new and modified entries;
     CHANGED_IDS_FILE, produced by the weekly DNATCO processing);
  2. fetch their GraphQL records from RCSB (the query of the original metadata download, plus
     the release/revision dates and experimental methods);
  3. entries with an RNA or DNA polymer are added (at the end) or replaced (in
     place, so the order of the file - and the group numbering of a full
     clustering - stays stable); entries that no longer contain RNA or DNA are
     removed;
  4. entries listed by RCSB as removed (obsoleted/withdrawn) are dropped and
     written to OBSOLETE_OUT (for update_clusters.py --remove and the other steps).

The output has the structure of the RCSB GraphQL responses:
[{"data": {"entries": [...]}}], one block.

Usage:
  update_metadata.py [--changed IDS] [--json-in IN.json ...] [--json-out OUT.json]
  (defaults: the PARAMETERS below)
"""

import argparse
import json
import os
import sys
import time
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from gzio import open_text, atomic_text  # noqa: E402

# =============================================================================
# PARAMETERS  (files ending with .gz are read/written compressed)
# =============================================================================

# PDB IDs changed since the last update, one per line (new and modified entries)
CHANGED_IDS_FILE = "/path/to/changed_ids.txt"
# Current metadata (several files are merged; an entry keeps its first record)
JSON_IN = ["/path/to/rcsb_RNA_graphQL.json",
           "/path/to/rcsb_DNA_graphQL.json"]
# Updated metadata and the list of obsoleted entries removed from it
JSON_OUT = "/path/to/out/rcsb_NA_graphQL.json.gz"
OBSOLETE_OUT = "/path/to/out/obsolete.txt"

RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
RCSB_REMOVED = "https://data.rcsb.org/rest/v1/holdings/removed/entry_ids"
BATCH = 100          # entries per GraphQL request
RETRIES = 3
NA_TYPES = ("RNA", "DNA")   # rcsb_entity_polymer_type values kept

# =============================================================================

QUERY = '''
{
  entries(entry_ids: [%s]) {
    rcsb_id
    rcsb_entry_container_identifiers { entry_id }
    rcsb_entry_info { resolution_combined }
    rcsb_accession_info { initial_release_date revision_date }
    exptl { method }
    polymer_entities {
      entity_poly {
        pdbx_seq_one_letter_code_can
        rcsb_entity_polymer_type
        rcsb_sample_sequence_length
        type
      }
      polymer_entity_instances {
        rcsb_polymer_entity_instance_container_identifiers { asym_id auth_asym_id }
      }
      rcsb_cluster_membership { cluster_id identity }
      rcsb_polymer_entity_group_membership { group_id aggregation_method similarity_cutoff }
      rcsb_polymer_entity { formula_weight }
      rcsb_polymer_entity_container_identifiers {
        auth_asym_ids
        entity_id
        entry_id
        reference_sequence_identifiers { database_accession database_name }
      }
    }
  }
}
'''


def log(*args):
    print(*args, file=sys.stderr)


def http_json(url, payload=None):
    data = None if payload is None else json.dumps(payload).encode()
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"})
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            log(f"request failed ({e}), attempt {attempt + 1} of {RETRIES}")
            time.sleep(10 * (attempt + 1))
    sys.exit("RCSB request failed: " + url)


def fetch(pdbids):
    records = {}
    for start in range(0, len(pdbids), BATCH):
        chunk = pdbids[start:start + BATCH]
        answer = http_json(RCSB_GRAPHQL, {"query": QUERY % ",".join('"' + p.upper() + '"' for p in chunk)})
        if answer.get("errors"):
            log("(Warning) RCSB returned errors: " + json.dumps(answer["errors"])[:500])
        for rec in (answer.get("data") or {}).get("entries") or []:
            if rec is not None:
                # RCSB does not return the entities in a fixed order; sort them so that
                # unchanged data gives an unchanged file
                rec["polymer_entities"] = sorted(
                    rec.get("polymer_entities") or [],
                    key=lambda p: int(p["rcsb_polymer_entity_container_identifiers"]["entity_id"]))
                records[rec["rcsb_id"].lower()] = rec
        log(f"fetched {min(start + BATCH, len(pdbids))} / {len(pdbids)}")
    return records


def has_na(record):
    return any(p["entity_poly"]["rcsb_entity_polymer_type"] in NA_TYPES for p in record["polymer_entities"] or [])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--changed", default=CHANGED_IDS_FILE)
    ap.add_argument("--json-in", nargs="+", default=JSON_IN)
    ap.add_argument("--json-out", default=JSON_OUT)
    ap.add_argument("--obsolete-out", default=OBSOLETE_OUT)
    args = ap.parse_args()

    entries = {}
    for fn in args.json_in:
        with open_text(fn) as f:
            blocks = json.load(f)
        for block in blocks:
            for rec in block["data"]["entries"]:
                if rec is not None:
                    entries.setdefault(rec["rcsb_id"].lower(), rec)
    log(f"{len(entries)} entries in the current metadata")

    with open_text(args.changed) as f:
        changed = list(dict.fromkeys(l.split()[0].lower() for l in f if l.strip()))
    fetched = fetch(changed)
    added = replaced = dropped = 0
    for pdbid in changed:
        rec = fetched.get(pdbid)
        if rec is None:
            log(f"(Warning) {pdbid} not returned by RCSB")
            continue
        if has_na(rec):
            if pdbid in entries:
                replaced += 1
            else:
                added += 1
            entries[pdbid] = rec          # dicts keep the position of an existing key
        elif pdbid in entries:
            del entries[pdbid]
            dropped += 1

    removed = {p.lower() for p in http_json(RCSB_REMOVED)}
    obsolete = sorted(p for p in entries if p in removed)
    for p in obsolete:
        del entries[p]

    with atomic_text(args.json_out) as f:
        json.dump([{"data": {"entries": list(entries.values())}}], f, separators=(",", ":"))
        f.write("\n")
    with atomic_text(args.obsolete_out) as f:
        f.write("".join(p + "\n" for p in obsolete))
    log(f"changed {len(changed)}: added {added}, replaced {replaced}, removed (no RNA/DNA any more) {dropped}; "
        f"obsolete removed {len(obsolete)}; {len(entries)} entries written to {args.json_out}")


if __name__ == "__main__":
    main()
