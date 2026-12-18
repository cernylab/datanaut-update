#!/usr/bin/env python3
"""
Sequence clustering of the nucleic-acid chains of the PDB (90% identity
neighborhoods) - one script for RNA and DNA; the type of each polymer entity is
taken from the RCSB metadata (rcsb_entity_polymer_type) and each type is written
to its own cluster file.

Two modes:
  --full         cluster all entities in the RCSB metadata JSON from scratch
                 (as the original make_non_redundant_{RNA,DNA}_v2.py; groups numbered in the
                 order of the JSON)
  (default)      add new entries to the existing cluster files
                 (as the original add_to_non_redundant_{RNA,DNA}.py): existing groups keep
                 their numbers, new groups are numbered after the current
                 maximum, new subgroups are appended at the end of a group;
                 the entries to add are given with -a/--add, or, with
                 --add-missing, all entries of the JSON not yet in the files

  --remove FILE  (both modes) PDB IDs to drop, e.g. obsoleted entries: their
                 records are removed from the cluster files; subgroups and
                 groups left without records are removed. Neighborhoods are not
                 recomputed, so a periodic --full run restores exact agreement
                 with a fresh clustering.

Alignment: Bio.Align.PairwiseAligner, local mode, gap open = extend = -50, the
jcdna matrix (lib/jcdna.mat: NUC.4.4 with U = T and I, P, X, Z = N), ties between optimal
alignments broken towards the most identical positions (TIE_EPS) - the engine of
make_non_redundant_*_v2.py; the incremental mode, formerly on Bio.pairwise2 and
Bio.SubsMat (Biopython 1.76), now uses the same engine.

Two sequences are in one neighborhood if their local alignment covers at least
L - d positions and has at least L - d identical positions, L = the longer
length, d = 2 for L < 24, else int(0.1 L) + 1. Entities shorter than MINLEN and
sequences with non-standard letters are not aligned.

Usage:
  update_clusters.py --full
  update_clusters.py --add-missing
  update_clusters.py -a ids.txt [--remove obsolete.txt]
ids.txt: "pdbid[,chains]" per line (# starts a comment).
"""

import argparse
import json
import os
import re
import sys
from collections import OrderedDict
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import cpu_count

from Bio.Align import PairwiseAligner, substitution_matrices

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
from gzio import open_text, atomic_text  # noqa: E402

# =============================================================================
# PARAMETERS  (files ending with .gz are read/written compressed)
# =============================================================================

# RCSB metadata (output of the metadata step; list of {"data": {"entries": [...]}} blocks).
# Several files are merged (an entry listed in more than one keeps its first record);
# the group numbers of --full follow the order of the entries in these files.
GRAPHQL_JSONS = ["/path/to/rcsb_RNA_graphQL.json",
                 "/path/to/rcsb_DNA_graphQL.json"]
# Existing cluster files (read in the incremental mode) and where to write the
# updated ones; {type} = RNA or DNA
CLUSTERS_IN = "/path/to/clusters_{type}.csv"
CLUSTERS_OUT = "/path/to/out/clusters_{type}.csv.gz"
# Polymer types to cluster (rcsb_entity_polymer_type values)
TYPES = ("RNA", "DNA")
# Substitution matrix
MATRIX_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib", "jcdna.mat")

SKIP_NMR = False          # skip entries without resolution
MINLEN = 6                # minimum sample sequence length of an entity
MAXRESOL = 1000.0         # skip entries with worse resolution
IDENTITY_LEVEL = 90       # protein sequence cluster level for the last column
TIE_EPS = 1e-5

# =============================================================================

SEP = ","
CHAIN_SEP = "_"
NONSTANDARD = re.compile('[^ATGCSWRYKMBVHDNUXIPZ]')

_matrix = substitution_matrices.read(MATRIX_FILE).astype(float)
for _c in _matrix.alphabet:
    _matrix[_c, _c] += TIE_EPS
ALIGNER = PairwiseAligner(mode="local", substitution_matrix=_matrix,
                          open_gap_score=-50, extend_gap_score=-50)


# Worker pools: ProcessPoolExecutor with the "fork" start method (the workers inherit the
# parameters set in main(); the default of Python >= 3.14 is forkserver). A killed worker
# (e.g. out of memory) stops the run with BrokenProcessPool, where multiprocessing.Pool
# would lose its task and wait forever.
def worker_pool(n):
    return ProcessPoolExecutor(n, mp_context=multiprocessing.get_context("fork"))


def log(*args):
    print(*args, file=sys.stderr)


def header(ptype):
    return SEP.join(["cluster/unique", "group#", "subgroup#", "pdbid", "resolution", "chains",
                     "prot" + ptype + "/naked", "sequence", "alignedREF", "alignedSUB",
                     "protein90homologyclusters"])


# ---------------------------------------------------------------- alignment

def aligned_rows(aln, seqa, seqb):
    c = aln.coordinates
    rowa, rowb = [], []
    for k in range(c.shape[1] - 1):
        a0, a1, b0, b1 = c[0, k], c[0, k + 1], c[1, k], c[1, k + 1]
        if a1 > a0 and b1 > b0:
            rowa.append(seqa[a0:a1]); rowb.append(seqb[b0:b1])
        elif a1 > a0:
            rowa.append(seqa[a0:a1]); rowb.append("-" * (a1 - a0))
        else:
            rowa.append("-" * (b1 - b0)); rowb.append(seqb[b0:b1])
    return "".join(rowa), "".join(rowb)


def max_and_diffs(lena, lenb):
    m = max(lena, lenb)
    return m, (2 if m < 24 else int(m * 0.10) + 1)


def candidate(a, b):
    if a == b:
        return False
    _, diffs = max_and_diffs(len(a), len(b))
    if abs(len(a) - len(b)) > diffs:
        return False
    return NONSTANDARD.search(a) is None and NONSTANDARD.search(b) is None


def align_pair(pair):
    """(a, b, alna, alnb) if a and b are in one neighborhood, else (a, b, None, None)."""
    a, b = pair
    m, diffs = max_and_diffs(len(a), len(b))
    try:
        alna, alnb = aligned_rows(next(iter(ALIGNER.align(a, b))), a, b)
    except StopIteration:
        return a, b, None, None
    if len(alna) >= m - diffs and sum(x == y for x, y in zip(alna, alnb)) >= m - diffs:
        return a, b, alna, alnb
    return a, b, None, None


# ---------------------------------------------------------------- RCSB metadata

def load_json(fns):
    entries = OrderedDict()
    for fn in fns:
        with open_text(fn) as f:
            data = json.load(f)
        for block in data:
            for record in block["data"]["entries"]:
                if record is not None:
                    entries.setdefault(record["rcsb_id"].lower(), record)
    return entries


def get_resolution(record, multiresol):
    pdbid = record["rcsb_id"].lower()
    resolution = record["rcsb_entry_info"]["resolution_combined"]
    if resolution is not None:
        if len(resolution) != 1:
            multiresol.append((pdbid, resolution))
        resolution = resolution[0]
        if float(resolution) > MAXRESOL:
            log(pdbid + " skipping, resolution", resolution)
            return None
        return resolution
    if SKIP_NMR:
        log(pdbid + " skipping, no resolution found")
        return None
    return "N/A"


def cluster_memberships(polymer):
    if polymer.get("rcsb_cluster_membership"):
        return polymer["rcsb_cluster_membership"]
    out = []
    for group in polymer.get("rcsb_polymer_entity_group_membership") or []:
        if group.get("aggregation_method") == "sequence_identity" and group.get("similarity_cutoff") is not None:
            cid = group["group_id"].rsplit("_", 1)[0]
            out.append({"cluster_id": int(cid) if cid.isdigit() else cid, "identity": int(group["similarity_cutoff"])})
    return out or None


def protein90_column(record, nonclustered=None):
    items = []
    for polymer in record["polymer_entities"]:
        if polymer["entity_poly"]["rcsb_entity_polymer_type"] != "Protein":
            continue
        chains = polymer["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
        memberships = cluster_memberships(polymer)
        if memberships is None:
            if nonclustered is not None:
                nonclustered.append((record["rcsb_id"].lower(), chains))
            continue
        cluster_id = identity_id = None
        for cluster in memberships:
            if cluster["identity"] == IDENTITY_LEVEL:
                cluster_id = cluster["cluster_id"]
            if cluster["identity"] == 100:
                identity_id = cluster["cluster_id"]
        if cluster_id is not None:
            items.append(str(identity_id) + CHAIN_SEP + CHAIN_SEP.join(chains))
    return ';'.join(sorted(items, key=lambda x: int(x.split('_')[0]) if x.split('_')[0].isdigit() else 0))


def entity_records(record, ptype, multiresol, nonclustered, chains_wanted=None, given_only=False):
    """[(sequence, [pdbid, resolution, chains, flag, prot90])] for the entities of type ptype."""
    pdbid = record["rcsb_id"].lower()
    resolution = get_resolution(record, multiresol)
    if resolution is None:
        return []
    cplx = any(p["entity_poly"]["rcsb_entity_polymer_type"] == "Protein" for p in record["polymer_entities"])
    prot = protein90_column(record, nonclustered)
    out = []
    for polymer in record["polymer_entities"]:
        if polymer["entity_poly"]["rcsb_entity_polymer_type"] != ptype:
            continue
        chains = polymer["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
        if chains_wanted:
            common = [c for c in chains if c in chains_wanted]
            if not common:
                continue
            if given_only:
                chains = common
        if polymer["entity_poly"]["rcsb_sample_sequence_length"] < MINLEN:
            continue
        seq = polymer["entity_poly"]["pdbx_seq_one_letter_code_can"]
        out.append((seq, [pdbid, str(resolution), CHAIN_SEP.join(chains),
                          ("prot" + ptype) if cplx else "naked", prot]))
    return out


# ---------------------------------------------------------------- cluster file model

class Subgroup:
    def __init__(self, seq, alna, alnb, recs=None):
        self.seq, self.alna, self.alnb = seq, alna, alnb
        self.recs = recs if recs is not None else []   # [pdbid, resolution, chains, flag, prot90]


class Group:
    def __init__(self, kind):
        self.kind = kind           # "cluster" or "unique"
        self.subs = OrderedDict()  # subgroup number -> Subgroup


def read_clusters(fn, ptype):
    groups = OrderedDict()
    with open_text(fn) as f:
        if f.readline().rstrip("\n") != header(ptype):
            log("(Warning) unexpected header in " + fn)
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split(SEP, 10)
            if len(fields) != 11:
                sys.exit("cannot parse line in " + fn + ": " + line)
            kind, gnr, subnr, pdbid, resol, chains, flag, seq, alna, alnb, prot = fields
            gnr, subnr = int(gnr), (int(subnr) if subnr else 1)
            g = groups.setdefault(gnr, Group(kind))
            if subnr not in g.subs:
                g.subs[subnr] = Subgroup(seq, alna, alnb)
            g.subs[subnr].recs.append([pdbid, resol, chains, flag, prot])
    return groups


def write_clusters(fn, ptype, groups, prot_by_pdbid=None):
    prot_by_pdbid = prot_by_pdbid or {}
    with atomic_text(fn) as out:
        out.write(header(ptype) + "\n")
        for gnr in sorted(groups):
            g = groups[gnr]
            for subnr, sg in g.subs.items():
                for rec in sg.recs:
                    if g.kind == "unique":
                        out.write(SEP.join(["unique", str(gnr), "", rec[0], rec[1], rec[2], rec[3],
                                            sg.seq, "", "", ""]) + "\n")
                    else:
                        out.write(SEP.join(["cluster", str(gnr), str(subnr), rec[0], rec[1], rec[2], rec[3],
                                            sg.seq, str(sg.alna), str(sg.alnb),
                                            prot_by_pdbid.get(rec[0], rec[4])]) + "\n")


# ---------------------------------------------------------------- full clustering

def full_clustering(entries, ptype, nproc, multiresol, nonclustered):
    """Groups as make_non_redundant_*_v2.py: one group per distinct sequence, in JSON order."""
    seqs = OrderedDict()     # sequence -> [records]
    for record in entries.values():
        for seq, rec in entity_records(record, ptype, multiresol, nonclustered):
            seqs.setdefault(seq, []).append(rec)
    seq_list = list(seqs)
    pairs = [(a, b) for a in seq_list for b in seq_list if candidate(a, b)]
    log(f"{ptype}: {len(seq_list)} sequences, aligning {len(pairs)} pairs using {nproc} processes")
    matches = OrderedDict()
    with worker_pool(nproc) as pool:
        for a, b, alna, alnb in pool.map(align_pair, pairs, chunksize=64):
            if alna is not None:
                matches.setdefault(a, []).append((b, alna, alnb))
    similar = set(matches) | {b for m in matches.values() for b, _, _ in m}
    groups = OrderedDict()
    for gnr, seq in enumerate(seq_list, 1):
        if seq not in similar:
            g = Group("unique")
            g.subs[1] = Subgroup(seq, "", "", [list(r) for r in seqs[seq]])
            groups[gnr] = g
        elif seq in matches:
            g = Group("cluster")
            g.subs[1] = Subgroup(seq, "None", "None", [list(r) for r in seqs[seq]])
            order = {s: i for i, s in enumerate(seq_list)}
            for b, alna, alnb in sorted(matches[seq], key=lambda m: order[m[0]]):
                g.subs[len(g.subs) + 1] = Subgroup(b, alna, alnb, [list(r) for r in seqs[b]])
            groups[gnr] = g
        # a sequence similar to others only in the reverse direction gets no own group
        # (as in make_non_redundant_*_v2.py); its group number is skipped
    return groups


# ---------------------------------------------------------------- incremental update

def add_entries(groups, entries, targets, ptype, nproc, given_only, multiresol, nonclustered):
    """Add the entities of type ptype of the target entries (logic of add_to_non_redundant_*.py)."""
    own_group, seq_places, seq_order, existing_rows, prot_by_pdbid = {}, {}, OrderedDict(), set(), {}
    for gnr, g in groups.items():
        for subnr, sg in g.subs.items():
            seq_places.setdefault(sg.seq, []).append(sg)
            if sg.seq not in seq_order or subnr == 1:
                seq_order[sg.seq] = sg
            if subnr == 1:
                own_group[sg.seq] = gnr
            for rec in sg.recs:
                existing_rows.add((rec[0], rec[2]))
                if g.kind == "cluster":
                    prot_by_pdbid[rec[0]] = rec[4]

    new_by_seq, added_rows = OrderedDict(), set()
    for pdbid, chains in targets:
        record = entries.get(pdbid)
        if record is None:
            continue
        for seq, rec in entity_records(record, ptype, multiresol, nonclustered, chains, given_only):
            if (rec[0], rec[2]) in existing_rows or (rec[0], rec[2]) in added_rows:
                continue
            added_rows.add((rec[0], rec[2]))
            prot_by_pdbid[rec[0]] = rec[4]
            new_by_seq.setdefault(seq, []).append(rec)
    changes = []
    if not new_by_seq:
        return prot_by_pdbid, changes

    new_seqs = []
    for seq, recs in new_by_seq.items():
        if seq in seq_places:
            for sg in seq_places[seq]:
                sg.recs.extend(list(r) for r in recs)
            changes.append(f"existing sequence: added {', '.join(r[0] + ':' + r[2] for r in recs)}")
        else:
            new_seqs.append(seq)

    old_seqs = list(seq_order)
    pairs = [(a, b) for a in new_seqs for b in old_seqs + new_seqs if candidate(a, b)]
    pairs += [(a, b) for a in old_seqs for b in new_seqs if candidate(a, b)]
    log(f"{ptype}: {len(new_seqs)} new sequences, aligning {len(pairs)} pairs using {nproc} processes")
    matches = {}
    if pairs:
        with worker_pool(nproc) as pool:
            for a, b, alna, alnb in pool.map(align_pair, pairs, chunksize=16):
                if alna is not None:
                    matches.setdefault(a, []).append((b, alna, alnb))

    next_gnr = max(groups) + 1 if groups else 1

    def old_recs(seq):
        return [list(r) for r in seq_order[seq].recs]

    def make_cluster(gnr, refseq, refrecs):
        g = Group("cluster")
        g.subs[1] = Subgroup(refseq, "None", "None", refrecs)
        groups[gnr] = g
        return g

    for a in old_seqs:
        if a not in matches:
            continue
        if a in own_group:
            g = groups[own_group[a]]
            if g.kind == "unique":
                g.kind = "cluster"
                g.subs[1].alna = g.subs[1].alnb = "None"
                changes.append(f"group {own_group[a]}: unique -> cluster")
        else:
            own_group[a] = next_gnr
            next_gnr += 1
            g = make_cluster(own_group[a], a, old_recs(a))
            changes.append(f"group {own_group[a]}: new cluster for an existing sequence")
        for b, alna, alnb in matches[a]:
            subnr = max(g.subs) + 1
            g.subs[subnr] = Subgroup(b, alna, alnb, [list(r) for r in new_by_seq[b]])
            changes.append(f"group {own_group[a]}: added subgroup {subnr}")

    matched_anywhere = {b for m in matches.values() for b, _, _ in m}
    for a in new_seqs:
        gnr = next_gnr
        next_gnr += 1
        own_group[a] = gnr
        if a in matches:
            g = make_cluster(gnr, a, [list(r) for r in new_by_seq[a]])

            def order(m):
                b = m[0]
                return (0, own_group.get(b, 0)) if b in seq_order else (1, new_seqs.index(b))
            for b, alna, alnb in sorted(matches[a], key=order):
                recs = old_recs(b) if b in seq_order else [list(r) for r in new_by_seq[b]]
                g.subs[max(g.subs) + 1] = Subgroup(b, alna, alnb, recs)
            changes.append(f"group {gnr}: new cluster with {len(g.subs) - 1} similar sequence(s)")
        else:
            g = Group("unique")
            g.subs[1] = Subgroup(a, "", "", [list(r) for r in new_by_seq[a]])
            groups[gnr] = g
            changes.append(f"group {gnr}: new unique")
            if a in matched_anywhere:
                log("(Warning) a new sequence is similar to others only in the reverse alignment; kept as unique")

    for g in groups.values():
        if g.kind == "cluster":
            for sg in g.subs.values():
                for rec in sg.recs:
                    if rec[0] not in prot_by_pdbid and rec[0] in entries:
                        prot_by_pdbid[rec[0]] = protein90_column(entries[rec[0]])
    return prot_by_pdbid, changes


def remove_entries(groups, pdbids):
    """Drop the records of the given entries; drop empty subgroups and groups."""
    removed = 0
    for gnr in list(groups):
        g = groups[gnr]
        for subnr in list(g.subs):
            sg = g.subs[subnr]
            before = len(sg.recs)
            sg.recs = [r for r in sg.recs if r[0] not in pdbids]
            removed += before - len(sg.recs)
            if not sg.recs:
                del g.subs[subnr]
        if not g.subs:
            del groups[gnr]
    return removed


# ---------------------------------------------------------------- main

def read_targets(fn):
    targets = []
    for line in open_text(fn):
        tokens = [t for t in re.split(r'[,\s]+', line.split('#', 1)[0].strip()) if t]
        if tokens:
            chains = [c for t in tokens[1:] for c in t.split(CHAIN_SEP) if c]
            targets.append((tokens[0].lower(), chains or None))
    return targets


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true", help="cluster everything from scratch")
    ap.add_argument("-a", "--add", help="file with pdbid[,chains] per line to add")
    ap.add_argument("--add-missing", action="store_true", help="add all JSON entries not yet in the cluster files")
    ap.add_argument("--remove", help="file with PDB IDs to remove (e.g. obsoleted entries)")
    ap.add_argument("--given-chains-only", action="store_true")
    ap.add_argument("-n", "--nproc", type=int, default=max(1, cpu_count() - 1))
    ap.add_argument("--json", nargs="+", help="override GRAPHQL_JSONS")
    ap.add_argument("--clusters-in", help="override CLUSTERS_IN ({type} = RNA/DNA)")
    ap.add_argument("--clusters-out", help="override CLUSTERS_OUT ({type} = RNA/DNA)")
    args = ap.parse_args()
    global GRAPHQL_JSONS, CLUSTERS_IN, CLUSTERS_OUT
    GRAPHQL_JSONS = args.json or GRAPHQL_JSONS
    CLUSTERS_IN = args.clusters_in or CLUSTERS_IN
    CLUSTERS_OUT = args.clusters_out or CLUSTERS_OUT

    entries = load_json(GRAPHQL_JSONS)
    log(f"{len(entries)} entries in {', '.join(GRAPHQL_JSONS)}")
    remove = set(l.split()[0].lower() for l in open_text(args.remove) if l.strip()) if args.remove else set()
    os.makedirs(os.path.dirname(CLUSTERS_OUT.format(type="X")) or ".", exist_ok=True)

    for ptype in TYPES:
        multiresol, nonclustered = [], []
        if args.full:
            groups = full_clustering(OrderedDict((k, v) for k, v in entries.items() if k not in remove),
                                     ptype, args.nproc, multiresol, nonclustered)
            prot, changes = {}, []
        else:
            groups = read_clusters(CLUSTERS_IN.format(type=ptype), ptype)
            if remove:
                log(f"{ptype}: removed {remove_entries(groups, remove)} records of {len(remove)} entries")
            present = {r[0] for g in groups.values() for sg in g.subs.values() for r in sg.recs}
            targets = read_targets(args.add) if args.add else []
            if args.add_missing:
                targets += [(p, None) for p in entries if p not in present and p not in remove]
            prot, changes = add_entries(groups, entries, targets, ptype, args.nproc,
                                        args.given_chains_only, multiresol, nonclustered)
        out = CLUSTERS_OUT.format(type=ptype)
        write_clusters(out, ptype, groups, prot)
        log(f"{ptype}: {len(groups)} groups written to {out}; {len(changes)} changes")
        for c in changes[:50]:
            log("  " + c)
        if multiresol:
            log(f"(Warning) {len(multiresol)} entries with multiple resolutions (first one used)")


if __name__ == "__main__":
    main()
