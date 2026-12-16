#!/usr/bin/env python3
"""
Clashscore per chain, from wwPDB validation reports.

    clashscore = number of clashes * 1000 / number of atoms (hydrogens included)

Where the numbers come from:
  - clashes:      validation file, _pdbx_vrpt_instance_clashes
                  (each clash is listed twice there, once for each atom,
                   both halves share the same "cid" - we count each cid once).
                  All clashes with at least one atom in the chain are counted
                  (partner in the same chain, another chain, a ligand or water).
  - heavy atoms:  model file, _atom_site (waters are not counted; atoms with
                  altlocs are counted once per altloc, as the wwPDB does)
  - hydrogens, two methods:
      "reduce"    _pdbx_vrpt_model_instance_geometry.num_H_reduce, i.e. the
                  hydrogens the wwPDB added with Reduce - the same hydrogens the
                  clashes were found with. For residues with altlocs this
                  per-residue number misses the hydrogens on shared atoms
                  (altloc '.'); these are added from the gemmi method.
      "gemmi"     hydrogens built by us from the PDB Chemical Component
                  Dictionary (CCD), with the code in gemmi_addH/rna_h_counts.py.

Only the first model is used.

Use from another script:
    import clashscore_per_chain
    info = clashscore_per_chain.entry_info("7k00")       # method, clashscore
    cs = clashscore_per_chain.chain_clashscore("7k00", "a")
    cs["clashscore_reduce"], cs["clashscore_gemmi"]

Or run it on its own (writes a TSV, see SETTINGS):
    .gemmi_venv/bin/python clashscore_per_chain.py RNA_list_XRay_sel.csv
"""

import csv
import os
import sys
import types
from collections import Counter

import gemmi


# =============================================================================
# SETTINGS
# =============================================================================

# Copy (2026-12-06) of clashscore_per_chain.py of the original UCQS scoring scripts.
# Changes: the file locations below are
# defaults that the calling script overrides with configure(); rna_h_counts is
# imported from this lib/ directory.
#
# Where to look for the files. The templates are tried in order and the first
# file that exists is used.
#   {pdb_id}  is replaced by the id in lower case, e.g. 100d
#   {middle}  is replaced by the two middle characters of the id, e.g. 00
VALIDATION_FILE_TEMPLATES = [
    "validation_reports/{pdb_id}_validation.cif.gz",
    "validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.cif.gz",
]

MODEL_FILE_TEMPLATES = [
    "cif/{pdb_id}.cif.gz",
    "cif/{middle}/{pdb_id}.cif.gz",
]

# PDB Chemical Component Dictionary - needed for the gemmi hydrogens.
CCD_FILE = "components.cif.gz"

# Output of the stand-alone run.
OUTPUT_FILE = "clashscore_per_chain.tsv"

# Columns of the input CSV (counted from 0) used by the stand-alone run.
PDB_COLUMN = 3       # e.g. 1bna
CHAINS_COLUMN = 5    # e.g. A_B  (auth chain ids separated by "_")


def configure(validation_templates=None, model_templates=None, ccd_file=None):
    """Set the file locations (called by the script that imports this module)."""
    global VALIDATION_FILE_TEMPLATES, MODEL_FILE_TEMPLATES, CCD_FILE
    if validation_templates is not None:
        VALIDATION_FILE_TEMPLATES = list(validation_templates)
    if model_templates is not None:
        MODEL_FILE_TEMPLATES = list(model_templates)
    if ccd_file is not None:
        CCD_FILE = ccd_file


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rna_h_counts  # noqa: E402  (the copy in this lib/ directory)
import pdbid  # noqa: E402  (classic and extended PDB IDs, directory layout)


def log(message):
    """Messages go to stderr, so they don't mix with the CSV on stdout."""
    print(message, file=sys.stderr)


# =============================================================================
# FINDING FILES
# =============================================================================

def find_file(templates, pdb_id):
    """Return the first path from the templates that exists, or None.
    Templates may use {prefix}, {middle}, {pdb_id}, {id8}, {short} (see pdbid.py), so
    classic (1abc) and extended (pdb_0001abcd / 0001abcd) IDs are both found."""
    return pdbid.find_file(templates, pdb_id)


# =============================================================================
# READING THE VALIDATION FILE
# =============================================================================

def to_int(value):
    """CIF values '?' and '.' mean 'nothing' - we treat them as 0."""
    if value in ("?", "."):
        return 0
    return int(value)


def read_validation(path):
    block = gemmi.cif.read(path).sole_block()
    data = {}

    data["method"] = gemmi.cif.as_string(block.find_value("_pdbx_vrpt_exptl.method") or "?")
    # NMR reports have clashscore_full_length instead of clashscore
    data["clashscore"] = (block.find_value("_pdbx_vrpt_summary_geometry.clashscore")
                          or block.find_value("_pdbx_vrpt_summary_geometry.clashscore_full_length"))
    data["total_H_reduce"] = to_int(
        block.find_value("_pdbx_vrpt_summary_geometry.num_H_reduce") or "?")
    # resolution: X-ray (diffraction) or EM; NMR has none
    data["resolution"] = (block.find_value("_pdbx_vrpt_summary_diffraction.PDB_resolution_high")
                          or block.find_value("_pdbx_vrpt_summary_em.EMDB_resolution"))
    data["Rfree"] = block.find_value("_pdbx_vrpt_summary_diffraction.PDB_Rfree")

    # EM: average residue inclusion and Q_score (average over the atoms of
    # the chain) per (auth chain, entity), first model
    data["average_residue_inclusion"] = {}
    data["chain_Q_score"] = {}
    table = block.find("_pdbx_vrpt_summary_entity_fit_to_map.",
                       ["PDB_model_num", "entity_id", "auth_asym_id",
                        "average_residue_inclusion", "?Q_score"])
    for row in table:
        if row[0] != "1":
            continue
        if row[3] not in "?.":
            data["average_residue_inclusion"][(row[2], row[1])] = float(row[3])
        if row.has(4) and row[4] not in "?.":
            data["chain_Q_score"][(row[2], row[1])] = float(row[4])

    entity_type = {}
    for row in block.find("_pdbx_vrpt_entity.", ["id", "type"]):
        entity_type[row[0]] = row[1]

    # instance = one residue (or one altloc of a residue) in one model
    instances = {}
    table = block.find("_pdbx_vrpt_model_instance.",
                       ["id", "PDB_model_num", "entity_id", "label_asym_id",
                        "auth_asym_id", "auth_seq_id", "PDB_ins_code",
                        "label_comp_id", "label_alt_id"])
    for row in table:
        if row[1] != "1":
            continue  # first model only
        instances[row[0]] = {
            "entity": row[2],
            "type": entity_type.get(row[2], "?"),
            "label_asym": row[3],
            "auth_asym": row[4],
            "auth_seq": row[5],
            "ins_code": "" if row[6] in "?." else row[6],
            # same key as for model residues, see residue_key()
            "residue": (row[3], row[5], "" if row[6] in "?." else row[6], row[7]),
            "altloc": row[8],
            "H_reduce": 0,
            # fit to density (X-ray) / map (EM); None when not in the file
            "RSCC": None,
            "RSR": None,
            "Q_score": None,
        }
    for row in block.find("_pdbx_vrpt_model_instance_geometry.",
                          ["instance_id", "num_H_reduce"]):
        if row[0] in instances:
            instances[row[0]]["H_reduce"] = to_int(row[1])
    for row in block.find("_pdbx_vrpt_model_instance_density.",
                          ["instance_id", "?RSRCC", "?RSR"]):
        if row[0] in instances:
            if row.has(1) and row[1] not in "?.":
                instances[row[0]]["RSCC"] = float(row[1])
            if row.has(2) and row[2] not in "?.":
                instances[row[0]]["RSR"] = float(row[2])
    for row in block.find("_pdbx_vrpt_model_instance_map_fitting.",
                          ["instance_id", "?Q_score"]):
        if row[0] in instances and row.has(1) and row[1] not in "?.":
            instances[row[0]]["Q_score"] = float(row[1])
    data["instances"] = instances

    # clashes: cid -> instance ids
    halves = {}
    for row in block.find("_pdbx_vrpt_instance_clashes.", ["cid", "instance_id"]):
        if row[1] in instances:
            halves.setdefault(row[0], []).append(row[1])
    data["clashes"] = list(halves.values())
    return data


# =============================================================================
# THE MODEL FILE AND THE GEMMI HYDROGENS
# =============================================================================

_ccd = None


def get_ccd():
    """Read the CCD only once, and only when it is first needed (it is big)."""
    global _ccd
    if _ccd is None:
        _ccd = rna_h_counts.Ccd(CCD_FILE)
    return _ccd


def residue_key(residue):
    return (residue.subchain, str(residue.seqid.num),
            residue.seqid.icode.strip(), residue.name)


def has_altlocs(residue):
    for atom in residue:
        if atom.altloc != "\0":
            return True
    return False


def gemmi_hydrogens(entry, residue):
    """
    Build hydrogens for one residue (the residue itself is not changed).
    Returns (all hydrogens, hydrogens without altloc), or None if the
    residue is not in the CCD.
    """
    template = get_ccd().get(residue.name)
    if template is None:
        return None
    hydrogens = rna_h_counts.compute_hydrogens(
        residue, template, entry["neighbors"], entry["model"],
        types.SimpleNamespace(acid_h=False), Counter())
    shared = 0
    for h in hydrogens:
        if h.altloc == "\0":
            shared += 1
    return len(hydrogens), shared


# =============================================================================
# ONE ENTRY (read once, then kept in memory)
# =============================================================================

_models = {}


def load_model(pdb_id):
    """
    The model file (first model, neighbor search for the gemmi hydrogens),
    or None if it is not found. Does not need the validation file.
    """
    pdb_id = pdb_id.lower()
    if pdb_id not in _models:
        model = None
        model_path = find_file(MODEL_FILE_TEMPLATES, pdb_id)
        if model_path is not None:
            structure = gemmi.read_structure(model_path)
            structure.setup_entities()
            model = {"structure": structure, "model": structure[0]}
            model["neighbors"] = gemmi.NeighborSearch(
                model["model"], structure.cell, 5).populate(include_h=False)
        _models[pdb_id] = model
    return _models[pdb_id]


_entries = {}


def load_entry(pdb_id):
    pdb_id = pdb_id.lower()
    if pdb_id in _entries:
        return _entries[pdb_id]

    entry = None
    validation_path = find_file(VALIDATION_FILE_TEMPLATES, pdb_id)
    if validation_path is None:
        log(f"{pdb_id}: validation file not found")
    elif load_model(pdb_id) is None:
        log(f"{pdb_id}: model file not found")
    else:
        entry = read_validation(validation_path)
        entry["model"] = load_model(pdb_id)["model"]
        entry["neighbors"] = load_model(pdb_id)["neighbors"]
        repair_reduce_hydrogens(pdb_id, entry)
    _entries[pdb_id] = entry
    return entry


def repair_reduce_hydrogens(pdb_id, entry):
    """
    For a residue with altlocs the validation file has one instance per
    altloc, and each counts only that altloc's hydrogens. The hydrogens on
    shared atoms (altloc '.') are not in any of them. Here we count those
    shared hydrogens with gemmi and remember them per residue.

    Then we check: per-residue Reduce hydrogens + repairs should equal the
    whole-entry num_H_reduce.
    """
    instances_per_residue = Counter()
    for inst in entry["instances"].values():
        instances_per_residue[inst["residue"]] += 1

    entry["repair"] = {}   # residue key -> hydrogens to add
    for chain in entry["model"]:
        for residue in chain:
            key = residue_key(residue)
            if (residue.is_water() or not has_altlocs(residue)
                    or instances_per_residue[key] < 2):
                continue
            result = gemmi_hydrogens(entry, residue)
            if result is None:
                log(f"{pdb_id}: {residue.name} not in CCD, its shared H are not repaired")
            else:
                entry["repair"][key] = result[1]

    per_residue = sum(inst["H_reduce"] for inst in entry["instances"].values())
    repaired = per_residue + sum(entry["repair"].values())
    if repaired != entry["total_H_reduce"]:
        log(f"{pdb_id}: WARNING Reduce hydrogens: per residue {per_residue}, "
            f"after altloc repair {repaired}, whole entry {entry['total_H_reduce']}")


# =============================================================================
# WHAT OTHER SCRIPTS USE
# =============================================================================

def entry_info(pdb_id):
    """
    Whole-entry values from the validation file (as text, None when missing):
    method, clashscore, resolution, Rfree.
    """
    entry = load_entry(pdb_id)
    if entry is None:
        return None
    return {"method": entry["method"], "clashscore": entry["clashscore"],
            "resolution": entry["resolution"], "Rfree": entry["Rfree"]}


def chain_residues(pdb_id, auth_chain):
    """
    Residues (validation 'instances', first model) of one auth chain.

    An auth chain can contain several entities (e.g. the polymer, ligands and
    waters with the same chain letter); we take the polymer entity with the
    most residues (waters are not polymer, so they are never chosen).

    Returns (entity id, list of instances) or (None, []). Each instance is a
    dictionary with e.g. "auth_seq", "ins_code", "RSCC", "RSR", "Q_score"
    (None when the value is not in the file). Residues with altlocs appear
    once per altloc.
    """
    entry = load_entry(pdb_id)
    if entry is None:
        return None, []
    per_entity = {}
    for inst in entry["instances"].values():
        if inst["auth_asym"] == auth_chain and inst["type"] == "polymer":
            per_entity.setdefault(inst["entity"], []).append(inst)
    if not per_entity:
        return None, []
    best = max(per_entity, key=lambda entity: len(per_entity[entity]))
    return best, per_entity[best]


def average_residue_inclusion(pdb_id, auth_chain, entity):
    """EM only: average residue inclusion of the chain, or None."""
    entry = load_entry(pdb_id)
    if entry is None:
        return None
    return entry["average_residue_inclusion"].get((auth_chain, entity))


def chain_Q_score(pdb_id, auth_chain, entity):
    """EM only: Q_score of the whole chain (average over its atoms), or None."""
    entry = load_entry(pdb_id)
    if entry is None:
        return None
    return entry["chain_Q_score"].get((auth_chain, entity))


def chain_atoms(pdb_id, auth_chain, entity_id):
    """
    For a per-chain clashscore without the validation file (e.g. clashes and
    Reduce hydrogens from the JSON): the polymer (auth chain + entity id) in
    the model file. Returns (heavy atoms, shared hydrogens), or None if the
    model file or the entity is not found.
      heavy atoms:       counted as in compute_chain() (no waters, atoms with
                         altlocs once per altloc)
      shared hydrogens:  {(auth seq, ins code): number} for residues with
                         altlocs - the hydrogens on atoms without altloc
                         (gemmi), which per-altloc Reduce counts miss (see
                         repair_reduce_hydrogens())
    """
    model = load_model(pdb_id)
    if model is None:
        log(f"{pdb_id}: model file not found")
        return None
    entity = model["structure"].get_entity(entity_id)
    if entity is None:
        log(f"{pdb_id}: no entity {entity_id} in the model file")
        return None
    subchains = set(entity.subchains)

    heavy = 0
    shared = {}
    for chain in model["model"]:
        if chain.name != auth_chain:
            continue
        for residue in chain:
            if residue.subchain not in subchains or residue.is_water():
                continue
            for atom in residue:
                if not atom.is_hydrogen():
                    heavy += 1
            if has_altlocs(residue):
                result = gemmi_hydrogens(model, residue)
                if result is None:
                    log(f"{pdb_id}: {residue.name} not in CCD, its shared H are not repaired")
                else:
                    shared[(str(residue.seqid.num), residue.seqid.icode.strip())] = result[1]
    return heavy, shared


def is_em(pdb_id):
    info = entry_info(pdb_id)
    return info is not None and "electron" in info["method"].lower()


_chains = {}


def chain_clashscore(pdb_id, auth_chain):
    """
    Clashscores of the polymer part of one chain (auth chain id, e.g. "a"),
    or None if it can't be computed. Ligands and waters that share the auth
    chain id are not part of it.
    """
    key = (pdb_id.lower(), auth_chain)
    if key not in _chains:
        _chains[key] = compute_chain(pdb_id.lower(), auth_chain)
    return _chains[key]


def compute_chain(pdb_id, auth_chain):
    entry = load_entry(pdb_id)
    if entry is None:
        return None

    # label_asym_id(s) of the polymer with this auth chain id
    label_asyms = set()
    for inst in entry["instances"].values():
        if inst["auth_asym"] == auth_chain and inst["type"] == "polymer":
            label_asyms.add(inst["label_asym"])
    if not label_asyms:
        log(f"{pdb_id}: no polymer chain {auth_chain} in the validation file")
        return None

    # clashes with at least one atom in the chain
    clashes = 0
    for halves in entry["clashes"]:
        for instance_id in halves:
            if entry["instances"][instance_id]["label_asym"] in label_asyms:
                clashes += 1
                break

    # Reduce hydrogens
    h_reduce = 0
    for inst in entry["instances"].values():
        if inst["label_asym"] in label_asyms:
            h_reduce += inst["H_reduce"]

    # heavy atoms, gemmi hydrogens, altloc repair of the Reduce hydrogens
    heavy = 0
    h_gemmi = 0
    gemmi_complete = True
    for chain in entry["model"]:
        for residue in chain:
            if residue.subchain not in label_asyms or residue.is_water():
                continue
            for atom in residue:
                if not atom.is_hydrogen():
                    heavy += 1
            h_reduce += entry["repair"].get(residue_key(residue), 0)
            result = gemmi_hydrogens(entry, residue)
            if result is None:
                log(f"{pdb_id}: {residue.name} not in CCD, chain {auth_chain} "
                    f"has no gemmi clashscore")
                gemmi_complete = False
            else:
                h_gemmi += result[0]

    result = {
        "clashes": clashes,
        "heavy_atoms": heavy,
        "H_reduce": h_reduce,
        "H_gemmi": h_gemmi if gemmi_complete else None,
        "clashscore_reduce": None,
        "clashscore_gemmi": None,
    }
    if heavy + h_reduce > 0:
        result["clashscore_reduce"] = clashes * 1000 / (heavy + h_reduce)
    if gemmi_complete and heavy + h_gemmi > 0:
        result["clashscore_gemmi"] = clashes * 1000 / (heavy + h_gemmi)
    return result


# =============================================================================
# STAND-ALONE RUN: input CSV -> TSV
# =============================================================================

def fmt(value):
    """Number with 2 decimals, or empty when missing."""
    if value is None:
        return ""
    return f"{value:.2f}"


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: clashscore_per_chain.py input.csv")

    header = ["pdb_id", "chain", "method", "clashscore_validation", "clashes",
              "heavy_atoms", "H_reduce", "clashscore_reduce", "H_gemmi",
              "clashscore_gemmi"]
    rows = []
    done = set()
    with open(sys.argv[1], newline="") as f:
        for line in csv.reader(f):
            pdb_id = line[PDB_COLUMN].lower()
            for chain in line[CHAINS_COLUMN].split("_"):
                if (pdb_id, chain) in done:
                    continue
                done.add((pdb_id, chain))
                log(f"{pdb_id} {chain}")
                info = entry_info(pdb_id)
                cs = chain_clashscore(pdb_id, chain)
                if info is None or cs is None:
                    continue
                rows.append([pdb_id, chain, info["method"], info["clashscore"],
                             cs["clashes"], cs["heavy_atoms"], cs["H_reduce"],
                             fmt(cs["clashscore_reduce"]),
                             "" if cs["H_gemmi"] is None else cs["H_gemmi"],
                             fmt(cs["clashscore_gemmi"])])

    with open(OUTPUT_FILE, "w") as out:
        out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join(str(value) for value in row) + "\n")
    log(f"written: {OUTPUT_FILE} ({len(rows)} chains)")


if __name__ == "__main__":
    main()
