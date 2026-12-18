#!/usr/bin/env python3
"""
UCQS (unified chain quality score) of every polymer chain of the given PDB
entries - one script for RNA, DNA and protein chains from X-ray and cryo-EM
structures; the polymer type and the method are detected per chain/entry.

    UCQS = s * (resolution + sum_i w_i * m_i)

with the weights w_i and scaling factors s of Supplementary Table S2 of the
DataNAut paper (in preparation; RNA X-ray structures as the reference, s = 1).
Q-score, average residue inclusion and RSCC enter as 1 - x. Lower is better.

Merged from the original UCQS scoring scripts of the DataNAut paper (X-ray and cryo-EM;
not part of this repository): each value is
looked for in several files, in this order:

    1. wwPDB validation XML report   (VALIDATION_XML_TEMPLATES)
    2. wwPDB validation mmCIF report (VALIDATION_CIF_TEMPLATES)
    3. model mmCIF                   (MODEL_CIF_TEMPLATES)
    4. penalty value: 100 for resolution and clashscore, 1 for Rfree,
       -1 for RSCC, Q-score and average residue inclusion, 40 for RSR

The per-chain values (RSCC/RSR averages over observed residues, Q-score average,
average residue inclusion, fraction of unobserved residues, per-chain clashscore
with fallback to the clashscore of the whole entry) are computed exactly as in
those scripts; see their documentation. Residues whose atoms all have occupancy 0
count as unobserved.

Differences to the original scoring scripts:
  - the XML report is parsed directly (they read a JSON converted from it);
  - the weights are those of Supplementary Table S2 (the scripts contain an
    older set), and the scaling factor is applied here (UCQS column);
  - chains, polymer types and sequence lengths come from the model mmCIF, not
    from an input table; one run handles all polymer types and both methods;
  - method other than cryo-EM (X-ray, but also NMR, neutron, ...) uses the X-ray
    formula, as the "nonEM" score files of the DataNAut paper did; for methods without
    resolution and map/density fit the value is dominated by the penalties.

Entries without any validation report (neither XML nor mmCIF) are skipped, except
those listed in --no-report-ok (validation_tracker.py: reports overdue for more than
NO_REPORT_DAYS): their chains are scored from the model mmCIF alone, with the penalty
values for all validation metrics (fit_remark "no validation report").

Usage:
    ucqs_scores.py [-j JOBS] [-o OUT.csv] [--status STATUS.csv] [--no-report-ok IDS2] IDS
IDS: a file with one PDB ID per line (all polymer chains are scored), or with
"pdbid chain" per line (only those auth chains).
STATUS.csv: per entry pdbid, status, method, release date (first revision of the model
mmCIF); status: scored, scored_without_report, no_report (skipped), no_model, failed
(a report exists, but no chain could be scored).
Messages and the summary of value sources go to stderr.
"""

import argparse
import csv
import gzip
import os
import sys
import traceback
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import gemmi

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib"))
import clashscore_per_chain  # noqa: E402
from gzio import open_text  # noqa: E402  (.gz files read/written compressed)
import pdbid as pdbid_util  # noqa: E402  (classic and extended PDB IDs)
import params  # noqa: E402  (--set NAME=VALUE overrides of the PARAMETERS)

# =============================================================================
# PARAMETERS
# =============================================================================

# File locations; the first existing file is used, an empty list = source not used.
# Placeholders (lib/pdbid.py): {pdb_id} = 1ehz for classic IDs, the 8-character form
# (0001abcd) for extended ones; {middle} = eh / bc; {prefix} = 0000 / 0001;
# {id8} = 00001ehz / 0001abcd.
VALIDATION_XML_TEMPLATES = [
    "/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.xml.gz",
]
VALIDATION_CIF_TEMPLATES = [
    "/path/to/pdb/validation_reports/{middle}/{pdb_id}/{pdb_id}_validation.cif.gz",
]
MODEL_CIF_TEMPLATES = [
    "/path/to/pdb/cif/{middle}/{pdb_id}.cif.gz",
]
# PDB Chemical Component Dictionary (hydrogens for the per-chain clashscore)
CCD_FILE = "/path/to/components.cif.gz"

# Weights (Supplementary Table S2). X-ray: Rfree, 1-RSCC, RSR; cryo-EM:
# 1-Q-score, 1-average residue inclusion; both: fraction unobserved, clashscore.
WEIGHTS = {
    ("RNA", "X-ray"):       dict(Rfree=20.99, RSCC=6.863, RSR=19.52, fraction_unobs=5.215, clashscore=0.052),
    ("RNA", "cryo-EM"):     dict(Q_score=2.901, res_incl=2.150, fraction_unobs=1.966, clashscore=0.056),
    ("DNA", "X-ray"):       dict(Rfree=17.02, RSCC=8.827, RSR=19.86, fraction_unobs=12.77, clashscore=0.042),
    ("DNA", "cryo-EM"):     dict(Q_score=2.630, res_incl=1.941, fraction_unobs=1.337, clashscore=0.037),
    ("protein", "X-ray"):   dict(Rfree=16.48, RSCC=15.00, RSR=20.83, fraction_unobs=9.934, clashscore=0.076),
    ("protein", "cryo-EM"): dict(Q_score=3.077, res_incl=2.174, fraction_unobs=2.146, clashscore=0.061),
}
# Scaling factors s (Supplementary Table S2; mode matching to RNA X-ray)
FACTORS = {("RNA", "X-ray"): 1.0, ("RNA", "cryo-EM"): 2.101, ("DNA", "X-ray"): 1.150,
           ("DNA", "cryo-EM"): 2.021, ("protein", "X-ray"): 1.177, ("protein", "cryo-EM"): 2.011}

# Penalty values for missing data
PENALTY = dict(resolution=100.0, clashscore=100.0, Rfree=1.0, RSCC=-1.0, RSR=40.0,
               Q_score=-1.0, res_incl=-1.0)

# Exit with an error (the weekly driver then stops) if more than this fraction of the
# entries that have a validation report get no score (entries without a report only warn)
MAX_UNSCORED_FRACTION = 0.2

# Chains of DNA/RNA hybrid entities are scored as DNA if at least this fraction of the
# nucleotides of their sequence (deoxyribo- + ribonucleotides known to gemmi) are
# deoxyribonucleotides, otherwise as RNA (majority rule, 2026-12-12; was 0.9 of the whole
# sequence). Entities typed RNA or DNA are always scored as RNA or DNA.
DNA_FRACTION = 0.5

# =============================================================================

OUTPUT_HEADER = ["pdbid", "auth_chain", "label_asym_id", "entity_id", "polymer_type", "score_type",
                 "method", "score_method", "resolution", "Rfree", "RSCC", "RSR", "Q_score",
                 "average_res_incl", "chain_Q_score", "len_residues", "len_seq", "fraction_unobs",
                 "chain_clash", "clash_remark", "clashscore_entry", "fit_remark",
                 "composite", "scale_factor", "UCQS"]

# where each value came from (per process; summed in main)
sources = defaultdict(Counter)
zero_occupancy_count = [0]
# entries that may be scored without a validation report (--no-report-ok; set before the
# worker processes are started)
no_report_ok = set()


def warn(message):
    print(message, file=sys.stderr)


def value_or_none(value):
    """Values that mean 'nothing' in XML or cif files become None."""
    if value is None or value in ("", "?", ".", "NotAvailable"):
        return None
    return value


def first_found(what, name, candidates):
    """(value, source) of the first candidate that is not None; values may be callables."""
    for source, value in candidates:
        if callable(value):
            value = value()
        if value is not None:
            sources[what][source] += 1
            if source != "xml":
                warn(what + " for " + name + " not in XML, taken from " + source)
            return value, source
    sources[what]["default"] += 1
    return None, None


def find_file(templates, pdbid):
    return pdbid_util.find_file(templates, pdbid)


# =============================================================================
# 1. VALIDATION XML (same structure as the JSON the original scripts read:
#    attribute names prefixed with '@', clashes as a 'clash' list per subgroup)
# =============================================================================

def read_xml(pdbid):
    path = find_file(VALIDATION_XML_TEMPLATES, pdbid)
    if path is None:
        warn("validation XML for " + pdbid + " not found")
        return None
    validation = {"Entry": {}, "ModelledEntityInstance": [], "ModelledSubgroup": []}
    try:
        with gzip.open(path) if path.endswith(".gz") else open(path, "rb") as f:
            for _, elem in ET.iterparse(f, events=("end",)):
                tag = elem.tag
                if tag == "Entry":
                    validation["Entry"] = {"@" + k: v for k, v in elem.attrib.items()}
                elif tag == "ModelledEntityInstance":
                    validation["ModelledEntityInstance"].append({"@" + k: v for k, v in elem.attrib.items()})
                elif tag == "ModelledSubgroup":
                    rec = {"@" + k: v for k, v in elem.attrib.items()}
                    rec["clash"] = [{"@" + k: v for k, v in c.attrib.items()} for c in elem.findall("clash")]
                    validation["ModelledSubgroup"].append(rec)
                    elem.clear()
    except Exception as e:
        warn("validation XML for " + pdbid + " not readable: " + str(e))
        return None
    return validation


def xml_entry(validation):
    e = validation["Entry"]
    return {"resolution": value_or_none(e.get("@PDB-resolution")),
            "clashscore": value_or_none(e.get("@clashscore")),
            "Rfree": value_or_none(e.get("@PDB-Rfree"))}


def residue_key(resnum, icode, altcode, resname):
    """The same residue has the same key in the XML and the validation cif."""
    icode = "" if icode.strip() in ("", "?", ".") else icode.strip()
    altcode = "" if altcode.strip() in ("", "?", ".") else altcode.strip()
    return (resnum, icode, altcode, resname)


def xml_chain(validation, chain):
    """(entity, residues, average residue inclusion, chain Q-score) or None."""
    instances = validation["ModelledEntityInstance"]
    subgroups = [r for r in validation["ModelledSubgroup"] if r.get("@model") == "1"]
    ents = set(r["@ent"] for r in instances if r.get("@chain") == chain)
    if not ents:
        return None
    ent_counts = Counter(r["@ent"] for r in subgroups if r.get("@chain") == chain)
    entity = max(ents, key=lambda e: ent_counts[e])
    res_incl = chain_Q = None
    for r in instances:
        if r.get("@chain") == chain and r["@ent"] == entity and r.get("@model") == "1":
            res_incl = value_or_none(r.get("@average_residue_inclusion"))
            chain_Q = value_or_none(r.get("@Q_score"))
    residues = []
    for r in subgroups:
        if r.get("@chain") == chain and r["@ent"] == entity:
            residues.append({"key": residue_key(r["@resnum"], r["@icode"], r["@altcode"], r["@resname"]),
                             "resnum": r["@resnum"] + r["@icode"],
                             "RSCC": value_or_none(r.get("@rscc")),
                             "RSR": value_or_none(r.get("@rsr")),
                             "Q_score": value_or_none(r.get("@Q_score"))})
    return entity, residues, res_incl, chain_Q


def xml_chain_clashscore(pdbid, validation, chain, entity):
    """Per-chain clashscore from the XML (clashes, Reduce H) + model cif (heavy atoms)."""
    if value_or_none(validation["Entry"].get("@clashscore")) is None:
        return None
    cids, hydrogens, records = set(), 0, Counter()
    for r in validation["ModelledSubgroup"]:
        if r.get("@model") != "1" or r.get("@chain") != chain or r["@ent"] != entity:
            continue
        h = value_or_none(r.get("@num-H-reduce"))
        if h is None:
            warn("no Reduce hydrogens in the XML for residue " + r["@resnum"] + " of " + pdbid + " " + chain)
            return None
        hydrogens += int(h)
        for clash in r["clash"]:
            cids.add(clash["@cid"])
        records[(r["@resnum"], r["@icode"].strip())] += 1
    atoms = clashscore_per_chain.chain_atoms(pdbid, chain, entity)
    if atoms is None:
        return None
    heavy, shared = atoms
    for key, count in records.items():
        if count > 1:
            hydrogens += shared.get(key, 0)
    if heavy + hydrogens == 0:
        return None
    return len(cids) * 1000.0 / (heavy + hydrogens)


# =============================================================================
# 2. VALIDATION CIF (clashscore_per_chain.py)
# =============================================================================

def vcif_entry(pdbid):
    info = clashscore_per_chain.entry_info(pdbid)
    if info is None:
        return None
    return {"resolution": value_or_none(info["resolution"]),
            "clashscore": value_or_none(info["clashscore"]),
            "Rfree": value_or_none(info["Rfree"]),
            "method": value_or_none(info["method"])}


def vcif_chain(pdbid, chain):
    entity, instances = clashscore_per_chain.chain_residues(pdbid, chain)
    if not instances:
        return None
    residues = [{"key": residue_key(i["auth_seq"], i["ins_code"], i["altloc"], i["residue"][3]),
                 "resnum": i["auth_seq"] + i["ins_code"],
                 "RSCC": i["RSCC"], "RSR": i["RSR"], "Q_score": i["Q_score"]} for i in instances]
    return (entity, residues, clashscore_per_chain.average_residue_inclusion(pdbid, chain, entity),
            clashscore_per_chain.chain_Q_score(pdbid, chain, entity))


def vcif_chain_clashscore(pdbid, chain):
    info = clashscore_per_chain.entry_info(pdbid)
    if info is None or info["clashscore"] is None:
        return None
    per_chain = clashscore_per_chain.chain_clashscore(pdbid, chain)
    return None if per_chain is None else per_chain["clashscore_reduce"]


# =============================================================================
# 3. MODEL CIF
# =============================================================================

def model_structure(pdbid):
    m = clashscore_per_chain.load_model(pdbid)
    return None if m is None else m["structure"]


def model_cif_value(pdbid, tags):
    path = find_file(MODEL_CIF_TEMPLATES, pdbid)
    if path is None:
        return None
    block = gemmi.cif.read(path).sole_block()
    for tag in tags:
        value = value_or_none(block.find_value(tag))
        if value is not None:
            return gemmi.cif.as_string(value)
    return None


def model_methods(pdbid):
    path = find_file(MODEL_CIF_TEMPLATES, pdbid)
    if path is None:
        return []
    block = gemmi.cif.read(path).sole_block()
    return [gemmi.cif.as_string(v) for v in block.find_values("_exptl.method")]


def model_release_date(pdbid):
    """Initial release date (first revision of the model mmCIF), '' if not known."""
    path = find_file(MODEL_CIF_TEMPLATES, pdbid)
    if path is None:
        return ""
    block = gemmi.cif.read(path).sole_block()
    dates = [gemmi.cif.as_string(v) for v in block.find_values("_pdbx_audit_revision_history.revision_date")]
    dates = [d for d in dates if value_or_none(d)]
    return min(dates) if dates else ""


def model_residues(structure, chain):
    """Residues of the polymer of a chain in the model (for entries without a report)."""
    polymer = structure[0][chain].get_polymer()
    return [{"key": residue_key(str(r.seqid.num), r.seqid.icode, "", r.name),
             "resnum": str(r.seqid.num) + r.seqid.icode.strip(),
             "RSCC": None, "RSR": None, "Q_score": None} for r in polymer]


def zero_occupancy_residues(structure):
    found = set()
    for chain in structure[0]:
        for residue in chain:
            if all(atom.occ == 0 for atom in residue):
                found.add((chain.name, str(residue.seqid.num) + residue.seqid.icode.strip()))
    return found


def polymer_chains(structure):
    """[(auth chain, label_asym, entity id, polymer type, score type, sequence length)]."""
    out, seen = [], set()
    for chain in structure[0]:
        polymer = chain.get_polymer()
        if not polymer or chain.name in seen:
            continue
        entity = structure.get_entity_of(polymer)
        if entity is None:
            continue
        pt = entity.polymer_type
        seq = [gemmi.Entity.first_mon(m) for m in entity.full_sequence]
        if pt in (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD):
            ptype, stype = "protein", "protein"
        elif pt in (gemmi.PolymerType.Rna, gemmi.PolymerType.Dna, gemmi.PolymerType.DnaRnaHybrid):
            kinds = Counter()
            for name in seq:
                info = gemmi.find_tabulated_residue(name)
                kinds[info.kind if info else None] += 1
            na = kinds[gemmi.ResidueKind.DNA] + kinds[gemmi.ResidueKind.RNA]
            dna = kinds[gemmi.ResidueKind.DNA] / na if na else 0.0
            ptype = {gemmi.PolymerType.Rna: "RNA", gemmi.PolymerType.Dna: "DNA"}.get(pt, "DNA/RNA hybrid")
            stype = "DNA" if (pt == gemmi.PolymerType.Dna or dna >= DNA_FRACTION) and pt != gemmi.PolymerType.Rna else "RNA"
        else:
            continue
        seen.add(chain.name)
        out.append((chain.name, polymer.subchain_id(), entity.name, ptype, stype, len(seq)))
    return out


def method_class(methods):
    """cryo-EM if any method is electron microscopy, otherwise the X-ray formula."""
    text = " ".join(m.upper() for m in methods)
    return "cryo-EM" if "ELECTRON MICROSCOPY" in text else "X-ray"


# =============================================================================
# ONE CHAIN
# =============================================================================

def clashscore_for_chain(pdbid, chain, validation, x_chain, whole, whole_source):
    name = pdbid + " " + chain
    clash, source = first_found("clashscore (chain)", name, [
        ("xml", lambda: None if (validation is None or x_chain is None)
         else xml_chain_clashscore(pdbid, validation, chain, x_chain[0])),
        ("validation cif", lambda: vcif_chain_clashscore(pdbid, chain))])
    if clash is not None:
        return clash, "chain (" + source + ")"
    if whole is not None:
        sources["clashscore (whole for chain)"][whole_source] += 1
        warn("clashscore of " + name + " can't be computed, using the clashscore of the whole structure")
        return float(whole), "whole structure (" + whole_source + ")"
    sources["clashscore (whole for chain)"]["default"] += 1
    warn("clashscore not available for " + name + ", using " + str(PENALTY["clashscore"]))
    return PENALTY["clashscore"], "penalty"


def averaged(name, residues, x_chain, v_chain, what, default):
    """Average of a per-residue value over the observed residues + remark."""
    vres = {r["key"]: r for r in v_chain[1]} if v_chain is not None else {}
    total, from_vcif, missing = 0.0, 0, 0
    for r in residues:
        value = r[what]
        vr = vres.get(r["key"])
        if value is None and x_chain is not None and vr is not None and vr[what] is not None:
            value, from_vcif = vr[what], from_vcif + 1
        if value is None:
            total += default
            missing += 1
        else:
            total += float(value)
    key = what + " (residues)"
    if x_chain is None:
        sources[key]["validation cif"] += len(residues) - missing
    else:
        sources[key]["xml"] += len(residues) - missing - from_vcif
        sources[key]["validation cif"] += from_vcif
    sources[key]["default"] += missing
    if from_vcif:
        warn(what + " for " + str(from_vcif) + " residues of " + name + " not in XML, taken from validation cif")
    if missing:
        warn(what + " not available for " + str(missing) + " residues of " + name + ", using " + str(default))
    if not residues:
        return default, "no observed residues"
    remark = ("complete" if missing == 0 else "all missing" if missing == len(residues)
              else "missing " + str(missing) + " of " + str(len(residues)))
    return total / len(residues), remark


def process_chain(pdbid, validation, structure, zero_occ, chain_info, methods, method):
    chain, label_asym, entity_id, ptype, stype, len_seq = chain_info
    name = pdbid + " " + chain
    x_entry = xml_entry(validation) if validation is not None else None
    x_chain = xml_chain(validation, chain) if validation is not None else None
    v_entry = vcif_entry(pdbid)
    v_chain = vcif_chain(pdbid, chain) if v_entry is not None else None
    no_report = validation is None and v_entry is None
    if no_report and pdbid not in no_report_ok:
        warn("no validation XML and no validation cif for " + pdbid + ", skipped")
        return None

    res_tags = (['_em_3d_reconstruction.resolution', '_refine.ls_d_res_high', '_reflns.d_resolution_high']
                if method == "cryo-EM" else
                ['_refine.ls_d_res_high', '_reflns.d_resolution_high', '_em_3d_reconstruction.resolution'])
    resolution, _ = first_found("resolution", pdbid, [
        ("xml", x_entry and x_entry["resolution"]),
        ("validation cif", v_entry and v_entry["resolution"]),
        ("model cif", lambda: model_cif_value(pdbid, res_tags))])
    if resolution is None:
        resolution = PENALTY["resolution"]
        warn("resolution not available for " + pdbid + ", using " + str(resolution))
    resolution = float(resolution)

    clashscore, clash_source = first_found("clashscore", pdbid, [
        ("xml", x_entry and x_entry["clashscore"]),
        ("validation cif", v_entry and v_entry["clashscore"])])

    if x_chain is not None:
        entity, residues, res_incl_x, chain_Q_x = x_chain
    elif v_chain is not None:
        entity, residues, _, _ = v_chain
        res_incl_x = chain_Q_x = None
        warn("chain " + chain + " of " + pdbid + " not in XML, residues taken from validation cif")
    elif no_report:
        entity, residues = entity_id, model_residues(structure, chain)
        res_incl_x = chain_Q_x = None
        warn("no validation report for " + pdbid + ": chain " + chain + " scored with the penalty values")
    else:
        warn("chain " + chain + " not found in the validation reports of " + pdbid)
        return None

    observed = []
    for r in residues:
        if (chain, r["key"][0] + r["key"][1]) in zero_occ:
            zero_occupancy_count[0] += 1
        else:
            observed.append(r)
    residues = observed
    resnums = list(dict.fromkeys(r["resnum"] for r in residues))
    fraction_unobs = 0.0 if len_seq == len(resnums) else 1 - len(resnums) / len_seq

    chain_clash, clash_remark = clashscore_for_chain(pdbid, chain, validation, x_chain, clashscore, clash_source)
    w = WEIGHTS[(stype, method)]
    row = dict(pdbid=pdbid, auth_chain=chain, label_asym_id=label_asym, entity_id=entity_id,
               polymer_type=ptype, score_type=stype, method=";".join(methods), score_method=method,
               resolution="%g" % resolution, len_residues=len(residues), len_seq=len_seq,
               fraction_unobs="%.5f" % fraction_unobs, chain_clash="%.2f" % chain_clash,
               clash_remark=clash_remark, clashscore_entry="" if clashscore is None else clashscore,
               Rfree="", RSCC="", RSR="", Q_score="", average_res_incl="", chain_Q_score="")

    if method == "X-ray":
        Rfree, _ = first_found("Rfree", pdbid, [
            ("xml", x_entry and x_entry["Rfree"]),
            ("validation cif", v_entry and v_entry["Rfree"]),
            ("model cif", lambda: model_cif_value(pdbid, ['_refine.ls_R_factor_R_free']))])
        Rfree = PENALTY["Rfree"] if Rfree is None else float(Rfree)
        rscc, rr = averaged(name, residues, x_chain, v_chain, "RSCC", PENALTY["RSCC"])
        rsr, sr = averaged(name, residues, x_chain, v_chain, "RSR", PENALTY["RSR"])
        if rr == sr:
            fit_remark = rr if rr in ("complete", "no observed residues") else "RSCC and RSR " + rr
        else:
            fit_remark = "; ".join(f"{k} {v}" for k, v in (("RSCC", rr), ("RSR", sr)) if v != "complete")
        composite = (resolution + w["Rfree"] * Rfree + w["RSCC"] * (1 - rscc) + w["RSR"] * rsr
                     + w["fraction_unobs"] * fraction_unobs + w["clashscore"] * chain_clash)
        row.update(Rfree="%g" % Rfree, RSCC="%.5f" % rscc, RSR="%.5f" % rsr)
    else:
        res_incl_v = (clashscore_per_chain.average_residue_inclusion(pdbid, chain, entity)
                      if v_entry is not None else None)
        res_incl, _ = first_found("average residue inclusion", name,
                                  [("xml", res_incl_x), ("validation cif", res_incl_v)])
        res_incl = PENALTY["res_incl"] if res_incl is None else float(res_incl)
        chain_Q_v = clashscore_per_chain.chain_Q_score(pdbid, chain, entity) if v_entry is not None else None
        chain_Q, _ = first_found("Q_score (chain)", name, [("xml", chain_Q_x), ("validation cif", chain_Q_v)])
        q, fit_remark = averaged(name, residues, x_chain, v_chain, "Q_score", PENALTY["Q_score"])
        if q < 0:
            q = PENALTY["Q_score"]
        composite = (resolution + w["Q_score"] * (1 - q) + w["res_incl"] * (1 - res_incl)
                     + w["fraction_unobs"] * fraction_unobs + w["clashscore"] * chain_clash)
        row.update(Q_score="%.5f" % q, average_res_incl="%.5f" % res_incl,
                   chain_Q_score="" if chain_Q is None else "%.5f" % float(chain_Q))

    if no_report:
        fit_remark = "no validation report"
    factor = FACTORS[(stype, method)]
    row.update(fit_remark=fit_remark, composite="%.5f" % composite, scale_factor=factor,
               UCQS="%.3f" % (factor * composite))
    return row


# =============================================================================
# ONE ENTRY (run in a worker process)
# =============================================================================

def clear_caches():
    for cache in ("_models", "_entries", "_chains"):
        getattr(clashscore_per_chain, cache).clear()


def process_entry(item):
    pdbid, wanted = item
    sources.clear()
    zero_occupancy_count[0] = 0
    rows = []
    has_report = bool(find_file(VALIDATION_XML_TEMPLATES, pdbid) or find_file(VALIDATION_CIF_TEMPLATES, pdbid))
    status = dict(pdbid=pdbid, status="no_model", method="", release_date="")
    try:
        structure = model_structure(pdbid)
        if structure is None:
            warn("model cif for " + pdbid + " not found, skipped")
        else:
            v = vcif_entry(pdbid)
            methods = model_methods(pdbid) or ([v["method"]] if v and v["method"] else [])
            method = method_class(methods)
            status.update(method=";".join(methods), release_date=model_release_date(pdbid))
            validation = read_xml(pdbid)
            zero_occ = zero_occupancy_residues(structure)
            for info in polymer_chains(structure):
                if wanted and info[0] not in wanted:
                    continue
                try:
                    row = process_chain(pdbid, validation, structure, zero_occ, info, methods, method)
                    if row is not None:
                        rows.append(row)
                except Exception:
                    warn("error for " + pdbid + " " + info[0] + "\n" + traceback.format_exc())
            if rows:
                status["status"] = "scored" if has_report else "scored_without_report"
            else:
                status["status"] = "failed" if has_report else "no_report"
    except Exception:
        warn("error for " + pdbid + "\n" + traceback.format_exc())
        status["status"] = "failed"
    finally:
        clear_caches()
    return rows, {k: dict(c) for k, c in sources.items()}, zero_occupancy_count[0], status


def read_ids(path):
    entries = {}
    for line in open_text(path):
        f = line.split()
        if not f:
            continue
        pdbid = pdbid_util.display_id(f[0])
        entries.setdefault(pdbid, set())
        if len(f) > 1:
            entries[pdbid].add(f[1])
    return list(entries.items())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids")
    ap.add_argument("-o", "--output", default="-")
    ap.add_argument("-j", "--jobs", type=int, default=1)
    ap.add_argument("--status", help="per-entry status CSV")
    ap.add_argument("--no-report-ok", help="IDs that may be scored without a validation report")
    params.add_argument(ap)
    args = ap.parse_args()
    params.apply(globals(), args.set)

    clashscore_per_chain.configure(VALIDATION_CIF_TEMPLATES, MODEL_CIF_TEMPLATES, CCD_FILE)
    if args.no_report_ok:
        no_report_ok.update(p for p, _ in read_ids(args.no_report_ok))
    items = read_ids(args.ids)
    total = defaultdict(Counter)
    zero = 0
    out = sys.stdout if args.output == "-" else open_text(args.output, "w")
    w = csv.DictWriter(out, fieldnames=OUTPUT_HEADER, lineterminator="\n")
    w.writeheader()
    pool = None
    if args.jobs > 1:
        # The CCD (several GB in memory) is read once here, before the workers are forked, so
        # they share it (copy-on-write) instead of each reading its own copy. "fork" is
        # requested explicitly (the default start method of Python >= 3.14 is forkserver).
        # ProcessPoolExecutor: a killed worker (e.g. out of memory) stops the run with
        # BrokenProcessPool; multiprocessing.Pool would lose its task and wait forever.
        clashscore_per_chain.get_ccd()
        pool = ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context("fork"))
    results = pool.map(process_entry, items) if pool else map(process_entry, items)
    n_rows = n_entries = 0
    statuses = []
    for rows, src, z, status in results:
        for row in rows:
            w.writerow(row)
        n_rows += len(rows)
        n_entries += bool(rows)
        statuses.append(status)
        for k, c in src.items():
            total[k].update(c)
        zero += z
    if pool:
        pool.shutdown()
    if out is not sys.stdout:
        out.close()
    if args.status:
        with open_text(args.status, "w") as f:
            sw = csv.DictWriter(f, fieldnames=["pdbid", "status", "method", "release_date"], lineterminator="\n")
            sw.writeheader()
            sw.writerows(statuses)
    count = Counter(s["status"] for s in statuses)
    warn(f"{n_rows} chains of {n_entries} of {len(items)} entries scored; " +
         ", ".join(f"{k}: {v}" for k, v in sorted(count.items())))
    if count["no_report"]:
        warn(f"(Warning) {count['no_report']} entries without a validation report, not scored")
    with_report = count["scored"] + count["failed"]
    if with_report and count["failed"] > MAX_UNSCORED_FRACTION * with_report:
        warn(f"FAILED: more than {MAX_UNSCORED_FRACTION:.0%} of the entries with a validation report "
             f"without any score ({count['failed']} of {with_report})")
        sys.exit(1)
    warn("\nSUMMARY - where the values came from:")
    for what, c in total.items():
        warn("  %-30s xml %7d   validation cif %7d   model cif %7d   default %7d" % (
            what, c["xml"], c["validation cif"], c["model cif"], c["default"]))
    warn("  residues with occupancy 0 (counted as unobserved): %d" % zero)


if __name__ == "__main__":
    main()
