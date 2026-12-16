#!/usr/bin/env python3
"""
Identify nucleic acid chains in mmCIF files and output as CSV.
Usage: python identify_na_chains.py <pdbid>
"""

import argparse
import sys
import gemmi
import os
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pdbid as pdbid_util  # noqa: E402

# _chem_comp.type values (mmCIF PDBx dictionary) for genuine, natural-chirality
# nucleic-acid monomers, split by DNA vs RNA. Used to verify residues against
# their monomer definition (_chem_comp, as recorded for every comp_id used in
# the structure) rather than trusting _entity_poly.type alone -- e.g. a
# polymer flagged "polyribonucleotide" whose residues are actually CYS
# (chem_comp.type "L-peptide linking"), not cytidine. L-DNA/L-RNA linking
# (mirror-image chirality) is deliberately excluded.
DNA_CHEM_COMP_TYPES = {
    'DNA LINKING',
    'DNA OH 3 PRIME TERMINUS',
    'DNA OH 5 PRIME TERMINUS',
}
RNA_CHEM_COMP_TYPES = {
    'RNA LINKING',
    'RNA OH 3 PRIME TERMINUS',
    'RNA OH 5 PRIME TERMINUS',
}
MIRROR_CHEM_COMP_TYPES = {
    'L-RNA LINKING',
    'L-DNA LINKING',
}


def na_residue_kind(comp_id, chem_comp_type_map):
    """
    'DNA', 'RNA', or None, per comp_id's _chem_comp.type as recorded in this
    file. A comp_id with no (or no usable) _chem_comp.type entry is not
    counted -- it is not guessed at.
    """
    chem_comp_type = chem_comp_type_map.get(comp_id)
    if chem_comp_type in DNA_CHEM_COMP_TYPES:
        return 'DNA'
    if chem_comp_type in RNA_CHEM_COMP_TYPES:
        return 'RNA'
    return None


# Purine/pyrimidine comp_id lists (standard + modified residues). Used to pick the correct
# glycosidic-nitrogen marker (N9 for purines, N1 for pyrimidines) when
# checking whether a residue's base is actually modeled.
PURINES = {"0AD","0AV","0SP","0UH","12A","18M","1AP","1MA","1MG","2BU","2EG","2MA","2MG","2PR","6FK","6HA","6HB","6HG","6IA","6MA","6MC","6MT","6OG","6PO","7AT","7BG","7DA","7GU","7MG","8AA","8BA","8FG","8MG","8OG","8PY","A","A23","A2L","A2M","A44","A5L","A5O","A6A","A6G","A7E","A9Z","ABR","ABS","AET","AF2","AFG","AP7","ATP","AVC","B8K","B8W","B9B","BGH","BGM","C6G","CG1","DA","DCG","DFG","DG","DZM","E","E1X","E6G","E7G","EDA","EHG","F74","FDG","FMG","G25","G2L","G48","G7M","GAO","GF2","GMS","GOM","GRB","GSR","GSS","GX1","HN0","HN1","IG","IGU","KAG","LCG","LG","LGP","M1G","M2G","M7A","MA6","MA7","MAD","MFO","MG1","MGV","MHG","MIA","MRG","MTU","N6G","O2G","OGX","OMG","P5P","P7G","PG7","PGN","PGP","PPW","PR5","PRN","QUO","R","RDG","RIA","S6G","SDH","T6A","V3L","X","XPB","XUA","XUG","YG","YYG","AD2","A3P","DDG","GDP","GFL","G","GNE","GTP","TGP","2FI","2DA","DI"}
PYRIMIDINES = {"0AP","0AU","125","126","127","18Q","1CC","1FC","1RN","2AT","2AU","2BT","2GT","2MU","2NT","2OM","2OT","2ST","3AU","3ME","3MU","47C","4OC","4PC","4PD","4PE","4SU","4U3","5BU","5CM","5FC","5HC","5HM","5HU","5IC","5IT","5IU","5MC","5MU","5NC","5PC","5PY","5SE","64T","6HC","6HT","70U","75B","77Y","85Y","8DT","8RO","94O","9QV","A5M","A6C","A6U","ATD","ATL","B7C","B8Q","B8T","B9H","BOE","BRU","C25","C2L","C34","C43","C5L","CAR","CB2","CBR","CCC","CDW","CH","CTG","D00","DC","DDN","DFC","DHU","DNR","DRT","DT","DU","DUZ","E3C","EIT","F3H","GMU","H2U","HEU","I4U","I5C","IC","IMC","IU","JDT","JMH","LC","LHU","LSH","LST","M5M","MNU","N5M","NCU","NDU","NMS","NMT","NTT","OHU","OMC","OMU","ONE","P2T","P4U","PDU","PST","PYO","RPC","RSQ","S2M","S4U","SMT","SUR","T39","T3P","T4S","T5O","T5S","TA3","TAF","TC1","TDY","TED","TFE","TLC","TLN","TTM","U25","U2L","U2N","U36","U8U","UAR","UBI","UBR","UD5","UFT","UMS","UMX","UPE","UPV","UR3","URX","US3","USM","UVX","XCY","YCO","Z","ZDU","CFL","C","C38","DOC","F2T","ME6","SPT","T","TPC","TCP","U","UMP","2DT","CFZ"}

# Representative atom names for each nucleotide part, used to check whether
# that part is actually modeled. A residue modeled with only "P" (no sugar or
# base atom) is a coarse-grained backbone-trace representation, not a full
# atomic model.
PHOSPHATE_REPRESENTATIVE_ATOM = 'P'
SUGAR_REPRESENTATIVE_ATOM = "C1'"


def base_representative_atom(comp_id):
    """N9 for purines, N1 for pyrimidines, or None if comp_id is unclassified."""
    if comp_id in PURINES:
        return 'N9'
    if comp_id in PYRIMIDINES:
        return 'N1'
    return None


def base_modeled(comp_id, atom_names):
    """
    Whether the residue's base is modeled. Modified residues outside the
    purine/pyrimidine lists (e.g. LNA, 2'-OMe, phosphorothioate monomers) are
    judged by N9 or N1, both of which belong to the base ring.
    """
    base_atom = base_representative_atom(comp_id)
    if base_atom is not None:
        return base_atom in atom_names
    return 'N9' in atom_names or 'N1' in atom_names


# Controlled vocabulary for _exptl.method per the mmCIF PDBx dictionary
# (https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_exptl.method.html),
# mapped to the categories used in this script's output. Exact matches only --
# substring matching (e.g. checking for "diffraction") would wrongly bucket
# NEUTRON DIFFRACTION or FIBER DIFFRACTION under X-ray.
EXPTL_METHOD_TO_CATEGORY = {
    'X-RAY DIFFRACTION': 'X-ray',
    'POWDER DIFFRACTION': 'X-ray',
    'FIBER DIFFRACTION': 'Fiber',
    'NEUTRON DIFFRACTION': 'Neutron',
    'ELECTRON CRYSTALLOGRAPHY': 'cryo-EM',
    'ELECTRON MICROSCOPY': 'cryo-EM',
    'SOLUTION NMR': 'NMR',
    'SOLID-STATE NMR': 'NMR',
    'SOLUTION SCATTERING': 'Solution scattering',
    'EPR': 'EPR',
    'FLUORESCENCE TRANSFER': 'Fluorescence transfer',
    'INFRARED SPECTROSCOPY': 'Infrared spectroscopy',
    'THEORETICAL MODEL': 'Theoretical model',
}


def classify_exptl_method(raw_method):
    """
    Map a raw _exptl.method value to its category via exact lookup against
    the mmCIF controlled vocabulary. Unknown/non-standard values are passed
    through unchanged (upper-cased) rather than guessed at.
    """
    method = raw_method.strip().strip("'\"").upper()
    return EXPTL_METHOD_TO_CATEGORY.get(method, method)


# The file locations are templates set by the calling
# script with configure(); placeholders as in pdbid.py ({prefix}, {middle}, {pdb_id}, ...).
EXTENDED_CIF_TEMPLATES = ["0000/{middle}/{pdb_id}_dnatco_extended.cif.gz"]
MODEL_CIF_TEMPLATES = ["cif/{middle}/{pdb_id}.cif.gz"]


def configure(extended_templates=None, model_templates=None):
    global EXTENDED_CIF_TEMPLATES, MODEL_CIF_TEMPLATES
    if extended_templates is not None:
        EXTENDED_CIF_TEMPLATES = list(extended_templates)
    if model_templates is not None:
        MODEL_CIF_TEMPLATES = list(model_templates)


def _first_path(templates, pdbid):
    found = pdbid_util.find_file(templates, pdbid)
    return Path(found if found else pdbid_util.path(templates[0], pdbid))


def get_mmcif_path(pdbid):
    """The DNATCO extended mmCIF (first existing of EXTENDED_CIF_TEMPLATES)."""
    return _first_path(EXTENDED_CIF_TEMPLATES, pdbid)


def get_original_mmcif_path(pdbid):
    """The original (non-DNATCO) mmCIF, used when the extended file is missing."""
    return _first_path(MODEL_CIF_TEMPLATES, pdbid)


def get_experimental_method(doc):
    """
    Extract the experimental method from the mmCIF document.
    """
    block = doc.sole_block()

    # Try to get from _exptl.method (might be a loop or single value)
    try:
        exptl_table = block.find('_exptl.', ['method'])
        # Get first method if multiple
        for row in exptl_table:
            return classify_exptl_method(row.str(0))
    except Exception:
        pass

    # Try as a single value
    try:
        if '_exptl.method' in block:
            return classify_exptl_method(block.find_value('_exptl.method').str())
    except Exception:
        pass

    return "Unknown"


def analyze_structure(pdbid):
    """
    Analyze a structure and identify nucleic acid chains.
    Returns list of tuples:
    (pdbid, chain, authchain, na_type, method, dna_count, rna_count,
     phosphate_fraction, sugar_fraction, base_fraction,
     dnatco_status, na_sequence, na_sequence_full)
    """
    # Read the DNATCO-extended file, falling back to the original mmCIF file
    # if it is missing or unreadable (DNATCO leaves an empty file when it
    # produces no steps, e.g. for abasic chains).
    filepath = get_mmcif_path(pdbid)
    dnatco_status = ""
    doc = block = None

    if filepath.exists():
        try:
            doc = gemmi.cif.read(str(filepath))
            block = doc.sole_block()
        except Exception as e:
            print(f"Warning: unreadable {filepath}, using original mmCIF: {e}", file=sys.stderr)

    if block is None:
        fallback_path = get_original_mmcif_path(pdbid)
        if not fallback_path.exists():
            print(f"Error: No usable file: {filepath} or {fallback_path}", file=sys.stderr)
            return []
        filepath = fallback_path
        dnatco_status = "dnatco-failed"
        try:
            doc = gemmi.cif.read(str(filepath))
            block = doc.sole_block()
        except Exception as e:
            print(f"Error reading {filepath}: {e}", file=sys.stderr)
            return []

    # Get experimental method
    method = get_experimental_method(doc)

    # Identify nucleic acid entities from _entity_poly, and grab each entity's
    # sequences while we're at it: the canonical one-letter sequence, and the
    # one that spells out modified residues (e.g. "AC(5CM)GU").
    entity_to_na_type = {}
    entity_to_sequence = {}
    entity_to_sequence_full = {}
    try:
        entity_poly_table = block.find(
            '_entity_poly.',
            ['entity_id', 'type', 'pdbx_seq_one_letter_code_can', 'pdbx_seq_one_letter_code'],
        )
        for row in entity_poly_table:
            entity_id = row.str(0)
            poly_type = row.str(1).lower()

            # Determine NA type based on polymer type
            if 'polydeoxyribonucleotide/polyribonucleotide hybrid' in poly_type:
                entity_to_na_type[entity_id] = "DNA/RNA"
            elif 'polydeoxyribonucleotide' in poly_type:
                entity_to_na_type[entity_id] = "DNA"
            elif 'polyribonucleotide' in poly_type:
                entity_to_na_type[entity_id] = "RNA"

            # Sequence text can be wrapped across lines in the file.
            entity_to_sequence[entity_id] = "".join(row.str(2).split())
            entity_to_sequence_full[entity_id] = "".join(row.str(3).split())
    except Exception as e:
        print(f"Warning: No _entity_poly data in {filepath}: {e}", file=sys.stderr)

    if not entity_to_na_type:
        return []

    # Get label_asym_id to entity_id mapping from _struct_asym
    asym_to_entity = {}
    try:
        struct_asym_table = block.find('_struct_asym.', ['id', 'entity_id'])
        for row in struct_asym_table:
            asym_id = row.str(0)
            entity_id = row.str(1)
            asym_to_entity[asym_id] = entity_id
    except Exception as e:
        print(f"Warning: No _struct_asym data in {filepath}: {e}", file=sys.stderr)

    # Get label_asym_id to auth_asym_id mapping, and each residue's set of
    # modeled atom names (to check completeness of phosphate/sugar/base
    # further down), from _atom_site.
    label_to_auth = {}
    residue_atoms = {}  # (asym_id, seq_id) -> {atom_id, ...}
    try:
        atom_site_table = block.find(
            '_atom_site.', ['label_asym_id', 'auth_asym_id', 'label_atom_id', 'label_seq_id']
        )
        for row in atom_site_table:
            label = row.str(0)
            auth = row.str(1)
            atom_id = row.str(2)
            seq_id = row.str(3)
            if label not in label_to_auth:
                label_to_auth[label] = auth
            if seq_id in ('', '.', '?'):
                continue  # not a polymer residue (e.g. water, heteroatom)
            residue_atoms.setdefault((label, int(seq_id)), set()).add(atom_id)
    except Exception as e:
        print(f"Warning: No _atom_site data in {filepath}: {e}", file=sys.stderr)

    # Monomer definitions (_chem_comp), used to verify each residue is a real
    # nucleic-acid monomer rather than trusting _entity_poly.type.
    chem_comp_type_map = {}
    try:
        chem_comp_table = block.find('_chem_comp.', ['id', 'type'])
        for row in chem_comp_table:
            chem_comp_type_map[row.str(0)] = row.str(1).strip("'\"").upper()
    except Exception as e:
        print(f"Warning: No _chem_comp data in {filepath}: {e}", file=sys.stderr)

    # Each entity's ordered monomer list (from _entity_poly_seq), used only to
    # verify residue types against _chem_comp -- not for the reported sequence.
    entity_monomers = {}  # entity_id -> {num: mon_id}
    try:
        entity_poly_seq_table = block.find('_entity_poly_seq.', ['entity_id', 'num', 'mon_id'])
        for row in entity_poly_seq_table:
            entity_id = row.str(0)
            num = int(row.str(1))
            mon_id = row.str(2)
            entity_monomers.setdefault(entity_id, {})[num] = mon_id
    except Exception as e:
        print(f"Warning: No _entity_poly_seq data in {filepath}: {e}", file=sys.stderr)

    # Verify each NA-flagged entity actually contains real NA monomers.
    entity_na_residues = {}  # entity_id -> [(num, mon_id), ...] for real NA monomers only
    for entity_id in list(entity_to_na_type):
        monomers = entity_monomers.get(entity_id, {})
        na_residues = [
            (num, mon_id) for num, mon_id in monomers.items()
            if na_residue_kind(mon_id, chem_comp_type_map) is not None
        ]
        n_mirror = sum(
            1 for mon_id in monomers.values()
            if chem_comp_type_map.get(mon_id) in MIRROR_CHEM_COMP_TYPES
        )
        if not na_residues or n_mirror >= len(na_residues):
            # _entity_poly.type claimed a nucleic acid, but none (or only a
            # minority) of its monomers are natural NA residues per
            # _chem_comp -- e.g. a "polyribonucleotide" entity that is
            # really a protein, or a mirror-image L-RNA chain carrying a
            # single modified D-residue.
            del entity_to_na_type[entity_id]
            continue
        entity_na_residues[entity_id] = na_residues

    results = []

    # Find all nucleic acid chains
    for asym_id, entity_id in asym_to_entity.items():
        if entity_id not in entity_to_na_type:
            continue

        na_type = entity_to_na_type[entity_id]
        auth_chain = label_to_auth.get(asym_id, asym_id)
        na_sequence = entity_to_sequence.get(entity_id, "")
        na_sequence_full = entity_to_sequence_full.get(entity_id, "")

        # Residues entirely absent from the model (no atoms at all -- missing
        # density) aren't part of this chain's actual content, so they're
        # excluded from both the counts and the completeness fractions below.
        modeled_na_residues = [
            (num, mon_id) for num, mon_id in entity_na_residues[entity_id]
            if residue_atoms.get((asym_id, num))
        ]
        total = len(modeled_na_residues)
        if total == 0:
            continue

        dna_count = 0
        rna_count = 0
        phosphate_count = 0
        sugar_count = 0
        base_count = 0
        for num, mon_id in modeled_na_residues:
            kind = na_residue_kind(mon_id, chem_comp_type_map)
            if kind == 'DNA':
                dna_count += 1
            elif kind == 'RNA':
                rna_count += 1

            atom_names = residue_atoms[(asym_id, num)]
            if PHOSPHATE_REPRESENTATIVE_ATOM in atom_names:
                phosphate_count += 1
            if SUGAR_REPRESENTATIVE_ATOM in atom_names:
                sugar_count += 1
            if base_modeled(mon_id, atom_names):
                base_count += 1
        phosphate_fraction = phosphate_count / total
        sugar_fraction = sugar_count / total
        base_fraction = base_count / total

        results.append(
            (pdbid, asym_id, auth_chain, na_type, method, dna_count, rna_count,
             phosphate_fraction, sugar_fraction, base_fraction,
             dnatco_status, na_sequence, na_sequence_full)
        )

    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdbid")
    parser.add_argument(
        "--no-header", action="store_true",
        help="Skip printing the CSV header (for parallel runs writing to a shared output)",
    )
    args = parser.parse_args()

    if not args.no_header:
        print(
            "pdbid,chain,authchain,NA_type,method,DNA_count,RNA_count,"
            "phosphate_fraction,sugar_fraction,base_fraction,"
            "dnatco_status,NA_sequence,NA_sequence_full"
        )

    # Analyze structure
    results = analyze_structure(args.pdbid)

    # Print results
    for (pdbid, chain, authchain, na_type, method, dna_count, rna_count,
         phosphate_fraction, sugar_fraction, base_fraction,
         dnatco_status, na_sequence, na_sequence_full) in results:
        print(
            f"{pdbid},{chain},{authchain},{na_type},{method},{dna_count},{rna_count},"
            f"{phosphate_fraction:.3f},{sugar_fraction:.3f},{base_fraction:.3f},"
            f"{dnatco_status},{na_sequence},{na_sequence_full}"
        )


if __name__ == "__main__":
    main()
