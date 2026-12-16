#!/usr/bin/env python3
"""
Parse base pair data from DNATCO extended mmCIF files.

This script extracts information from _ndb_base_pair_list and
_ndb_base_pair_annotation loops and generates a CSV with base pair statistics
per chain for model 1 only.
"""

import gemmi
import csv
import sys
import os
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pdbid as pdbid_util  # noqa: E402


def is_complementary_pair(comp1, comp2):
    """
    Check if two residues form a complementary Watson-Crick pair (G-C or A-U/T).
    Only considers standard DNA bases (DG, DC, DA, DT) and RNA bases (G, C, A, U).
    Modified bases are treated as non-complementary.
    """
    # Normalize to uppercase
    comp1 = comp1.upper()
    comp2 = comp2.upper()

    # Define complementary pairs (both directions)
    complementary = {
        ('DG', 'DC'), ('DC', 'DG'),  # DNA G-C
        ('DA', 'DT'), ('DT', 'DA'),  # DNA A-T
        ('G', 'C'), ('C', 'G'),      # RNA G-C
        ('A', 'U'), ('U', 'A')       # RNA A-U
    }

    return (comp1, comp2) in complementary


def parse_base_pair_data(cif_path, output_dir=None):
    """
    Parse base pair data from a gzipped mmCIF file.

    Returns a dictionary with chain statistics.
    """
    # Extract pdbid from filename (classic and extended IDs via pdbid.py,
    # e.g. 1ehz_..., 00001ehz_..., pdb_0001abcd_...)
    basename = os.path.basename(cif_path)
    stem = basename[4:] if basename.lower().startswith("pdb_") else basename
    id_parts = pdbid_util.parts(stem.split('_')[0])
    pdbid = id_parts["pdb_id"]

    try:
        doc = gemmi.cif.read(cif_path)
        # Also read structure for residue counting
        structure = gemmi.read_structure(cif_path)
    except Exception as e:
        print(f"Error reading {cif_path}: {e}", file=sys.stderr)
        return {}

    block = doc.sole_block()

    # First, identify nucleic acid entities from _entity_poly
    na_entity_ids = set()
    na_types = {'polydeoxyribonucleotide', 'polyribonucleotide',
                'polydeoxyribonucleotide/polyribonucleotide hybrid'}

    try:
        entity_poly_table = block.find('_entity_poly.', ['entity_id', 'type'])
        for row in entity_poly_table:
            entity_id = row.str(0)
            poly_type = row.str(1).lower()
            if any(na_type in poly_type for na_type in na_types):
                na_entity_ids.add(entity_id)
    except Exception as e:
        print(f"Warning: No _entity_poly data in {cif_path}: {e}", file=sys.stderr)

    # Get label_asym_id to entity_id mapping from _struct_asym
    asym_to_entity = {}
    try:
        struct_asym_table = block.find('_struct_asym.', ['id', 'entity_id'])
        for row in struct_asym_table:
            asym_id = row.str(0)
            entity_id = row.str(1)
            asym_to_entity[asym_id] = entity_id
    except Exception as e:
        print(f"Warning: No _struct_asym data in {cif_path}: {e}", file=sys.stderr)

    # Get label_asym_id to auth_asym_id mapping from _atom_site
    label_to_auth = {}
    try:
        atom_site_table = block.find('_atom_site.', ['label_asym_id', 'auth_asym_id'])
        for row in atom_site_table:
            label = row.str(0)
            auth = row.str(1)
            if label not in label_to_auth:
                label_to_auth[label] = auth
    except Exception as e:
        print(f"Warning: No _atom_site data in {cif_path}: {e}", file=sys.stderr)

    # Count all residues in nucleic acid polymer entities
    residue_counts = {}
    chain_auth_map = {}

    if len(structure) > 0:
        model = structure[0]  # Only process first model
        # Iterate by subchains (label_asym_id groups)
        for subchain in model.subchains():
            label_chain = subchain.subchain_id()  # This is label_asym_id

            # Check if this chain belongs to a nucleic acid entity
            entity_id = asym_to_entity.get(label_chain, '')
            if entity_id not in na_entity_ids:
                continue

            # Get auth chain name from label_to_auth mapping
            auth_chain = label_to_auth.get(label_chain, label_chain)

            # Count all residues in this nucleic acid polymer
            na_count = len(list(subchain))

            if na_count > 0:
                key = (pdbid, '1', label_chain)
                residue_counts[key] = na_count
                chain_auth_map[label_chain] = auth_chain

    # Get base pair list data
    base_pair_map = {}
    try:
        bp_list_table = block.find('_ndb_base_pair_list.',
                                     ['base_pair_id', 'PDB_model_number',
                                      'asym_id_1', 'seq_id_1', 'comp_id_1', 'auth_asym_id_1',
                                      'asym_id_2', 'seq_id_2', 'comp_id_2', 'auth_asym_id_2'])

        for row in bp_list_table:
            bp_id = row.str(0)
            model = row.str(1)
            chain1 = row.str(2)
            seq1 = row.str(3)
            comp1 = row.str(4)
            authchain1 = row.str(5)
            chain2 = row.str(6)
            seq2 = row.str(7)
            comp2 = row.str(8)
            authchain2 = row.str(9)

            base_pair_map[bp_id] = {
                'model': model,
                'chain1': chain1,
                'seq1': seq1,
                'comp1': comp1,
                'authchain1': authchain1,
                'chain2': chain2,
                'seq2': seq2,
                'comp2': comp2,
                'authchain2': authchain2
            }
    except Exception as e:
        print(f"No _ndb_base_pair_list data in {cif_path}: {e}", file=sys.stderr)
        return {}

    # Initialize chain statistics
    # Structure: {(pdbid, model, chain, authchain): {stats}}
    chain_stats = defaultdict(lambda: {
        'cWW_complementary_same': 0,
        'other_pairs_same': 0,
        'cWW_complementary_cross': 0,
        'other_pairs_cross': 0,
        'paired_residues': set()  # Track unique residues involved in pairing
    })

    # Per-chain-pair statistics for cross-chain interactions
    # Key: (chain1, authchain1, chain2, authchain2) normalized so chain1 < chain2
    chain_pair_stats = defaultdict(lambda: {
        'cWW_complementary': 0,
        'other_pairs': 0,
        'paired_residues_1': set(),
        'paired_residues_2': set(),
    })

    # Get base pair annotation data and count pairs
    try:
        bp_annot_table = block.find('_ndb_base_pair_annotation.',
                                      ['base_pair_id', 'l-w_family'])

        for row in bp_annot_table:
            bp_id = row.str(0)
            lw_family = row.str(1)

            if bp_id not in base_pair_map:
                continue

            bp_info = base_pair_map[bp_id]
            model = bp_info['model']

            # Only process model 1
            if model != '1':
                continue

            chain1 = bp_info['chain1']
            seq1 = bp_info['seq1']
            authchain1 = bp_info['authchain1']
            comp1 = bp_info['comp1']
            chain2 = bp_info['chain2']
            seq2 = bp_info['seq2']
            authchain2 = bp_info['authchain2']
            comp2 = bp_info['comp2']

            # Determine if same chain or cross chain
            is_same_chain = (chain1 == chain2)

            # Determine if cWW complementary pair
            is_cww = (lw_family == 'cWW')
            is_complementary = is_complementary_pair(comp1, comp2)
            is_cww_complementary = is_cww and is_complementary

            # Count for chain1
            key1 = (pdbid, model, chain1, authchain1)
            # Track that both residues in the pair are paired
            chain_stats[key1]['paired_residues'].add(seq1)

            if is_same_chain:
                # For same-chain pairs, also track residue 2
                chain_stats[key1]['paired_residues'].add(seq2)

                if is_cww_complementary:
                    chain_stats[key1]['cWW_complementary_same'] += 1
                else:
                    chain_stats[key1]['other_pairs_same'] += 1
            else:
                if is_cww_complementary:
                    chain_stats[key1]['cWW_complementary_cross'] += 1
                else:
                    chain_stats[key1]['other_pairs_cross'] += 1

            # Count for chain2 (if different chain)
            if not is_same_chain:
                key2 = (pdbid, model, chain2, authchain2)
                # Track that this residue is paired
                chain_stats[key2]['paired_residues'].add(seq2)

                if is_cww_complementary:
                    chain_stats[key2]['cWW_complementary_cross'] += 1
                else:
                    chain_stats[key2]['other_pairs_cross'] += 1

                # Track per-chain-pair stats (normalize key so chain1 < chain2)
                if chain1 < chain2:
                    pair_key = (chain1, authchain1, chain2, authchain2)
                    chain_pair_stats[pair_key]['paired_residues_1'].add(seq1)
                    chain_pair_stats[pair_key]['paired_residues_2'].add(seq2)
                else:
                    pair_key = (chain2, authchain2, chain1, authchain1)
                    chain_pair_stats[pair_key]['paired_residues_1'].add(seq2)
                    chain_pair_stats[pair_key]['paired_residues_2'].add(seq1)
                if is_cww_complementary:
                    chain_pair_stats[pair_key]['cWW_complementary'] += 1
                else:
                    chain_pair_stats[pair_key]['other_pairs'] += 1

    except Exception as e:
        print(f"No _ndb_base_pair_annotation data in {cif_path}: {e}", file=sys.stderr)
        return {}

    # Write individual CSV file if output_dir is specified
    # Combine all chains from both sources
    all_chains_set = set()
    # From residue counts (pdbid, model, chain)
    for key in residue_counts.keys():
        all_chains_set.add(key)
    # From chain_stats (pdbid, model, chain, authchain) - extract first 3
    for key in chain_stats.keys():
        all_chains_set.add((key[0], key[1], key[2]))

    if output_dir and all_chains_set:
        # Create directory structure: <prefix>/<middle>/<pdb_id>/ (0000/eh/1ehz/, 0001/bc/0001abcd/)
        csv_dir = os.path.join(output_dir, id_parts["prefix"], id_parts["middle"], pdbid)
        os.makedirs(csv_dir, exist_ok=True)

        csv_file = os.path.join(csv_dir, f'{pdbid}_pairs.csv')

        with open(csv_file, 'w', newline='') as f:
            fieldnames = ['pdbid', 'model', 'chain', 'authchain',
                          'num_residues', 'num_unpaired',
                          'cWW_complementary_same_chain', 'other_pairs_same_chain',
                          'cWW_complementary_cross_chain', 'other_pairs_cross_chain',
                          'total_pairs',
                          'per_res_cWW_same', 'per_res_other_same',
                          'per_res_cWW_cross', 'per_res_other_cross',
                          'per_res_unpaired']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()

            for key in sorted(all_chains_set):
                pid, model, chain = key
                authchain = chain_auth_map.get(chain, chain)

                # Get pair stats (default to 0 if no pairs)
                stats = chain_stats.get((pid, model, chain, authchain),
                                       {'cWW_complementary_same': 0,
                                        'other_pairs_same': 0,
                                        'cWW_complementary_cross': 0,
                                        'other_pairs_cross': 0,
                                        'paired_residues': set()})

                total_pairs = (stats['cWW_complementary_same'] +
                              stats['other_pairs_same'] +
                              stats['cWW_complementary_cross'] +
                              stats['other_pairs_cross'])

                # Get residue count
                num_residues = residue_counts.get(key, 0)
                # Count unpaired residues based on unique paired residues, not total pairs
                num_paired_residues = len(stats['paired_residues'])
                num_unpaired = max(0, num_residues - num_paired_residues)

                # Calculate per-residue statistics
                if num_residues > 0:
                    per_res_cWW_same = round(stats['cWW_complementary_same'] / num_residues, 3)
                    per_res_other_same = round(stats['other_pairs_same'] / num_residues, 3)
                    per_res_cWW_cross = round(stats['cWW_complementary_cross'] / num_residues, 3)
                    per_res_other_cross = round(stats['other_pairs_cross'] / num_residues, 3)
                    per_res_unpaired = round(num_unpaired / num_residues, 3)
                else:
                    per_res_cWW_same = 0.0
                    per_res_other_same = 0.0
                    per_res_cWW_cross = 0.0
                    per_res_other_cross = 0.0
                    per_res_unpaired = 0.0

                writer.writerow({
                    'pdbid': pid,
                    'model': model,
                    'chain': chain,
                    'authchain': authchain,
                    'num_residues': num_residues,
                    'num_unpaired': num_unpaired,
                    'cWW_complementary_same_chain': stats['cWW_complementary_same'],
                    'other_pairs_same_chain': stats['other_pairs_same'],
                    'cWW_complementary_cross_chain': stats['cWW_complementary_cross'],
                    'other_pairs_cross_chain': stats['other_pairs_cross'],
                    'total_pairs': total_pairs,
                    'per_res_cWW_same': per_res_cWW_same,
                    'per_res_other_same': per_res_other_same,
                    'per_res_cWW_cross': per_res_cWW_cross,
                    'per_res_other_cross': per_res_other_cross,
                    'per_res_unpaired': per_res_unpaired
                })

        # Write per-chain-pair CSVs for cross-chain interactions
        for pair_key, pstats in sorted(chain_pair_stats.items()):
            c1, ac1, c2, ac2 = pair_key
            num_res1 = residue_counts.get((pdbid, '1', c1), 0)
            num_res2 = residue_counts.get((pdbid, '1', c2), 0)
            n_paired_1 = len(pstats['paired_residues_1'])
            n_paired_2 = len(pstats['paired_residues_2'])
            total = pstats['cWW_complementary'] + pstats['other_pairs']

            per_res_cWW_1 = round(pstats['cWW_complementary'] / num_res1, 3) if num_res1 > 0 else 0.0
            per_res_other_1 = round(pstats['other_pairs'] / num_res1, 3) if num_res1 > 0 else 0.0
            per_res_cWW_2 = round(pstats['cWW_complementary'] / num_res2, 3) if num_res2 > 0 else 0.0
            per_res_other_2 = round(pstats['other_pairs'] / num_res2, 3) if num_res2 > 0 else 0.0

            pair_csv = os.path.join(csv_dir, f'{pdbid}_pairs_{ac1}_{ac2}.csv')
            with open(pair_csv, 'w', newline='') as f:
                pair_fields = [
                    'pdbid', 'model', 'chain1', 'authchain1', 'chain2', 'authchain2',
                    'num_residues_chain1', 'num_residues_chain2',
                    'cWW_complementary', 'other_pairs', 'total_pairs',
                    'paired_residues_chain1', 'paired_residues_chain2',
                    'per_res_cWW_chain1', 'per_res_other_chain1',
                    'per_res_cWW_chain2', 'per_res_other_chain2'
                ]
                writer = csv.DictWriter(f, fieldnames=pair_fields)
                writer.writeheader()
                writer.writerow({
                    'pdbid': pdbid, 'model': '1',
                    'chain1': c1, 'authchain1': ac1,
                    'chain2': c2, 'authchain2': ac2,
                    'num_residues_chain1': num_res1,
                    'num_residues_chain2': num_res2,
                    'cWW_complementary': pstats['cWW_complementary'],
                    'other_pairs': pstats['other_pairs'],
                    'total_pairs': total,
                    'paired_residues_chain1': n_paired_1,
                    'paired_residues_chain2': n_paired_2,
                    'per_res_cWW_chain1': per_res_cWW_1,
                    'per_res_other_chain1': per_res_other_1,
                    'per_res_cWW_chain2': per_res_cWW_2,
                    'per_res_other_chain2': per_res_other_2,
                })

    return chain_stats


def main():
    if len(sys.argv) < 3:
        print("Usage: python parse_base_pairs.py <cif_file> <output_dir>")
        print("Example: python parse_base_pairs.py /path/to/0000100d_dnatco_extended.cif.gz /path/to/output")
        print("\nOutput files will be created as: output_dir/0000/bc/abcd/abcd_pairs.csv")
        print("\nFor batch processing with GNU parallel:")
        print("  find /path/to/RCSB_v5.0 -name '0000????_dnatco_extended.cif.gz' | \\")
        print("    parallel python parse_base_pairs.py {} /path/to/output")
        sys.exit(1)

    cif_file = sys.argv[1]
    output_dir = sys.argv[2]

    if not os.path.exists(cif_file):
        print(f"Error: CIF file does not exist: {cif_file}", file=sys.stderr)
        sys.exit(1)

    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)

    # Process the single file
    chain_stats = parse_base_pair_data(cif_file, output_dir=output_dir)

    if chain_stats:
        print(f"Processed {cif_file}: {len(chain_stats)} chain(s)", file=sys.stderr)
    else:
        print(f"No base pair data found in {cif_file}", file=sys.stderr)


if __name__ == '__main__':
    main()
