#!/usr/bin/env python3
"""
Parse NtC conformation data from DNATCO extended mmCIF files.

This script extracts information from _ndb_struct_ntc_step and
_ndb_struct_ntc_step_summary loops and generates a CSV with statistics
per chain for model 1 only.
"""

import gemmi
import csv
import sys
import os
import glob
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pdbid as pdbid_util  # noqa: E402


def parse_ntc_data(cif_path, output_dir=None):
    """
    Parse NtC conformation data from a gzipped mmCIF file.

    If output_dir is provided, writes CSV to output_dir/0000/bc/abcd/abcd_NtC.csv

    Returns a dictionary with structure:
    {
        (pdbid, model, chain, authchain): {
            'assigned': count,
            'nant': count
        }
    }
    """
    # Extract pdbid from filename (classic and extended IDs via pdbid.py,
    # e.g. 1ehz_..., 00001ehz_..., pdb_0001abcd_...)
    basename = os.path.basename(cif_path)
    stem = basename[4:] if basename.lower().startswith("pdb_") else basename
    id_parts = pdbid_util.parts(stem.split('_')[0])
    pdbid = id_parts["pdb_id"]

    try:
        doc = gemmi.cif.read(cif_path)
    except Exception as e:
        print(f"Error reading {cif_path}: {e}", file=sys.stderr)
        return {}

    block = doc.sole_block()

    # Get _ndb_struct_ntc_step data to map step_id to chains
    # Note: We use label_asym_id_1 as the chain identifier since each step
    # connects two residues and we want to count by the first residue's chain
    step_chain_map = {}
    try:
        ntc_step_table = block.find('_ndb_struct_ntc_step.',
                                     ['id', 'PDB_model_number', 'label_asym_id_1', 'auth_asym_id_1'])

        for row in ntc_step_table:
            step_id = row.str(0)
            model = row.str(1)
            chain = row.str(2)
            authchain = row.str(3)

            step_chain_map[step_id] = {
                'model': model,
                'chain': chain,
                'authchain': authchain
            }
    except Exception as e:
        print(f"No _ndb_struct_ntc_step data in {cif_path}: {e}", file=sys.stderr)
        return {}

    # Get _ndb_struct_ntc_step_summary data for assignments and confal scores
    chain_stats = defaultdict(lambda: {'assigned': 0, 'nant': 0, 'confal_sum': 0.0, 'confal_count': 0,
                                       'confal_sum_assigned': 0.0, 'confal_count_assigned': 0})

    try:
        ntc_summary_table = block.find('_ndb_struct_ntc_step_summary.',
                                        ['step_id', 'assigned_NtC', 'confal_score'])

        for row in ntc_summary_table:
            step_id = row.str(0)
            assigned_ntc = row.str(1)
            confal_score_str = row.str(2)

            if step_id not in step_chain_map:
                continue

            step_info = step_chain_map[step_id]
            model = step_info['model']
            chain = step_info['chain']
            authchain = step_info['authchain']

            # Only process model 1
            if model != '1':
                continue

            key = (pdbid, model, chain, authchain)

            # Check if assigned_NtC is NANT or has a value
            is_assigned = assigned_ntc not in ['NANT', 'NAN', '.', '?', '']
            if is_assigned:
                chain_stats[key]['assigned'] += 1
            else:
                chain_stats[key]['nant'] += 1

            # Add confal score if it's a valid number
            try:
                confal_score = float(confal_score_str)
                chain_stats[key]['confal_sum'] += confal_score
                chain_stats[key]['confal_count'] += 1
                if is_assigned:
                    chain_stats[key]['confal_sum_assigned'] += confal_score
                    chain_stats[key]['confal_count_assigned'] += 1
            except (ValueError, TypeError):
                pass  # Skip invalid confal scores

    except Exception as e:
        print(f"No _ndb_struct_ntc_step_summary data in {cif_path}: {e}", file=sys.stderr)
        return {}

    # Write individual CSV file if output_dir is specified
    if output_dir and chain_stats:
        # Create directory structure: <prefix>/<middle>/<pdb_id>/ (0000/eh/1ehz/, 0001/bc/0001abcd/)
        csv_dir = os.path.join(output_dir, id_parts["prefix"], id_parts["middle"], pdbid)
        os.makedirs(csv_dir, exist_ok=True)

        csv_file = os.path.join(csv_dir, f'{pdbid}_NtC.csv')

        with open(csv_file, 'w', newline='') as f:
            fieldnames = ['pdbid', 'model', 'chain', 'authchain',
                          'assigned_count', 'nant_count',
                          'pct_assigned', 'pct_nant', 'avg_confal', 'avg_confal_assigned']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()

            for (pid, model, chain, authchain), stats in sorted(chain_stats.items()):
                total = stats['assigned'] + stats['nant']
                if total == 0:
                    pct_assigned = 0.0
                    pct_nant = 0.0
                else:
                    pct_assigned = round(stats['assigned'] / total * 100, 2)
                    pct_nant = round(stats['nant'] / total * 100, 2)

                # Calculate average confal score
                if stats['confal_count'] > 0:
                    avg_confal = round(stats['confal_sum'] / stats['confal_count'], 2)
                else:
                    avg_confal = 0.0

                # Average confal over assigned (non-NANT) steps only; left empty
                # when the chain has no assigned step
                if stats['confal_count_assigned'] > 0:
                    avg_confal_assigned = round(
                        stats['confal_sum_assigned'] / stats['confal_count_assigned'], 2)
                else:
                    avg_confal_assigned = ''

                writer.writerow({
                    'pdbid': pid,
                    'model': model,
                    'chain': chain,
                    'authchain': authchain,
                    'assigned_count': stats['assigned'],
                    'nant_count': stats['nant'],
                    'pct_assigned': pct_assigned,
                    'pct_nant': pct_nant,
                    'avg_confal': avg_confal,
                    'avg_confal_assigned': avg_confal_assigned
                })

    return chain_stats


def main():
    if len(sys.argv) < 3:
        print("Usage: python parse_ntc_conformations.py <cif_file> <output_dir>")
        print("Example: python parse_ntc_conformations.py /path/to/0000100d_dnatco_extended.cif.gz /path/to/output")
        print("\nOutput files will be created as: output_dir/0000/bc/abcd/abcd_NtC.csv")
        print("\nFor batch processing with GNU parallel:")
        print("  find /path/to/RCSB_v5.0 -name '0000????_dnatco_extended.cif.gz' | \\")
        print("    parallel python parse_ntc_conformations.py {} /path/to/output")
        sys.exit(1)

    cif_file = sys.argv[1]
    output_dir = sys.argv[2]

    if not os.path.exists(cif_file):
        print(f"Error: CIF file does not exist: {cif_file}", file=sys.stderr)
        sys.exit(1)

    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)

    # Process the single file
    chain_stats = parse_ntc_data(cif_file, output_dir=output_dir)

    if chain_stats:
        print(f"Processed {cif_file}: {len(chain_stats)} chain(s)", file=sys.stderr)
    else:
        print(f"No NtC data found in {cif_file}", file=sys.stderr)


if __name__ == '__main__':
    main()
