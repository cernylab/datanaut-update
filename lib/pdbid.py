"""PDB IDs in the classic (1abc) and the extended form (pdb_0001abcd or 0001abcd), and the
directory layout of the data files.

An ID is normalized to its 8-character form (1abc -> 00001abc, pdb_0001abcd -> 0001abcd).
  prefix  = its first 4 characters               (0000 for classic IDs, 0001 for 0001abcd)
  short   = its last 4 characters                 (1abc, abcd)
  middle  = characters 2-3 of short               (ab for 1abc, bc for 0001abcd)
  pdb_id  = the classic 4-character ID if prefix is 0000, else the 8-character form
so the data of 1abc are in 0000/ab/, those of 0001abcd in 0001/bc/.

Path templates may contain {prefix}, {middle}, {pdb_id}, {id8} and {short}.
"""
import os


def normalize(pdbid):
    """8-character lower-case form of a classic or extended PDB ID."""
    p = pdbid.strip().lower()
    if p.startswith("pdb_"):
        p = p[4:]
    if len(p) == 4:
        p = "0000" + p
    if len(p) != 8:
        raise ValueError("not a PDB ID: " + pdbid)
    return p


def parts(pdbid):
    id8 = normalize(pdbid)
    prefix, short = id8[:4], id8[4:]
    return {"id8": id8, "prefix": prefix, "short": short, "middle": short[1:3],
            "pdb_id": short if prefix == "0000" else id8}


def display_id(pdbid):
    """The form used in tables: classic 4-character ID, or the 8-character form."""
    return parts(pdbid)["pdb_id"]


def path(template, pdbid):
    return template.format(**parts(pdbid))


def find_file(templates, pdbid):
    """First existing path from the templates, or None."""
    for template in templates:
        p = path(template, pdbid)
        if os.path.exists(p):
            return p
    return None
