#!/usr/bin/env python3
"""Count heavy atoms and hydrogens of RNA residues in RNA polymer chains.

Hydrogens are (re)built from ideal coordinates in the PDB CCD: for each H,
the CCD ideal coordinates of its parent atom and the nearest heavy atoms
(bonded ones, or more distant if needed to have 3 atoms) are superposed
onto the model, and the rotated ideal parent->H vector is attached to the
parent atom in the model (the X-H distance stays the CCD one).

Hydrogens/deuteriums already present in the input are removed first
(their number is reported in column h_input), so nothing is counted twice.

Chemistry rules on top of the CCD (which describes free, neutral components):
- an H whose parent atom is missing in the model is not added
  (e.g. HOP3 when OP3 is absent),
- for each covalent bond of a parent atom to another residue, the H closest
  to the bonded atom is not added (e.g. HO3' when O3' is linked to next P),
- phosphate O-H are not added (deprotonated phosphate), unless --acid-h,
- a 5'-terminal residue without P gets HO5' (CCD nucleotides are
  5'-monophosphates, so there is no HO5' in the CCD); it points where P
  would be in the CCD ideal conformation.

Altlocs: H atoms are computed separately for each altloc (altlocs of
the residue and of atoms covalently bonded to it). An H identical in all
altlocs gets no altloc, otherwise it is added per altloc. Each atom is
counted once: row with altloc '.' counts shared atoms (without altloc),
and there is one row per altloc that counts only atoms with that altloc,
so the sum of all rows of a residue is the total number of atoms.
Residues without altlocs have only the '.' row.

Output: TSV on stdout. Optionally, models with added H are written to
--out-dir as mmCIF (H are added only to the counted RNA residues).

Usage:
  rna_h_counts.py 1ehz [more files or PDB IDs ...] [--out-dir DIR] > counts.tsv
"""
import argparse
import os
import sys
from collections import Counter

import gemmi
from gemmi import cif

PDB_MIRROR = '/path/to/pdb/cif/{mid}/{id}.cif.gz'
RNA_CHAINS = (gemmi.PolymerType.Rna, gemmi.PolymerType.DnaRnaHybrid)
EL_O = gemmi.Element('O')
EL_P = gemmi.Element('P')
# (parent, CCD neighbor, H name, X-H distance): if the neighbor is absent in
# the model and the parent is not bonded to another residue, the parent gets
# H in the direction of the absent neighbor. CCD nucleotides are
# 5'-monophosphates, so a 5'-terminal residue without P needs HO5'.
CAPS = [("O5'", 'P', "HO5'", 0.967)]


def resolve_input(arg):
    if os.path.exists(arg):
        return arg
    if len(arg) == 4 and arg.isalnum():
        path = PDB_MIRROR.format(mid=arg[1:3].lower(), id=arg.lower())
        if os.path.exists(path):
            return path
    raise FileNotFoundError(arg)


class Template:
    """CCD component: type, ideal positions, elements and bond graph."""
    def __init__(self, block):
        self.type = block.find_value('_chem_comp.type') or ''
        self.is_rna = 'RNA' in cif.as_string(self.type).upper()
        self.pos = {}
        self.el = {}
        cols = ['atom_id', 'type_symbol',
                'pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal',
                'pdbx_model_Cartn_z_ideal',
                '?model_Cartn_x', '?model_Cartn_y', '?model_Cartn_z']
        for row in block.find('_chem_comp_atom.', cols):
            name = cif.as_string(row[0])
            xyz = [row[i] for i in (2, 3, 4)]
            if any(cif.is_null(v) for v in xyz) and row.has(5):
                xyz = [row[i] for i in (5, 6, 7)]
            self.el[name] = gemmi.Element(cif.as_string(row[1]))
            if not any(cif.is_null(v) for v in xyz):
                self.pos[name] = gemmi.Position(*(cif.as_number(v) for v in xyz))
        self.nbr = {name: [] for name in self.el}
        for row in block.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2']):
            a, b = cif.as_string(row[0]), cif.as_string(row[1])
            if a in self.nbr and b in self.nbr:
                self.nbr[a].append(b)
                self.nbr[b].append(a)
        # (H name, parent name) in CCD order
        self.hydrogens = []
        for name, el in self.el.items():
            if el.is_hydrogen and name in self.pos:
                parents = self.heavy_nbr(name)
                if len(parents) == 1 and parents[0] in self.pos:
                    self.hydrogens.append((name, parents[0]))

    def heavy_nbr(self, name):
        return [n for n in self.nbr[name] if not self.el[n].is_hydrogen]

    def is_phosphate_oh(self, parent):
        return (self.el[parent] == EL_O and
                any(self.el[n] == EL_P for n in self.heavy_nbr(parent)))

    def frame(self, parent, present):
        """Parent and its nearest heavy atoms (in bonds) that are present:
        bonded atoms, or more distant ones if needed to get 3 atoms.
        A local frame is not distorted by different torsions further away."""
        frame = [parent]
        shell = [parent]
        seen = {parent}
        while len(frame) < 3 and shell:
            next_shell = []
            for a in shell:
                for n in self.heavy_nbr(a):
                    if n not in seen:
                        seen.add(n)
                        next_shell.append(n)
            shell = next_shell
            frame += [a for a in shell if a in present and a in self.pos]
        return frame


class Ccd:
    """Lazily parsed templates from components.cif(.gz)."""
    def __init__(self, path):
        sys.stderr.write(f'Reading {path} ...\n')
        self.doc = cif.read(path)
        self.cache = {}

    def get(self, name):
        if name not in self.cache:
            block = self.doc.find_block(name)
            self.cache[name] = Template(block) if block is not None else None
        return self.cache[name]


def is_same_altloc(alt1, alt2):
    return alt1 == '\0' or alt2 == '\0' or alt1 == alt2


def count_atoms(atoms, alt):
    """atoms: list of (is_hydrogen, altloc) -> (n_heavy, n_h) with altloc alt"""
    c = Counter(is_h for is_h, a in atoms if a == alt)
    return c[False], c[True]


def pick_atoms(heavy, alt):
    """Atom name -> heavy atom of altloc alt (or without altloc)."""
    atoms = {}
    for atom in heavy:
        if atom.altloc == '\0':
            atoms.setdefault(atom.name, atom)
        elif atom.altloc == alt:
            atoms[atom.name] = atom
    return atoms


def external_partners(ns, model, res, atom):
    """Heavy, non-metal atoms in other residues covalently bonded to atom
    (any altloc compatible with atom.altloc)."""
    out = []
    for mark in ns.find_atoms(atom.pos, atom.altloc, radius=2.2):
        cra = mark.to_cra(model)
        other = cra.atom
        if (cra.residue is res or other.is_hydrogen() or
                other.element.is_metal or atom.element.is_metal):
            continue
        d = atom.pos.dist(other.pos)  # bonds across symmetry are ignored
        if d < 1.2 * (atom.element.covalent_r + other.element.covalent_r):
            out.append(other)
    return out


def ideal_vector(tmpl, atoms, parent, target):
    """CCD ideal vector parent->target rotated onto the model, or None."""
    frame = tmpl.frame(parent, atoms)
    if len(frame) < 3:
        return None
    sup = gemmi.superpose_positions([atoms[a].pos for a in frame],
                                    [tmpl.pos[a] for a in frame])
    tr = sup.transform
    return gemmi.Position(tr.apply(tmpl.pos[target]) - tr.apply(tmpl.pos[parent]))


def compute_hydrogens(res, tmpl, ns, model, args, stats):
    """Returns list of new H atoms for residue res (not added yet)."""
    heavy = [a for a in res if not a.is_hydrogen()]
    partners = {}  # (name, altloc) -> list of bonded atoms in other residues
    alt_occ = {}   # altloc -> occupancy
    for a in heavy:
        if a.altloc != '\0':
            alt_occ.setdefault(a.altloc, a.occ)
        ps = external_partners(ns, model, res, a)
        partners[(a.name, a.altloc)] = ps
        for p in ps:
            if p.altloc != '\0':
                alt_occ.setdefault(p.altloc, p.occ)
    alts = sorted(alt_occ) or ['\0']

    per_alt = {}  # alt -> {H name: (pos, parent atom)}
    for alt in alts:
        atoms = pick_atoms(heavy, alt)
        placed = {}  # parent name -> list of [H name, pos]
        for hname, parent in tmpl.hydrogens:
            if parent not in atoms:
                stats['parent missing'] += 1
                continue
            if not args.acid_h and tmpl.is_phosphate_oh(parent):
                stats['phosphate O-H'] += 1
                continue
            vec = ideal_vector(tmpl, atoms, parent, hname)
            if vec is None:
                stats['frame < 3 atoms'] += 1
                continue
            placed.setdefault(parent, []).append((hname, atoms[parent].pos + vec))
        # cap a free terminal atom whose CCD neighbor is absent (5'-OH)
        for parent, missing, hname, dist in CAPS:
            if (parent in atoms and missing not in atoms and
                    missing in tmpl.heavy_nbr(parent) and
                    not any(is_same_altloc(alt, o.altloc) for o in
                            partners[(parent, atoms[parent].altloc)])):
                vec = ideal_vector(tmpl, atoms, parent, missing)
                if vec is not None:
                    f = dist / vec.length()
                    vec = gemmi.Position(vec.x * f, vec.y * f, vec.z * f)
                    placed.setdefault(parent, []).append((hname, atoms[parent].pos + vec))
                    stats['terminal cap'] += 1
        result = {}
        for parent, hs in placed.items():
            p = atoms[parent]
            for other in partners[(p.name, p.altloc)]:
                if hs and is_same_altloc(alt, other.altloc):
                    hs.sort(key=lambda h: h[1].dist(other.pos))
                    hs.pop(0)
                    stats['inter-residue bond'] += 1
            for hname, pos in hs:
                result[hname] = (pos, p)
        per_alt[alt] = result

    def make_h(name, pos, parent, altloc, occ):
        h = gemmi.Atom()
        h.name = name
        h.element = gemmi.Element('H')
        h.pos = pos
        h.altloc = altloc
        h.occ = occ
        h.b_iso = parent.b_iso
        h.calc_flag = gemmi.CalcFlag.Calculated
        return h

    new_atoms = []
    all_names = [h for h, _ in tmpl.hydrogens] + [c[2] for c in CAPS]
    names = [h for h in all_names if any(h in per_alt[a] for a in alts)]
    for name in names:
        present = [a for a in alts if name in per_alt[a]]
        pos0, parent0 = per_alt[present[0]][name]
        same = (len(present) == len(alts) and
                all(per_alt[a][name][1].altloc == '\0' and
                    per_alt[a][name][0].dist(pos0) < 1e-3 for a in present))
        if same:  # alts == ['\0'] also gets here
            new_atoms.append(make_h(name, pos0, parent0, '\0', parent0.occ))
        else:
            for a in present:
                pos, parent = per_alt[a][name]
                occ = parent.occ if parent.altloc == a else alt_occ[a]
                new_atoms.append(make_h(name, pos, parent, a, occ))
    return new_atoms


def process(path, ccd, args, out):
    st = gemmi.read_structure(path)
    st.setup_entities()
    pdb_id = st.name
    models = list(st) if args.all_models else [st[0]]
    stats = Counter()
    for model in models:
        # 1. select RNA residues in RNA chains, record input, remove H
        targets = []
        for chain in model:
            polymer = chain.get_polymer()
            if not polymer or polymer.check_polymer_type() not in RNA_CHAINS:
                continue
            for res in polymer:
                tmpl = ccd.get(res.name)
                if tmpl is None:
                    stats['residue not in CCD'] += 1
                    sys.stderr.write(f'{pdb_id}: {res.name} not in CCD\n')
                elif tmpl.is_rna:
                    inp = [(a.is_hydrogen(), a.altloc) for a in res]
                    targets.append((chain.name, res, tmpl, inp))
        for _, res, _, _ in targets:
            res.remove_hydrogens()
        # 2. compute H (neighbor search must be set up after removing H,
        #    and H are added only at the end, as marks store atom indices)
        ns = gemmi.NeighborSearch(model, st.cell, 5).populate(include_h=False)
        new_h = [compute_hydrogens(res, tmpl, ns, model, args, stats)
                 for _, res, tmpl, _ in targets]
        # 3. add H and count
        for (chain_name, res, tmpl, inp), hs in zip(targets, new_h):
            for h in hs:
                res.add_atom(h)
            stats['H added'] += len(hs)
            now = [(a.is_hydrogen(), a.altloc) for a in res]
            # shared row + altlocs from input (incl. input H) and output atoms
            alts = ['\0'] + sorted({alt for _, alt in now + inp if alt != '\0'})
            for alt in alts:
                n_heavy, n_h = count_atoms(now, alt)
                h_in = count_atoms(inp, alt)[1]
                out.write('\t'.join(map(str, [
                    pdb_id, model.num, chain_name, res.seqid.num,
                    res.seqid.icode.strip() or '.', res.name,
                    alt if alt != '\0' else '.', n_heavy, n_h, h_in])) + '\n')
    if args.out_dir:
        st.assign_serial_numbers()
        st.make_mmcif_document().write_file(
            os.path.join(args.out_dir, f'{pdb_id.lower()}_H.cif'))
    sys.stderr.write(f'{pdb_id}: ' + ', '.join(f'{k}: {v}' for k, v in stats.items()) + '\n')


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('inputs', nargs='+', help='coordinate files or PDB IDs')
    p.add_argument('--ccd', default='/path/to/components.cif.gz',
                   help='CCD components.cif(.gz) (default: %(default)s)')
    p.add_argument('--acid-h', action='store_true',
                   help='add H on phosphate oxygens (neutral phosphate as in CCD)')
    p.add_argument('--all-models', action='store_true',
                   help='process all models (default: only the first one)')
    p.add_argument('--out-dir', help='write mmCIF files with added H here')
    args = p.parse_args()
    if args.out_dir:
        os.makedirs(args.out_dir, exist_ok=True)

    ccd = Ccd(args.ccd)
    out = sys.stdout
    out.write('pdb\tmodel\tchain\tseq\ticode\tresname\taltloc\theavy\th\th_input\n')
    for arg in args.inputs:
        try:
            process(resolve_input(arg), ccd, args, out)
        except Exception as e:
            sys.stderr.write(f'ERROR {arg}: {e}\n')


if __name__ == '__main__':
    main()
