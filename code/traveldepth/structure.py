"""Reading PDB files and splitting them into macromolecule / ligand / the rest.

This file is a library used by every step.  Run on its own, it shows how a
structure file is split:

    python code/traveldepth/structure.py                                    1MK5, ligand BTN (biotin)
    python code/traveldepth/structure.py data/structures/1a0q.pdb HEP

prints how many heavy atoms went into the macromolecule, the ligand and
"other" (ions, cofactors, extra ligand copies), and the radii used.
"""
from __future__ import annotations

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    import os as _os
    import sys as _sys
    _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import warnings
from dataclasses import dataclass

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.PDBExceptions import PDBConstructionWarning

# Bondi (1964) van der Waals radii -- reference 12 of the paper ("standard atomic radii").
BONDI = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20,
         "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90}
DEFAULT_RADIUS = 1.80
WATER = {"HOH", "WAT", "DOD", "H2O"}


@dataclass
class Atoms:
    coords: np.ndarray     # (N, 3)
    radii: np.ndarray      # (N,)
    elements: np.ndarray   # (N,) str
    names: np.ndarray      # (N,) atom name, e.g. "CA"
    resnames: np.ndarray   # (N,)
    chains: np.ndarray     # (N,)
    resseqs: np.ndarray    # (N,) int
    serials: np.ndarray    # (N,) int, serial number in the file

    def __len__(self):
        return len(self.coords)

    def subset(self, mask):
        return Atoms(*(getattr(self, f)[mask] for f in self.__dataclass_fields__))


def _pack(atom_list):
    if not atom_list:
        return Atoms(np.zeros((0, 3)), np.zeros(0), *(np.array([], dtype=object) for _ in range(4)),
                     np.zeros(0, int), np.zeros(0, int))
    el = [a.element.upper() if a.element else a.get_name()[0] for a in atom_list]
    return Atoms(
        coords=np.array([a.coord for a in atom_list], dtype=float),
        radii=np.array([BONDI.get(e, DEFAULT_RADIUS) for e in el]),
        elements=np.array(el, dtype=object),
        names=np.array([a.get_name() for a in atom_list], dtype=object),
        resnames=np.array([a.get_parent().get_resname().strip() for a in atom_list], dtype=object),
        chains=np.array([a.get_parent().get_parent().id for a in atom_list], dtype=object),
        resseqs=np.array([a.get_parent().id[1] for a in atom_list]),
        serials=np.array([a.get_serial_number() for a in atom_list]),
    )


def load_structure(path, ligand_resname=None):
    """Return (macromolecule, ligand, other_hets).

    macromolecule : every heavy atom of the polymer chains (protein, DNA, RNA),
                    including modified residues that are part of a chain.
    ligand        : heavy atoms of the FIRST copy of `ligand_resname` in the
                    file (PDBbind also keeps one ligand copy per complex);
                    empty if ligand_resname is None or absent.
    other_hets    : every remaining non-water hetero atom (ions, cofactors,
                    further ligand copies).  Not part of the surface.

    Hydrogens and waters are dropped.  First model only.  For atoms with
    alternate locations Biopython keeps the highest-occupancy one.
    """
    parser = MMCIFParser(QUIET=True) if str(path).lower().endswith((".cif", ".mmcif")) else PDBParser(QUIET=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PDBConstructionWarning)
        model = next(iter(parser.get_structure("s", str(path))))

    macro, ligand, other = [], [], []
    ligand_key = None
    for chain in model:
        for res in chain:
            het, name = res.id[0], res.get_resname().strip()
            if name in WATER:
                continue
            heavy = [a for a in res if (a.element or "").upper() not in ("H", "D")]
            if het == " ":
                macro += heavy
                continue
            # HETATM residue: is it a modified residue inside a polymer (e.g. MSE)?
            names = {a.get_name() for a in res}
            in_polymer = {"N", "CA", "C"} <= names or {"P", "C4'", "C1'"} <= names or {"P", "C4*", "C1*"} <= names
            if ligand_resname and name == ligand_resname:
                if ligand_key is None:
                    ligand_key = (chain.id, res.id)
                (ligand if ligand_key == (chain.id, res.id) else other).extend(heavy)
            elif in_polymer:
                macro += heavy
            else:
                other += heavy
    return _pack(macro), _pack(ligand), _pack(other)


def write_depth_pdb(path, atoms: Atoms, atom_depth):
    """PDB file with per-atom travel depth in the B-factor column (for PyMOL:
    `spectrum b, red_green_blue`)."""
    with open(path, "w") as fh:
        for i in range(len(atoms)):
            x, y, z = atoms.coords[i]
            nm = atoms.names[i]
            nm = nm if len(nm) == 4 else " " + nm.ljust(3)
            b = atom_depth[i] if np.isfinite(atom_depth[i]) else 0.0
            fh.write("ATOM  %5d %4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n" % (
                (i + 1) % 100000, nm, atoms.resnames[i][:3], str(atoms.chains[i])[:1], atoms.resseqs[i] % 10000,
                x, y, z, 1.0, b, atoms.elements[i][:2].rjust(2)))
        fh.write("END\n")


if __name__ == "__main__":
    import os
    import sys
    from experiments import paths
    pdb = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.STRUCTURES, "1mk5.pdb")
    lig_name = sys.argv[2] if len(sys.argv) > 2 else ("BTN" if len(sys.argv) == 1 else None)
    macro, lig, other = load_structure(pdb, lig_name)
    print("%s" % os.path.basename(pdb))
    print("  macromolecule: %d heavy atoms in chains %s" % (len(macro), " ".join(sorted(set(macro.chains)))))
    print("  ligand %s: %d heavy atoms" % (lig_name or "(none asked for)", len(lig)))
    print("  other (ions, cofactors, other copies): %d atoms %s"
          % (len(other), " ".join(sorted(set(other.resnames))) if len(other) else ""))
    radii = sorted({(e, r) for e, r in zip(macro.elements, macro.radii)})
    print("  radii used: " + ", ".join("%s %.2f A" % er for er in radii))
