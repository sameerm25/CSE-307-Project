"""Helper (not a step): reads the three text files in data/.

Used by steps 1-5; not run on its own.  Every file in data/ is plain text:
one record per line, '#' starts a comment, columns separated by spaces.

    read_dataset(path)                 data/dataset.txt -> list of complexes
    read_validation_structures(path)   data/validation_structures.txt -> list of example structures
    read_paper_values(path)            data/paper_reference_values.txt -> {key: number}

To check that the data files are read correctly:

    python code/experiments/data_io.py
    -> "data/dataset.txt: 557 complexes ...", one line per file
"""
from __future__ import annotations

import os


def _lines(path):
    with open(path) as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line:
                yield line


def read_dataset(path):
    """data/dataset.txt -> list of dicts (pdb, ligand, neglogK, measure, year, resolution)."""
    out = []
    for line in _lines(path):
        pdb, ligand, neglogK, measure, year, resolution = line.split()
        out.append(dict(pdb=pdb.lower(), ligand=ligand, neglogK=float(neglogK), measure=measure,
                        year=int(year), resolution=float(resolution)))
    return out


def read_validation_structures(path):
    """data/validation_structures.txt -> list of dicts (pdb, ligand, kind, figure, name)."""
    out = []
    for line in _lines(path):
        pdb, ligand, kind, figure, name = line.split(None, 4)
        out.append(dict(pdb=pdb.lower(), ligand=None if ligand == "-" else ligand, kind=kind,
                        figure=figure, name=name))
    return out


def read_paper_values(path):
    """data/paper_reference_values.txt -> {key: float}."""
    out = {}
    for line in _lines(path):
        key, value = (s.strip() for s in line.split("=", 1))
        out[key] = float(value)
    return out


def structure_path(structures_dir, pdb):
    path = os.path.join(structures_dir, pdb.lower() + ".pdb")
    if not os.path.exists(path):
        raise FileNotFoundError("%s not found; download it with: python code/tools/fetch_structures.py %s"
                                % (path, pdb.upper()))
    return path


if __name__ == "__main__":
    import sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments import paths
    c = read_dataset(paths.DATASET_TXT)
    v = read_validation_structures(paths.VALIDATION_TXT)
    p = read_paper_values(paths.PAPER_TXT)
    missing = [x["pdb"] for x in c + v if not os.path.exists(os.path.join(paths.STRUCTURES, x["pdb"] + ".pdb"))]
    print("data/dataset.txt: %d complexes, released %d-%d, affinity -logK %.1f to %.1f"
          % (len(c), min(x["year"] for x in c), max(x["year"] for x in c),
             min(x["neglogK"] for x in c), max(x["neglogK"] for x in c)))
    print("data/validation_structures.txt: %d structures (%s)" % (len(v), ", ".join(x["pdb"].upper() for x in v)))
    print("data/paper_reference_values.txt: %d values" % len(p))
    print("data/structures/: %s" % ("all structure files present" if not missing else "MISSING: " + " ".join(missing)))
