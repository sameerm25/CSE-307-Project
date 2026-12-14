"""Download PDB files from the RCSB Protein Data Bank.

    python code/tools/fetch_structures.py                   # every structure listed in data/dataset.txt
    python code/tools/fetch_structures.py 1ATJ 1H2R 3ZNA    # specific entries

Files go to data/structures/; files that are already present are skipped.
Needs an internet connection.  (All structures used by runProject.py are
already in data/structures/; this is for re-downloading or adding more.)
"""
import os, sys, time, urllib.request

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
OUT = os.path.join(ROOT, "data", "structures")


def fetch(pdb_id, out_dir=OUT):
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, pdb_id.lower() + ".pdb")
    if not os.path.exists(path):
        urllib.request.urlretrieve("https://files.rcsb.org/download/%s.pdb" % pdb_id.upper(), path)
        time.sleep(0.2)                       # be polite to the server
    return path


if __name__ == "__main__":
    if sys.argv[1:]:
        ids = sys.argv[1:]
    else:
        sys.path.insert(0, os.path.join(ROOT, "code"))
        from experiments.data_io import read_dataset, read_validation_structures
        ids = [e["pdb"] for e in read_validation_structures(os.path.join(ROOT, "data", "validation_structures.txt"))]
        ids += [c["pdb"] for c in read_dataset(os.path.join(ROOT, "data", "dataset.txt"))]
    for i, pdb_id in enumerate(ids, 1):
        try:
            print("%4d/%d %s" % (i, len(ids), fetch(pdb_id)))
        except Exception as exc:
            print("%4d/%d %s FAILED: %s" % (i, len(ids), pdb_id, exc))
