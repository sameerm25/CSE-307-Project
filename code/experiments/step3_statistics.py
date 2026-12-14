"""Step 3 (experiment 2, part 2): the paper's statistics over the protein-ligand dataset.

    python code/experiments/step3_statistics.py            (a few seconds)
    python code/experiments/step3_statistics.py --quick    uses the --quick results of step 2

Reads:   outputs/tables/dataset_results.csv   from step 2
Writes:  outputs/tables/summary.json          every summary number (--quick: summary_quick.json)
Prints:  the headline numbers next to the paper's

Computes every number the paper reports about PDBbind (Results section,
Figures 6-9): how many binding sites are significantly deep, the line fits of
depth against protein size and against affinity, and the depth histograms.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import numpy as np
from scipy.stats import pearsonr

from experiments import paths
from experiments.data_io import read_paper_values


def _num(r, k):
    return float(r[k]) if r.get(k) not in ("", None) else np.nan


def linfit(x, y):
    """Least-squares line y = slope * x + intercept, with Pearson R, R^2 and the p-value of R."""
    slope, icpt = np.polyfit(x, y, 1)
    r, p = pearsonr(x, y)
    return dict(slope=float(slope), intercept=float(icpt), R=float(r), R2=float(r * r), p=float(p), n=int(len(x)))


def compute_statistics(rows):
    """Returns (S, A): S = dict of summary numbers, A = dict of per-complex arrays for plotting."""
    S = {}
    S["listed"] = len(rows)
    S["skipped_ligand"] = sum(r["status"] in ("ligand_not_in_file", "no_macromolecule") or r["status"].startswith("error")
                              for r in rows)
    computed = [r for r in rows if r["n_surface_points"] != ""]

    # Paper: ligands "completely enclosed in cavities, inaccessible to solvent" are left out.
    # Our rule (fixed before looking at results): left out if no ligand atom sits in
    # solvent connected to the outside, or no outer surface point is within 4 A.
    enclosed = [r for r in computed if int(r["lig_atoms_outside"]) == 0 or r["status"] == "no_surface_within_4A"]
    ok = [r for r in computed if r["status"] == "ok" and int(r["lig_atoms_outside"]) > 0]
    S["computed"] = len(computed)
    S["excluded_enclosed"] = len(enclosed)
    S["excluded_no_surface_4A"] = sum(r["status"] == "no_surface_within_4A" for r in computed)
    S["analysed"] = n = len(ok)
    if n < 3:
        raise RuntimeError("only %d complexes could be analysed; nothing to fit" % n)

    A = {k: np.array([_num(r, c) for r in ok]) for k, c in
         (("d_site", "d_site"), ("d_all", "d_all"), ("d_rest", "d_rest"), ("p", "p_value"),
          ("heavy", "n_heavy_atoms"), ("affinity", "neglogK"), ("buried", "buried_area"))}
    A["pdb"] = [r["pdb"] for r in ok]

    # --- Figure 6: is the binding site deeper than the protein's surface on average?
    S["site_deeper_n"] = int((A["d_site"] > A["d_all"]).sum())
    S["median_d_site"] = float(np.median(A["d_site"])); S["median_d_all"] = float(np.median(A["d_all"]))

    # --- permutation test
    S["n_perm"] = int(ok[0]["n_perm"])
    p = A["p"]
    S["perm_not_significant"] = int((p > 0.05).sum())
    S["perm_significant"] = int((p <= 0.05).sum())
    S["perm_strictest"] = int((p == 0).sum())                 # no random draw was as deep
    # sensitivity: keep the borderline sealed-pocket complexes that still have outer surface within 4 A
    alt = np.array([_num(r, "p_value") for r in computed if r["status"] == "ok"])
    S["alt_analysed"] = int(len(alt)); S["alt_not_significant"] = int((alt > 0.05).sum())

    # --- Figure 7: depth distributions, pooled over all analysed complexes
    H = np.zeros((2, 100))
    for r in ok:
        H[0] += np.array(r["hist_all"].split(), float)
        H[1] += np.array(r["hist_site"].split(), float)
    A["hist_all"], A["hist_site"] = H[0], H[1]
    centres = np.arange(100) + 0.5
    S["mode_depth_all"] = float(centres[H[0].argmax()]); S["mode_depth_site"] = float(centres[H[1].argmax()])

    # --- Figure 8: depth vs protein size (cube root of the number of heavy atoms)
    x = A["heavy"] ** (1 / 3)
    S["size_surface"] = linfit(x, A["d_all"])
    S["size_site"] = linfit(x, A["d_site"])

    # --- Figure 9: depth vs affinity, for "significantly deep" sites (strictest level, as in the paper)
    sig = (p == 0) & np.isfinite(A["affinity"])
    A["significant"] = sig
    S["affinity_all"] = linfit(A["affinity"][sig], A["d_site"][sig])
    S["affinity_buried"] = {}
    for cut in (500, 400, 350):
        m = sig & (A["buried"] < cut)
        S["affinity_buried"][cut] = linfit(A["affinity"][m], A["d_site"][m]) if m.sum() >= 3 else dict(n=int(m.sum()))

    # --- travel depth vs straight-line depth to the hull
    tot = sum(int(r["n_surface_points"]) for r in ok)
    S["gt_straightline_any"] = sum(int(r["n_travel_gt_euclid"]) for r in ok) / tot
    S["gt_straightline_1A"] = sum(int(r["n_travel_gt_euclid_1A"]) for r in ok) / tot
    S["gt_straightline_5A"] = sum(int(r["n_travel_gt_euclid_5A"]) for r in ok) / tot

    S["seconds_total"] = float(np.nansum([_num(r, "seconds") for r in rows]))
    S["seconds_median"] = float(np.median([_num(r, "seconds") for r in ok]))
    return S, A


def read_rows(quick=False):
    """The rows of step 2's CSV file."""
    import csv
    path = paths.dataset_csv(quick)
    if not os.path.exists(path):
        raise FileNotFoundError("%s not found: run step 2 first (code/experiments/step2_dataset.py%s)"
                                % (path, " --quick" if quick else ""))
    return list(csv.DictReader(open(path)))


def load_summary(quick=False):
    """summary.json as written by run(); the buried-area keys come back as integers."""
    import json
    path = paths.summary_json(quick)
    if not os.path.exists(path):
        raise FileNotFoundError("%s not found: run step 3 first (code/experiments/step3_statistics.py%s)"
                                % (path, " --quick" if quick else ""))
    S = json.load(open(path))
    S["affinity_buried"] = {int(k): v for k, v in S["affinity_buried"].items()}
    return S


def run(quick=False, log=print):
    """Step 3 as called by runProject.py.  Returns the summary dict S."""
    import json
    S, _ = compute_statistics(read_rows(quick))
    with open(paths.summary_json(quick), "w") as fh:
        json.dump(S, fh, indent=1, default=float)
    P = read_paper_values(paths.PAPER_TXT)
    log("  analysed %d complexes; significantly deep binding sites: %d (%.1f%%)   paper: %d of %d (%.1f%%)"
        % (S["analysed"], S["perm_significant"], 100.0 * S["perm_significant"] / S["analysed"],
           P["perm.significant"], P["dataset.analysed"], 100.0 * P["perm.significant"] / P["dataset.analysed"]))
    log("  surface depth vs size:  R^2 = %.2f   paper %.2f" % (S["size_surface"]["R2"], P["size.surface.r2"]))
    log("  site depth vs size:     R^2 = %.2f   paper %.2f" % (S["size_site"]["R2"], P["size.site.r2"]))
    log("  site depth vs affinity: R^2 = %.3f  paper %.3f" % (S["affinity_all"]["R2"], P["affinity.r2"]))
    return S


if __name__ == "__main__":
    run(quick="--quick" in sys.argv[1:])
