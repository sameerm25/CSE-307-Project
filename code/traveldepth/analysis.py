"""The analyses the paper runs on top of travel depth.

This file is a library used by steps 1 and 2.  Run on its own, it runs the
binding-site analysis of step 2 on one complex:

    python code/traveldepth/analysis.py                                 1MK5 with biotin (BTN)
    python code/traveldepth/analysis.py data/structures/1a0q.pdb HEP

prints the number of binding-site surface points, their average and maximum
depth against the whole surface, the permutation-test p-value (100,000
draws), and the buried surface area.
"""
from __future__ import annotations

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    import os as _os
    import sys as _sys
    _sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import numpy as np
from scipy.spatial import cKDTree


def binding_site_points(verts, ligand_coords, cutoff=4.0):
    """Indices of the surface points that make up the binding site.

    Paper: "For each atom in the ligand, the single nearest surface point was
    found and included in the binding site if it was within an arbitrary
    threshold of 4 A."  (Deliberately conservative: at most one surface point
    per ligand atom.)
    """
    d, idx = cKDTree(verts).query(ligand_coords, k=1)
    return np.unique(idx[d <= cutoff])


def permutation_p_value(depths, site_idx, n_perm=1_000_000, seed=0, chunk=100_000):
    """Is the binding site deeper than a random set of surface points of the same size?

    Paper: draw as many surface points at random as there are binding-site
    points, average their depth, repeat; p = (number of draws whose average
    is greater than the binding site's average) / (number of draws).  The paper used
    5,000,000 draws (smallest non-zero p = 2e-7); the default here is 1,000,000
    (smallest non-zero p = 1e-6).
    """
    rng = np.random.default_rng(seed)
    n, k = len(depths), len(site_idx)
    observed = depths[site_idx].mean()
    greater = 0
    done = 0
    while done < n_perm:
        m = min(chunk, n_perm - done)
        draw = rng.integers(0, n, size=(m, k))
        if k > 1:  # draws are without replacement: redo the rare rows with a repeated point
            s = np.sort(draw, axis=1)
            bad = np.flatnonzero((s[:, 1:] == s[:, :-1]).any(axis=1))
            for r in bad:
                draw[r] = rng.choice(n, size=k, replace=False)
        greater += int((depths[draw].mean(axis=1) > observed).sum())
        done += m
    return greater / n_perm


def atom_depths(verts, vert_depth, atom_coords, atom_radii):
    """Per-atom depth = mean depth of the surface points that belong to the atom
    (a surface point belongs to the atom whose van der Waals sphere is nearest).
    Atoms that own no surface point are buried: NaN."""
    owner = nearest_atom(verts, atom_coords, atom_radii)
    s = np.bincount(owner, weights=vert_depth, minlength=len(atom_coords))
    c = np.bincount(owner, minlength=len(atom_coords))
    return np.where(c > 0, s / np.maximum(c, 1), np.nan)


def nearest_atom(points, atom_coords, atom_radii, k=8):
    """Index of the atom whose van der Waals surface is nearest to each point."""
    k = min(k, len(atom_coords))
    d, idx = cKDTree(atom_coords).query(points, k=k)
    if k == 1:
        return idx
    best = np.argmin(d - atom_radii[idx], axis=1)
    return idx[np.arange(len(points)), best]


# ---------------------------------------------------------------------------
# Solvent accessible surface area (Shrake & Rupley), for the buried-area term
# ---------------------------------------------------------------------------
def _sphere_points(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


def sasa(coords, radii, probe=1.4, n_points=200, subset=None):
    """Solvent accessible surface area (A^2) of each atom in `subset` (default: all),
    in the presence of all atoms in `coords`."""
    coords = np.asarray(coords, float)
    R = np.asarray(radii, float) + probe
    tree = cKDTree(coords)
    unit = _sphere_points(n_points)
    idx = np.arange(len(coords)) if subset is None else np.asarray(subset)
    out = np.zeros(len(idx))
    rmax = R.max()
    for j, i in enumerate(idx):
        pts = coords[i] + R[i] * unit
        nb = [q for q in tree.query_ball_point(coords[i], R[i] + rmax) if q != i]
        if nb:
            d2 = ((pts[:, None, :] - coords[nb][None, :, :]) ** 2).sum(axis=2)
            free = ~(d2 < (R[nb] ** 2)[None, :]).any(axis=1)
        else:
            free = np.ones(n_points, bool)
        out[j] = 4 * np.pi * R[i] ** 2 * free.mean()
    return out


def buried_area(protein_coords, protein_radii, ligand_coords, ligand_radii, probe=1.4):
    """Solvent accessible area lost when the ligand binds:
    SASA(protein) + SASA(ligand) - SASA(complex)."""
    tree = cKDTree(protein_coords)
    reach = protein_radii.max() + ligand_radii.max() + 2 * probe + 0.1
    near = np.unique(np.concatenate([np.array(x, dtype=int) for x in tree.query_ball_point(ligand_coords, reach)]))
    if len(near) == 0:
        return 0.0
    all_c = np.vstack([protein_coords, ligand_coords])
    all_r = np.concatenate([protein_radii, ligand_radii])
    lig_idx = len(protein_coords) + np.arange(len(ligand_coords))
    prot_alone = sasa(protein_coords, protein_radii, probe, subset=near).sum()
    prot_bound = sasa(all_c, all_r, probe, subset=near).sum()
    lig_alone = sasa(ligand_coords, ligand_radii, probe).sum()
    lig_bound = sasa(all_c, all_r, probe, subset=lig_idx).sum()
    return float((prot_alone - prot_bound) + (lig_alone - lig_bound))


if __name__ == "__main__":
    import os
    import sys
    from experiments import paths
    from traveldepth import compute_travel_depth, load_structure
    pdb = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.STRUCTURES, "1mk5.pdb")
    lig_name = sys.argv[2] if len(sys.argv) > 2 else "BTN"
    macro, lig, _ = load_structure(pdb, lig_name)
    if len(lig) == 0:
        sys.exit("ligand %s not found in %s" % (lig_name, pdb))
    r = compute_travel_depth(macro.coords, macro.radii)
    site = binding_site_points(r.verts, lig.coords)
    p = permutation_p_value(r.vert_depth, site, n_perm=100_000)
    print("%s with %s (%d ligand atoms)" % (os.path.basename(pdb), lig_name, len(lig)))
    print("  binding site: %d surface points, average depth %.1f A, maximum %.1f A"
          % (len(site), r.vert_depth[site].mean(), r.vert_depth[site].max()))
    print("  whole surface: %d points, average depth %.1f A" % (len(r.verts), r.mean_depth))
    print("  permutation test (100,000 draws): p %s" % ("< 1e-5 (no random draw as deep)" if p == 0 else "= %.3g" % p))
    print("  buried surface area: %.0f A^2" % buried_area(macro.coords, macro.radii, lig.coords, lig.radii))
