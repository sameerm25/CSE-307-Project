"""Step 4: every figure of the reproduction, drawn from the files that steps 1-3 saved.

    python code/experiments/step4_figures.py                 (about 1 minute)
    python code/experiments/step4_figures.py --quick         uses the --quick results of steps 2-3
    python code/experiments/step4_figures.py --no-pictures   skip the 3-D PyMOL pictures

Reads:   outputs/tables/validation.csv, sensitivity.csv      from step 1
         outputs/depth_files/<pdb>_surface.npz               from step 1
         outputs/tables/dataset_results.csv                  from step 2
         data/paper_reference_values.txt                     the paper's numbers, drawn alongside ours
         data/validation_structures.txt, data/structures/    to place the ligand / ion in the pictures
Writes:  outputs/figures/*.png                               13 figures (9 without PyMOL)

Paper-style figures keep the paper's figure numbers (fig01 ... fig11).
Figures starting with "compare_" are extra: they put our numbers next to the
paper's so that agreement can be judged at a glance.

3-D surface pictures (fig02, fig03, fig04, fig11) need PyMOL; if it is not
installed they are skipped with a message and everything else still runs.
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from scipy.spatial import ConvexHull

from experiments import paths
from experiments.data_io import read_paper_values, read_validation_structures, structure_path

INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e4e4e4"
OURS, PAPER, ACCENT = "#2a6fb0", "#a3a3a3", "#d9682a"     # palette validated for colour-blind separation
DEPTH_CMAP = LinearSegmentedColormap.from_list("paper_rgb", [(1, 0, 0), (0, 1, 0), (0, 0, 1)])  # paper: red shallow, blue deep

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "savefig.dpi": 170, "savefig.bbox": "tight"})


def _minus(s):
    return s.replace("-", "−")


def _eq(f):
    return _minus("y = %.2fx %s %.2f" % (f["slope"], "+" if f["intercept"] >= 0 else "-", abs(f["intercept"])))


def _save(fig, out_dir, name):
    path = os.path.join(out_dir, name)
    fig.savefig(path); plt.close(fig)
    return path


# ===========================================================================
# Experiment 1 figures
# ===========================================================================
def grid_slice(res, lig, out_dir):
    """Paper Figure 1, drawn from real data: the cube classes and the depths Dijkstra assigns."""
    k = int(round((lig.coords[:, 2].mean() - res.origin[2]) / res.grid))         # slice through the ligand
    cls = res.classes[:, :, k].T
    depth = res.depth_grid[:, :, k].T.copy()
    depth[(cls == 0) | (cls == 3)] = np.nan
    ext = [res.origin[0] - .5, res.origin[0] + cls.shape[1] - .5, res.origin[1] - .5, res.origin[1] + cls.shape[0] - .5]
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.6))
    axes[0].imshow(cls, origin="lower", cmap=ListedColormap(["#4a4a4a", "#e9a23b", "#bcd7ee", "#ffffff"]),
                   vmin=0, vmax=3, extent=ext, interpolation="nearest")
    for name, col in (("O  outside the convex hull (depth 0)", "#ffffff"), ("B  between hull and surface", "#bcd7ee"),
                      ("S  holds surface points", "#e9a23b"), ("I  inside the molecule (never entered)", "#4a4a4a")):
        axes[0].plot([], [], "s", ms=9, mfc=col, mec="#888888", label=name)
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=8)
    axes[0].set_title("Step 5: every 1 Å cube gets a class", loc="left", fontsize=10)
    cmap = DEPTH_CMAP.copy(); cmap.set_bad("#4a4a4a")
    im = axes[1].imshow(depth, origin="lower", cmap=cmap, vmin=0, vmax=res.max_depth, extent=ext, interpolation="nearest")
    axes[1].imshow(np.where(cls == 3, 1.0, np.nan), origin="lower", cmap=ListedColormap(["#ffffff"]), extent=ext)
    cb = fig.colorbar(im, ax=axes[1], orientation="horizontal", fraction=0.045, pad=0.14)
    cb.set_label("travel depth (Å)", fontsize=8)
    axes[1].set_title("Step 6: Dijkstra spreads depth inward from the O cubes", loc="left", fontsize=10)
    near = np.abs(lig.coords[:, 2] - (res.origin[2] + k * res.grid)) < 1.5
    for ax in axes:
        ax.plot(lig.coords[near, 0], lig.coords[near, 1], "o", ms=5, mfc="none", mec="black", mew=1.2)
        ax.set_xlabel("x (Å)", fontsize=8); ax.set_ylabel("y (Å)", fontsize=8); ax.tick_params(labelsize=7)
    fig.suptitle("Paper Figure 1 on real data: one slice of the grid for 1MK5 (black circles: biotin atoms)", fontsize=10, y=0.98)
    return _save(fig, out_dir, "fig01_grid_slice_1mk5.png")


def surface_pictures(results, out_dir, log=print):
    """Paper Figures 2, 3, 4, 11: depth-coloured molecular surfaces (needs PyMOL)."""
    try:
        from traveldepth import viz
        import pymol  # noqa: F401
    except ImportError:
        log("  PyMOL is not installed: skipping the 3-D surface pictures (fig02, fig03, fig04, fig11).")
        return []
    paths = []
    for pdb, (entry, macro, lig, res) in results.items():
        centre = res.verts.mean(0)
        kw = {}
        if entry["kind"] == "pocket":                    # look into the pocket, show the hull edges (Fig. 3)
            kw = dict(look_from=lig.coords.mean(0) + 3 * (lig.coords.mean(0) - centre), ligand_coords=lig.coords, hull=res.hull)
        elif entry["kind"] == "tunnel":                  # look down the tunnel from the nearest hull face (Fig. 4)
            deep = res.verts[int(np.argmax(res.vert_depth))]
            eq = res.hull.equations
            n_out = eq[np.argmin(-(eq[:, :3] @ deep + eq[:, 3])), :3]
            kw = dict(look_from=centre + 50 * n_out, ligand_coords=lig.coords)
        elif entry["kind"] == "dna":                     # side view, paper's 0-14 A colour scale (Fig. 2)
            axis = np.linalg.svd(macro.coords - macro.coords.mean(0))[2][0]
            kw = dict(vmax=14.0, look_from=centre + 50 * np.cross(axis, [1.0, 0.3, 0.2]))
        elif entry["kind"] == "rna" and len(lig):        # look at the Mg site (Fig. 11)
            kw = dict(look_from=lig.coords.mean(0) + 3 * (lig.coords.mean(0) - centre), ligand_coords=lig.coords)
        png = os.path.join(out_dir, "fig%02d_%s_surface.png" % (int(entry["figure"]), pdb))
        vmax = viz.render(png, res.verts, res.faces, res.vert_depth, **kw)
        viz.add_colorbar(png, vmax, title="%s %s (cf. paper Figure %s); red = shallow, blue = deep"
                         % (pdb.upper(), entry["name"], entry["figure"]))
        paths.append(png)
    return paths


def compare_validation(rows, out_dir):
    """Our depth vs the paper's, for every quantity in Table 2 / the colour bars."""
    r = [x for x in rows if x["paper"] != ""]
    ours = np.array([x["ours"] for x in r], float); paper = np.array([x["paper"] for x in r], float)
    labels = ["%s  %s" % (x["pdb"].upper(), x["quantity"]) for x in r]
    order = np.argsort(paper)
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    y = np.arange(len(r))
    for i, j in enumerate(order):
        ax.plot([paper[j], ours[j]], [i, i], color=GRID, lw=3, solid_capstyle="round", zorder=1)
    ax.scatter(paper[order], y, s=60, color=PAPER, zorder=2, label="paper (Table 2 / colour bars)")
    ax.scatter(ours[order], y, s=60, color=OURS, zorder=3, edgecolor="white", linewidth=1.5, label="this reproduction")
    for i, j in enumerate(order):
        d = ours[j] - paper[j]
        ax.text(max(ours[j], paper[j]) + 0.6, i, _minus("%+.1f Å" % d), va="center", fontsize=8, color=INK)
    ax.set_yticks(y); ax.set_yticklabels([labels[j] for j in order], fontsize=8)
    ax.set_xlabel("travel depth (Å)"); ax.set_xlim(0, max(ours.max(), paper.max()) + 4)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    ax.set_title("All %d published depths reproduced within %.1f Å (paper: ~1 Å differences are not meaningful)"
                 % (len(r), np.abs(ours - paper).max()), loc="left", fontsize=9)
    return _save(fig, out_dir, "compare_validation_depths.png")


def compare_sensitivity(rows, out_dir):
    """Does the answer depend on grid spacing or orientation?"""
    pdbs = list(dict.fromkeys(x["pdb"] for x in rows)); settings = [x["setting"] for x in rows if x["pdb"] == pdbs[0]]
    fig, axes = plt.subplots(1, len(pdbs), figsize=(4.2 * len(pdbs), 3.4), sharey=False)
    axes = np.atleast_1d(axes)
    for ax, pdb in zip(axes, pdbs):
        sub = [x for x in rows if x["pdb"] == pdb]
        y = np.arange(len(sub))
        ax.barh(y - 0.2, [x["site_avg"] for x in sub], height=0.36, color=OURS, label="binding site, average")
        ax.barh(y + 0.2, [x["site_max"] for x in sub], height=0.36, color=ACCENT, label="binding site, maximum")
        for yi, x in zip(y, sub):
            ax.text(x["site_avg"] + 0.3, yi - 0.2, "%.1f" % x["site_avg"], va="center", fontsize=7)
            ax.text(x["site_max"] + 0.3, yi + 0.2, "%.1f" % x["site_max"], va="center", fontsize=7)
        ax.set_yticks(y); ax.set_yticklabels(settings if ax is axes[0] else [""] * len(y), fontsize=8)
        ax.invert_yaxis(); ax.set_title(pdb, loc="left", fontsize=9); ax.set_xlabel("travel depth (Å)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.13))
    fig.suptitle("Grid spacing and orientation change binding-site depths by about 1 Å or less", fontsize=9, x=0.02, y=1.04, ha="left")
    return _save(fig, out_dir, "compare_sensitivity.png")


def travel_vs_straightline(results, out_dir):
    """Why travel depth: for the 1A0Q tunnel, straight-line depth to the hull underestimates many points."""
    pdb = next((p for p, v in results.items() if v[0]["kind"] == "tunnel"), next(iter(results)))
    res = results[pdb][3]
    e, t = res.euclidean_depth(), res.vert_depth
    fig, ax = plt.subplots(figsize=(5.0, 4.4))
    hb = ax.hexbin(e, t, gridsize=55, cmap="Blues", bins="log", mincnt=1, linewidths=0)
    m = max(e.max(), t.max())
    ax.plot([0, m], [0, m], color=ACCENT, lw=1.2); ax.text(m * 0.98, m * 0.82, "y = x", color=ACCENT, ha="right", va="top", fontsize=8)
    ax.set_xlabel("straight-line distance to convex hull (Å)"); ax.set_ylabel("travel depth (Å)")
    fig.colorbar(hb, ax=ax, fraction=0.05).set_label("surface points (log scale)", fontsize=8)
    ax.set_title("%s: points above y = x are deeper than the straight-line distance says" % pdb.upper(), loc="left", fontsize=9)
    return _save(fig, out_dir, "compare_travel_vs_straightline_%s.png" % pdb)


# ===========================================================================
# Experiment 2 figures (paper Figures 6-9)
# ===========================================================================
def fig6_site_vs_surface(S, A, out_dir):
    fig, ax = plt.subplots(figsize=(4.8, 4.3))
    ax.scatter(A["d_all"], A["d_site"], s=10, facecolors="none", edgecolors=OURS, linewidths=0.7)
    lim = max(A["d_all"].max(), 14)
    ax.plot([0, lim], [0, lim], color=MUTED, lw=1); ax.text(lim, lim + 1, "y = x", color=MUTED, ha="right", fontsize=8)
    ax.set_xlim(0, lim * 1.02); ax.set_ylim(0, max(60, A["d_site"].max() * 1.05))
    ax.set_xlabel("average travel depth of protein surface (Å)"); ax.set_ylabel("average travel depth of binding site (Å)")
    ax.set_title("Paper Fig. 6: %d of %d binding sites lie above y = x" % (S["site_deeper_n"], S["analysed"]), loc="left", fontsize=9)
    return _save(fig, out_dir, "fig06_site_vs_surface.png")


def fig7_histograms(S, A, out_dir):
    c = np.arange(100) + 0.5
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.plot(c, A["hist_all"] / A["hist_all"].sum(), color=INK, lw=1.8, label="all protein surface points")
    ax.plot(c, A["hist_site"] / A["hist_site"].sum(), color=ACCENT, lw=1.8, ls="--", label="binding-site surface points")
    ax.set_xlim(0, 65); ax.set_ylim(0, None)
    ax.set_xlabel("travel depth (Å)"); ax.set_ylabel("fraction of points per 1 Å bin"); ax.legend(frameon=False)
    ax.set_title("Paper Fig. 7: binding-site points are shifted to greater depth", loc="left", fontsize=9)
    return _save(fig, out_dir, "fig07_depth_histograms.png")


def fig8_size(S, A, paper, out_dir):
    x = A["heavy"] ** (1 / 3); xs = np.array([x.min(), x.max()])
    fig, axes = plt.subplots(2, 1, figsize=(5.4, 6.0), sharex=True)
    for ax, y, key, col, lab in ((axes[0], A["d_site"], "site", ACCENT, "binding site"),
                                 (axes[1], A["d_all"], "surface", OURS, "entire protein surface")):
        f = S["size_" + key]
        ax.scatter(x, y, s=8, facecolors="none", edgecolors=col, linewidths=0.6)
        ax.plot(xs, f["slope"] * xs + f["intercept"], color=INK, lw=1.3, label="ours:  %s, R² = %.2f" % (_eq(f), f["R2"]))
        ps, pi = paper["size.%s.slope" % key], paper["size.%s.intercept" % key]
        ax.plot(xs, ps * xs + pi, color=INK, lw=1.3, ls=":",
                label="paper: %s, R² = %.2f" % (_eq(dict(slope=ps, intercept=pi)), paper["size.%s.r2" % key]))
        ax.set_ylabel("average travel depth (Å)"); ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.set_title(lab, loc="left", fontsize=9)
    axes[1].set_xlabel("(number of heavy atoms)$^{1/3}$")
    fig.suptitle("Paper Fig. 8: depth grows linearly with protein size", fontsize=9, x=0.02, ha="left")
    return _save(fig, out_dir, "fig08_depth_vs_size.png")


def fig9_affinity(S, A, paper, out_dir):
    sig = A["significant"]; aff, ds, bur = A["affinity"], A["d_site"], A["buried"]
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.6], hspace=0.45, wspace=0.3)
    for j, cut in enumerate((500, 400, 350)):
        m = sig & (bur < cut); f = S["affinity_buried"][cut]
        ax = fig.add_subplot(gs[0, j]); ax.scatter(aff[m], ds[m], s=7, color=INK)
        if "R" in f:
            xs = np.array([aff[m].min(), aff[m].max()]); ax.plot(xs, f["slope"] * xs + f["intercept"], color=ACCENT, lw=1.2)
            ax.set_title(_minus("buried < %d Å²\nn = %d, R = %.2f (paper %.2f)" % (cut, f["n"], f["R"], paper["affinity.r.buried_lt_%d" % cut])),
                         loc="left", fontsize=8)
        ax.set_xlim(0, 12); ax.set_ylim(0, 60); ax.set_xlabel("affinity (−log K)", fontsize=8)
        if j == 0:
            ax.set_ylabel("travel depth (Å)", fontsize=8)
    ax = fig.add_subplot(gs[1, :]); f = S["affinity_all"]
    ax.scatter(aff[sig], ds[sig], s=10, color=INK)
    xs = np.array([0, 14])
    ax.plot(xs, f["slope"] * xs + f["intercept"], color=ACCENT, lw=1.3, label="ours:  %s, R² = %.3f" % (_eq(f), f["R2"]))
    ax.plot(xs, paper["affinity.slope"] * xs + paper["affinity.intercept"], color=ACCENT, lw=1.3, ls=":",
            label="paper: %s, R² = %.3f" % (_eq(dict(slope=paper["affinity.slope"], intercept=paper["affinity.intercept"])), paper["affinity.r2"]))
    ax.legend(frameon=False, fontsize=8)
    ax.set_xlim(0, 14); ax.set_ylim(0, 60); ax.set_xlabel("affinity (−log K)"); ax.set_ylabel("binding-site travel depth (Å)")
    ax.set_title("Paper Fig. 9: all significantly deep sites (n = %d): depth does not predict affinity" % f["n"], loc="left", fontsize=9)
    return _save(fig, out_dir, "fig09_depth_vs_affinity.png")


def compare_dataset(S, paper, out_dir):
    """The headline dataset results, ours next to the paper's."""
    n, pn = S["analysed"], paper["dataset.analysed"]
    pct = [
        ("ligand in a significantly\ndeep pocket (p < 0.05)", 100 * S["perm_significant"] / n, 100 * paper["perm.significant"] / pn),
        ("no random draw\nas deep (strictest p)", 100 * S["perm_strictest"] / n, 100 * paper["perm.strictest"] / pn),
        ("not significantly\ndeep (p > 0.05)", 100 * S["perm_not_significant"] / n, 100 * paper["perm.not_significant"] / pn),
        ("ligands left out\nas enclosed", 100 * S["excluded_enclosed"] / S["computed"], 100 * paper["dataset.excluded_enclosed"] / paper["dataset.listed"]),
    ]
    r2 = [("surface depth\nvs size", S["size_surface"]["R2"], paper["size.surface.r2"]),
          ("binding-site depth\nvs size", S["size_site"]["R2"], paper["size.site.r2"]),
          ("binding-site depth\nvs affinity", S["affinity_all"]["R2"], paper["affinity.r2"])]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.9), gridspec_kw=dict(width_ratios=[4, 3], wspace=0.3))
    for ax, data, fmt, xlabel, title in (
            (axes[0], pct, "%.1f%%", "percent of complexes", "Permutation test and exclusions"),
            (axes[1], r2, "%.2f", "R² of the linear fit", "Strength of the trends (Fig. 8, Fig. 9)")):
        y = np.arange(len(data))
        ax.barh(y - 0.19, [d[1] for d in data], height=0.36, color=OURS, label="this reproduction (n = %d)" % n)
        ax.barh(y + 0.19, [d[2] for d in data], height=0.36, color=PAPER, label="paper (n = %d)" % pn)
        top = max(max(d[1], d[2]) for d in data)
        for yi, d in zip(y, data):
            ax.text(d[1] + top * 0.015, yi - 0.19, fmt % d[1], va="center", fontsize=8)
            ax.text(d[2] + top * 0.015, yi + 0.19, fmt % d[2], va="center", fontsize=8, color=MUTED)
        ax.set_yticks(y); ax.set_yticklabels([d[0] for d in data], fontsize=8); ax.invert_yaxis()
        ax.set_xlim(0, top * 1.18); ax.set_xlabel(xlabel); ax.set_title(title, loc="left", fontsize=9)
    axes[0].legend(frameon=False, fontsize=8, loc="lower right")
    return _save(fig, out_dir, "compare_dataset_results.png")


# ===========================================================================
# Reading what steps 1-3 saved, and drawing everything
# ===========================================================================
class SavedSurface:
    """A depth-coloured surface read back from outputs/depth_files/<pdb>_surface.npz."""

    def __init__(self, npz_path):
        d = np.load(npz_path)
        self.verts = d["verts"].astype(float)
        self.faces = d["faces"].astype(np.int64)
        self.vert_depth = d["depth"].astype(float)
        self.hull = ConvexHull(self.verts)

    def euclidean_depth(self):
        """Straight-line distance from every surface point to the convex hull."""
        eq = self.hull.equations
        return np.maximum(np.min(-(self.verts @ eq[:, :3].T + eq[:, 3]), axis=1), 0.0)


def _read_csv(path, numeric):
    import csv
    if not os.path.exists(path):
        raise FileNotFoundError("%s not found: run step 1 first (code/experiments/step1_validation.py)" % path)
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k in numeric:
            r[k] = float(r[k]) if r[k] != "" else ""
    return rows


def run(quick=False, pictures=True, log=print):
    """Step 4 as called by runProject.py.  Returns the paths of the figures written."""
    from traveldepth import compute_travel_depth, load_structure
    from experiments.step3_statistics import compute_statistics, read_rows

    paths.make_output_folders()
    paper = read_paper_values(paths.PAPER_TXT)
    made = []

    # --- experiment 1 figures (from step 1's files)
    val_rows = _read_csv(os.path.join(paths.TAB, "validation.csv"), ("ours", "paper", "difference"))
    sens_rows = _read_csv(os.path.join(paths.TAB, "sensitivity.csv"),
                          ("site_avg", "site_max", "surface_mean", "surface_max", "seconds"))
    made.append(compare_validation(val_rows, paths.FIG))
    made.append(compare_sensitivity(sens_rows, paths.FIG))

    results = {}
    for entry in read_validation_structures(paths.VALIDATION_TXT):
        macro, lig, _ = load_structure(structure_path(paths.STRUCTURES, entry["pdb"]), entry["ligand"])
        npz = os.path.join(paths.DEPTH, entry["pdb"] + "_surface.npz")
        if not os.path.exists(npz):
            raise FileNotFoundError("%s not found: run step 1 first" % npz)
        results[entry["pdb"]] = (entry, macro, lig, SavedSurface(npz))
    made.append(travel_vs_straightline(results, paths.FIG))

    # Figure 1 needs the grid itself, which is not saved: recompute it for the pocket structure (~2 s)
    entry, macro, lig, _ = next(v for v in results.values() if v[0]["kind"] == "pocket")
    made.append(grid_slice(compute_travel_depth(macro.coords, macro.radii), lig, paths.FIG))
    if pictures:
        made += surface_pictures(results, paths.FIG, log)
    else:
        log("  --no-pictures: skipping the 3-D surface pictures")

    # --- experiment 2 figures (from step 2's file)
    S, A = compute_statistics(read_rows(quick))
    made.append(fig6_site_vs_surface(S, A, paths.FIG))
    made.append(fig7_histograms(S, A, paths.FIG))
    made.append(fig8_size(S, A, paper, paths.FIG))
    made.append(fig9_affinity(S, A, paper, paths.FIG))
    made.append(compare_dataset(S, paper, paths.FIG))
    for f in sorted(made):
        log("  wrote outputs/figures/%s" % os.path.basename(f))
    return made


if __name__ == "__main__":
    args = sys.argv[1:]
    run(quick="--quick" in args, pictures="--no-pictures" not in args)
