"""Step 5: write outputs/RESULTS.md, every number of the run next to the paper's.

    python code/experiments/step5_report.py            (instant)
    python code/experiments/step5_report.py --quick    report on the --quick results

Reads:   outputs/tables/tests.txt                  from step 0 (optional)
         outputs/tables/validation.csv, sensitivity.csv   from step 1
         outputs/tables/summary.json               from step 3
         outputs/figures/                          the list of figures from step 4
         data/paper_reference_values.txt           the paper's numbers
Writes:  outputs/RESULTS.md
"""
from __future__ import annotations

import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

from experiments import paths
from experiments.data_io import read_paper_values


def _pct(a, b):
    return "%d of %d (%.1f%%)" % (a, b, 100.0 * a / b)


def _eq(f):
    return ("y = %.2fx %s %.2f" % (f["slope"], "+" if f["intercept"] >= 0 else "-", abs(f["intercept"]))).replace("-", "−")


def write_report(path, val_rows, sens_rows, S, paper, figures, quick=False, test_summary=None):
    P = paper
    L = ["# Travel depth reproduction: results of this run", ""]
    if quick:
        L += ["> **Quick mode**: only part of the dataset and fewer permutation draws were used. "
              "Run `python runProject.py` without `--quick` for the full results.", ""]
    if test_summary:
        L += ["**Synthetic-shape tests:** " + test_summary, ""]

    L += ["## Experiment 1: depths of the paper's example structures", "",
          "| Structure | Quantity | Ours (Å) | Paper (Å) | Difference (Å) |", "|---|---|---|---|---|"]
    for r in val_rows:
        L.append("| %s | %s | %.1f | %s | %s |" % (r["structure"], r["quantity"], r["ours"],
                                                   "" if r["paper"] == "" else "%.1f" % r["paper"],
                                                   "" if r["difference"] == "" else ("%+.1f" % r["difference"]).replace("-", "−")))
    diffs = [abs(r["difference"]) for r in val_rows if r["difference"] != ""]
    L += ["", "Largest difference: **%.1f Å** over %d published values." % (max(diffs), len(diffs)), ""]

    if sens_rows:
        L += ["### Sensitivity to grid spacing and orientation", "",
              "| Structure | Setting | Site average (Å) | Site max (Å) | Surface mean (Å) | Surface max (Å) | Seconds |",
              "|---|---|---|---|---|---|---|"]
        for r in sens_rows:
            L.append("| %s | %s | %.1f | %.1f | %.1f | %.1f | %.1f |" % (r["pdb"], r["setting"], r["site_avg"], r["site_max"],
                                                                    r["surface_mean"], r["surface_max"], r["seconds"]))
        L.append("")

    if S:
        n, pn = S["analysed"], int(P["dataset.analysed"])
        sz, ss, af = S["size_surface"], S["size_site"], S["affinity_all"]
        rows = [
            ("Complexes listed", "%d" % S["listed"], "%d" % P["dataset.listed"]),
            ("Skipped: ligand is several residues (peptide, sugar chain)", "%d" % S["skipped_ligand"], "not stated"),
            ("Left out: ligand enclosed, not reachable by solvent", _pct(S["excluded_enclosed"], S["computed"]),
             _pct(int(P["dataset.excluded_enclosed"]), int(P["dataset.listed"]))),
            ("Complexes analysed", "%d" % n, "%d" % pn),
            ("Binding site deeper than the protein's average surface (Fig. 6)", _pct(S["site_deeper_n"], n), '"vast majority"'),
            ("Permutation test: significantly deep, p < 0.05", _pct(S["perm_significant"], n), _pct(int(P["perm.significant"]), pn)),
            ("Permutation test: not significant, p > 0.05", _pct(S["perm_not_significant"], n), _pct(int(P["perm.not_significant"]), pn)),
            ("Permutation test: no random draw as deep", _pct(S["perm_strictest"], n) + ", p < %.0e" % (1.0 / S["n_perm"]),
             _pct(int(P["perm.strictest"]), pn) + ", p < %.0e" % (1.0 / P["perm.n_draws"])),
            ("Same, keeping borderline sealed-pocket ligands: p > 0.05", _pct(S["alt_not_significant"], S["alt_analysed"]), ""),
            ("Most common depth, all surface points (Fig. 7)", "%.0f–%.0f Å" % (S["mode_depth_all"] - .5, S["mode_depth_all"] + .5), "about 2–3 Å (read off plot)"),
            ("Most common depth, binding-site points (Fig. 7)", "%.0f–%.0f Å" % (S["mode_depth_site"] - .5, S["mode_depth_site"] + .5), "about 10–15 Å (read off plot)"),
            ("Surface depth vs size^(1/3): fit (Fig. 8)", _eq(sz), _eq(dict(slope=P["size.surface.slope"], intercept=P["size.surface.intercept"]))),
            ("Surface depth vs size^(1/3): R²", "%.2f" % sz["R2"], "%.2f" % P["size.surface.r2"]),
            ("Site depth vs size^(1/3): fit (Fig. 8)", _eq(ss), _eq(dict(slope=P["size.site.slope"], intercept=P["size.site.intercept"]))),
            ("Site depth vs size^(1/3): R²", "%.2f" % ss["R2"], "%.2f" % P["size.site.r2"]),
            ("Site depth vs affinity, significant sites: fit (Fig. 9)", _eq(af), _eq(dict(slope=P["affinity.slope"], intercept=P["affinity.intercept"]))),
            ("Site depth vs affinity, significant sites: R²", "%.3f (n = %d)" % (af["R2"], af["n"]), "%.3f (n = %d)" % (P["affinity.r2"], P["affinity.n"])),
        ]
        for cut in (500, 400, 350):
            f = S["affinity_buried"][cut]
            ours = ("%.2f (n = %d, p = %.2f)" % (f["R"], f["n"], f["p"])).replace("-", "−") if "R" in f else "n = %d (too few)" % f["n"]
            rows.append(("Depth-affinity R, buried area < %d Å²" % cut, ours, "%.2f" % P["affinity.r.buried_lt_%d" % cut]))
        rows += [("Surface points with travel depth > straight-line depth + 5 Å", "%.1f%%" % (100 * S["gt_straightline_5A"]),
                  "%.0f%%" % (100 * P["straightline.frac_gt_5A"])),
                 ("Same, by more than 1 Å", "%.1f%%" % (100 * S["gt_straightline_1A"]), "not reported"),
                 ("Processor time, all complexes", "%.0f s (median %.1f s per complex)" % (S["seconds_total"], S["seconds_median"]), '"less than a week"')]
        L += ["## Experiment 2: protein-ligand complexes", "", "| Quantity | This run | Paper |", "|---|---|---|"]
        L += ["| %s | %s | %s |" % r for r in rows]
        L.append("")

    L += ["## Figures", ""]
    for f in figures:
        L.append("- `%s`" % os.path.relpath(f, os.path.dirname(path)))
    L.append("")
    with open(path, "w") as fh:
        fh.write("\n".join(L))
    return path


def run(quick=False, log=print):
    """Step 5 as called by runProject.py: builds RESULTS.md from the saved tables."""
    import csv
    import glob
    from experiments.step3_statistics import load_summary

    def table(name, numeric):
        rows = list(csv.DictReader(open(os.path.join(paths.TAB, name))))
        for r in rows:
            for k in numeric:
                r[k] = float(r[k]) if r[k] != "" else ""
        return rows

    val_rows = table("validation.csv", ("ours", "paper", "difference"))
    sens_rows = table("sensitivity.csv", ("site_avg", "site_max", "surface_mean", "surface_max", "seconds"))
    S = load_summary(quick)
    tests = os.path.join(paths.TAB, "tests.txt")
    test_summary = open(tests).read().strip().splitlines()[-1] if os.path.exists(tests) else None
    figures = sorted(glob.glob(os.path.join(paths.FIG, "*.png")))
    out = write_report(os.path.join(paths.OUT, "RESULTS.md"), val_rows, sens_rows, S,
                       read_paper_values(paths.PAPER_TXT), figures, quick=quick, test_summary=test_summary)
    log("  wrote outputs/RESULTS.md (%d figures listed)" % len(figures))
    return out


if __name__ == "__main__":
    run(quick="--quick" in sys.argv[1:])
