"""Step 0: check the travel-depth code on artificial shapes whose depth is known.

    python code/experiments/step0_tests.py

Reads:   nothing (the shapes are built in code/tests/test_synthetic.py)
Writes:  outputs/tables/tests.txt   one line per test (passed / FAILED) and a summary line
Prints:  the same, e.g. "5 of 5 tests passed"

These tests are not in the paper.  They confirm that the algorithm behaves
correctly before it is compared with the paper (step 1).
"""
import os
import sys

if __name__ == "__main__":                        # run directly: make code/ importable, use .venv/
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from experiments.paths import bootstrap
    bootstrap(__file__)

from experiments import paths


def run(log=print):
    """Run every test_* function in code/tests/test_synthetic.py; returns the summary line."""
    sys.path.insert(0, os.path.join(paths.CODE, "tests"))
    import test_synthetic
    names = sorted(n for n in dir(test_synthetic) if n.startswith("test_"))
    lines, failed = [], []
    for name in names:
        try:
            getattr(test_synthetic, name)()
            lines.append("passed  %s" % name)
        except AssertionError as exc:
            failed.append(name)
            lines.append("FAILED  %s  (%s)" % (name, exc))
        log("  " + lines[-1])
    summary = "%d of %d tests passed" % (len(names) - len(failed), len(names))
    if failed:
        summary += "; failed: " + ", ".join(failed)
    paths.make_output_folders()
    with open(os.path.join(paths.TAB, "tests.txt"), "w") as fh:
        fh.write("\n".join(lines + ["", summary]) + "\n")
    log("  " + summary)
    return summary


if __name__ == "__main__":
    run()
