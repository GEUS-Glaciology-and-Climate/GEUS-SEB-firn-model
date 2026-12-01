"""Redo the figures of every run in a folder, then compare that folder with an
earlier run.

    python tools/replot_and_compare.py
        [--runs "output/new version"] [--base "output/2026-03-16"]
        [--stations DY2 KAN_M ...] [--no-plot] [--no-compare]

1. plot_output.main on each <station>_<n>_layers_<freq> folder of --runs.
   A station that fails is reported and skipped.
2. tools/compare_versions.py --new <runs> --base <base>: figures and tables in
   output/comparison <runs> vs <base>.
"""
import argparse
import os
import subprocess
import sys
import traceback

import matplotlib
matplotlib.use("Agg")  # no windows: figures are only written to files

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
os.chdir(REPO)
sys.path.insert(0, REPO)
import plot_output as po  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs", default="output/new version", help="folder of the runs to plot")
    p.add_argument("--base", default="output/2026-03-16",
                   help="earlier run to compare with (default: the March 2026 CARRA run)")
    p.add_argument("--stations", nargs="*", help="only these stations (default: all)")
    p.add_argument("--no-plot", action="store_true", help="skip the figures of each run")
    p.add_argument("--no-compare", action="store_true", help="skip the comparison")
    args = p.parse_args()

    runs = sorted(d for d in os.listdir(args.runs)
                  if os.path.isfile(os.path.join(args.runs, d, "constants.csv")))
    if args.stations:
        # folder <station>_<n>_layers_<freq>
        runs = [r for r in runs if r.rsplit("_", 3)[0] in args.stations]

    failed = []
    if not args.no_plot:
        for i, run_name in enumerate(runs):
            print(f"\n=== [{i + 1}/{len(runs)}] plotting {run_name}")
            try:
                po.main(args.runs + "/", run_name)
            except Exception as e:
                traceback.print_exc()
                failed.append((run_name, repr(e)))
            finally:
                matplotlib.pyplot.close("all")
        print(f"\nPlotted {len(runs) - len(failed)} of {len(runs)} runs")
        for run_name, err in failed:
            print(f"  failed: {run_name}: {err}")

    if not args.no_compare:
        print(f"\n=== comparing {args.runs} with {args.base}")
        cmd = [sys.executable, os.path.join("tools", "compare_versions.py"),
               "--new", args.runs, "--base", args.base]
        if args.stations:
            cmd += ["--stations", *args.stations]
        subprocess.run(cmd, check=False)


if __name__ == "__main__":
    main()
