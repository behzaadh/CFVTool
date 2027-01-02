"""Measure the acidizing simulation with every linear solver and number of threads.

    python run_profiling.py <folder with the programs> [--threads 1 2 4 8] [--steps N]

The runs go one after another, because programs running at the same time would slow each other down.
Each run takes minutes: close other programs first. The times go to results.csv.
Needs only the standard library; plot_profiling.py draws the figure.
"""

import argparse
import csv
import os
import pathlib
import subprocess
import sys

# Program and whether it can use several threads. Solvers that are not built are skipped.
# The diagonal preconditioner is missing on purpose: it does not converge here, see README.md.
PROGRAMS = [
    ("mkl_direct", True),
    ("eigen_iterative_ilut", True),
    ("mkl_iterative_ilut", True),
    ("eigen_direct", False),
]
COLUMNS = ["solver", "threads", "steps", "total_s", "linear_solver_s", "pore_volumes", "mean_porosity"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=pathlib.Path, help="folder with the compiled programs")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--steps", type=int, default=20000, help="stop early, for a quick look")
    parser.add_argument("--dll-path", default="", help="folders with the DLLs of MKL (Windows), separated by ;")
    parser.add_argument("--output", type=pathlib.Path, default=pathlib.Path(__file__).with_name("results.csv"))
    args = parser.parse_args()

    environment = dict(os.environ)
    environment["PATH"] = os.pathsep.join(filter(None, [args.dll_path, environment.get("PATH", "")]))
    suffix = ".exe" if os.name == "nt" else ""
    runs = [
        (args.folder / (name + suffix), threads)
        for name, parallel in PROGRAMS
        if (args.folder / (name + suffix)).exists()
        for threads in (args.threads if parallel else [1])
    ]
    if not runs:
        sys.exit(f"no programs in {args.folder}; build with -DCFVTOOL_BUILD_PROFILING=ON")

    failed = False
    with open(args.output, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(COLUMNS)
        for program, threads in runs:
            print(f"{program.stem}, {threads} thread(s) ...", flush=True)
            result = subprocess.run(
                [str(program.resolve()), str(threads), str(args.steps)],
                env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            lines = [line for line in result.stdout.splitlines() if line.startswith("RESULT,")]
            if result.returncode != 0 or not lines:
                failed = True
                print(f"  failed with code {result.returncode}:\n{result.stdout[-500:]}", flush=True)
                continue
            row = lines[0].split(",")[1:]
            writer.writerow(row)
            file.flush()
            print(f"  {float(row[3]):.1f} s, {float(row[4]):.1f} s of it in the linear solver", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
