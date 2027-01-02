"""Draw the figure of the MATLAB comparison from results.csv. Needs matplotlib.

    python plot_results.py [results.csv] [figure.png]
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = pathlib.Path(__file__).parent
# Toolbox and solver in results.csv: label
SOLVERS = {
    ("fvtool", "backslash"): "Original toolbox, backslash",
    ("cfvtool", "pardiso"): "C++ backend, MKL PARDISO",
    ("cfvtool", "backslash"): "C++ backend, backslash (default without MKL)",
    ("cfvtool", "bicgstab"): "C++ backend, BiCGSTAB",
    ("cfvtool", "sparselu"): "C++ backend, SparseLU",
}
SOLVER, REST = "#257de0", "#f2a600"
TEXT, MUTED, GRID = "#191919", "#666666", "#e4e4e4"


def main():
    source = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results.csv"
    target = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "matlab_performance.png"
    with open(source, newline="") as file:
        rows = list(csv.DictReader(file))
    order = list(SOLVERS)
    rows.sort(key=lambda row: (order.index((row["toolbox"], row["solver"])), int(row["threads"])))

    labels = []
    for row in rows:
        threads = int(row["threads"])
        labels.append(f"{SOLVERS[row['toolbox'], row['solver']]}, {threads} thread{'s' if threads > 1 else ''}")
    solver = [float(row["linear_solver_s"]) / 60 for row in rows]
    total = [float(row["total_s"]) / 60 for row in rows]
    rest = [t - s for t, s in zip(total, solver)]

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "text.color": TEXT})
    figure, axes = plt.subplots(figsize=(10, 4.4), dpi=160)
    y = range(len(rows))
    style = dict(height=0.6, edgecolor="white", linewidth=1.5, zorder=3)
    axes.barh(y, solver, color=SOLVER, label="Linear solver", **style)
    axes.barh(y, rest, left=solver, color=REST, label="Rest: matrices, fields, rock properties", **style)
    for i, minutes in enumerate(total):
        axes.annotate(f"{minutes:.1f}", (minutes, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=9)
    axes.set_yticks(y, labels)
    axes.invert_yaxis()
    axes.xaxis.set_major_locator(MultipleLocator(5))
    axes.set_title("Time for the whole simulation in MATLAB [min]", loc="left", fontsize=11)
    axes.grid(axis="x", color=GRID, linewidth=0.8)
    axes.set_axisbelow(True)
    axes.tick_params(length=0, colors=MUTED)
    axes.tick_params(axis="y", labelcolor=TEXT)
    for side in axes.spines.values():
        side.set_visible(False)
    axes.set_xlim(0, 1.08 * max(total))
    figure.legend(loc="lower center", ncols=2, frameon=False)
    figure.tight_layout(rect=(0, 0.08, 1, 1))
    figure.savefig(target, facecolor="white")
    print(f"wrote {target}")


if __name__ == "__main__":
    main()
