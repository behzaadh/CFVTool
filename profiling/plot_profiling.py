"""Draw the figure of README.md from results.csv. Needs matplotlib.

    python plot_profiling.py [results.csv] [figure.png]
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = pathlib.Path(__file__).parent
# Name in results.csv: label and color
SOLVERS = {
    "mkl_direct": ("MKL PARDISO (direct)", "#257de0"),
    "eigen_iterative_ilut": ("Eigen BiCGSTAB (iterative)", "#f47230"),
    "mkl_iterative_ilut": ("MKL FGMRES (iterative)", "#00b894"),
    "eigen_direct": ("Eigen SparseLU (direct)", "#f2a600"),
}
TEXT, MUTED, GRID = "#191919", "#666666", "#e4e4e4"


def main():
    source = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results.csv"
    target = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "solver_performance.png"
    times = {}
    with open(source, newline="") as file:
        for row in csv.DictReader(file):
            times.setdefault(row["solver"], {})[int(row["threads"])] = float(row["total_s"]) / 60
    threads = sorted({n for runs in times.values() for n in runs})

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "text.color": TEXT, "axes.labelcolor": MUTED,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6), dpi=160)
    handles = []
    for name, (label, color) in SOLVERS.items():
        if name not in times:
            continue
        runs = sorted(times[name].items())
        n, minutes = zip(*runs)
        style = dict(color=color, linewidth=2, marker="o", markersize=7, markeredgecolor="white", markeredgewidth=1.5)
        line, = left.plot(n, minutes, label=label, zorder=3, **style)
        handles.append(line)
        if len(runs) == 1:  # one thread only: a dashed line for comparison
            left.axhline(minutes[0], color=color, linewidth=1.2, linestyle=(0, (4, 3)), zorder=2)
            left.annotate(f"{minutes[0]:.1f}, always one thread", (threads[-1], minutes[0]), xytext=(0, 5),
                          textcoords="offset points", ha="right", color=TEXT, fontsize=9)
            continue
        right.plot(n, [minutes[0] / m for m in minutes], zorder=3, **style)
        best = min(runs, key=lambda run: run[1])
        left.annotate(f"{best[1]:.1f}", best, xytext=(0, -14), textcoords="offset points", ha="center", color=TEXT, fontsize=9)
        below = name == "eigen_iterative_ilut"  # its line is the lowest one
        right.annotate(f"{minutes[0] / best[1]:.2f}x", (best[0], minutes[0] / best[1]), xytext=(0, -15 if below else 7),
                       textcoords="offset points", ha="center", color=TEXT, fontsize=9)

    ideal = [2 ** (i / 20) for i in range(20 * 10) if 2 ** (i / 20) <= threads[-1]]
    right.plot(ideal, ideal, color=MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
    top = 1.35 * max(max(runs[min(runs)] / m for m in runs.values()) for runs in times.values())
    right.set_ylim(0, max(top, 2))
    right.annotate("ideal", (right.get_ylim()[1] * 0.93,) * 2, xytext=(7, -3), textcoords="offset points", color=MUTED, fontsize=9)
    left.set_ylim(0, 1.15 * max(max(runs.values()) for runs in times.values()))

    left.set_title("Time for the whole simulation [min]", loc="left", fontsize=11, color=TEXT)
    right.set_title("Speed-up over one thread of the same solver", loc="left", fontsize=11, color=TEXT)
    left.yaxis.set_major_locator(MultipleLocator(5))
    right.yaxis.set_major_locator(MultipleLocator(1))
    for axes in (left, right):
        axes.set_xscale("log", base=2)
        axes.set_xticks(threads, [str(n) for n in threads])
        axes.minorticks_off()
        axes.set_xlabel("Threads")
        axes.grid(axis="y", color=GRID, linewidth=0.8)
        axes.set_axisbelow(True)
        axes.tick_params(length=0)
        for side in ("top", "right", "left"):
            axes.spines[side].set_visible(False)
    figure.legend(handles=handles, loc="lower center", ncols=4, frameon=False, labelcolor=TEXT)
    figure.tight_layout(rect=(0, 0.07, 1, 1), w_pad=3)
    figure.savefig(target, facecolor="white")
    print(f"wrote {target}")


if __name__ == "__main__":
    main()
