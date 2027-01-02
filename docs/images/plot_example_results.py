"""Draw example_results.png from the .vtu files of four examples. Needs numpy and matplotlib.

Run these in the folder build/Examples (build/Examples/Release/ holds the programs with Visual Studio):

    acidizing_core_flood
    two_phase_implicit heterogeneous 0.05
    lid_driven_cavity
    diffusion_radial_2d

Then: python docs/images/plot_example_results.py build/Examples/output
"""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

INK, MUTED = "#0b0b0b", "#52514e"
BLUES = LinearSegmentedColormap.from_list("blues", ["#eaf3fd", "#86b6ef", "#2a78d6", "#0d366b"])

# File, field, title, colour limits (None: from the data), scale of x and y kept equal
PANELS = [
    ("acidizing_core_flood", "porosity", "Wormholes in an acidized core: porosity", None, True),
    ("diffusion_radial_2d", "phi", "Diffusion in a half ring", None, True),
    ("two_phase_heterogeneous", "water_saturation", "Waterflood of a heterogeneous reservoir: water saturation", None, False),
    ("lid_driven_cavity", "speed", "Lid-driven cavity, Re = 100: speed", None, True),
]


def read(path, name):
    """Outline of every cell in the xy plane and one value per cell of an ASCII .vtu file."""
    arrays = {a.get("Name"): a.text for a in ET.parse(path).iter("DataArray")}
    points = np.array(arrays["Points"].split(), float).reshape(-1, 3)
    cells = np.array(arrays["connectivity"].split(), int).reshape(-1, 8)
    return points[cells[:, :4], :2], np.array(arrays[name].split(), float)


def main(folder):
    plt.rcParams.update({"font.size": 9, "text.color": INK})
    figure, axes = plt.subplots(2, 2, figsize=(10, 5), width_ratios=[1.7, 1], layout="constrained")
    for ax, (file, name, title, limits, equal) in zip(axes.flat, PANELS):
        outlines, values = read(Path(folder) / f"{file}.vtu", name)
        cells = PolyCollection(outlines, array=values, cmap=BLUES, edgecolors="face", linewidths=0.2)
        if limits:
            cells.set_clim(*limits)
        ax.add_collection(cells)
        ax.autoscale_view()
        ax.margins(0)
        ax.set_aspect("equal" if equal else "auto")
        ax.set_axis_off()
        ax.set_title(title, loc="left", fontsize=10)
        bar = figure.colorbar(cells, ax=ax, shrink=0.8, pad=0.02, aspect=18)
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=0, colors=MUTED)
    figure.savefig(Path(__file__).with_name("example_results.png"), dpi=150, facecolor="white")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "build/Examples/output")
