"""Generate all educational diagrams and numerical benchmark figures for CFVTool docs.

This script is self-contained (requires only numpy, scipy, and matplotlib) and runs both
locally and inside the GitHub Actions documentation workflow. All diagrams are original
educational illustrations inspired by Versteeg & Malalasekera (2nd ed.) and tailored to
CFVTool's exact notation, sign conventions, and C++ API.

Usage:
    python docs/scripts/generate_figures.py
"""

from __future__ import annotations

from pathlib import Path
import shutil
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import erf
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge, Polygon
from matplotlib.colors import LinearSegmentedColormap

OUT_DIR = Path(__file__).resolve().parent.parent / "figures"

# Cohesive textbook color palette matching docs/images/example_results.png
NAVY = "#0d366b"
BLUE = "#2a78d6"
LIGHT_BLUE = "#eaf3fd"
MID_BLUE = "#b8d6f8"
CORAL = "#d9483b"
LIGHT_CORAL = "#fdeceb"
TEAL = "#158467"
LIGHT_TEAL = "#e5f6f1"
AMBER = "#d97706"
LIGHT_AMBER = "#fef3c7"
PURPLE = "#6d28d9"
LIGHT_PURPLE = "#f3e8ff"
INK = "#1a202c"
MUTED = "#525a66"
GRID_GRAY = "#cbd5e1"
BG_GRAY = "#f8fafc"

BLUES_CMAP = LinearSegmentedColormap.from_list(
    "cfv_blues", ["#eaf3fd", "#86b6ef", "#2a78d6", "#0d366b"]
)

DPI = 180


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.5,
            "axes.edgecolor": "#94a3b8",
            "axes.linewidth": 0.9,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "legend.frameon": True,
            "legend.facecolor": "white",
            "legend.edgecolor": "#cbd5e1",
            "legend.fontsize": 9.2,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def clean_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", linewidth=0.6, color="#dbe4ee", alpha=0.9)


def save_fig(fig: plt.Figure, name: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUT_DIR / name
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor="white", pad_inches=0.15)
    plt.close(fig)
    print(f"  Generated {path.name}")


def draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    subtitle: str = "",
    facecolor: str = LIGHT_BLUE,
    edgecolor: str = BLUE,
    title_color: str = NAVY,
    title_size: float = 10.0,
    sub_size: float = 8.4,
    lw: float = 1.6,
    mono: bool = False,
) -> None:
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.02,rounding_size=0.08",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=3,
    )
    ax.add_patch(box)
    if subtitle:
        ax.text(
            x + w / 2,
            y + h * 0.66,
            title,
            ha="center",
            va="center",
            fontsize=title_size,
            fontweight="bold",
            color=title_color,
            zorder=4,
        )
        ax.text(
            x + w / 2,
            y + h * 0.28,
            subtitle,
            ha="center",
            va="center",
            fontsize=sub_size,
            color=MUTED,
            zorder=4,
            family="monospace" if mono else "DejaVu Sans",
        )
    else:
        ax.text(
            x + w / 2,
            y + h / 2,
            title,
            ha="center",
            va="center",
            fontsize=title_size,
            fontweight="bold",
            color=title_color,
            zorder=4,
        )


def draw_arrow(
    ax: plt.Axes,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color: str = NAVY,
    lw: float = 1.8,
    rad: float = 0.0,
) -> None:
    arr = FancyArrowPatch(
        p1,
        p2,
        arrowstyle="-|>,head_length=6,head_width=3.5",
        connectionstyle=f"arc3,rad={rad}",
        color=color,
        linewidth=lw,
        zorder=5,
    )
    ax.add_patch(arr)


# ---------------------------------------------------------------------------
# Lightweight 1D FVM helper mirroring CFVTool's exact ghost-cell formulation
# ---------------------------------------------------------------------------
def solve_1d_fvm(
    nx: int,
    length: float,
    D_cells: np.ndarray,
    u_val: float = 0.0,
    bc_left: tuple[float, float, float] = (0.0, 1.0, 1.0),
    bc_right: tuple[float, float, float] = (0.0, 1.0, 0.0),
    beta: float = 0.0,
    gamma: np.ndarray | float = 0.0,
    scheme: str = "central",
    averaging: str = "harmonic",
) -> tuple[np.ndarray, np.ndarray]:
    """Solve steady 1D: div(u*phi) - div(D grad phi) + beta*phi + gamma = 0
    using CFVTool's ghost-cell convention (indices 0..nx+1).
    """
    dx = length / nx
    xc = (np.arange(nx) + 0.5) * dx
    ntot = nx + 2

    # Face diffusivity (length nx+1)
    D_pad = np.empty(ntot)
    D_pad[1:-1] = D_cells
    D_pad[0] = D_cells[0]
    D_pad[-1] = D_cells[-1]
    if averaging == "harmonic":
        Df = 2.0 * D_pad[:-1] * D_pad[1:] / np.maximum(D_pad[:-1] + D_pad[1:], 1e-30)
    else:
        Df = 0.5 * (D_pad[:-1] + D_pad[1:])

    M = np.zeros((ntot, ntot))
    rhs = np.zeros(ntot)
    gamma_arr = np.full(nx, gamma) if np.isscalar(gamma) else np.asarray(gamma)

    for i in range(1, nx + 1):
        Dw, De = Df[i - 1], Df[i]
        # -div(D grad phi)
        aw_d = Dw / (dx * dx)
        ae_d = De / (dx * dx)
        M[i, i - 1] -= aw_d
        M[i, i + 1] -= ae_d
        M[i, i] += aw_d + ae_d

        # +div(u phi)
        if scheme == "central":
            M[i, i - 1] += -u_val / (2.0 * dx)
            M[i, i + 1] += u_val / (2.0 * dx)
        elif scheme == "upwind":
            in_lo = max(u_val, 0.0) / dx
            out_lo = min(u_val, 0.0) / dx
            in_hi = min(u_val, 0.0) / dx
            out_hi = max(u_val, 0.0) / dx
            c_lo, c_p, c_hi = -in_lo, out_hi - out_lo, in_hi
            if i == 1:
                c_lo *= 0.5
                c_p -= 0.5 * in_lo
            if i == nx:
                c_hi *= 0.5
                c_p += 0.5 * in_hi
            M[i, i - 1] += c_lo
            M[i, i] += c_p
            M[i, i + 1] += c_hi

        # + beta * phi + gamma = 0 -> M[i,i] += beta, rhs[i] -= gamma
        M[i, i] += beta
        rhs[i] -= gamma_arr[i - 1]

    # Ghost rows matching CFVTool BoundaryCondition.cpp
    AL, BL, CL = bc_left
    M[0, 0] = -(BL / 2.0 - AL / dx)
    M[0, 1] = -(BL / 2.0 + AL / dx)
    rhs[0] = -CL

    AR, BR, CR = bc_right
    M[nx + 1, nx + 1] = BR / 2.0 + AR / dx
    M[nx + 1, nx] = BR / 2.0 - AR / dx
    rhs[nx + 1] = CR

    phi_pad = np.linalg.solve(M, rhs)
    return xc, phi_pad[1:-1]


# ===========================================================================
# FIGURE 1: End-to-End FVM Pipeline in CFVTool
# ===========================================================================
def fig_01_fvm_pipeline() -> None:
    fig, ax = plt.subplots(figsize=(11.5, 4.3))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 4.6)
    ax.axis("off")

    # Stage headers (Pre-processor, Solver, Post-processor — Versteeg Ch. 1)
    stages = [
        (0.2, 3.85, 3.7, 0.55, "1. PRE-PROCESSOR", LIGHT_BLUE, BLUE),
        (4.15, 3.85, 5.45, 0.55, "2. FINITE VOLUME SOLVER", LIGHT_TEAL, TEAL),
        (9.85, 3.85, 1.95, 0.55, "3. POST-PROCESS", LIGHT_AMBER, AMBER),
    ]
    for x, y, w, h, label, fc, ec in stages:
        draw_box(ax, x, y, w, h, label, facecolor=fc, edgecolor=ec, title_color=ec, title_size=9.5, lw=1.3)

    # Row 1: Physical / Mathematical meaning
    steps = [
        (0.2, 2.25, 1.7, 1.25, "Domain & Grid", "Control volumes\n+ ghost layer", LIGHT_BLUE, BLUE),
        (2.2, 2.25, 1.7, 1.25, "Properties & BCs", "Cell/Face fields\nRobin A, B, C", LIGHT_BLUE, BLUE),
        (4.15, 2.25, 1.75, 1.25, "CV Integration", "Gauss theorem\nFlux balances", LIGHT_TEAL, TEAL),
        (6.15, 2.25, 1.6, 1.25, "Sparse System", "Assemble M*phi = b\nAdditive terms", LIGHT_TEAL, TEAL),
        (8.0, 2.25, 1.6, 1.25, "Linear Solve", "Direct (LU/PARDISO)\nor BiCGSTAB", LIGHT_TEAL, TEAL),
        (9.85, 2.25, 1.95, 1.25, "Visualize & Verify", "ParaView (.vtu)\nExact benchmarks", LIGHT_AMBER, AMBER),
    ]
    for x, y, w, h, t, s, fc, ec in steps:
        draw_box(ax, x, y, w, h, t, s, facecolor=fc, edgecolor=ec, title_size=8.9, sub_size=7.7)

    for i in range(len(steps) - 1):
        x1 = steps[i][0] + steps[i][2]
        x2 = steps[i + 1][0]
        draw_arrow(ax, (x1 + 0.03, 2.87), (x2 - 0.03, 2.87), color=NAVY)

    # Row 2: Exact CFVTool C++ API calls
    apis = [
        (0.2, 0.55, 1.7, 1.1, "Mesh API", "createMesh1D/2D/3D\ncreateMeshRadial2D"),
        (2.2, 0.55, 1.7, 1.1, "Fields & BC API", "createBC(mesh)\nharmonicMean(D)"),
        (4.15, 0.55, 1.75, 1.1, "Operators API", "diffusionTerm(D)\nconvection*Term(u)"),
        (6.15, 0.55, 1.6, 1.1, "Assembly API", "M = Mconv - Mdiff\n  + Mt + Mbc"),
        (8.0, 0.55, 1.6, 1.1, "Solver API", "solvePDE(m,M,b)\nPDESolver::solve"),
        (9.85, 0.55, 1.95, 1.1, "Output API", "exportVtu(m,phi)\ninteriorValues(phi)"),
    ]
    for x, y, w, h, t, s in apis:
        draw_box(ax, x, y, w, h, t, s, facecolor=BG_GRAY, edgecolor="#64748b", title_color=INK, title_size=8.7, sub_size=7.4, lw=1.1, mono=True)
        draw_arrow(ax, (x + w / 2, 2.22), (x + w / 2, 1.68), color="#64748b", lw=1.2)

    ax.text(
        6.0,
        0.15,
        "CFVTool mirrors the textbook FVM pipeline: every term in the transport PDE maps 1-to-1 to an additive C++ operator.",
        ha="center",
        va="center",
        fontsize=9.2,
        style="italic",
        color=MUTED,
    )
    save_fig(fig, "fig_01_fvm_pipeline.png")


# ===========================================================================
# FIGURE 2: 2D & 3D Control Volume Flux Balance (Gauss Divergence Theorem)
# ===========================================================================
def fig_02_control_volume_balance() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.8))

    # Left: 2D Control Volume P with fluxes on w, e, s, n
    ax1.set_xlim(-0.3, 4.5)
    ax1.set_ylim(-0.3, 4.3)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title("2D Control Volume Flux Balance", pad=8)

    # Neighbor ghost outlines
    for rx, ry in [(0.3, 1.2), (2.7, 1.2), (1.5, 0.0), (1.5, 2.4)]:
        ax1.add_patch(patches.Rectangle((rx, ry), 1.2, 1.2, fc=BG_GRAY, ec=GRID_GRAY, ls="--", lw=1.0))

    # Central CV P
    ax1.add_patch(patches.Rectangle((1.5, 1.2), 1.2, 1.2, fc=LIGHT_BLUE, ec=NAVY, lw=2.2, zorder=3))
    ax1.scatter([2.1, 0.9, 3.3, 2.1, 2.1], [1.8, 1.8, 1.8, 0.6, 3.0], color=NAVY, s=42, zorder=6)
    ax1.text(2.1, 1.98, "P", ha="center", va="bottom", fontweight="bold", fontsize=12, color=NAVY, zorder=7)
    ax1.text(0.9, 1.98, "W", ha="center", va="bottom", fontweight="bold", fontsize=11, color=MUTED)
    ax1.text(3.3, 1.98, "E", ha="center", va="bottom", fontweight="bold", fontsize=11, color=MUTED)
    ax1.text(2.1, 0.35, "S", ha="center", va="top", fontweight="bold", fontsize=11, color=MUTED)
    ax1.text(2.1, 3.18, "N", ha="center", va="bottom", fontweight="bold", fontsize=11, color=MUTED)

    # Face dots & labels
    faces = [(1.5, 1.8, "w", (-0.14, 0.16)), (2.7, 1.8, "e", (0.14, 0.16)), (2.1, 1.2, "s", (0.16, -0.15)), (2.1, 2.4, "n", (0.16, 0.14))]
    for fx, fy, lbl, (ox, oy) in faces:
        ax1.scatter([fx], [fy], color=CORAL, s=36, zorder=7)
        ax1.text(fx + ox, fy + oy, lbl, color=CORAL, fontweight="bold", fontsize=10.5, ha="center", va="center")

    # Flux arrows
    draw_arrow(ax1, (1.05, 1.62), (1.72, 1.62), color=TEAL, lw=2.0)
    ax1.text(0.65, 1.38, r"$J_w A_w$", color=TEAL, fontsize=9.5, fontweight="bold")
    draw_arrow(ax1, (2.48, 1.62), (3.15, 1.62), color=CORAL, lw=2.0)
    ax1.text(3.25, 1.38, r"$J_e A_e$", color=CORAL, fontsize=9.5, fontweight="bold")
    draw_arrow(ax1, (1.92, 0.8), (1.92, 1.42), color=TEAL, lw=2.0)
    ax1.text(1.42, 0.72, r"$J_s A_s$", color=TEAL, fontsize=9.5, fontweight="bold")
    draw_arrow(ax1, (1.92, 2.18), (1.92, 2.82), color=CORAL, lw=2.0)
    ax1.text(1.42, 2.88, r"$J_n A_n$", color=CORAL, fontsize=9.5, fontweight="bold")

    # Source badge
    ax1.text(2.1, 1.42, r"$S_P V_P$", ha="center", va="center", fontsize=9.2, color=AMBER, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc=LIGHT_AMBER, ec=AMBER, lw=1.0), zorder=7)

    ax1.text(2.1, -0.15, r"Total flux: $\mathbf{J} = \mathbf{u}\phi - \mathcal{D}\nabla\phi$", ha="center", fontsize=9.8, color=INK)

    # Right: 3D Hexahedral Control Volume + Gauss Balance Box
    ax2.set_xlim(0, 5.2)
    ax2.set_ylim(0, 4.6)
    ax2.axis("off")
    ax2.set_title("3D Control Volume & Gauss's Divergence Theorem", pad=8)

    # Isometric cube coordinates
    dx3, dy3 = 0.75, 0.55
    x0, y0, s = 1.15, 1.75, 1.65
    front = [(x0, y0), (x0 + s, y0), (x0 + s, y0 + s), (x0, y0 + s)]
    back = [(px + dx3, py + dy3) for px, py in front]

    # Top face
    ax2.add_patch(Polygon([front[3], front[2], back[2], back[3]], fc="#d4e6fb", ec=NAVY, lw=1.5, zorder=2))
    # Right face
    ax2.add_patch(Polygon([front[1], back[1], back[2], front[2]], fc="#b8d6f8", ec=NAVY, lw=1.5, zorder=2))
    # Front face
    ax2.add_patch(Polygon(front, fc=LIGHT_BLUE, ec=NAVY, lw=1.8, zorder=3))
    # Hidden edges
    for a, b in [(front[0], back[0]), (back[0], back[1]), (back[0], back[3])]:
        ax2.plot([a[0], b[0]], [a[1], b[1]], ls="--", color=NAVY, alpha=0.45, lw=1.1, zorder=2)

    # Center P
    cx, cy = x0 + s / 2 + dx3 / 2, y0 + s / 2 + dy3 / 2
    ax2.scatter([cx], [cy], color=NAVY, s=48, zorder=6)
    ax2.text(cx, cy + 0.16, "P", ha="center", fontweight="bold", fontsize=11.5, color=NAVY, zorder=7)

    # 6 outward normal arrows (e, w, n, s, t, b)
    draw_arrow(ax2, (x0 + s + dx3 / 2, y0 + s / 2 + dy3 / 2), (x0 + s + dx3 / 2 + 0.72, y0 + s / 2 + dy3 / 2), color=CORAL)
    ax2.text(x0 + s + dx3 / 2 + 0.78, y0 + s / 2 + dy3 / 2, r"$\mathbf{A}_e$ (+x)", va="center", color=CORAL, fontsize=9, fontweight="bold")

    draw_arrow(ax2, (x0 + dx3 * 0.2, y0 + s / 2 + dy3 * 0.2), (x0 - 0.58, y0 + s / 2 + dy3 * 0.2), color=TEAL)
    ax2.text(x0 - 0.65, y0 + s / 2 + dy3 * 0.2, r"$\mathbf{A}_w$", ha="right", va="center", color=TEAL, fontsize=9, fontweight="bold")

    draw_arrow(ax2, (x0 + s / 2 + dx3 / 2, y0 + s + dy3 / 2), (x0 + s / 2 + dx3 / 2, y0 + s + dy3 / 2 + 0.55), color=CORAL)
    ax2.text(x0 + s / 2 + dx3 / 2 + 0.08, y0 + s + dy3 / 2 + 0.45, r"$\mathbf{A}_n$ (+y)", va="center", color=CORAL, fontsize=9, fontweight="bold")

    draw_arrow(ax2, (x0 + s / 2, y0 + s / 2), (x0 + s / 2 - 0.42, y0 + s / 2 - 0.34), color=BLUE)
    ax2.text(x0 + s / 2 - 0.5, y0 + s / 2 - 0.44, r"$\mathbf{A}_f$ (+z)", ha="center", color=BLUE, fontsize=9, fontweight="bold")

    # Integral balance summary box
    draw_box(
        ax2,
        0.15,
        0.15,
        4.9,
        1.18,
        "Integral Conservation Law over Control Volume V_P",
        r"$\alpha \frac{\partial}{\partial t}\int_{V_P}\phi\,dV + \sum_f (\mathbf{u}\phi - \mathcal{D}\nabla\phi)_f \cdot \mathbf{A}_f + \int_{V_P}(\beta\phi+\gamma)\,dV = 0$",
        facecolor=BG_GRAY,
        edgecolor=NAVY,
        title_size=9.4,
        sub_size=9.2,
        lw=1.3,
    )

    fig.tight_layout()
    save_fig(fig, "fig_02_control_volume_balance.png")


# ===========================================================================
# FIGURE 3: PDE Classification (Elliptic, Parabolic, Hyperbolic)
# ===========================================================================
def fig_03_pde_classification() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 3.9))

    # 1. Elliptic: Steady diffusion
    ax = axes[0]
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.2, 1.2)
    ax.set_aspect("equal")
    ax.set_title("Elliptic (Steady Diffusion)", color=NAVY)
    ax.add_patch(patches.Rectangle((-1, -1), 2, 2, fc=LIGHT_BLUE, ec=NAVY, lw=2))
    for r in [0.28, 0.55, 0.82]:
        ax.add_patch(patches.Circle((0, 0), r, fc="none", ec=BLUE, ls="--", lw=1.2, alpha=0.85))
    ax.scatter([0], [0], color=CORAL, s=55, zorder=5)
    for ang in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        draw_arrow(ax, (0.14 * np.cos(ang), 0.14 * np.sin(ang)), (0.72 * np.cos(ang), 0.72 * np.sin(ang)), color=BLUE, lw=1.3)
    ax.text(0, -1.14, "Disturbance spreads in ALL directions\nNeeds BCs on the entire boundary", ha="center", va="top", fontsize=8.6, color=MUTED)
    ax.set_xticks([]); ax.set_yticks([])
    for spn in ax.spines.values():
        spn.set_visible(False)

    # 2. Parabolic: Transient Diffusion
    ax = axes[1]
    ax.set_xlim(-0.15, 1.15)
    ax.set_ylim(-0.2, 1.15)
    ax.set_title("Parabolic (Transient Diffusion)", color=TEAL)
    ax.add_patch(Polygon([(0, 0.45), (1, 0.45), (1, 1.0), (0, 1.0)], fc=LIGHT_TEAL, ec="none", alpha=0.85))
    ax.plot([0, 1], [0.45, 0.45], color=TEAL, ls="--", lw=1.4)
    ax.scatter([0.5], [0.45], color=CORAL, s=55, zorder=6)
    ax.text(0.5, 0.36, r"Event at $(x_0, t_0)$", ha="center", va="top", fontsize=8.6, color=CORAL, fontweight="bold")
    ax.text(0.5, 0.74, "Zone of Influence\n(t > t0, all x)", ha="center", va="center", fontsize=9.0, color=TEAL, fontweight="bold")
    draw_arrow(ax, (0, 0), (1.08, 0), color=INK, lw=1.5)
    draw_arrow(ax, (0, 0), (0, 1.08), color=INK, lw=1.5)
    ax.text(1.06, -0.07, "x", fontsize=10, fontweight="bold")
    ax.text(-0.08, 1.05, "t", fontsize=10, fontweight="bold")
    ax.text(0.5, -0.18, "Marches forward in time (t >= t0)\nNeeds IC + boundary conditions", ha="center", va="top", fontsize=8.6, color=MUTED)
    ax.set_xticks([]); ax.set_yticks([])
    for spn in ax.spines.values():
        spn.set_visible(False)

    # 3. Hyperbolic: Pure Advection / Wave
    ax = axes[2]
    ax.set_xlim(-0.15, 1.15)
    ax.set_ylim(-0.2, 1.15)
    ax.set_title("Hyperbolic (Pure Advection / Wave)", color=CORAL)
    ax.add_patch(Polygon([(0.42, 0.45), (0.65, 1.0), (0.98, 1.0)], fc=LIGHT_CORAL, ec="none", alpha=0.8))
    ax.add_patch(Polygon([(0.42, 0.45), (0.12, 0.0), (0.35, 0.0)], fc=LIGHT_AMBER, ec="none", alpha=0.8))
    ax.plot([0.12, 0.98], [0.0, 1.0], color=CORAL, lw=1.8)
    ax.plot([0.35, 0.65], [0.0, 1.0], color=CORAL, lw=1.8, ls="--")
    ax.scatter([0.42], [0.45], color=NAVY, s=55, zorder=6)
    ax.text(0.77, 0.85, "Zone of\nInfluence", ha="center", fontsize=8.4, color=CORAL, fontweight="bold")
    ax.text(0.24, 0.14, "Domain of\nDependence", ha="center", fontsize=8.2, color=AMBER, fontweight="bold")
    draw_arrow(ax, (0, 0), (1.08, 0), color=INK, lw=1.5)
    draw_arrow(ax, (0, 0), (0, 1.08), color=INK, lw=1.5)
    ax.text(1.06, -0.07, "x", fontsize=10, fontweight="bold")
    ax.text(-0.08, 1.05, "t", fontsize=10, fontweight="bold")
    ax.text(0.5, -0.18, "Finite propagation speed along\ncharacteristics (x - u t = const)", ha="center", va="top", fontsize=8.6, color=MUTED)
    ax.set_xticks([]); ax.set_yticks([])
    for spn in ax.spines.values():
        spn.set_visible(False)

    fig.tight_layout()
    save_fig(fig, "fig_03_pde_classification.png")


# ===========================================================================
# FIGURE 4: 1D Structured Grid & Ghost Cells (Uniform vs Non-Uniform)
# ===========================================================================
def fig_04_1d_grid_ghost_cells() -> None:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11.2, 5.2), gridspec_kw={"height_ratios": [1.05, 1.0]})

    # Top panel: Uniform 1D mesh with ghost cells (Nx = 4)
    ax1.set_xlim(-1.2, 5.3)
    ax1.set_ylim(-0.65, 1.55)
    ax1.axis("off")
    ax1.set_title("1D Uniform Mesh in CFVTool: createMesh1D(Nx=4, Lx) — Interior + Ghost Cells", loc="left", color=NAVY)

    # Draw cells: index 0 (ghost), 1..4 (interior), 5 (ghost)
    for idx in range(6):
        x0 = idx - 1.0
        is_ghost = idx in (0, 5)
        fc = LIGHT_AMBER if is_ghost else LIGHT_BLUE
        ec = AMBER if is_ghost else NAVY
        ls = "--" if is_ghost else "-"
        ax1.add_patch(patches.Rectangle((x0, 0.15), 1.0, 0.75, fc=fc, ec=ec, ls=ls, lw=1.8))
        cx = x0 + 0.5
        ax1.scatter([cx], [0.525], color=ec, s=45, zorder=5)
        role = "Ghost 0" if idx == 0 else ("Ghost Nx+1" if idx == 5 else f"Cell i={idx}")
        ax1.text(cx, 0.72, role, ha="center", va="center", fontsize=8.8, fontweight="bold", color=ec)
        ax1.text(cx, 0.30, rf"$\phi_{{{idx}}}$", ha="center", va="center", fontsize=10.5, color=INK)

    # Domain boundaries highlighted
    ax1.plot([0, 0], [0.0, 1.08], color=CORAL, lw=3.0, zorder=6)
    ax1.plot([4, 4], [0.0, 1.08], color=CORAL, lw=3.0, zorder=6)
    ax1.text(0, 1.15, "Left boundary\nx = 0 (face 0)", ha="center", va="bottom", fontsize=8.5, color=CORAL, fontweight="bold")
    ax1.text(4, 1.15, "Right boundary\nx = Lx (face Nx)", ha="center", va="bottom", fontsize=8.5, color=CORAL, fontweight="bold")

    # Faces
    for f in range(5):
        ax1.scatter([f], [0.525], color=CORAL, marker="|", s=120, lw=2.4, zorder=6)
        ax1.text(f, -0.05, f"f={f}", ha="center", va="top", fontsize=8.2, color=CORAL)

    # Width bracket
    ax1.annotate("", xy=(1.0, -0.35), xytext=(2.0, -0.35), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.4))
    ax1.text(1.5, -0.45, r"$\Delta x = L_x / N_x$ (Cellsize.X[2])", ha="center", va="top", fontsize=8.8, color=NAVY)
    ax1.annotate("", xy=(1.5, 1.08), xytext=(2.5, 1.08), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.4))
    ax1.text(2.0, 1.14, r"$\delta x_{PE} = \frac{1}{2}(\Delta x_P + \Delta x_E)$", ha="center", va="bottom", fontsize=9.0, color=TEAL)

    # Bottom panel: Non-uniform 1D mesh (stretched near wall)
    ax2.set_xlim(-0.55, 5.75)
    ax2.set_ylim(-0.65, 1.45)
    ax2.axis("off")
    ax2.set_title("Non-Uniform 1D Mesh: createMesh1D(xFaceCenters) — Face-to-Face Cell Widths", loc="left", color=NAVY)

    faces_x = np.array([0.0, 0.35, 0.85, 1.65, 2.75, 4.15])
    dx_int = np.diff(faces_x)
    # Ghost widths match adjacent boundary cell width
    x_edges = np.concatenate(([faces_x[0] - dx_int[0]], faces_x, [faces_x[-1] + dx_int[-1]]))
    for idx in range(len(x_edges) - 1):
        x0, x1 = x_edges[idx], x_edges[idx + 1]
        is_ghost = idx in (0, len(x_edges) - 2)
        fc = LIGHT_AMBER if is_ghost else LIGHT_TEAL
        ec = AMBER if is_ghost else TEAL
        ls = "--" if is_ghost else "-"
        ax2.add_patch(patches.Rectangle((x0, 0.15), x1 - x0, 0.72, fc=fc, ec=ec, ls=ls, lw=1.7))
        cx = 0.5 * (x0 + x1)
        ax2.scatter([cx], [0.51], color=ec, s=40, zorder=5)
        lbl = "G" if is_ghost else f"P{idx}"
        ax2.text(cx, 0.70, lbl, ha="center", va="center", fontsize=8.6, fontweight="bold", color=ec)

    ax2.plot([faces_x[0], faces_x[0]], [0.02, 1.02], color=CORAL, lw=2.8)
    ax2.plot([faces_x[-1], faces_x[-1]], [0.02, 1.02], color=CORAL, lw=2.8)
    ax2.annotate("", xy=(faces_x[2], -0.22), xytext=(faces_x[3], -0.22), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.4))
    ax2.text(0.5 * (faces_x[2] + faces_x[3]), -0.32, r"$\Delta x_P$", ha="center", va="top", fontsize=9.2, color=TEAL)
    ax2.annotate("", xy=(faces_x[3], -0.22), xytext=(faces_x[4], -0.22), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.4))
    ax2.text(0.5 * (faces_x[3] + faces_x[4]), -0.32, r"$\Delta x_E$", ha="center", va="top", fontsize=9.2, color=TEAL)
    cP = 0.5 * (faces_x[2] + faces_x[3])
    cE = 0.5 * (faces_x[3] + faces_x[4])
    ax2.annotate("", xy=(cP, 1.03), xytext=(cE, 1.03), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.4))
    ax2.text(0.5 * (cP + cE), 1.10, r"Face $e$ is NOT midpoint of $P, E$: $\delta x_{PE} = \frac{1}{2}(\Delta x_P + \Delta x_E)$", ha="center", va="bottom", fontsize=8.8, color=NAVY)

    fig.tight_layout()
    save_fig(fig, "fig_04_1d_grid_ghost_cells.png")


# ===========================================================================
# FIGURE 5: 2D Linear Indexing G(i,j) & Staggered FaceVariable Layout
# ===========================================================================
def fig_05_2d_indexing_staggered() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))
    nx, ny = 3, 3

    # Left: Linear index G(i,j) = i + j*(Nx+2)
    ax1.set_xlim(-0.35, nx + 2.35)
    ax1.set_ylim(-0.45, ny + 2.4)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title(r"2D Padded Grid & Column-Major Index $G(i,j) = i + j(N_x+2)$", fontsize=10.5, color=NAVY)

    for j in range(ny + 2):
        for i in range(nx + 2):
            g = i + j * (nx + 2)
            corner = (i in (0, nx + 1)) and (j in (0, ny + 1))
            ghost = (i in (0, nx + 1)) or (j in (0, ny + 1))
            if corner:
                fc, ec = "#e2e8f0", "#94a3b8"
            elif ghost:
                fc, ec = LIGHT_AMBER, AMBER
            else:
                fc, ec = LIGHT_BLUE, NAVY
            ax1.add_patch(patches.Rectangle((i, j), 1, 1, fc=fc, ec=ec, lw=1.3 if not corner else 1.0))
            ax1.text(i + 0.5, j + 0.62, f"G={g}", ha="center", va="center", fontsize=8.8, fontweight="bold", color=INK if not corner else MUTED)
            ax1.text(i + 0.5, j + 0.28, f"({i},{j})", ha="center", va="center", fontsize=7.6, color=MUTED)

    # Physical domain box
    ax1.add_patch(patches.Rectangle((1, 1), nx, ny, fc="none", ec=CORAL, lw=2.6, zorder=6))
    ax1.text(2.5, -0.22, "i (x-index: 0..Nx+1)  —  Red frame = physical domain", ha="center", fontsize=8.8, color=INK)

    # Legend patches
    leg_items = [
        patches.Patch(fc=LIGHT_BLUE, ec=NAVY, label="Interior cell"),
        patches.Patch(fc=LIGHT_AMBER, ec=AMBER, label="Ghost cell (BC)"),
        patches.Patch(fc="#e2e8f0", ec="#94a3b8", label="Corner (unused)"),
    ]
    ax1.legend(handles=leg_items, loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=3, fontsize=8.0, frameon=True)

    # Right: Staggered FaceVariable Xvalue & Yvalue
    ax2.set_xlim(-0.4, nx + 0.6)
    ax2.set_ylim(-0.55, ny + 0.55)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title("CellVariable vs. Staggered FaceVariable (Nx=3, Ny=3)", fontsize=10.5, color=NAVY)

    for j in range(ny):
        for i in range(nx):
            ax2.add_patch(patches.Rectangle((i, j), 1, 1, fc=BG_GRAY, ec="#94a3b8", lw=1.2))
            ax2.scatter([i + 0.5], [j + 0.5], color=NAVY, s=48, zorder=5)

    # X-faces: (Nx+1) x Ny
    for j in range(ny):
        for i in range(nx + 1):
            ax2.scatter([i], [j + 0.5], color=CORAL, marker=">", s=65, zorder=6)

    # Y-faces: Nx x (Ny+1)
    for j in range(ny + 1):
        for i in range(nx):
            ax2.scatter([i + 0.5], [j], color=TEAL, marker="^", s=65, zorder=6)

    # Legend
    h_cell = plt.Line2D([], [], marker="o", ls="None", color=NAVY, markersize=7, label=r"CellVariable $\phi_P$ ($N_x+2 \times N_y+2$)")
    h_xf = plt.Line2D([], [], marker=">", ls="None", color=CORAL, markersize=8, label=r"FaceVariable::Xvalue ($N_x+1 \times N_y$)")
    h_yf = plt.Line2D([], [], marker="^", ls="None", color=TEAL, markersize=8, label=r"FaceVariable::Yvalue ($N_x \times N_y+1$)")
    ax2.legend(handles=[h_cell, h_xf, h_yf], loc="lower center", bbox_to_anchor=(0.5, -0.15), ncol=1, fontsize=8.4)

    fig.tight_layout()
    save_fig(fig, "fig_05_2d_indexing_staggered.png")


# ===========================================================================
# FIGURE 6: Curvilinear Coordinate Systems & StaticGeometry Metrics
# ===========================================================================
def fig_06_coordinate_systems() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))

    # 1. Cartesian 2D
    ax = axes[0, 0]
    ax.set_xlim(0, 4); ax.set_ylim(0, 3); ax.axis("off")
    ax.set_title("Cartesian 1D / 2D / 3D  (eCartesian_*)", color=NAVY)
    for x in [0.6, 1.4, 2.2, 3.0]:
        ax.plot([x, x], [0.5, 2.3], color=GRID_GRAY, lw=1.2)
    for y in [0.5, 1.1, 1.7, 2.3]:
        ax.plot([0.6, 3.0], [y, y], color=GRID_GRAY, lw=1.2)
    ax.add_patch(patches.Rectangle((1.4, 1.1), 0.8, 0.6, fc=LIGHT_BLUE, ec=NAVY, lw=2.0))
    ax.scatter([1.8], [1.4], color=NAVY, s=40, zorder=5)
    ax.text(1.8, 1.52, "P", ha="center", fontweight="bold", color=NAVY)
    draw_arrow(ax, (0.3, 0.35), (1.1, 0.35), color=INK, lw=1.4)
    draw_arrow(ax, (0.3, 0.35), (0.3, 1.15), color=INK, lw=1.4)
    ax.text(1.18, 0.32, "x", fontweight="bold"); ax.text(0.25, 1.22, "y", fontweight="bold")
    ax.text(2.0, 0.12, r"$A_f / V_P = 1/\Delta x$,  scale $h = 1$", ha="center", fontsize=9.2, color=NAVY,
            bbox=dict(boxstyle="round,pad=0.25", fc=BG_GRAY, ec=GRID_GRAY))

    # 2. Cylindrical (r, z)
    ax = axes[0, 1]
    ax.set_xlim(0, 4.2); ax.set_ylim(0, 3.0); ax.axis("off")
    ax.set_title("Cylindrical Axisymmetric (r, z)  (eCylindrical_1D/2D)", color=NAVY)
    # Symmetry axis
    ax.plot([0.7, 0.7], [0.4, 2.65], color=CORAL, ls="-.", lw=1.8)
    ax.text(0.7, 2.7, "Axis r = 0", ha="center", fontsize=8.5, color=CORAL, fontweight="bold")
    # Draw annular ring cross-section
    for x in [1.2, 1.9, 2.6, 3.3]:
        ax.plot([x, x], [0.6, 2.4], color=GRID_GRAY, lw=1.2)
    for y in [0.6, 1.2, 1.8, 2.4]:
        ax.plot([1.2, 3.3], [y, y], color=GRID_GRAY, lw=1.2)
    ax.add_patch(patches.Rectangle((1.9, 1.2), 0.7, 0.6, fc=LIGHT_TEAL, ec=TEAL, lw=2.0))
    ax.scatter([2.25], [1.5], color=TEAL, s=40, zorder=5)
    ax.annotate("", xy=(0.7, 1.5), xytext=(2.25, 1.5), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=1.2))
    ax.text(1.45, 1.62, r"$r_P$", color=TEAL, fontweight="bold", fontsize=9.5)
    ax.text(1.88, 2.0, r"$r_w$", color=MUTED, fontsize=8.8)
    ax.text(2.62, 2.0, r"$r_e$", color=MUTED, fontsize=8.8)
    ax.text(2.2, 0.12, r"$A_f / V_P = r_f / (r_P \Delta r)$,  $V_P = 2\pi r_P \Delta r \Delta z$", ha="center", fontsize=9.2, color=TEAL,
            bbox=dict(boxstyle="round,pad=0.25", fc=BG_GRAY, ec=GRID_GRAY))

    # 3. Radial / Polar 2D (r, theta)
    ax = axes[1, 0]
    ax.set_xlim(-2.3, 2.3); ax.set_ylim(-0.35, 2.35); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(r"Radial / Polar 2D $(r, \theta)$  (eRadial_2D)", color=NAVY)
    radii = [0.55, 1.0, 1.45, 1.9]
    thetas = np.linspace(0, np.pi, 7)
    for r in radii:
        th = np.linspace(0, np.pi, 80)
        ax.plot(r * np.cos(th), r * np.sin(th), color=GRID_GRAY, lw=1.2)
    for t in thetas:
        ax.plot([radii[0] * np.cos(t), radii[-1] * np.cos(t)], [radii[0] * np.sin(t), radii[-1] * np.sin(t)], color=GRID_GRAY, lw=1.2)
    # Highlight one polar CV
    w = Wedge((0, 0), 1.45, np.degrees(thetas[2]), np.degrees(thetas[3]), width=0.45, fc=LIGHT_AMBER, ec=AMBER, lw=2.0, zorder=4)
    ax.add_patch(w)
    tm = 0.5 * (thetas[2] + thetas[3])
    rm = 1.225
    ax.scatter([rm * np.cos(tm)], [rm * np.sin(tm)], color=AMBER, s=40, zorder=6)
    ax.text(rm * np.cos(tm), rm * np.sin(tm) + 0.14, "P", ha="center", fontweight="bold", color=AMBER, zorder=7)
    ax.text(0.0, -0.25, r"$\theta$-axis: arc length $h = r_P$,  $A_\theta/V_P = 1/(r_P \Delta\theta)$", ha="center", fontsize=9.2, color=AMBER,
            bbox=dict(boxstyle="round,pad=0.25", fc=BG_GRAY, ec=GRID_GRAY))

    # 4. Spherical 1D / 3D
    ax = axes[1, 1]
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-1.6, 2.08); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(r"Spherical 1D / 3D $(r, \theta, \phi)$  (eSpherical_1D/3D)", color=NAVY)
    for r, alpha in [(0.45, 0.3), (0.85, 0.5), (1.25, 0.9), (1.6, 0.3)]:
        ax.add_patch(patches.Circle((0, 0.2), r, fc="none", ec=GRID_GRAY, lw=1.2))
    # Highlight spherical shell between r=0.85 and r=1.25
    shell = Wedge((0, 0.2), 1.25, 0, 360, width=0.40, fc=LIGHT_PURPLE, ec=PURPLE, lw=1.8, alpha=0.85, zorder=3)
    ax.add_patch(shell)
    ax.plot([0, 1.25 * np.cos(0.5)], [0.2, 0.2 + 1.25 * np.sin(0.5)], color=PURPLE, lw=1.6, zorder=5)
    ax.scatter([1.05 * np.cos(0.5)], [0.2 + 1.05 * np.sin(0.5)], color=PURPLE, s=40, zorder=6)
    ax.text(1.42, 0.92, r"$r_e$", color=PURPLE, fontweight="bold")
    ax.text(0.55, 0.65, r"$r_w$", color=PURPLE, fontweight="bold")
    ax.text(0.0, -1.42, r"Exact shell $V_P = \frac{4}{3}\pi(r_e^3 - r_w^3)$,  $A_f = 4\pi r_f^2$", ha="center", fontsize=9.2, color=PURPLE,
            bbox=dict(boxstyle="round,pad=0.25", fc=BG_GRAY, ec=GRID_GRAY))

    fig.tight_layout()
    save_fig(fig, "fig_06_coordinate_systems.png")


# ===========================================================================
# FIGURE 7: Diffusion Stencil & Telescoping Flux Conservation
# ===========================================================================
def fig_07_diffusion_stencil() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    # Left: 2D 5-point stencil
    ax1.set_xlim(-0.2, 3.8); ax1.set_ylim(-0.5, 3.4); ax1.set_aspect("equal"); ax1.axis("off")
    ax1.set_title("2D 5-Point Diffusion Stencil", color=NAVY)
    coords = {"P": (1.8, 1.6), "W": (0.6, 1.6), "E": (3.0, 1.6), "S": (1.8, 0.4), "N": (1.8, 2.8)}
    for k, (x, y) in coords.items():
        fc = LIGHT_BLUE if k == "P" else BG_GRAY
        ec = NAVY if k == "P" else BLUE
        ax1.add_patch(patches.Rectangle((x - 0.45, y - 0.42), 0.9, 0.84, fc=fc, ec=ec, lw=1.8 if k == "P" else 1.2))
        ax1.scatter([x], [y], color=ec, s=44, zorder=5)
        ax1.text(x, y + 0.14, k, ha="center", fontweight="bold", fontsize=11, color=ec)

    # Stencil links with labels
    links = [
        ((1.35, 1.6), (1.05, 1.6), r"$a_W$", (1.2, 1.82)),
        ((2.25, 1.6), (2.55, 1.6), r"$a_E$", (2.4, 1.82)),
        ((1.8, 1.18), (1.8, 0.82), r"$a_S$", (2.06, 1.0)),
        ((1.8, 2.02), (1.8, 2.38), r"$a_N$", (2.06, 2.2)),
    ]
    for p1, p2, lbl, lp in links:
        ax1.plot([p1[0], p2[0]], [p1[1], p2[1]], color=CORAL, lw=2.4)
        ax1.text(lp[0], lp[1], lbl, ha="center", va="center", color=CORAL, fontweight="bold", fontsize=10.5)

    ax1.text(1.8, -0.25, r"$a_P \phi_P + a_W \phi_W + a_E \phi_E + a_S \phi_S + a_N \phi_N = 0$,   $a_P = -(a_W+a_E+a_S+a_N)$",
             ha="center", fontsize=8.8, color=INK, bbox=dict(boxstyle="round,pad=0.25", fc=LIGHT_BLUE, ec=BLUE, lw=1.0))

    # Right: Conservativeness telescoping flux cancellation (Versteeg Fig. 5.7/5.8 concept)
    ax2.set_xlim(-0.35, 4.78); ax2.set_ylim(-0.6, 2.6); ax2.axis("off")
    ax2.set_title("Conservativeness: Interior Face Fluxes Cancel Exactly", color=NAVY)
    for idx in range(4):
        x0 = 0.2 + idx * 1.0
        ax2.add_patch(patches.Rectangle((x0, 0.75), 1.0, 0.9, fc=LIGHT_BLUE if idx in (1, 2) else BG_GRAY, ec=NAVY, lw=1.5))
        ax2.text(x0 + 0.5, 1.2, f"CV {idx+1}", ha="center", va="center", fontweight="bold", color=NAVY)

    # Opposing fluxes across interior faces
    for fx, lbl in [(1.2, r"$J_{1|2}$"), (2.2, r"$J_{2|3}$"), (3.2, r"$J_{3|4}$")]:
        draw_arrow(ax2, (fx - 0.28, 1.48), (fx + 0.02, 1.48), color=CORAL, lw=1.6)
        draw_arrow(ax2, (fx + 0.28, 0.92), (fx - 0.02, 0.92), color=TEAL, lw=1.6)
        ax2.text(fx, 1.80, f"+{lbl} - {lbl} = 0", ha="center", fontsize=8.4, color=MUTED, fontweight="bold")

    draw_arrow(ax2, (-0.12, 1.2), (0.22, 1.2), color=TEAL, lw=2.2)
    ax2.text(0.02, 1.48, r"$J_{\mathrm{in}}$", ha="center", color=TEAL, fontweight="bold", fontsize=10)
    draw_arrow(ax2, (4.18, 1.2), (4.52, 1.2), color=CORAL, lw=2.2)
    ax2.text(4.32, 1.48, r"$J_{\mathrm{out}}$", ha="center", color=CORAL, fontweight="bold", fontsize=10)

    ax2.text(2.2, 0.12,
             "Summing all CV balances cancels every shared interior face flux.\nGlobal conservation holds even on coarse grids!",
             ha="center", va="center", fontsize=9.2, color=NAVY,
             bbox=dict(boxstyle="round,pad=0.35", fc=LIGHT_TEAL, ec=TEAL, lw=1.2))

    fig.tight_layout()
    save_fig(fig, "fig_07_diffusion_stencil.png")


# ===========================================================================
# FIGURE 8: Harmonic Mean vs Arithmetic Mean Across Material Interface
# ===========================================================================
def fig_08_harmonic_vs_arithmetic() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Left: Physical composite slab diagram (series thermal resistance)
    ax1.set_xlim(0, 4.4); ax1.set_ylim(0, 3.6); ax1.axis("off")
    ax1.set_title("Composite Wall: Flux Continuity at Interface", color=NAVY)
    ax1.add_patch(patches.Rectangle((0.5, 1.2), 1.6, 1.6, fc=LIGHT_BLUE, ec=NAVY, lw=1.8))
    ax1.add_patch(patches.Rectangle((2.1, 1.2), 1.6, 1.6, fc=LIGHT_AMBER, ec=AMBER, lw=1.8))
    ax1.plot([2.1, 2.1], [1.0, 3.0], color=CORAL, lw=2.6, ls="--")
    ax1.scatter([1.3, 2.9], [2.0, 2.0], color=INK, s=45, zorder=5)
    ax1.text(1.3, 2.25, r"Cell $P$: $k_1 = 0.1$", ha="center", fontweight="bold", color=NAVY, fontsize=9.5)
    ax1.text(2.9, 2.25, r"Cell $E$: $k_2 = 0.5$", ha="center", fontweight="bold", color=AMBER, fontsize=9.5)
    ax1.text(2.1, 3.08, "Material interface f", ha="center", color=CORAL, fontweight="bold", fontsize=9.0)
    ax1.text(0.42, 2.0, r"$T_L=300$", ha="right", va="center", fontsize=9, fontweight="bold", color=BLUE)
    ax1.text(3.78, 2.0, r"$T_R=350$", ha="left", va="center", fontsize=9, fontweight="bold", color=CORAL)

    ax1.text(2.2, 0.45,
             r"Series resistance: $\frac{\Delta x}{k_f} = \frac{\Delta x_P/2}{k_1} + \frac{\Delta x_E/2}{k_2}$" + "\n"
             + r"$\Rightarrow\ k_{\mathrm{harm}} = \frac{2 k_1 k_2}{k_1 + k_2} = 0.167\ \mathrm{vs.}\ k_{\mathrm{arith}} = 0.300$",
             ha="center", va="center", fontsize=9.2, color=INK,
             bbox=dict(boxstyle="round,pad=0.35", fc=BG_GRAY, ec=NAVY, lw=1.1))

    # Right: Numerical comparison matching Examples/coupled_domains.cpp
    n = 4  # coarse grid to make the arithmetic error dramatic and clear
    L_half = 0.2
    k1, k2 = 0.1, 0.5
    TL, TR = 300.0, 350.0
    k_cells = np.concatenate([np.full(n, k1), np.full(n, k2)])

    xc, T_harm = solve_1d_fvm(2 * n, 2 * L_half, k_cells, bc_left=(0, 1, TL), bc_right=(0, 1, TR), averaging="harmonic")
    _, T_arith = solve_1d_fvm(2 * n, 2 * L_half, k_cells, bc_left=(0, 1, TL), bc_right=(0, 1, TR), averaging="arithmetic")

    x_exact = np.linspace(0, 2 * L_half, 400)
    flux = (TR - TL) / (L_half / k1 + L_half / k2)
    T_exact = np.where(x_exact < L_half, TL + flux * x_exact / k1, TR - flux * (2 * L_half - x_exact) / k2)
    T_exact_xc = np.where(xc < L_half, TL + flux * xc / k1, TR - flux * (2 * L_half - xc) / k2)
    err_arith = np.max(np.abs(T_arith - T_exact_xc))

    clean_ax(ax2)
    ax2.axvline(L_half, color=CORAL, ls=":", lw=1.4, label="Interface (x = 0.2 m)")
    ax2.plot(x_exact, T_exact, color=INK, lw=2.2, label="Exact analytical solution")
    ax2.plot(xc, T_harm, "o-", color=TEAL, ms=7, lw=1.6, label="CFVTool harmonicMean (EXACT!)")
    ax2.plot(xc, T_arith, "s--", color=CORAL, ms=6.5, lw=1.5, label=f"arithmeticMean ({err_arith:.1f} K max error)")
    ax2.set_xlabel("Position x [m]")
    ax2.set_ylabel("Temperature T [K]")
    ax2.set_title("1D Composite Wall (8 cells, coupled_domains.cpp)", color=NAVY)
    ax2.legend(loc="lower right")

    fig.tight_layout()
    save_fig(fig, "fig_08_harmonic_vs_arithmetic.png")


# ===========================================================================
# FIGURE 9: Versteeg Ch. 4 Diffusion Benchmarks (Ex. 4.1, 4.2, 4.3)
# ===========================================================================
def fig_09_diffusion_benchmarks() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0))

    # (a) Ex. 4.1: Source-free rod conduction
    ax = axes[0]
    clean_ax(ax)
    L, k, TA, TB = 0.5, 1000.0, 100.0, 500.0
    xc5, T5 = solve_1d_fvm(5, L, np.full(5, k), bc_left=(0, 1, TA), bc_right=(0, 1, TB))
    xe = np.linspace(0, L, 200)
    ax.plot(xe, TA + (TB - TA) * xe / L, color=INK, lw=2.0, label="Exact: T = 800x + 100")
    ax.plot(xc5, T5, "o", color=BLUE, ms=7.5, label="FVM (N = 5 cells)")
    ax.set_title("(a) Ex. 4.1: Source-Free Rod", color=NAVY)
    ax.set_xlabel("x [m]"); ax.set_ylabel("T [°C]")
    ax.legend(loc="upper left")

    # (b) Ex. 4.2: Plate with uniform heat generation q = 1e6 W/m^3
    ax = axes[1]
    clean_ax(ax)
    L, k, q, TA, TB = 0.02, 0.5, 1e6, 100.0, 200.0
    xc5, T5 = solve_1d_fvm(5, L, np.full(5, k), bc_left=(0, 1, TA), bc_right=(0, 1, TB), gamma=-q)
    xc20, T20 = solve_1d_fvm(20, L, np.full(20, k), bc_left=(0, 1, TA), bc_right=(0, 1, TB), gamma=-q)
    xe = np.linspace(0, L, 200)
    Te = ((TB - TA) / L + q / (2 * k) * (L - xe)) * xe + TA
    ax.plot(xe * 100, Te, color=INK, lw=2.0, label="Exact analytical")
    ax.plot(xc5 * 100, T5, "s--", color=CORAL, ms=6.5, lw=1.3, label="FVM (N = 5)")
    ax.plot(xc20 * 100, T20, "o", color=TEAL, ms=4.5, label="FVM (N = 20)")
    ax.set_title("(b) Ex. 4.2: Uniform Heat Source", color=NAVY)
    ax.set_xlabel("x [cm]"); ax.set_ylabel("T [°C]")
    ax.legend(loc="lower center")

    # (c) Ex. 4.3: Cooling Fin with Convective Sink n^2 = 25 m^-2
    ax = axes[2]
    clean_ax(ax)
    L, n2, TB, Tinf = 1.0, 25.0, 100.0, 20.0
    # -d2T/dx2 + n2*(T - Tinf) = 0 -> beta = n2, gamma = -n2*Tinf
    xc5, T5 = solve_1d_fvm(5, L, np.ones(5), bc_left=(0, 1, TB), bc_right=(1, 0, 0), beta=n2, gamma=-n2 * Tinf)
    xc20, T20 = solve_1d_fvm(20, L, np.ones(20), bc_left=(0, 1, TB), bc_right=(1, 0, 0), beta=n2, gamma=-n2 * Tinf)
    xe = np.linspace(0, L, 200)
    n_val = np.sqrt(n2)
    Te = Tinf + (TB - Tinf) * np.cosh(n_val * (L - xe)) / np.cosh(n_val * L)
    ax.plot(xe, Te, color=INK, lw=2.0, label="Exact cosh profile")
    ax.plot(xc5, T5, "s--", color=CORAL, ms=6.5, lw=1.3, label="FVM (N = 5)")
    ax.plot(xc20, T20, "o", color=BLUE, ms=4.5, label="FVM (N = 20)")
    ax.set_title("(c) Ex. 4.3: Cooling Fin (Insulated Tip)", color=NAVY)
    ax.set_xlabel("x [m]"); ax.set_ylabel("T [°C]")
    ax.legend(loc="upper right")

    fig.tight_layout()
    save_fig(fig, "fig_09_diffusion_benchmarks.png")


# ===========================================================================
# FIGURE 10: Ghost-Cell Boundary Condition Types (Dirichlet, Neumann, Robin, Periodic)
# ===========================================================================
def fig_10_boundary_ghost_cells() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 6.8))

    def setup_bc_panel(ax: plt.Axes, title: str, color: str) -> None:
        ax.set_xlim(-1.15, 1.45)
        ax.set_ylim(-0.35, 1.45)
        ax.axvline(0.0, color=CORAL, lw=2.6, zorder=4)
        ax.axvspan(-1.0, 0.0, ymin=0.18, ymax=0.88, fc=LIGHT_AMBER, alpha=0.55)
        ax.axvspan(0.0, 1.0, ymin=0.18, ymax=0.88, fc=LIGHT_BLUE, alpha=0.55)
        ax.text(-0.5, 1.33, "Ghost cell 0", ha="center", fontsize=8.8, color=AMBER, fontweight="bold")
        ax.text(0.5, 1.33, "Interior cell 1", ha="center", fontsize=8.8, color=NAVY, fontweight="bold")
        ax.text(0.02, -0.22, "Boundary\nface", ha="left", fontsize=8.0, color=CORAL)
        ax.set_title(title, color=color, fontsize=10.5)
        ax.set_xticks([]); ax.set_yticks([])
        for spn in ax.spines.values():
            spn.set_color("#cbd5e1")

    # 1. Dirichlet: phi_wall = C
    ax = axes[0, 0]
    setup_bc_panel(ax, "(a) Dirichlet: A = 0, B = 1, C = phi_wall", NAVY)
    ax.plot([-0.5, 0.5], [0.95, 0.35], color=BLUE, lw=2.2, zorder=5)
    ax.scatter([-0.5, 0.0, 0.5], [0.95, 0.65, 0.35], color=[AMBER, CORAL, NAVY], s=55, zorder=6)
    ax.text(-0.55, 1.02, r"$\phi_0 = 2\phi_w - \phi_1$", ha="center", fontsize=9.0, color=AMBER, fontweight="bold")
    ax.text(0.08, 0.72, r"$\phi_w$", fontsize=9.5, color=CORAL, fontweight="bold")
    ax.text(0.55, 0.25, r"$\phi_1$", fontsize=9.5, color=NAVY, fontweight="bold")
    ax.text(0.2, -0.05, r"$(\phi_0 + \phi_1)/2 = \phi_w$", ha="left", fontsize=8.8, color=INK)

    # 2. Neumann: dphi/dx = g
    ax = axes[0, 1]
    setup_bc_panel(ax, "(b) Neumann: A = 1, B = 0, C = g", TEAL)
    ax.plot([-0.5, 0.5], [0.65, 0.65], color=TEAL, lw=2.2, ls="--", label="Zero flux (g=0)")
    ax.plot([-0.5, 0.5], [0.35, 0.85], color=BLUE, lw=2.2, label="Inward slope (g>0)")
    ax.scatter([-0.5, 0.5], [0.65, 0.65], color=TEAL, s=45, zorder=6)
    ax.scatter([-0.5, 0.5], [0.35, 0.85], color=BLUE, s=45, zorder=6)
    ax.text(-0.5, 0.16, r"$\phi_0 = \phi_1 - g\Delta x$", ha="center", fontsize=9.0, color=BLUE, fontweight="bold")
    ax.legend(loc="lower right", fontsize=8.2)

    # 3. Robin convective wall & Axis Sign Convention
    ax = axes[1, 0]
    ax.set_xlim(-0.2, 4.4); ax.set_ylim(-0.2, 2.6); ax.axis("off")
    ax.set_title("(c) Robin Convective Cooling: Axis Sign Convention!", color=CORAL, fontsize=10.5)
    ax.add_patch(patches.Rectangle((1.1, 0.7), 2.2, 1.2, fc=LIGHT_BLUE, ec=NAVY, lw=2.0))
    ax.text(2.2, 1.3, "Solid Domain\n(conductivity k)", ha="center", va="center", fontweight="bold", color=NAVY)
    draw_arrow(ax, (1.5, 0.35), (2.9, 0.35), color=INK, lw=1.8)
    ax.text(2.2, 0.10, "+x axis direction (dT/dx)", ha="center", fontsize=8.8, fontweight="bold")

    # Left wall heat loss
    draw_arrow(ax, (1.1, 1.5), (0.35, 1.5), color=CORAL, lw=2.2)
    ax.text(0.55, 2.05, "Left / Bottom / Back\n" + r"$+k\frac{dT}{dx} = h(T-T_\infty)$" + "\n" + r"$A = -k/h,\ B = 1,\ C = T_\infty$",
            ha="center", va="center", fontsize=8.3, color=CORAL,
            bbox=dict(boxstyle="round,pad=0.25", fc=LIGHT_CORAL, ec=CORAL, lw=1.0))

    # Right wall heat loss
    draw_arrow(ax, (3.3, 1.5), (4.05, 1.5), color=TEAL, lw=2.2)
    ax.text(3.85, 2.05, "Right / Top / Front\n" + r"$-k\frac{dT}{dx} = h(T-T_\infty)$" + "\n" + r"$A = +k/h,\ B = 1,\ C = T_\infty$",
            ha="center", va="center", fontsize=8.3, color=TEAL,
            bbox=dict(boxstyle="round,pad=0.25", fc=LIGHT_TEAL, ec=TEAL, lw=1.0))

    # 4. Periodic wrap-around
    ax = axes[1, 1]
    ax.set_xlim(-0.3, 4.7); ax.set_ylim(-0.2, 2.5); ax.axis("off")
    ax.set_title("(d) Periodic: BC.Left.Periodic = BC.Right.Periodic = true", color=PURPLE, fontsize=10.5)
    labels = ["G0", "1", "2", "3", "Nx", "G_N+1"]
    for idx, lbl in enumerate(labels):
        x0 = idx * 0.72 + 0.05
        is_g = idx in (0, 5)
        ax.add_patch(patches.Rectangle((x0, 0.85), 0.72, 0.65, fc=LIGHT_PURPLE if is_g else LIGHT_BLUE, ec=PURPLE if is_g else NAVY, ls="--" if is_g else "-", lw=1.6))
        ax.text(x0 + 0.36, 1.175, lbl, ha="center", va="center", fontweight="bold", fontsize=9.0, color=PURPLE if is_g else NAVY)
    draw_arrow(ax, (0.05 + 4 * 0.72 + 0.36, 1.52), (0.05 + 0.36, 1.52), color=PURPLE, lw=1.7, rad=0.35)
    draw_arrow(ax, (0.05 + 1 * 0.72 + 0.36, 0.82), (0.05 + 5 * 0.72 + 0.36, 0.82), color=TEAL, lw=1.7, rad=0.35)
    ax.text(2.2, 2.22, r"Ghost 0 copies interior cell $N_x$", ha="center", fontsize=8.8, color=PURPLE, fontweight="bold")
    ax.text(2.2, 0.12, r"Ghost $N_x+1$ copies interior cell 1 (flux & value wrap seamlessly)", ha="center", fontsize=8.6, color=TEAL, fontweight="bold")

    fig.tight_layout()
    save_fig(fig, "fig_10_boundary_ghost_cells.png")


# ===========================================================================
# FIGURE 11: Anatomy of M_diff + M_bc = b_bc Matrix Equation (Nx = 4)
# ===========================================================================
def fig_11_bc_matrix_anatomy() -> None:
    fig, ax = plt.subplots(figsize=(10.8, 4.4))
    ax.set_xlim(0, 11.2); ax.set_ylim(0, 4.7); ax.axis("off")
    ax.set_title("How CFVTool Assembles the Full (Nx + 2) Linear System  (Nx = 4 Interior Cells)", color=NAVY, pad=8)

    n = 6
    cell_w, cell_h = 0.72, 0.56
    x0, y0 = 0.7, 0.65

    # Matrix M grid
    entries = [
        [r"$-\frac{B_L}{2}+\frac{A_L}{\Delta x}$", r"$-\frac{B_L}{2}-\frac{A_L}{\Delta x}$", "", "", "", ""],
        [r"$a_W$", r"$a_P$", r"$a_E$", "", "", ""],
        ["", r"$a_W$", r"$a_P$", r"$a_E$", "", ""],
        ["", "", r"$a_W$", r"$a_P$", r"$a_E$", ""],
        ["", "", "", r"$a_W$", r"$a_P$", r"$a_E$"],
        ["", "", "", "", r"$\frac{B_R}{2}-\frac{A_R}{\Delta x}$", r"$\frac{B_R}{2}+\frac{A_R}{\Delta x}$"],
    ]
    for r in range(n):
        for c in range(n):
            yy = y0 + (n - 1 - r) * cell_h
            xx = x0 + c * cell_w
            is_bc = r in (0, n - 1)
            val = entries[r][c]
            fc = LIGHT_AMBER if (is_bc and val) else (LIGHT_BLUE if val else "white")
            ec = AMBER if (is_bc and val) else (BLUE if val else "#e2e8f0")
            ax.add_patch(patches.Rectangle((xx, yy), cell_w, cell_h, fc=fc, ec=ec, lw=1.2 if val else 0.7))
            if val:
                ax.text(xx + cell_w / 2, yy + cell_h / 2, val, ha="center", va="center",
                        fontsize=7.2 if is_bc else 9.2, color=INK, fontweight="bold" if not is_bc else "normal")
        # Row label
        yy = y0 + (n - 1 - r) * cell_h + cell_h / 2
        rlbl = "row 0 (G)" if r == 0 else ("row 5 (G)" if r == n - 1 else f"row {r}")
        ax.text(x0 - 0.1, yy, rlbl, ha="right", va="center", fontsize=8.2, color=AMBER if r in (0, n - 1) else NAVY)

    ax.text(x0 + n * cell_w / 2, y0 + n * cell_h + 0.18, r"$\mathbf{M} = \mathbf{M}_{\mathrm{diff}} + \mathbf{M}_{\mathrm{bc}}$", ha="center", fontsize=11, fontweight="bold", color=NAVY)

    # Vector phi
    xp = x0 + n * cell_w + 0.55
    for r in range(n):
        yy = y0 + (n - 1 - r) * cell_h
        is_bc = r in (0, n - 1)
        ax.add_patch(patches.Rectangle((xp, yy), 0.72, cell_h, fc=LIGHT_AMBER if is_bc else LIGHT_TEAL, ec=AMBER if is_bc else TEAL, lw=1.2))
        ax.text(xp + 0.36, yy + cell_h / 2, rf"$\phi_{{{r}}}$", ha="center", va="center", fontsize=10, color=INK)
    ax.text(xp + 0.36, y0 + n * cell_h + 0.18, r"$\boldsymbol{\phi}$", ha="center", fontsize=11, fontweight="bold", color=TEAL)

    ax.text(xp + 1.05, y0 + n * cell_h / 2, "=", ha="center", va="center", fontsize=16, fontweight="bold", color=INK)

    # Vector b
    xb = xp + 1.4
    b_vals = [r"$-C_L$", "0", "0", "0", "0", r"$+C_R$"]
    for r in range(n):
        yy = y0 + (n - 1 - r) * cell_h
        is_bc = r in (0, n - 1)
        ax.add_patch(patches.Rectangle((xb, yy), 0.85, cell_h, fc=LIGHT_AMBER if is_bc else BG_GRAY, ec=AMBER if is_bc else "#94a3b8", lw=1.2))
        ax.text(xb + 0.425, yy + cell_h / 2, b_vals[r], ha="center", va="center", fontsize=9.5, color=INK)
    ax.text(xb + 0.425, y0 + n * cell_h + 0.18, r"$\mathbf{b}_{\mathrm{bc}}$", ha="center", fontsize=11, fontweight="bold", color=AMBER)

    # Callout legend on the right
    draw_box(ax, 8.2, 2.7, 2.8, 1.25, "Ghost Rows (M_bc)", "Rows 0 and Nx+1 come\nsolely from boundaryCondition()", LIGHT_AMBER, AMBER, AMBER, 9.2, 8.0)
    draw_box(ax, 8.2, 1.05, 2.8, 1.25, "Interior Rows (Operators)", "Rows 1..Nx come from\ndiffusionTerm / convectionTerm", LIGHT_BLUE, BLUE, NAVY, 9.2, 8.0)

    ax.text(5.6, 0.2, "Because ghost rows and interior rows never overlap, adding M_diff + M_bc produces a clean, complete linear system.",
            ha="center", fontsize=8.8, style="italic", color=MUTED)
    save_fig(fig, "fig_11_bc_matrix_anatomy.png")


# ===========================================================================
# FIGURE 12: Transportiveness & Peclet Number Contours (Versteeg Fig. 5.9 idea)
# ===========================================================================
def fig_12_transportiveness_peclet() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 3.8))
    x = np.linspace(-2.0, 3.0, 220)
    y = np.linspace(-2.0, 2.0, 180)
    X, Y = np.meshgrid(x, y)
    r = np.sqrt(X**2 + Y**2) + 0.12

    from scipy.special import k0

    cases = [
        (0.02, r"$Pe \approx 0$  (Pure Diffusion)", "Isotropic circular contours:\nEast and West influence P equally"),
        (1.5, r"$Pe = 1.5$  (Mixed Regime)", "Contours shift downstream:\nUpstream node W gains weight"),
        (8.0, r"$Pe \gg 2$  (Convection Dominated)", "Sharp downstream plume:\nInformation flows strictly upwind!"),
    ]
    for ax, (pec, title, note) in zip(axes, cases):
        # 2D Green's function for point source in uniform flow u along +x: exp(Pe*x/2) * K0(Pe*r/2)
        lam = max(pec / 2.0, 0.01)
        phi = np.exp(lam * X) * k0(lam * r)
        if pec < 0.1:
            phi = (phi - np.min(phi)) / (np.max(phi) - np.min(phi))
            levels = np.linspace(0.08, 0.92, 9)
        else:
            phi = phi / np.max(phi)
            levels = np.geomspace(0.015, 0.95, 10)
        cf = ax.contourf(X, Y, phi, levels=levels, cmap=BLUES_CMAP)
        ax.contour(X, Y, phi, levels=levels, colors=NAVY, linewidths=0.6, alpha=0.55)
        ax.scatter([0], [0], color=CORAL, s=55, zorder=6)
        ax.text(0.0, -0.32, "Source P", ha="center", fontsize=8.5, fontweight="bold", color=CORAL)
        if pec > 0.1:
            draw_arrow(ax, (-1.75, 1.45), (-0.75, 1.45), color=CORAL, lw=2.2)
            ax.text(-1.25, 1.63, r"Flow $\mathbf{u}$", ha="center", fontsize=8.8, fontweight="bold", color=CORAL)
        ax.set_aspect("equal")
        ax.set_title(title, color=NAVY)
        ax.set_xlabel(note, fontsize=8.6, color=MUTED)
        ax.set_xticks([]); ax.set_yticks([])

    fig.tight_layout()
    save_fig(fig, "fig_12_transportiveness_peclet.png")


# ===========================================================================
# FIGURE 13: Peclet Number & Central Differencing Wiggles (Versteeg Ex. 5.1)
# ===========================================================================
def fig_13_peclet_wiggles_comparison() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.1))
    L, D = 1.0, 0.1
    phi0, phiL = 1.0, 0.0

    def exact_cd(x: np.ndarray, u: float) -> np.ndarray:
        pe_L = u * L / D
        return phi0 + (phiL - phi0) * (np.exp(u * x / D) - 1.0) / (np.exp(pe_L) - 1.0)

    xe = np.linspace(0, L, 300)

    # Case 1: u = 0.1, N = 5 -> Pe = 0.2
    ax = axes[0]
    clean_ax(ax)
    u = 0.1
    xc, phi_cd = solve_1d_fvm(5, L, np.full(5, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="central")
    _, phi_up = solve_1d_fvm(5, L, np.full(5, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="upwind")
    ax.plot(xe, exact_cd(xe, u), color=INK, lw=2.0, label="Exact")
    ax.plot(xc, phi_cd, "o-", color=BLUE, ms=6.5, lw=1.5, label="Central (CD)")
    ax.plot(xc, phi_up, "s--", color=TEAL, ms=5.5, lw=1.4, label="Upwind (UD)")
    ax.set_title("(a) Low Peclet: u = 0.1, N = 5 (Pe = 0.2)", color=NAVY)
    ax.set_xlabel("x [m]"); ax.set_ylabel(r"$\phi$")
    ax.legend()

    # Case 2: u = 2.5, N = 5 -> Pe = 5.0 (> 2: CD wiggles!)
    ax = axes[1]
    clean_ax(ax)
    u = 2.5
    xc, phi_cd = solve_1d_fvm(5, L, np.full(5, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="central")
    _, phi_up = solve_1d_fvm(5, L, np.full(5, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="upwind")
    ax.plot(xe, exact_cd(xe, u), color=INK, lw=2.0, label="Exact")
    ax.plot(xc, phi_cd, "o-", color=CORAL, ms=6.8, lw=1.7, label="Central (Pe=5: WIGGLES!)")
    ax.plot(xc, phi_up, "s--", color=TEAL, ms=5.8, lw=1.5, label="Upwind (bounded)")
    ax.axhline(1.0, color=GRID_GRAY, ls=":", lw=1.0)
    ax.annotate("Unphysical\novershoot > 1!", xy=(xc[2], phi_cd[2]), xytext=(0.06, 1.32),
                arrowprops=dict(arrowstyle="->", color=CORAL, lw=1.5), color=CORAL, fontweight="bold", fontsize=8.8)
    ax.set_title("(b) High Peclet: u = 2.5, N = 5 (Pe = 5 > 2)", color=CORAL)
    ax.set_xlabel("x [m]"); ax.set_ylabel(r"$\phi$")
    ax.set_ylim(-0.05, 1.52)
    ax.legend(loc="lower left")

    # Case 3: u = 2.5, N = 20 -> Pe = 1.25 (< 2: CD recovered!)
    ax = axes[2]
    clean_ax(ax)
    u = 2.5
    xc, phi_cd = solve_1d_fvm(20, L, np.full(20, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="central")
    _, phi_up = solve_1d_fvm(20, L, np.full(20, D), u_val=u, bc_left=(0, 1, phi0), bc_right=(0, 1, phiL), scheme="upwind")
    ax.plot(xe, exact_cd(xe, u), color=INK, lw=2.0, label="Exact")
    ax.plot(xc, phi_cd, "o-", color=BLUE, ms=4.5, lw=1.4, label="Central (accurate, Pe=1.25)")
    ax.plot(xc, phi_up, "s--", color=TEAL, ms=4.2, lw=1.4, label="Upwind (more diffusive)")
    ax.set_title("(c) Refined Grid: u = 2.5, N = 20 (Pe = 1.25)", color=TEAL)
    ax.set_xlabel("x [m]"); ax.set_ylabel(r"$\phi$")
    ax.legend(loc="lower left")

    fig.tight_layout()
    save_fig(fig, "fig_13_peclet_wiggles_comparison.png")


# ===========================================================================
# FIGURE 14: Sweby r - psi(r) TVD Flux Limiter Diagram
# ===========================================================================
def fig_14_sweby_tvd_diagram() -> None:
    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    clean_ax(ax)
    r = np.linspace(-0.3, 4.0, 600)
    rp = np.maximum(r, 0.0)

    # Shaded 1st-order TVD region: 0 <= psi <= min(2r, 2)
    upper_tvd = np.minimum(2.0 * rp, 2.0)
    ax.fill_between(r, 0.0, upper_tvd, where=(r >= 0), color=LIGHT_BLUE, alpha=0.65, label="TVD region (monotonic)")

    # Shaded 2nd-order TVD region (Sweby): max(min(r,1)) <= psi <= min(2r, 2) & min(r,2) <= ...
    lower_2nd = np.where(r <= 1.0, rp, 1.0)
    upper_2nd = np.where(r <= 1.0, np.minimum(2.0 * rp, 1.0), np.minimum(rp, 2.0))
    ax.fill_between(r, lower_2nd, upper_2nd, where=(r >= 0), color=MID_BLUE, alpha=0.75, label="2nd-order TVD (Sweby) region")

    # Limiters matching CFVTool FieldVariables.cpp
    psi_minmod = np.maximum(0.0, np.minimum(1.0, r))
    psi_vanleer = (r + np.abs(r)) / (1.0 + np.abs(r))
    psi_muscl = np.maximum(0.0, np.minimum(np.minimum(2.0 * r, 0.5 * (r + 1.0)), 2.0))
    psi_superbee = np.maximum(0.0, np.maximum(np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)))
    psi_koren = np.maximum(0.0, np.minimum(np.minimum(2.0 * r, (1.0 + 2.0 * r) / 3.0), 2.0))

    ax.plot(r, psi_superbee, color=CORAL, lw=2.3, label="SUPERBEE (compressive upper bound)")
    ax.plot(r, psi_koren, color=PURPLE, lw=1.9, ls="-.", label="Koren")
    ax.plot(r, psi_muscl, color=AMBER, lw=2.0, ls="--", label="MUSCL")
    ax.plot(r, psi_vanleer, color=BLUE, lw=2.2, label="VanLeer (smooth)")
    ax.plot(r, psi_minmod, color=TEAL, lw=2.3, label="MinMod (diffusive lower bound)")

    # Reference lines: Upwind (psi=0), Central (psi=1)
    ax.axhline(1.0, color=MUTED, ls=":", lw=1.2)
    ax.text(3.92, 1.04, "Central Differencing (psi = 1, unbounded for r < 0.5)", ha="right", fontsize=8.4, color=MUTED)
    ax.axhline(0.0, color=INK, lw=1.0)
    ax.axvline(0.0, color=INK, lw=1.0)
    ax.scatter([1.0], [1.0], color=NAVY, s=55, zorder=8)
    ax.annotate("Smooth linear\nprofile (r=1, psi=1)", xy=(1.0, 1.0), xytext=(1.35, 0.45),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.3), fontsize=8.8, color=NAVY, fontweight="bold")

    ax.set_xlim(-0.3, 4.0)
    ax.set_ylim(-0.12, 2.25)
    ax.set_xlabel(r"Consecutive gradient ratio  $r = \frac{\phi_P - \phi_W}{\phi_E - \phi_P}$")
    ax.set_ylabel(r"Flux limiter  $\psi(r)$")
    ax.set_title("Sweby TVD Diagram & Flux Limiters Built into CFVTool", color=NAVY)
    ax.legend(loc="lower right", ncol=2, fontsize=8.3)
    save_fig(fig, "fig_14_sweby_tvd_diagram.png")


# ===========================================================================
# FIGURE 15: 1D Periodic Advection (Upwind vs TVD Limiters — convection_tvd.cpp)
# ===========================================================================
def fig_15_tvd_advection_test() -> None:
    nx = 200
    L = 1.0
    dx = L / nx
    u = 1.0
    cfl = 0.25
    dt = cfl * dx / u
    steps = int(round(L / (u * dt)))  # 1 full periodic revolution
    x = (np.arange(nx) + 0.5) * dx

    # Square wave + sine wave packet (same spirit as Examples/convection_tvd.cpp)
    phi0 = np.zeros(nx)
    phi0[(x >= 0.08) & (x <= 0.28)] = 1.0
    mask_sin = (x >= 0.42) & (x <= 0.82)
    phi0[mask_sin] = np.sin(5.0 * np.pi * (x[mask_sin] - 0.42) / 0.40)

    def psi_fn(r: np.ndarray, name: str) -> np.ndarray:
        if name == "Upwind":
            return np.zeros_like(r)
        if name == "MinMod":
            return np.maximum(0.0, np.minimum(1.0, r))
        if name == "VanLeer":
            return (r + np.abs(r)) / (1.0 + np.abs(r))
        if name == "SUPERBEE":
            return np.maximum(0.0, np.maximum(np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)))
        raise ValueError(name)

    def advect_tvd(name: str) -> np.ndarray:
        phi = phi0.copy()
        eps = 1e-14
        for _ in range(steps):
            # Explicit TVD flux update (2nd-order SSP-RK2 to isolate spatial accuracy cleanly)
            def rhs(f: np.ndarray) -> np.ndarray:
                f_m1 = np.roll(f, 1)
                f_p1 = np.roll(f, -1)
                diff_e = f_p1 - f
                diff_w = f - f_m1
                r_e = diff_w / np.where(np.abs(diff_e) < eps, np.where(diff_e >= 0, eps, -eps), diff_e)
                face_e = f + 0.5 * psi_fn(r_e, name) * diff_e
                face_w = np.roll(face_e, 1)
                return -u * (face_e - face_w) / dx

            k1 = phi + dt * rhs(phi)
            phi = 0.5 * phi + 0.5 * (k1 + dt * rhs(k1))
        return phi

    res_up = advect_tvd("Upwind")
    res_mm = advect_tvd("MinMod")
    res_vl = advect_tvd("VanLeer")
    res_sb = advect_tvd("SUPERBEE")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.2))
    clean_ax(ax1); clean_ax(ax2)

    ax1.plot(x, phi0, color=INK, lw=2.2, ls="--", label="Exact (initial profile)")
    ax1.plot(x, res_up, color=CORAL, lw=2.0, label="First-Order Upwind (severe smearing)")
    ax1.plot(x, res_vl, color=BLUE, lw=2.0, label="TVD VanLeer")
    ax1.set_title("(a) Upwind False Diffusion vs. TVD VanLeer", color=NAVY)
    ax1.set_xlabel("Periodic domain x [m]"); ax1.set_ylabel(r"$\phi$")
    ax1.set_ylim(-1.18, 1.25)
    ax1.legend(loc="lower left")

    ax2.plot(x, phi0, color=INK, lw=2.2, ls="--", label="Exact (initial profile)")
    ax2.plot(x, res_mm, color=TEAL, lw=1.8, label="TVD MinMod (more diffusive)")
    ax2.plot(x, res_vl, color=BLUE, lw=1.8, label="TVD VanLeer (balanced)")
    ax2.plot(x, res_sb, color=CORAL, lw=1.9, label="TVD SUPERBEE (sharpest step)")
    ax2.set_title("(b) Comparing CFVTool Flux Limiters (1 Full Revolution)", color=NAVY)
    ax2.set_xlabel("Periodic domain x [m]"); ax2.set_ylabel(r"$\phi$")
    ax2.set_ylim(-1.18, 1.25)
    ax2.legend(loc="lower left")

    fig.tight_layout()
    save_fig(fig, "fig_15_tvd_advection_test.png")


# ===========================================================================
# FIGURE 16: Space-Time Stencils (Explicit, Crank-Nicolson, Implicit Euler)
# ===========================================================================
def fig_16_time_stepping_stencils() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 4.1))
    configs = [
        (
            r"Explicit Euler ($\theta = 0$)" + "\nCFVTool: solveExplicitPDE",
            CORAL,
            [(0, 0), (1, 0), (2, 0)],
            [(1, 1)],
            [((0, 0), (1, 1)), ((1, 0), (1, 1)), ((2, 0), (1, 1))],
            "No linear system!\nConditionally stable:\n" + r"$\mathrm{Fo} = \frac{D\Delta t}{\Delta x^2} \leq \frac{1}{2}$",
        ),
        (
            r"Crank-Nicolson ($\theta = 1/2$)" + "\n2nd-Order in Time",
            AMBER,
            [(0, 0), (1, 0), (2, 0)],
            [(0, 1), (1, 1), (2, 1)],
            [((0, 0), (1, 0.5)), ((1, 0), (1, 0.5)), ((2, 0), (1, 0.5)), ((0, 1), (1, 0.5)), ((1, 1), (1, 0.5)), ((2, 1), (1, 0.5))],
            "Coupled linear system\nUnconditionally stable\n(oscillation-free if Fo <= 1)",
        ),
        (
            r"Fully Implicit Euler ($\theta = 1$)" + "\nCFVTool: transientTerm + solvePDE",
            TEAL,
            [(1, 0)],
            [(0, 1), (1, 1), (2, 1)],
            [((1, 0), (1, 1)), ((0, 1), (1, 1)), ((2, 1), (1, 1))],
            "Coupled sparse system\nUnconditionally stable\n& always bounded (any dt!)",
        ),
    ]

    for ax, (title, col, old_pts, new_pts, segs, note) in zip(axes, configs):
        ax.set_xlim(-0.55, 2.55)
        ax.set_ylim(-0.78, 1.52)
        ax.axis("off")
        ax.set_title(title, color=col, fontsize=10.0)

        # Horizontal time lines
        ax.plot([-0.3, 2.3], [0, 0], color=GRID_GRAY, lw=1.4, zorder=1)
        ax.plot([-0.3, 2.3], [1, 1], color=GRID_GRAY, lw=1.4, zorder=1)
        ax.text(-0.42, 0, r"$t^n$", ha="right", va="center", fontweight="bold", color=MUTED)
        ax.text(-0.42, 1, r"$t^{n+1}$", ha="right", va="center", fontweight="bold", color=NAVY)
        for xi, lbl in [(0, "W"), (1, "P"), (2, "E")]:
            ax.plot([xi, xi], [-0.12, 1.15], color="#eef2f7", lw=1.0, zorder=0)
            ax.text(xi, -0.22, lbl, ha="center", fontweight="bold", color=INK)

        for p1, p2 in segs:
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=col, lw=2.3, zorder=3)

        # Known nodes (filled blue) vs unknown nodes (coral/white rings)
        for x, y in [(0, 0), (1, 0), (2, 0)]:
            active = (x, y) in old_pts
            ax.scatter([x], [y], s=110 if active else 55, fc=BLUE if active else "white", ec=NAVY if active else GRID_GRAY, lw=1.8, zorder=5)
        for x, y in [(0, 1), (1, 1), (2, 1)]:
            active = (x, y) in new_pts
            ax.scatter([x], [y], s=115 if active else 55, fc=col if active else "white", ec=col if active else GRID_GRAY, lw=2.0, zorder=5)

        ax.text(1.0, -0.58, note, ha="center", va="center", fontsize=8.4, color=INK,
                bbox=dict(boxstyle="round,pad=0.3", fc=BG_GRAY, ec=col, lw=1.1))

    fig.tight_layout()
    save_fig(fig, "fig_16_time_stepping_stencils.png")


# ===========================================================================
# FIGURE 17: Explicit Stability Blow-up vs Implicit Accuracy (Versteeg Ch. 8)
# ===========================================================================
def fig_17_explicit_stability_vs_implicit() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.3))
    clean_ax(ax1); clean_ax(ax2)

    # Panel (a): Explicit stability test (Fo = 0.40 stable vs Fo = 0.62 unstable!)
    L, D, nx = 1.0, 1.0, 20
    dx = L / nx
    xc = (np.arange(nx) + 0.5) * dx

    def run_explicit(fo: float, t_target: float) -> np.ndarray:
        dt = fo * dx * dx / D
        steps = max(1, int(round(t_target / dt)))
        phi = np.zeros(nx)
        for _ in range(steps):
            pad = np.empty(nx + 2)
            pad[1:-1] = phi
            pad[0] = 2.0 * 1.0 - phi[0]  # Dirichlet phi(0) = 1
            pad[-1] = phi[-1]            # Zero-flux Neumann at x = L
            phi = phi + fo * (pad[:-2] - 2.0 * pad[1:-1] + pad[2:])
        return phi

    t_check = 0.015
    phi_stable = run_explicit(0.40, t_check)
    phi_unstable = run_explicit(0.62, t_check)
    xe = np.linspace(0, L, 300)
    exact_short = 1.0 - erf(xe / np.sqrt(4.0 * D * t_check))

    ax1.plot(xe, exact_short, color=INK, lw=2.2, label="Exact erf solution")
    ax1.plot(xc, phi_stable, "o-", color=TEAL, ms=5.0, lw=1.6, label=r"Explicit Euler: $\mathrm{Fo}=0.40 \leq 0.5$ (stable)")
    ax1.plot(xc, phi_unstable, "s--", color=CORAL, ms=5.0, lw=1.5, label=r"Explicit Euler: $\mathrm{Fo}=0.62 > 0.5$ (BLOW-UP!)")
    ax1.set_ylim(-0.6, 1.75)
    ax1.set_xlabel("Position x [m]"); ax1.set_ylabel(r"$\phi$")
    ax1.set_title("(a) Explicit Euler Stability Limit (Fo <= 0.5)", color=CORAL)
    ax1.legend(loc="upper right", fontsize=8.4)

    # Panel (b): Implicit Euler (CFVTool transientTerm) vs Analytical erf at multiple times
    nx2 = 40
    dx2 = L / nx2
    xc2 = (np.arange(nx2) + 0.5) * dx2
    # Build implicit 1D matrix: M_diff + M_bc
    def solve_implicit(t_end: float, dt: float = 0.002) -> np.ndarray:
        steps = int(round(t_end / dt))
        ntot = nx2 + 2
        Mdiff = np.zeros((ntot, ntot))
        for i in range(1, nx2 + 1):
            Mdiff[i, i - 1] = D / dx2**2
            Mdiff[i, i] = -2 * D / dx2**2
            Mdiff[i, i + 1] = D / dx2**2
        Mbc = np.zeros((ntot, ntot))
        bbc = np.zeros(ntot)
        # Left Dirichlet phi=1, Right zero-flux
        Mbc[0, 0] = -0.5; Mbc[0, 1] = -0.5; bbc[0] = -1.0
        Mbc[nx2 + 1, nx2 + 1] = 1.0 / dx2; Mbc[nx2 + 1, nx2] = -1.0 / dx2; bbc[nx2 + 1] = 0.0
        Mt = np.zeros((ntot, ntot))
        for i in range(1, nx2 + 1):
            Mt[i, i] = 1.0 / dt
        A = Mt - Mdiff + Mbc
        phi = np.zeros(ntot)
        for _ in range(steps):
            rhst = np.zeros(ntot)
            rhst[1:-1] = phi[1:-1] / dt
            phi = np.linalg.solve(A, rhst + bbc)
        return phi[1:-1]

    times = [(0.005, BLUE), (0.02, TEAL), (0.06, AMBER)]
    for t_val, col in times:
        phi_num = solve_implicit(t_val, dt=0.001)
        phi_ex = 1.0 - erf(xe / np.sqrt(4.0 * D * t_val))
        ax2.plot(xe, phi_ex, color=col, lw=2.0, alpha=0.85)
        ax2.plot(xc2[::2], phi_num[::2], "o", color=col, ms=4.8, mfc="white", mew=1.5, label=f"t = {t_val:.3f} s (Implicit vs Exact)")

    ax2.set_xlabel("Position x [m]"); ax2.set_ylabel(r"$\phi$")
    ax2.set_title("(b) Implicit Euler (transientTerm) vs. Exact erf", color=NAVY)
    ax2.legend(loc="upper right", fontsize=8.5)

    fig.tight_layout()
    save_fig(fig, "fig_17_explicit_stability_vs_implicit.png")


# ===========================================================================
# FIGURE 18: Sparse Matrix Sparsity Patterns (1D, 2D, Coupled Block System)
# ===========================================================================
def fig_18_sparse_matrix_patterns() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.8, 3.9))

    # 1D Diffusion + BC (Nx = 10 -> 12x12)
    nx = 10
    n1 = nx + 2
    M1 = np.zeros((n1, n1))
    M1[0, 0] = M1[0, 1] = 2
    M1[-1, -1] = M1[-1, -2] = 2
    for i in range(1, nx + 1):
        M1[i, i - 1] = M1[i, i] = M1[i, i + 1] = 1

    # 2D Diffusion + BC (Nx = 5, Ny = 5 -> 49x49)
    nx2, ny2 = 5, 5
    n2 = (nx2 + 2) * (ny2 + 2)
    M2 = np.zeros((n2, n2))
    def lin(i: int, j: int) -> int:
        return i + j * (nx2 + 2)
    for j in range(ny2 + 2):
        for i in range(nx2 + 2):
            idx = lin(i, j)
            if 1 <= i <= nx2 and 1 <= j <= ny2:
                for ni, nj in [(i, j), (i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)]:
                    M2[idx, lin(ni, nj)] = 1
            elif (i in (0, nx2 + 1)) != (j in (0, ny2 + 1)):
                M2[idx, idx] = 2
                ni = 1 if i == 0 else (nx2 if i == nx2 + 1 else i)
                nj = 1 if j == 0 else (ny2 if j == ny2 + 1 else j)
                M2[idx, lin(ni, nj)] = 2
            else:
                M2[idx, idx] = 2

    # Coupled 2x2 block system (1D Nx=6 -> 16x16)
    nb = 8
    B = np.zeros((2 * nb, 2 * nb))
    for blk_r in range(2):
        for blk_c in range(2):
            for i in range(1, nb - 1):
                B[blk_r * nb + i, blk_c * nb + i] = 1 if blk_r == blk_c else 3
                if blk_r == blk_c:
                    B[blk_r * nb + i, blk_c * nb + i - 1] = 1
                    B[blk_r * nb + i, blk_c * nb + i + 1] = 1
            if blk_r == blk_c:
                B[blk_r * nb, blk_c * nb] = B[blk_r * nb, blk_c * nb + 1] = 2
                B[blk_r * nb + nb - 1, blk_c * nb + nb - 1] = B[blk_r * nb + nb - 1, blk_c * nb + nb - 2] = 2

    cmap_spy = matplotlib.colors.ListedColormap(["white", BLUE, AMBER, TEAL])
    mats = [
        (M1, "(a) 1D Tridiagonal + Ghost BCs\n(12 x 12, nnz = 34)"),
        (M2, "(b) 2D 5-Band Matrix + Ghost Ring\n(49 x 49, 5-point stencil)"),
        (B, "(c) Coupled 2x2 Block System\n(blockMatrix: Mpp, Mps, Msp, Mss)"),
    ]
    for ax, (mat, title) in zip(axes, mats):
        ax.imshow(mat, cmap=cmap_spy, vmin=0, vmax=3, interpolation="nearest")
        ax.set_title(title, color=NAVY, fontsize=10.0)
        ax.set_xlabel("Column index"); ax.set_ylabel("Row index")
        if mat is B:
            ax.axhline(nb - 0.5, color=INK, lw=1.4, ls="--")
            ax.axvline(nb - 0.5, color=INK, lw=1.4, ls="--")

    leg = [
        patches.Patch(fc=BLUE, label="Interior stencil"),
        patches.Patch(fc=AMBER, label="Ghost / BC rows"),
        patches.Patch(fc=TEAL, label="Cross-coupling block"),
    ]
    fig.legend(handles=leg, loc="lower center", bbox_to_anchor=(0.5, -0.09), ncol=3, fontsize=9.0)
    fig.tight_layout()
    save_fig(fig, "fig_18_sparse_matrix_patterns.png")


# ===========================================================================
# FIGURE 19: Checkerboard Pressure Paradox, Rhie-Chow & SIMPLE Flowchart
# ===========================================================================
def fig_19_checkerboard_rhie_chow_simple() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # Left: Checkerboard pressure paradox vs Rhie-Chow
    ax1.set_xlim(-0.3, 5.3); ax1.set_ylim(-0.7, 3.6); ax1.axis("off")
    ax1.set_title("(a) Collocated Checkerboard Paradox vs. Rhie-Chow", color=NAVY)

    p_vals = [100, 200, 100, 200, 100]
    for i, pv in enumerate(p_vals):
        fc = LIGHT_CORAL if pv == 200 else LIGHT_BLUE
        ec = CORAL if pv == 200 else BLUE
        ax1.add_patch(patches.Rectangle((i, 1.55), 1.0, 1.05, fc=fc, ec=ec, lw=1.6))
        ax1.text(i + 0.5, 2.22, f"Cell {i+1}", ha="center", fontsize=8.4, color=MUTED)
        ax1.text(i + 0.5, 1.88, f"p = {pv}", ha="center", fontsize=10.5, fontweight="bold", color=ec)

    # Central cell gradient at cell 3 sees p4 - p2 = 200 - 200 = 0!
    ax1.annotate("", xy=(1.5, 2.78), xytext=(3.5, 2.78), arrowprops=dict(arrowstyle="<->", color=CORAL, lw=2.0))
    ax1.text(2.5, 2.95, r"Central $\left.\frac{\partial p}{\partial x}\right|_{P=3} = \frac{p_4 - p_2}{2\Delta x} = \frac{200 - 200}{2\Delta x} = 0$ !",
             ha="center", va="bottom", fontsize=9.2, color=CORAL, fontweight="bold")

    # Rhie-Chow face gradient sees p4 - p3 = 200 - 100 = +100!
    ax1.annotate("", xy=(2.5, 1.38), xytext=(3.5, 1.38), arrowprops=dict(arrowstyle="<->", color=TEAL, lw=2.2))
    ax1.text(3.0, 1.15, r"Rhie-Chow face $\left.\frac{\partial p}{\partial x}\right|_e = \frac{p_4 - p_3}{\Delta x} = \frac{200 - 100}{\Delta x} \neq 0$ !",
             ha="center", va="top", fontsize=9.2, color=TEAL, fontweight="bold")

    draw_box(
        ax1,
        0.05,
        -0.45,
        4.9,
        1.02,
        "CFVTool::RhieChow(...) Formula",
        r"$u_f = \overline{u}_f + \frac{V}{\overline{a_P}}\left(\overline{\frac{\partial p}{\partial x}} - \left.\frac{\partial p}{\partial x}\right|_f\right)$",
        facecolor=BG_GRAY,
        edgecolor=TEAL,
        title_color=TEAL,
        title_size=9.2,
        sub_size=9.5,
    )

    # Right: SIMPLE algorithm flowchart (matching Examples/lid_driven_cavity.cpp)
    ax2.set_xlim(0, 5.2); ax2.set_ylim(0, 5.5); ax2.axis("off")
    ax2.set_title("(b) SIMPLE Algorithm in lid_driven_cavity.cpp", color=NAVY)

    boxes = [
        (0.8, 4.55, 3.6, 0.72, "1. Guess Pressure p*, Velocities u*, v*", LIGHT_BLUE, BLUE),
        (0.8, 3.55, 3.6, 0.72, "2. Solve Momentum (U*, V*) with gradP", LIGHT_BLUE, BLUE),
        (0.8, 2.55, 3.6, 0.72, "3. Face Velocities via RhieChow(...)", LIGHT_TEAL, TEAL),
        (0.8, 1.55, 3.6, 0.72, "4. Solve Pressure Correction dP (div u = 0)", LIGHT_AMBER, AMBER),
        (0.8, 0.55, 3.6, 0.72, "5. Under-Relax p += alpha_p dP & Correct U, V", LIGHT_BLUE, NAVY),
    ]
    for x, y, w, h, t, fc, ec in boxes:
        draw_box(ax2, x, y, w, h, t, facecolor=fc, edgecolor=ec, title_color=INK, title_size=8.7, lw=1.4)

    for i in range(len(boxes) - 1):
        draw_arrow(ax2, (2.6, boxes[i][1] - 0.02), (2.6, boxes[i + 1][1] + boxes[i + 1][3] + 0.02), color=NAVY, lw=1.5)

    # Loop-back arrow
    ax2.plot([4.42, 4.9, 4.9, 4.44], [0.91, 0.91, 3.91, 3.91], color=CORAL, lw=1.8)
    draw_arrow(ax2, (4.7, 3.91), (4.42, 3.91), color=CORAL, lw=1.8)
    ax2.text(4.96, 2.4, "Repeat until\n|U - U_old|\n< tol", ha="left", va="center", fontsize=8.0, color=CORAL, fontweight="bold")

    fig.tight_layout()
    save_fig(fig, "fig_19_checkerboard_rhie_chow_simple.png")


# ===========================================================================
# FIGURE 20: Verification & Grid Convergence Order (p=1 vs p=2)
# ===========================================================================
def fig_20_grid_convergence_order() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.3))
    clean_ax(ax1); clean_ax(ax2)

    L, D, u = 1.0, 0.1, 1.0  # Pe_L = 10
    exact = lambda x: (np.exp(u * x / D) - 1.0) / (np.exp(u * L / D) - 1.0)

    # Left: Solution converging as N increases (Upwind)
    xe = np.linspace(0, L, 300)
    ax1.plot(xe, exact(xe), color=INK, lw=2.2, label="Exact analytical")
    for n, col, mk in [(5, CORAL, "s"), (10, AMBER, "^"), (20, BLUE, "o"), (80, TEAL, ".")]:
        xc, phi = solve_1d_fvm(n, L, np.full(n, D), u_val=u, bc_left=(0, 1, 0.0), bc_right=(0, 1, 1.0), scheme="upwind")
        ax1.plot(xc, phi, marker=mk, lw=1.3, ms=5.0 if n < 80 else 3.5, color=col, label=f"Upwind N = {n}")
    ax1.set_title("(a) Mesh Refinement Approaching Exact Solution", color=NAVY)
    ax1.set_xlabel("x [m]"); ax1.set_ylabel(r"$\phi$")
    ax1.legend(loc="upper left")

    # Right: Log-log L2 error vs dx comparing 1st-order Upwind vs 2nd-order Central
    ns = np.array([10, 20, 40, 80, 160, 320])
    dxs = L / ns
    err_up, err_cd = [], []
    for n in ns:
        xc, p_up = solve_1d_fvm(n, L, np.full(n, D), u_val=u, bc_left=(0, 1, 0.0), bc_right=(0, 1, 1.0), scheme="upwind")
        _, p_cd = solve_1d_fvm(n, L, np.full(n, D), u_val=u, bc_left=(0, 1, 0.0), bc_right=(0, 1, 1.0), scheme="central")
        pe = exact(xc)
        err_up.append(np.sqrt(np.mean((p_up - pe) ** 2)))
        err_cd.append(np.sqrt(np.mean((p_cd - pe) ** 2)))

    ax2.loglog(dxs, err_up, "s-", color=CORAL, lw=2.0, ms=6.5, label=r"Upwind Convection (slope $p \approx 1$)")
    ax2.loglog(dxs, err_cd, "o-", color=BLUE, lw=2.0, ms=6.5, label=r"Central Convection (slope $p \approx 2$)")

    # Reference slope lines
    ax2.loglog(dxs, 1.8 * dxs**1, "--", color=CORAL, alpha=0.55, lw=1.2, label=r"Reference $O(\Delta x)$")
    ax2.loglog(dxs, 1.5 * dxs**2, "--", color=BLUE, alpha=0.55, lw=1.2, label=r"Reference $O(\Delta x^2)$")

    ax2.set_title("(b) Grid Convergence Study (L2 Error vs. Cell Width)", color=NAVY)
    ax2.set_xlabel(r"Cell width $\Delta x$ [m] (log scale)")
    ax2.set_ylabel(r"$L_2$ Error $\|\phi_{\mathrm{num}} - \phi_{\mathrm{exact}}\|_2$")
    ax2.legend(loc="lower right", fontsize=8.4)

    fig.tight_layout()
    save_fig(fig, "fig_20_grid_convergence_order.png")


# ===========================================================================
# FIGURE 21: CFVTool Software Architecture & Code Map
# ===========================================================================
def fig_21_cfvtool_architecture() -> None:
    fig, ax = plt.subplots(figsize=(11.6, 6.2))
    ax.set_xlim(0, 12); ax.set_ylim(0, 6.6); ax.axis("off")
    ax.set_title("CFVTool C++17 Architecture & Module Data Flow", color=NAVY, fontsize=12.5, pad=8)

    # Top layer: User / Language Interfaces
    draw_box(ax, 0.4, 5.45, 2.55, 0.85, "C++17 Programs", "#include \"cfvtool.h\"", LIGHT_BLUE, NAVY, NAVY, 9.5, 8.2)
    draw_box(ax, 3.25, 5.45, 2.55, 0.85, "Python (pybind11)", "import cfvtool4py", LIGHT_TEAL, TEAL, TEAL, 9.5, 8.2)
    draw_box(ax, 6.1, 5.45, 2.55, 0.85, "MATLAB (MEX)", "import cfvtool.*", LIGHT_AMBER, AMBER, AMBER, 9.5, 8.2)
    draw_box(ax, 8.95, 5.45, 2.65, 0.85, "Julia (C wrapper)", "using CFVTool", LIGHT_PURPLE, PURPLE, PURPLE, 9.5, 8.2)

    # Layer 2: Core Public API Modules
    draw_box(ax, 0.4, 3.6, 2.1, 1.25, "Mesh & Geometry", "src/cfvtool.h/.cpp\n9 coordinate tags", LIGHT_BLUE, BLUE, NAVY, 9.3, 8.0)
    draw_box(ax, 2.75, 3.6, 2.1, 1.25, "Fields & Means", "src/fields/\nCellVariable, FaceVar", LIGHT_BLUE, BLUE, NAVY, 9.3, 8.0)
    draw_box(ax, 5.1, 3.6, 2.1, 1.25, "Boundaries", "src/boundary/\nRobin & Periodic BCs", LIGHT_BLUE, BLUE, NAVY, 9.3, 8.0)
    draw_box(ax, 7.45, 3.6, 2.1, 1.25, "Discretization", "src/discretization/\nDiff, Conv, TVD, RhieChow", LIGHT_BLUE, BLUE, NAVY, 9.3, 8.0)
    draw_box(ax, 9.8, 3.6, 1.8, 1.25, "Physics & Viz", "src/physics/\nVtuWriter & Qt", LIGHT_AMBER, AMBER, AMBER, 9.3, 8.0)

    # Arrows from interfaces to core API bar
    for x in [1.67, 4.52, 7.37, 10.27]:
        draw_arrow(ax, (x, 5.42), (x, 4.88), color="#64748b", lw=1.4)

    # Layer 3: Internal Engine (Zero-overhead C++ templates)
    draw_box(
        ax,
        0.4,
        1.85,
        5.4,
        1.25,
        "internal/GridGeometry.hpp — StaticGeometry<Metric>",
        "Compile-time coordinate dispatch (withGeometry):\nzero geometry branches inside inner cell loops!",
        LIGHT_TEAL,
        TEAL,
        TEAL,
        9.1,
        8.2,
    )
    draw_box(
        ax,
        6.1,
        1.85,
        5.5,
        1.25,
        "internal/SparseAssembly.hpp & FaceReconstruction.hpp",
        "O(N) direct CSC stencilMatrix (no triplet sorting)\n+ shared Upwind and TVD flux limiter engine",
        LIGHT_TEAL,
        TEAL,
        TEAL,
        9.1,
        8.2,
    )

    for x in [1.45, 3.8, 6.15, 8.5]:
        draw_arrow(ax, (x, 3.57), (x, 3.08), color=TEAL, lw=1.4)

    # Layer 4: Sparse Linear Algebra Backends
    draw_box(
        ax,
        0.4,
        0.25,
        11.2,
        1.1,
        "src/solvers/ — SolvePDE, PDESolver & BlockSystem (Eigen 5.0 + Optional OpenMP / Intel oneMKL)",
        "Row/Column Scaling  |  Direct: SparseLU & MKL PARDISO (cached factorization)  |  Iterative: BiCGSTAB & FGMRES",
        BG_GRAY,
        NAVY,
        NAVY,
        9.5,
        8.3,
        lw=1.8,
    )
    draw_arrow(ax, (3.1, 1.82), (3.1, 1.38), color=NAVY, lw=1.6)
    draw_arrow(ax, (8.8, 1.82), (8.8, 1.38), color=NAVY, lw=1.6)

    save_fig(fig, "fig_21_cfvtool_architecture.png")


# ===========================================================================
# FIGURE 22: Lid-Driven Cavity Validation vs Ghia, Ghia & Shin (1982)
# ===========================================================================
def fig_22_lid_driven_cavity_ghia() -> None:
    # Exact benchmark data from Examples/lid_driven_cavity.cpp (Ghia, Ghia & Shin 1982)
    ghiaY = np.array([1.0, 0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5,
                      0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547, 0.0])
    ghiaX = np.array([1.0, 0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5,
                      0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625, 0.0])
    u100 = np.array([1.0, 0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581,
                     -0.2109, -0.15662, -0.1015, -0.06434, -0.04775, -0.04192, -0.03717, 0.0])
    v100 = np.array([0.0, -0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533, 0.05454,
                     0.17527, 0.17507, 0.16077, 0.12317, 0.1089, 0.10091, 0.09233, 0.0])
    u400 = np.array([1.0, 0.75837, 0.68439, 0.61756, 0.55892, 0.29093, 0.16256, 0.02135, -0.11477,
                     -0.17119, -0.32726, -0.24299, -0.14612, -0.10338, -0.09266, -0.08186, 0.0])
    v400 = np.array([0.0, -0.12146, -0.15663, -0.19254, -0.22847, -0.23827, -0.44993, -0.38598, 0.05186,
                     0.30174, 0.30203, 0.28124, 0.22965, 0.2092, 0.19713, 0.1836, 0.0])
    u1000 = np.array([1.0, 0.65928, 0.57492, 0.51117, 0.46604, 0.33304, 0.18719, 0.05702, -0.0608,
                      -0.10648, -0.27805, -0.38289, -0.2973, -0.2222, -0.20196, -0.18109, 0.0])
    v1000 = np.array([0.0, -0.21388, -0.27669, -0.33714, -0.39188, -0.5155, -0.42665, -0.31966, 0.02526,
                      0.32235, 0.33075, 0.37095, 0.32627, 0.30353, 0.29012, 0.27485, 0.0])

    # Genuine 2D lid-driven cavity solve at Re=100 (streamfunction-vorticity on 49x49 grid)
    N = 49
    h = 1.0 / (N - 1)
    Re = 100.0
    psi = np.zeros((N, N))
    omega = np.zeros((N, N))

    # Build sparse 2D Poisson Laplacian for fast exact psi solve: -Lap(psi) = omega
    m_in = N - 2
    I1 = sp.eye(m_in, format="csc")
    D1 = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(m_in, m_in), format="csc")
    Lap = (sp.kron(I1, D1) + sp.kron(D1, I1)) / (h * h)
    solve_lap = spla.factorized(Lap)

    for it in range(1, 2500):
        # 1. Thom wall vorticity boundary conditions (under-relaxed for stability)
        w_top = -2.0 * (psi[-2, :] + h * 1.0) / (h * h)
        w_bot = -2.0 * psi[1, :] / (h * h)
        w_left = -2.0 * psi[:, 1] / (h * h)
        w_right = -2.0 * psi[:, -2] / (h * h)
        omega[-1, :] = 0.5 * omega[-1, :] + 0.5 * w_top
        omega[0, :] = 0.5 * omega[0, :] + 0.5 * w_bot
        omega[:, 0] = 0.5 * omega[:, 0] + 0.5 * w_left
        omega[:, -1] = 0.5 * omega[:, -1] + 0.5 * w_right

        # 2. Exact Poisson solve for streamfunction psi
        psi_old = psi.copy()
        psi[1:-1, 1:-1] = solve_lap(omega[1:-1, 1:-1].ravel()).reshape(m_in, m_in)

        # 3. Interior vorticity advection-diffusion update (central, Re_h = 100/48 ~ 2.08 -> relaxed)
        u_c = (psi[2:, 1:-1] - psi[:-2, 1:-1]) / (2.0 * h)
        v_c = -(psi[1:-1, 2:] - psi[1:-1, :-2]) / (2.0 * h)
        # Upwind convection for guaranteed stability at every step
        dw_dx = np.where(
            u_c >= 0,
            (omega[1:-1, 1:-1] - omega[1:-1, :-2]) / h,
            (omega[1:-1, 2:] - omega[1:-1, 1:-1]) / h,
        )
        dw_dy = np.where(
            v_c >= 0,
            (omega[1:-1, 1:-1] - omega[:-2, 1:-1]) / h,
            (omega[2:, 1:-1] - omega[1:-1, 1:-1]) / h,
        )
        omega_new = 0.25 * (
            omega[2:, 1:-1]
            + omega[:-2, 1:-1]
            + omega[1:-1, 2:]
            + omega[1:-1, :-2]
            - Re * h * h * (u_c * dw_dx + v_c * dw_dy)
        )
        omega[1:-1, 1:-1] = 0.6 * omega[1:-1, 1:-1] + 0.4 * omega_new

        if it > 100 and np.max(np.abs(psi - psi_old)) < 1e-7:
            break

    u_grid = np.zeros((N, N))
    v_grid = np.zeros((N, N))
    u_grid[1:-1, :] = (psi[2:, :] - psi[:-2, :]) / (2 * h)
    u_grid[-1, :] = 1.0
    v_grid[:, 1:-1] = -(psi[:, 2:] - psi[:, :-2]) / (2 * h)
    speed = np.sqrt(u_grid**2 + v_grid**2)
    coords = np.linspace(0, 1, N)
    X, Y = np.meshgrid(coords, coords)

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1))

    # Panel (a): Speed & Streamlines
    ax = axes[0]
    im = ax.contourf(X, Y, speed, levels=24, cmap=BLUES_CMAP)
    ax.streamplot(X, Y, u_grid, v_grid, color=NAVY, density=1.15, linewidth=0.85, arrowsize=0.8)
    ax.set_aspect("equal")
    ax.set_title("(a) Cavity Flow Field (Re = 100)", color=NAVY)
    ax.set_xlabel("x / L"); ax.set_ylabel("y / L")
    fig.colorbar(im, ax=ax, shrink=0.82, label="|u| / U_lid")

    # Panel (b): Vertical centerline u(y) vs Ghia
    ax = axes[1]
    clean_ax(ax)
    mid = N // 2
    ax.plot(u_grid[:, mid], coords, color=BLUE, lw=2.2, label="FVM solution (Re=100)")
    ax.scatter(u100, ghiaY, color=CORAL, s=36, zorder=6, label="Ghia et al. (Re=100)")
    ax.plot(u400, ghiaY, "s--", color=TEAL, ms=4.2, lw=1.1, alpha=0.85, label="Ghia et al. (Re=400)")
    ax.plot(u1000, ghiaY, "^:", color=AMBER, ms=4.2, lw=1.1, alpha=0.85, label="Ghia et al. (Re=1000)")
    ax.set_title("(b) Centerline u(y) at x = L/2", color=NAVY)
    ax.set_xlabel(r"$u / U_{\mathrm{lid}}$"); ax.set_ylabel("y / L")
    ax.legend(loc="lower right", fontsize=8.0)

    # Panel (c): Horizontal centerline v(x) vs Ghia
    ax = axes[2]
    clean_ax(ax)
    ax.plot(coords, v_grid[mid, :], color=BLUE, lw=2.2, label="FVM solution (Re=100)")
    ax.scatter(ghiaX, v100, color=CORAL, s=36, zorder=6, label="Ghia et al. (Re=100)")
    ax.plot(ghiaX, v400, "s--", color=TEAL, ms=4.2, lw=1.1, alpha=0.85, label="Ghia et al. (Re=400)")
    ax.plot(ghiaX, v1000, "^:", color=AMBER, ms=4.2, lw=1.1, alpha=0.85, label="Ghia et al. (Re=1000)")
    ax.set_title("(c) Centerline v(x) at y = L/2", color=NAVY)
    ax.set_xlabel("x / L"); ax.set_ylabel(r"$v / U_{\mathrm{lid}}$")
    ax.legend(loc="upper right", fontsize=8.0)

    fig.tight_layout()
    save_fig(fig, "fig_22_lid_driven_cavity_ghia.png")


# ===========================================================================
# FIGURE 23: First Simulation — Warm Front Propagating in a Channel
# ===========================================================================
def fig_23_first_sim_front() -> None:
    # Matches README / getting_started/first_simulation.md:
    # Lx = 2.0, u = 1.0, D = 0.01, phi(x=0)=1, dphi/dx(x=2)=0, dt = 0.01
    nx = 100
    Lx = 2.0
    dx = Lx / nx
    u, D, dt = 1.0, 0.01, 0.01
    xc = (np.arange(nx) + 0.5) * dx

    # Build sparse implicit matrix: (I/dt + M_conv_upwind - M_diff + M_bc)
    ntot = nx + 2
    M = np.zeros((ntot, ntot))
    for i in range(1, nx + 1):
        M[i, i] += 1.0 / dt + 2.0 * D / dx**2
        M[i, i - 1] -= D / dx**2
        M[i, i + 1] -= D / dx**2
        # Upwind convection u > 0
        in_lo = u / dx
        out_hi = u / dx
        if i == 1:
            M[i, i - 1] += -0.5 * in_lo
            M[i, i] += out_hi - 0.5 * in_lo
        else:
            M[i, i - 1] += -in_lo
            M[i, i] += out_hi
    # Left Dirichlet phi = 1; Right zero-gradient
    M[0, 0] = -0.5; M[0, 1] = -0.5
    M[nx + 1, nx + 1] = 1.0 / dx; M[nx + 1, nx] = -1.0 / dx
    bbc = np.zeros(ntot); bbc[0] = -1.0

    phi = np.zeros(ntot)
    snaps = {}
    for step in range(1, 151):
        rhst = np.zeros(ntot)
        rhst[1:-1] = phi[1:-1] / dt
        phi = np.linalg.solve(M, rhst + bbc)
        if step in (30, 75, 120):
            snaps[step * dt] = phi[1:-1].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 3.9), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Left: 2D channel heatmap at t = 1.0 s (step 100)
    # Re-run to t=1.0
    phi_1 = np.zeros(ntot)
    for _ in range(100):
        rhst = np.zeros(ntot); rhst[1:-1] = phi_1[1:-1] / dt
        phi_1 = np.linalg.solve(M, rhst + bbc)
    grid2d = np.tile(phi_1[1:-1], (25, 1))
    im = ax1.imshow(grid2d, extent=[0, Lx, 0, 1.0], origin="lower", cmap=BLUES_CMAP, aspect="auto", vmin=0, vmax=1)
    ax1.set_title("(a) 2D Channel Warm Front at t = 1.0 s (step 100)", color=NAVY)
    ax1.set_xlabel("x [m]"); ax1.set_ylabel("y [m]")
    draw_arrow(ax1, (0.2, 0.5), (0.75, 0.5), color="white", lw=2.2)
    ax1.text(0.47, 0.62, "u = 1.0 m/s", ha="center", color="white", fontweight="bold", fontsize=9.5)
    fig.colorbar(im, ax=ax1, shrink=0.88, label=r"$\phi$ (temperature)")

    # Right: 1D centerline profiles at t = 0.3, 0.75, 1.2 s
    clean_ax(ax2)
    for (t_val, arr), col in zip(snaps.items(), [BLUE, TEAL, CORAL]):
        ax2.plot(xc, arr, lw=2.2, color=col, label=f"t = {t_val:.2f} s  (front at x ≈ {u*t_val:.2f} m)")
        ax2.axvline(u * t_val, color=col, ls=":", lw=1.1, alpha=0.65)
    ax2.set_title("(b) Convection Translates, Diffusion Smooths the Front", color=NAVY)
    ax2.set_xlabel("x [m]"); ax2.set_ylabel(r"$\phi(x, t)$")
    ax2.set_ylim(-0.05, 1.08)
    ax2.legend(loc="upper right", fontsize=8.4)

    fig.tight_layout()
    save_fig(fig, "fig_23_first_sim_front.png")


def main() -> None:
    setup_style()
    print(f"Generating CFVTool educational figures in {OUT_DIR} ...")
    generators = [
        fig_01_fvm_pipeline,
        fig_02_control_volume_balance,
        fig_03_pde_classification,
        fig_04_1d_grid_ghost_cells,
        fig_05_2d_indexing_staggered,
        fig_06_coordinate_systems,
        fig_07_diffusion_stencil,
        fig_08_harmonic_vs_arithmetic,
        fig_09_diffusion_benchmarks,
        fig_10_boundary_ghost_cells,
        fig_11_bc_matrix_anatomy,
        fig_12_transportiveness_peclet,
        fig_13_peclet_wiggles_comparison,
        fig_14_sweby_tvd_diagram,
        fig_15_tvd_advection_test,
        fig_16_time_stepping_stencils,
        fig_17_explicit_stability_vs_implicit,
        fig_18_sparse_matrix_patterns,
        fig_19_checkerboard_rhie_chow_simple,
        fig_20_grid_convergence_order,
        fig_21_cfvtool_architecture,
        fig_22_lid_driven_cavity_ghia,
        fig_23_first_sim_front,
    ]
    for fn in generators:
        fn()
    # Keep profiling/solver_performance.png synced inside docs/images/ for Sphinx
    src_perf = Path(__file__).resolve().parent.parent.parent / "profiling" / "solver_performance.png"
    dst_perf = Path(__file__).resolve().parent.parent / "images" / "solver_performance.png"
    if src_perf.exists():
        dst_perf.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src_perf, dst_perf)
    print(f"Done! Generated {len(generators)} figures.")


if __name__ == "__main__":
    main()
