"""Figures for the Gate 6 documents, written to docs/figures.

    PYTHONPATH=src python scripts/make_gate6_figures.py            # all six, about five minutes
    PYTHONPATH=src python scripts/make_gate6_figures.py uniformity # one of them

direct_integral   the integral over the contour itself against the proved value (docs/data)
collinear_law     the time integral next to an edge in three arithmetics
uniformity        Theorem U of GATE_6_BOUNDS: the double pole over 24 decades of |s/t|
contour_field     the size of the displacement on a slice through the square
phase_map         arg z on the contour on the same slice
single_pole       an edge piece has the same single pole at every square; the faces of its chain
"""
from __future__ import annotations

import json
import sys
from math import pi
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures"

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"          # categorical slots 1 to 3
BLUES = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])


def style(ax, grid="both"):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=MUTED, labelsize=9, length=3, width=0.8)
    if grid:
        ax.grid(True, axis=grid, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png", dpi=200, facecolor="white", metadata={"Software": None})
    plt.close(fig)
    print("wrote", (OUT / f"{name}.png").relative_to(ROOT))


# --------------------------------------------------------------------------------------------
def direct_integral():
    runs = json.loads((ROOT / "docs" / "data" / "direct_integral_runs.json").read_text())["runs"]
    fig, ax = plt.subplots(figsize=(8.6, 0.62 * len(runs) + 1.5), constrained_layout=True)
    style(ax, grid="x")
    labels = []
    for row, run in enumerate(runs):
        value, exact = complex(*run["value"]), complex(*run["exact"])
        centre = 100 * (value / exact - 1).real
        bar = 100 * run["error"] / abs(exact)
        y = len(runs) - 1 - row
        ax.errorbar([centre], [y], xerr=[bar], fmt="o", color=BLUE, markersize=6.5, linewidth=2, capsize=0,
                    markeredgecolor="white", markeredgewidth=1.2)
        square = "second square" if run["angle"] != 1.1 else "first square"
        count = f"{run['lines']:,}".replace(",", " ")
        labels.append(f"{run['weight']},  η = {run['eta']}\n{square},  {count} lines")
        ax.annotate(f"{centre:+.2f} ± {bar:.2f} %".replace("-", "−"), (1.02, y), xycoords=("axes fraction", "data"),
                    va="center", ha="left", fontsize=9, color=INK, annotation_clip=False)
    ax.axvline(0, color=MUTED, linewidth=1)
    ax.set_yticks(range(len(runs)))
    ax.set_yticklabels(labels[::-1], fontsize=9, color=INK)
    ax.set_ylim(-0.6, len(runs) - 0.4)
    span = max(abs(100 * (complex(*r["value"]) / complex(*r["exact"]) - 1).real) + 100 * r["error"] / abs(complex(*r["exact"]))
               for r in runs)
    ax.set_xlim(-1.15 * span, 1.15 * span)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("direct integral over the contour, relative to the proved value (per cent; bar = one standard error)",
                  fontsize=9, color=MUTED)
    ax.set_title("The integral over the contour itself against the Mellin–Barnes value", fontsize=11, color=INK, loc="left")
    ax.annotate("", (1.19, 0.5), xycoords="axes fraction")                 # room for the column of numbers
    save(fig, "direct_integral")


# --------------------------------------------------------------------------------------------
def collinear_law():
    from geocusp import contour_integral as ci
    from geocusp import feynman_contour as fc

    C = fc.Contour(region="--")
    R = ci.ReducedContour(C)
    S = ci.Sampler(R, 0.3)
    foot = R.x[0] + 0.37 * R.p[0]
    law = pi / (S.L[0] * np.prod([ci._mdot3(foot - R.x[k], foot - R.x[k]) for k in (2, 3)]))

    def line(r):
        xz = S.A[0] + 0.37 * S.e[0] + r * np.cos(1.0) * S.n[0]
        return np.array([xz[0], xz[1], r * np.sin(1.0)])

    radii = 10.0 ** np.arange(-1.5, -9.01, -0.5)
    Q = np.array([line(r) for r in radii])
    double = -R.line_integral(Q, 0.3).imag * radii ** 2 / law
    extended = -R.line_integral(Q.astype(np.longdouble), 0.3, U=26.0, low=-55.0).astype(complex).imag * radii ** 2 / law
    deep = 10.0 ** np.arange(-4.0, -9.01, -1.0)
    exact = np.array([-ci.line_integral_mp(C, line(r), 0.3).imag * r * r / law for r in deep])

    fig, ax = plt.subplots(figsize=(8.6, 4.2), constrained_layout=True)
    style(ax)
    top, bottom = 1.5, 0.5

    for values, x, colour, marker, name, row in ((double, radii, BLUE, "o", "float64", 0.585),
                                                 (extended, radii, ORANGE, "s", "80-bit", 0.515),
                                                 (exact, deep, AQUA, "^", "40 digits (contour_mp)", None)):
        inside = (values > 0.62) & (values < top)
        ax.plot(x[inside], values[inside], color=colour, linewidth=2, marker=marker, markersize=6.5,
                markeredgecolor="white", markeredgewidth=1.2, label=name)
        if row is not None:                               # values off the scale: one row of open markers each
            ax.plot(x[~inside], np.full(np.sum(~inside), row), linestyle="none", marker=marker, markersize=6.5,
                    markerfacecolor="white", markeredgecolor=colour, markeredgewidth=1.6)
    ax.axhline(1, color=MUTED, linewidth=1)
    ax.set_xscale("log")
    ax.set_xlim(2e-10, 6e-2)
    ax.set_ylim(bottom - 0.04, top + 0.04)
    ax.set_xlabel("distance ρ⊥ from the edge", fontsize=9, color=MUTED)
    ax.set_ylabel("time integral  ÷  [ −iπ / (L ρ⊥² X₃X₄) ]", fontsize=9, color=MUTED)
    ax.annotate("float64 loses the poles\nbelow 10⁻⁴", (3e-5, 0.93), xytext=(6e-5, 0.72), fontsize=9, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.8))
    ax.annotate("80-bit holds to 10⁻⁶", (1e-6, 1.0), xytext=(3e-8, 1.27), fontsize=9, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.8))
    ax.annotate("open markers: wrong by more than 40 per cent (off the scale)", (6e-10, 0.66), fontsize=8.5, color=MUTED,
                va="bottom")
    ax.legend(frameon=False, fontsize=9, loc="upper right", labelcolor=INK)
    ax.set_title("Next to an edge the time integral is the collinear pole −iπ / (L ρ⊥² X₃X₄)", fontsize=11, color=INK, loc="left")
    save(fig, "collinear_law")


# --------------------------------------------------------------------------------------------
def uniformity():
    from geocusp import solver

    decades = list(range(-12, 13))
    cases = ((0.15, "p = 0.15"), (-0.1 + 1.5j, "p = −0.1 + 1.5 i"))
    regions = (("--", BLUE, "o", 4.5, "both diagonals spacelike"), ("+-", ORANGE, "s", 7.5, "s timelike"),
               ("-+", AQUA, "^", 4.0, "t timelike (coincides with s timelike)"))
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.7), sharey=True, constrained_layout=True)
    for ax, (p, title) in zip(axes, cases):
        style(ax)
        for region, colour, marker, size, name in regions:
            out = solver.uniformity(p, 0.01, region, decades)
            ratio = [row["ratio"] for row in out["rows"]]
            ax.plot(decades, ratio, color=colour, linewidth=2, marker=marker, markersize=size, markeredgecolor="white",
                    markeredgewidth=0.8, label=name)
        ax.set_title(title, fontsize=10, color=INK, loc="left")
        ax.set_xlabel("log₁₀ |s/t|", fontsize=9, color=MUTED)
        ax.set_xticks(range(-12, 13, 4))
        ax.set_ylim(0, 7.4)
    axes[0].set_ylabel(r"$|N_\eta-N_0|\;/\;[\,\eta\,(1+|\log|s/t||)\,e^{\pi|\mathrm{Im}\,p|}\,]$", fontsize=9.5, color=MUTED)
    axes[0].annotate("timelike: 6.5 at |s/t| = 1", (0, 6.49), xytext=(1.6, 6.3), fontsize=9, color=INK, va="center")
    axes[0].annotate("spacelike", (-1, 0.67), xytext=(-5.6, 0.45), fontsize=9, color=INK, va="center")
    axes[1].legend(frameon=False, fontsize=9, loc="upper right", labelcolor=INK)
    fig.suptitle("The double pole is uniform in the square: the ratio stays bounded over 24 decades (η = 0.01)",
                 fontsize=11, color=INK, x=0.012, ha="left")
    save(fig, "uniformity")


# --------------------------------------------------------------------------------------------
def _slice(reduced, t, z, x=0.0, rho=1e-3):
    T, Z = np.meshgrid(t, z, indexing="ij")
    P = np.column_stack([T.ravel(), np.full(T.size, x), Z.ravel(), np.full(T.size, rho)])
    return T, Z, P


def _cones(ax, reduced, t, z, x=0.0, rho=1e-3):
    T, Z = np.meshgrid(t, z, indexing="ij")
    for xi in reduced.x:
        ax.contour(Z, T, (T - xi[0]) ** 2 - (x - xi[1]) ** 2 - (Z - xi[2]) ** 2 - rho ** 2, levels=[0.0], colors=[INK],
                   linewidths=0.7)


def contour_field():
    from geocusp import contour_integral as ci
    from geocusp import feynman_contour as fc

    C = fc.Contour(region="--")
    R = ci.ReducedContour(C)
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9), constrained_layout=True)
    image = None
    for ax, half, title in ((axes[0], 22.0, "the whole contour"), (axes[1], 2.2, "around the square")):
        t = np.linspace(R.centre[0] - half, R.centre[0] + half, 700)
        z = np.linspace(R.centre[2] - half, R.centre[2] + half, 700)
        T, Z, P = _slice(R, t, z)
        V, sigma = R.field(P)
        size = np.sqrt(np.sum(V * V, axis=1) + (sigma * P[:, 3]) ** 2).reshape(T.shape)
        shown = np.ma.masked_less(np.log10(np.maximum(size, 1e-300)), -12)
        image = ax.pcolormesh(Z, T, shown, cmap=BLUES, vmin=-9, vmax=-1, shading="auto", rasterized=True)
        _cones(ax, R, t, z)
        ax.set_aspect("equal")
        ax.set_xlabel("z", fontsize=9, color=MUTED)
        ax.set_ylabel("t", fontsize=9, color=MUTED)
        ax.tick_params(colors=MUTED, labelsize=8, length=3, width=0.8)
        for side in ax.spines.values():
            side.set_color("#c8c8c8")
        ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax = axes[0]
    for radius, text in ((C.radius, "R"), (2 * C.radius, "2R")):
        offset = R.centre[1] ** 2
        circle = plt.Circle((R.centre[2], R.centre[0]), np.sqrt(radius ** 2 - offset), fill=False, edgecolor="white", linewidth=1.0)
        ax.add_patch(circle)
        ax.annotate(text, (R.centre[2] + np.sqrt(radius ** 2 - offset) * 0.72, R.centre[0] - np.sqrt(radius ** 2 - offset) * 0.72),
                    fontsize=9, color="white", ha="left", va="top")
    ax.annotate("far field, κ′ = 2·10⁻³", (0.5, 21.6), fontsize=8.5, color="white", ha="center", va="top")
    ax.annotate("V = 0", (19.4, 0.5), fontsize=8.5, color=INK, ha="center", va="center")
    ax = axes[1]
    ax.plot([R.x[0][2], R.x[1][2]], [R.x[0][0], R.x[1][0]], color=ORANGE, linewidth=2)
    ax.annotate("edge x₁x₂", (0.55, 0.45), fontsize=9, color=INK, ha="left", va="top")
    ax.annotate("frame fields\n(κ, ν ≈ 10⁻⁷)", (-1.85, 0.62), fontsize=8.5, color=INK, ha="left", va="center")
    bar = fig.colorbar(image, ax=axes, shrink=0.9, pad=0.02)
    bar.set_label("log₁₀ of the size of the displacement", fontsize=9, color=MUTED)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)
    fig.suptitle("The displacement on the slice x = 0 (thin lines: the four light cones)", fontsize=11, color=INK, x=0.012, ha="left")
    save(fig, "contour_field")


def phase_map():
    from geocusp import contour_integral as ci
    from geocusp import feynman_contour as fc

    C = fc.Contour(region="--")
    R = ci.ReducedContour(C)
    half = 2.2
    t = np.linspace(R.centre[0] - half, R.centre[0] + half, 900)
    z = np.linspace(R.centre[2] - half, R.centre[2] + half, 900)
    T, Z, P = _slice(R, t, z)
    image, _ = R.image(P)
    logs = []
    for X in R.invariants(image):
        a = np.angle(-X)
        logs.append(np.where(a <= -np.pi / 2, a + 2 * np.pi, a))
    phase = (logs[1] + logs[3] - logs[0] - logs[2]).reshape(T.shape) / pi
    colours = ListedColormap(["#1b64be", "#9dc8f7", "#efefef", "#f4a9a9", "#c9302f"])
    fig, ax = plt.subplots(figsize=(6.4, 4.9), constrained_layout=True)
    mesh = ax.pcolormesh(Z, T, phase, cmap=colours, norm=BoundaryNorm([-2.5, -1.5, -0.5, 0.5, 1.5, 2.5], 5), shading="auto",
                         rasterized=True)
    _cones(ax, R, t, z)
    ax.plot([R.x[0][2], R.x[1][2]], [R.x[0][0], R.x[1][0]], color=INK, linewidth=2)
    ax.set_aspect("equal")
    ax.set_xlabel("z", fontsize=9, color=MUTED)
    ax.set_ylabel("t", fontsize=9, color=MUTED)
    ax.tick_params(colors=MUTED, labelsize=8, length=3, width=0.8)
    for side in ax.spines.values():
        side.set_color("#c8c8c8")
    bar = fig.colorbar(mesh, ax=ax, ticks=[-2, -1, 0, 1, 2], shrink=0.85, pad=0.03)
    bar.ax.set_yticklabels(["−2π", "−π", "0", "π", "2π"], fontsize=9, color=INK)
    bar.set_label("arg z on the contour", fontsize=9, color=MUTED)
    bar.outline.set_visible(False)
    ax.set_title("The phase of z on the slice x = 0: it reaches ±2π", fontsize=11, color=INK, loc="left")
    save(fig, "phase_map")


def single_pole():
    """Left: eta (J - j2/eta^2) for the edge piece of z^p at three squares; it tends to the same j1.
    Right: j1 as a sum over the faces of the regularised keyhole chain (Proposition R)."""
    import mpmath as mp

    from geocusp import cusp_local as cl
    from geocusp import twisted_cycle as tc

    p = -0.3
    j2 = 2 / abs(p)
    exact = 2 * float(mp.digamma(1) - mp.digamma(1 - p)) / abs(p)
    etas = np.geomspace(0.2, 0.002, 11)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    style(ax)
    mp.mp.dps = 20
    for T, colour, marker in ((0.25, BLUE, "o"), (1.7, ORANGE, "s"), (10.0, AQUA, "D")):
        values = []
        for eta in etas:
            A = cl.edge_piece_one_dim(mp.mpf(p), mp.mpf(eta), mp.mpf(T) / (mp.mpf(T) + 1), dps=20)
            kappa = -mp.pi ** (1 + eta) / mp.gamma(1 + eta)
            J = A / (kappa * (-2j * mp.sin(mp.pi * p)))
            values.append(float(mp.re(eta * (J - j2 / eta ** 2))))
        ax.plot(etas, values, color=colour, linewidth=2, marker=marker, markersize=6, markeredgecolor="white",
                markeredgewidth=1.2, label=f"T = t/s = {T:g}")
    ax.axhline(exact, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_ylim(None, exact + 0.35)
    ax.annotate("j₁ = 2(ψ(1) − ψ(1 − p)) / |p|", (0.19, exact + 0.06), fontsize=9, color=INK, va="bottom")
    ax.set_xlabel("η", fontsize=9, color=MUTED)
    ax.set_ylabel("η (J − j₂/η²)", fontsize=9, color=MUTED)
    ax.legend(frameon=False, fontsize=9, loc="lower right", labelcolor=INK)
    ax.set_title("The single pole of an edge piece does not depend on the square", fontsize=10, color=INK, loc="left")

    ax = axes[1]
    style(ax, grid="x")
    faces = tc.single_pole_from_faces(p, 1.7)
    rows = [("the three corners, 1 + ½ + ½", faces["corners"]),
            ("prolongation of the edge (1,2)", faces["edge_12"]),
            ("edge (2,3)", faces["edge_23"]),
            ("edge (3,4), from x₃ to β = 0", faces["edge_34"]),
            ("divisor over x₃, two halves", faces["divisor_over_x3"]),
            ("sum of the faces", faces["total"])]
    y = np.arange(len(rows))[::-1]
    for (label, value), yy in zip(rows, y):
        last = label.startswith("sum")
        ax.barh(yy, value, height=0.56, color=INK if last else BLUE, edgecolor="white", linewidth=2)
        ax.annotate("0" if abs(value) < 5e-5 else f"{value:+.4f}", (2.55, yy), va="center", ha="right",
                    fontsize=9, color=INK)
    ax.axvline(0, color=MUTED, linewidth=1)
    ax.axvline(exact, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
    ax.annotate("exact j₁", (exact, len(rows) - 0.55), xytext=(4, 0), textcoords="offset points", fontsize=9,
                color=MUTED, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9, color=INK)
    ax.set_xlim(-3.4, 2.6)
    ax.set_xlabel("contribution to j₁  (p = −0.3, T = 1.7)", fontsize=9, color=MUTED)
    ax.set_title("j₁ as a sum over the faces of the keyhole chain", fontsize=10, color=INK, loc="left")
    fig.suptitle("Edge piece of zᵖ:  J = j₂/η² + j₁/η + O(1),  j₂ = 2/|p|", fontsize=11, color=INK, x=0.012, ha="left")
    fig.tight_layout()
    save(fig, "single_pole")


FIGURES = {"direct_integral": direct_integral, "collinear_law": collinear_law, "uniformity": uniformity,
           "contour_field": contour_field, "phase_map": phase_map, "single_pole": single_pole}

if __name__ == "__main__":
    names = sys.argv[1:] or list(FIGURES)
    unknown = [n for n in names if n not in FIGURES]
    if unknown:
        sys.exit("unknown figure: " + ", ".join(unknown) + "; choose from " + ", ".join(FIGURES))
    for name in names:
        FIGURES[name]()
