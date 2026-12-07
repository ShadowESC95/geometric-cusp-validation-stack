"""Matplotlib backend: always available, used for quick previews and for the two-dimensional figures."""
from __future__ import annotations

import math
import textwrap
from pathlib import Path

import numpy as np

from .scene import PALETTE, Scene, line_pieces


def draw_scene(ax, scene: Scene, labels: bool = True, azimuth: float | None = None, elevation: float | None = None,
               zoom: float = 1.0, max_faces: int = 40000, legend: bool = True) -> None:
    """Draw a scene into an existing 3D axes (also used by the desktop window)."""
    from matplotlib.colors import LightSource
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    scale = scene.size()
    light = LightSource(azdeg=225, altdeg=50)
    for m in scene.meshes:
        V = np.asarray(m.vertices, float)
        F = np.asarray(m.faces, int)
        if len(F) == 0:
            continue
        if len(F) > max_faces:
            F = F[:: int(math.ceil(len(F) / max_faces))]
        if m.vertex_colors is not None:
            C = np.asarray(m.vertex_colors, float)[F].mean(axis=1)
            colours = np.column_stack([C, np.full(len(C), m.opacity)])
        else:
            colours = np.tile([*m.color, m.opacity], (len(F), 1))
        try:
            coll = Poly3DCollection(V[F], facecolors=colours, edgecolors=colours, linewidths=0.0,
                                    shade=True, lightsource=light)
        except TypeError:                                   # older matplotlib: no shading arguments
            coll = Poly3DCollection(V[F], facecolors=colours, edgecolors="none", linewidths=0.0)
        ax.add_collection3d(coll)
    for line in scene.lines:
        for piece in line_pieces(line, scale):
            P = np.asarray(piece, float)
            ax.plot(P[:, 0], P[:, 1], P[:, 2], color=line.color, lw=line.width, solid_capstyle="round")
    for mk in scene.markers:
        x, y, z = mk.position
        ax.scatter([x], [y], [z], s=max(10.0, (mk.radius / scale * 420) ** 2), color=[mk.color], depthshade=False)
        if labels and mk.label:
            ax.text(x, y, z + 0.035 * scale, mk.label, fontsize=9, ha="center", va="bottom", color="#1a1a1a")
    low, high = scene.bounds()
    centre, half = (low + high) / 2, float(np.max(high - low)) / 2 / max(zoom, 1e-3)
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[1] - half, centre[1] + half)
    ax.set_zlim(centre[2] - half, centre[2] + half)
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()
    ax.view_init(elev=scene.view.get("elevation", 22.0) if elevation is None else elevation,
                 azim=scene.view.get("azimuth", 35.0) if azimuth is None else azimuth)
    if legend and scene.legend:
        ax.legend(handles=[Patch(color=c, label=l) for l, c in scene.legend], loc="lower left", fontsize=7.5,
                  frameon=False)


def predicted_n(pole: complex, beta: float) -> int:
    """The residue rule of CUSP_LOCAL_MODEL section 12: +1 in R1, -1 in R2, 0 elsewhere (and on other sheets)."""
    c = -math.log(1 - beta)
    if pole.real > c and -math.pi < pole.imag < 0:
        return 1
    if pole.real < c and 0 < pole.imag < math.pi:
        return -1
    return 0


def parse_poles(text) -> list:
    if isinstance(text, (list, tuple)):
        return [complex(p) for p in text]
    return [complex(t.strip().replace(" ", "").replace("i", "j")) for t in str(text).split(",") if t.strip()]


def compute_rule(poles, beta: float, psi: float) -> list:
    """The collinear coefficient for f(L) = 1/(L - pole) against the unit-circle mean, by quadrature."""
    from .. import cusp_local as cl

    rows = []
    for pole in poles:
        out = cl.collinear_pole_rule(pole, beta, psi)
        rows.append({"pole": pole, "predicted": predicted_n(pole, beta), "computed": complex(out["value"] - out["mean"]),
                     "value": complex(out["value"]), "mean": complex(out["mean"])})
    return rows


def draw_lplane(ax, beta: float = 0.3, poles=(), computed=None) -> None:
    """The plane of L = log z: the strip, the lips, the two one-sided paths and the quarter strips R1, R2."""
    from matplotlib.patches import FancyArrowPatch, Rectangle

    c = -math.log(1 - beta)
    xmin, xmax, pi = -4.0, 4.0, math.pi
    ax.add_patch(Rectangle((xmin, -pi), xmax - xmin, 2 * pi, color="#ececec", zorder=0))
    ax.add_patch(Rectangle((c, -pi), xmax - c, pi, color=PALETTE["blue"], alpha=0.16, zorder=1))
    ax.add_patch(Rectangle((xmin, 0), c - xmin, pi, color=PALETTE["orange"], alpha=0.18, zorder=1))
    for y, text in ((pi, "upper lip: z = -1 approached from above"), (-pi, "lower lip: z = -1 approached from below")):
        ax.axhline(y, color="#555555", lw=1.0, ls="--", zorder=2)
        ax.text(xmin + 0.1, y + (0.15 if y > 0 else -0.45), text, fontsize=8, color="#444444")
    ax.plot([c, c], [-pi, pi], color=PALETTE["dark"], lw=2.6, zorder=3)
    ax.text(c + 0.08, 0.35, "the path between the lips\n(the unit circle)", fontsize=8)

    def arrow(p, q, colour):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=11, color=colour, lw=1.6, zorder=4))

    arrow((c, -pi + 0.05), (xmax - 0.2, -pi + 0.05), PALETTE["blue"])
    arrow((xmax - 0.2, 0.05), (c + 0.05, 0.05), PALETTE["blue"])
    arrow((c, pi - 0.05), (xmin + 0.2, pi - 0.05), PALETTE["orange"])
    arrow((xmin + 0.2, -0.05), (c - 0.05, -0.05), PALETTE["orange"])
    ax.text(xmax - 1.6, -pi + 0.35, "path of k+", color=PALETTE["blue"], fontsize=8)
    ax.text(xmin + 0.2, pi - 0.7, "path of k-", color=PALETTE["orange"], fontsize=8)
    ax.text(xmax - 0.15, -pi + 0.55, "R1: +residue", ha="right", fontsize=9, color=PALETTE["blue"])
    ax.text(xmin + 0.15, pi - 1.25, "R2: -residue", ha="left", fontsize=9, color=PALETTE["orange"])
    found = {complex(r["pole"]): r for r in (computed or [])}
    for pole in poles:
        n = predicted_n(pole, beta)
        inside = abs(pole.imag) < pi
        colour = {1: PALETTE["blue"], -1: PALETTE["orange"], 0: "#666666"}[n]
        ax.scatter([pole.real], [pole.imag], s=55, zorder=5, facecolors=colour if inside else "none",
                   edgecolors=colour, linewidths=1.5)
        note = f"n = {n:+d}" if n else "n = 0"
        if pole in found:
            note += f"\ncomputed {found[pole]['computed'].real:+.4f}"
        ax.annotate(note, (pole.real, pole.imag), xytext=(6, 4), textcoords="offset points", fontsize=7.5)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-6.5, 6.5)
    ax.set_xlabel("Re L")
    ax.set_ylabel("Im L")
    ax.set_title(f"The quarter-strip rule at beta = {beta:g}: poles in R1 add their residue, poles in R2 subtract it,\n"
                 "and poles on other sheets (hollow) do not enter", fontsize=9, loc="left")


def _figure(width: int, height: int, dpi: int):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(width / dpi, height / dpi), dpi=dpi)
    FigureCanvasAgg(fig)
    return fig


def render(scene: Scene | None, outpath, width: int = 1600, height: int = 1200, dpi: int = 160, labels: bool = True,
           azimuth: float | None = None, elevation: float | None = None, zoom: float = 1.0, transparent: bool = False,
           title: bool = True, caption: bool = True, lplane: dict | None = None) -> Path:
    """Render a scene (or the two-dimensional L-plane figure) to an image file (PNG, SVG or PDF by suffix)."""
    outpath = Path(outpath)
    fig = _figure(width, height, dpi)
    if lplane is not None:
        ax = fig.add_subplot(111)
        poles = parse_poles(lplane.get("poles", ()))
        computed = compute_rule(poles, lplane["beta"], lplane.get("psi", 0.05)) if lplane.get("compute") else None
        draw_lplane(ax, lplane["beta"], poles, computed)
        fig.tight_layout()
    else:
        from matplotlib.patches import Patch

        ax = fig.add_subplot(111, projection="3d")
        draw_scene(ax, scene, labels=labels, azimuth=azimuth, elevation=elevation, zoom=zoom, legend=False)
        if title:
            fig.suptitle(scene.title, fontsize=12, x=0.02, ha="left")
        bottom = 0.02
        if caption:
            chars = max(40, int(width / dpi * 72 / (7 * 0.6)) - 6)
            lines = textwrap.wrap(scene.caption, chars)
            fig.text(0.02, 0.015, "\n".join(lines), fontsize=7, color="#333333", va="bottom")
            bottom = 0.03 + len(lines) * 7 * 1.35 / 72 / (height / dpi)
        if scene.legend:
            fig.legend(handles=[Patch(color=c, label=l) for l, c in scene.legend], loc="upper right", fontsize=8,
                       frameon=False)
        fig.subplots_adjust(left=0, right=1, top=0.95, bottom=min(bottom, 0.4))
    fig.savefig(outpath, dpi=dpi, transparent=transparent)
    return outpath
