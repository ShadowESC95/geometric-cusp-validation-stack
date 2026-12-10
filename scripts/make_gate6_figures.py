"""Figures for the Gate 6 documents, written to docs/figures.

    PYTHONPATH=src python scripts/make_gate6_figures.py            # all six, about five minutes
    PYTHONPATH=src python scripts/make_gate6_figures.py uniformity # one of them
    PYTHONPATH=src python scripts/make_gate6_figures.py --html     # also interactive versions (Plotly), written
                                                                   # to docs/figures/interactive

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


HTML = False                       # set by --html: also write an interactive version of each figure


def save_html(fig, name):
    """Write a Plotly figure as HTML next to the PNGs. plotly.js comes from its CDN (the files stay small), so the
    pages need a network connection to draw."""
    out = OUT / "interactive"
    out.mkdir(parents=True, exist_ok=True)
    fig.write_html(out / f"{name}.html", include_plotlyjs="cdn", full_html=True,
                   config={"displaylogo": False, "responsive": True,
                           "toImageButtonOptions": {"format": "png", "scale": 2, "filename": name}})
    print("wrote", (out / f"{name}.html").relative_to(ROOT))


def _plotly(fig, title, height, hover="closest"):
    """The house style of the PNGs, in Plotly: recessive axes and grid, text in the text inks, values on hover."""
    fig.update_layout(template="none", height=height, hovermode=hover, paper_bgcolor="white", plot_bgcolor="white",
                      title={"text": title, "x": 0.01, "xanchor": "left", "font": {"size": 15, "color": INK}},
                      font={"family": "system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif", "size": 12,
                            "color": INK},
                      margin={"l": 80, "r": 40, "t": 80, "b": 64},
                      hoverlabel={"bgcolor": "white", "bordercolor": "#c8c8c8", "font": {"color": INK, "size": 12}},
                      legend={"bgcolor": "rgba(255,255,255,0.8)", "font": {"color": INK}})
    axis = dict(showgrid=True, gridcolor=GRID, linecolor="#c8c8c8", showline=True, zeroline=False, ticks="outside",
                automargin=True,
                tickcolor="#c8c8c8", tickfont={"color": MUTED, "size": 11}, title_font={"color": MUTED, "size": 12})
    fig.update_xaxes(**axis)
    fig.update_yaxes(**axis)
    return fig


def _marker(colour, symbol="circle", size=9, open_=False):
    return {"symbol": symbol + ("-open" if open_ else ""), "size": size, "color": colour,
            "line": {"color": colour if open_ else "white", "width": 1.6 if open_ else 1.2}}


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
    if HTML:
        _html_direct_integral(runs, span)


def _html_direct_integral(runs, span):
    import plotly.graph_objects as go

    x, err, ylab, info = [], [], [], []
    for run in runs:
        value, exact = complex(*run["value"]), complex(*run["exact"])
        x.append(100 * (value / exact - 1).real)
        err.append(100 * run["error"] / abs(exact))
        square = "second square" if run["angle"] != 1.1 else "first square"
        count = f"{run['lines']:,}".replace(",", " ")
        ylab.append(f"{run['weight']},  η = {run['eta']}<br>{square},  {count} lines")
        info.append([err[-1], f"{value.real:.6g} {value.imag:+.6g} i", f"{exact.real:.6g} {exact.imag:+.6g} i"])
    fig = go.Figure(go.Scatter(
        x=x, y=ylab, mode="markers", marker=_marker(BLUE, size=11), customdata=info, showlegend=False,
        error_x={"type": "data", "array": err, "color": BLUE, "thickness": 2, "width": 0},
        hovertemplate="<b>%{x:+.2f} %</b> ± %{customdata[0]:.2f} %<br>direct integral %{customdata[1]}"
                      "<br>proved value %{customdata[2]}<extra></extra>"))
    for xx, e, y in zip(x, err, ylab):
        fig.add_annotation(x=1.0, xref="paper", y=y, text=f"{xx:+.2f} ± {e:.2f} %".replace("-", "−"), showarrow=False,
                           xanchor="left", xshift=8, font={"size": 12, "color": INK})
    fig.add_vline(x=0, line={"color": MUTED, "width": 1})
    _plotly(fig, "The integral over the contour itself against the Mellin–Barnes value", 110 + 78 * len(runs))
    fig.update_yaxes(autorange="reversed", showgrid=False, ticks="", tickfont={"color": INK})
    fig.update_xaxes(range=[-1.15 * span, 1.15 * span], ticksuffix=" %",
                     title="direct integral relative to the proved value (bar = one standard error)")
    fig.update_layout(margin={"r": 140})
    save_html(fig, "direct_integral")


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
    if HTML:
        _html_collinear_law([(double, radii, BLUE, "circle", "float64", 0.585),
                             (extended, radii, ORANGE, "square", "80-bit", 0.515),
                             (exact, deep, AQUA, "triangle-up", "40 digits (contour_mp)", None)], top)


def _html_collinear_law(series, top):
    import plotly.graph_objects as go

    fig = go.Figure()
    for values, x, colour, symbol, name, row in series:
        values, x = np.asarray(values, float), np.asarray(x, float)
        inside = (values > 0.62) & (values < top)
        fig.add_trace(go.Scatter(x=x[inside], y=values[inside], mode="lines+markers", name=name, legendgroup=name,
                                 line={"color": colour, "width": 2}, marker=_marker(colour, symbol),
                                 hovertemplate="%{y:.6f}<extra>" + name + "</extra>"))
        if row is not None and np.any(~inside):
            fig.add_trace(go.Scatter(x=x[~inside], y=np.full(int(np.sum(~inside)), row), mode="markers", name=name,
                                     legendgroup=name, showlegend=False, marker=_marker(colour, symbol, open_=True),
                                     customdata=values[~inside],
                                     hovertemplate="%{customdata:.4g} (off the scale)<extra>" + name + "</extra>"))
    fig.add_hline(y=1, line={"color": MUTED, "width": 1})
    fig.add_annotation(x=np.log10(3e-5), y=0.93, ax=np.log10(6e-5), ay=0.72, axref="x", ayref="y", showarrow=True,
                       arrowhead=0, arrowcolor=MUTED, arrowwidth=0.8, text="float64 loses the poles<br>below 10⁻⁴",
                       font={"color": INK}, xanchor="left")
    fig.add_annotation(x=np.log10(1e-6), y=1.0, ax=np.log10(3e-8), ay=1.27, axref="x", ayref="y", showarrow=True,
                       arrowhead=0, arrowcolor=MUTED, arrowwidth=0.8, text="80-bit holds to 10⁻⁶", font={"color": INK})
    fig.add_annotation(x=np.log10(6e-10), y=0.66, text="open markers: wrong by more than 40 per cent (off the scale; "
                       "the value is on hover)", showarrow=False, xanchor="left", font={"size": 11, "color": MUTED})
    _plotly(fig, "Next to an edge the time integral is the collinear pole −iπ / (L ρ⊥² X₃X₄)", 520, hover="x unified")
    fig.update_xaxes(type="log", range=[np.log10(2e-10), np.log10(6e-2)], title="distance ρ⊥ from the edge",
                     exponentformat="power")
    fig.update_yaxes(range=[0.46, 1.54], title="time integral ÷ [ −iπ / (L ρ⊥² X₃X₄) ]")
    fig.update_layout(legend={"x": 0.99, "xanchor": "right", "y": 0.99})
    save_html(fig, "collinear_law")


# --------------------------------------------------------------------------------------------
def uniformity():
    from geocusp import solver

    decades = list(range(-12, 13))
    cases = ((0.15, "p = 0.15"), (-0.1 + 1.5j, "p = −0.1 + 1.5 i"))
    regions = (("--", BLUE, "o", 4.5, "both diagonals spacelike"), ("+-", ORANGE, "s", 7.5, "s timelike"),
               ("-+", AQUA, "^", 4.0, "t timelike (coincides with s timelike)"))
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.7), sharey=True, constrained_layout=True)
    table = {}
    for ax, (p, title) in zip(axes, cases):
        style(ax)
        for region, colour, marker, size, name in regions:
            out = solver.uniformity(p, 0.01, region, decades)
            ratio = [row["ratio"] for row in out["rows"]]
            table[title, name] = ratio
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
    if HTML:
        _html_uniformity(decades, cases, regions, table)


def _html_uniformity(decades, cases, regions, table):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=0.05,
                        subplot_titles=[title for _, title in cases])
    symbols = {"o": "circle", "s": "square", "^": "triangle-up"}
    for col, (_, title) in enumerate(cases, start=1):
        for region, colour, marker, size, name in regions:
            fig.add_trace(go.Scatter(x=decades, y=table[title, name], mode="lines+markers", name=name,
                                     legendgroup=name, showlegend=col == 2, line={"color": colour, "width": 2},
                                     marker=_marker(colour, symbols[marker], size=max(8, 1.6 * size)),
                                     hovertemplate="%{y:.4f}<extra>" + name + "</extra>"), row=1, col=col)
    fig.add_annotation(x=1.6, y=6.3, xref="x", yref="y", text="timelike: 6.5 at |s/t| = 1", showarrow=False,
                       xanchor="left", font={"color": INK})
    fig.add_annotation(x=-5.6, y=0.45, xref="x", yref="y", text="spacelike", showarrow=False, xanchor="left",
                       font={"color": INK})
    _plotly(fig, "The double pole is uniform in the square: the ratio stays bounded over 24 decades (η = 0.01)", 480,
            hover="x unified")
    fig.update_xaxes(title="log₁₀ |s/t|", tickvals=list(range(-12, 13, 4)))
    fig.update_yaxes(range=[0, 7.4])
    fig.update_yaxes(title="|N<sub>η</sub> − N<sub>0</sub>| / [ η (1 + |log|s/t||) e<sup>π|Im p|</sup> ]", row=1,
                     col=1)
    fig.update_layout(legend={"x": 0.99, "xanchor": "right", "y": 0.98})
    for a in fig.layout.annotations[:2]:
        a.update(font={"size": 13, "color": INK}, x=a.x - 0.2, xanchor="left")
    save_html(fig, "uniformity")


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
    panels = []
    for ax, half, title in ((axes[0], 22.0, "the whole contour"), (axes[1], 2.2, "around the square")):
        t = np.linspace(R.centre[0] - half, R.centre[0] + half, 700)
        z = np.linspace(R.centre[2] - half, R.centre[2] + half, 700)
        T, Z, P = _slice(R, t, z)
        V, sigma = R.field(P)
        size = np.sqrt(np.sum(V * V, axis=1) + (sigma * P[:, 3]) ** 2).reshape(T.shape)
        shown = np.ma.masked_less(np.log10(np.maximum(size, 1e-300)), -12)
        image = ax.pcolormesh(Z, T, shown, cmap=BLUES, vmin=-9, vmax=-1, shading="auto", rasterized=True)
        panels.append((title, t, z, np.where(np.ma.getmaskarray(shown), np.nan, np.ma.getdata(shown))))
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
    if HTML:
        _html_contour_field(C, R, panels)


BLUE_STOPS = ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]


def _cone_traces(reduced, t, z, x=0.0, rho=1e-3):
    """The light cones on the slice, drawn exactly: (t - t_i)^2 = (z - z_i)^2 + (x - x_i)^2 + rho^2 is a hyperbola
    with two branches (the same curves as the zero contours in the PNG, without storing a grid)."""
    import plotly.graph_objects as go

    zz = np.linspace(z[0], z[-1], 600)
    out = []
    for xi in reduced.x:
        c = (x - xi[1]) ** 2 + rho ** 2
        for sign in (1, -1):
            tt = xi[0] + sign * np.sqrt((zz - xi[2]) ** 2 + c)
            tt = np.where((tt >= t[0]) & (tt <= t[-1]), tt, np.nan)
            out.append(go.Scatter(x=zz, y=tt, mode="lines", line={"color": INK, "width": 0.9}, hoverinfo="skip",
                                  showlegend=False, connectgaps=False))
    return out


def _html_contour_field(C, R, panels, step=3):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(rows=1, cols=2, horizontal_spacing=0.08, subplot_titles=[p[0] for p in panels])
    scale = [[k / (len(BLUE_STOPS) - 1), c] for k, c in enumerate(BLUE_STOPS)]
    for col, (title, t, z, shown) in enumerate(panels, start=1):
        t, z, shown = t[::step], z[::step], shown[::step, ::step].astype(np.float32)
        fig.add_trace(go.Heatmap(x=z, y=t, z=shown, colorscale=scale, zmin=-9, zmax=-1, showscale=col == 2,
                                 colorbar={"title": {"text": "log₁₀ |displacement|", "side": "right"}, "len": 0.9,
                                           "outlinewidth": 0, "tickfont": {"color": MUTED}},
                                 hovertemplate="z %{x:.4f}, t %{y:.4f}<br><b>log₁₀ |displacement| %{z:.2f}</b>"
                                               "<extra></extra>"), row=1, col=col)
        for trace in _cone_traces(R, t, z):
            fig.add_trace(trace, row=1, col=col)
    offset = R.centre[1] ** 2
    for radius, text in ((C.radius, "R"), (2 * C.radius, "2R")):
        r = float(np.sqrt(radius ** 2 - offset))
        fig.add_shape(type="circle", x0=R.centre[2] - r, x1=R.centre[2] + r, y0=R.centre[0] - r, y1=R.centre[0] + r,
                      line={"color": "white", "width": 1}, row=1, col=1)
        fig.add_annotation(x=R.centre[2] + 0.72 * r, y=R.centre[0] - 0.72 * r, text=text, showarrow=False,
                           font={"color": "white"}, xanchor="left", yanchor="top", row=1, col=1)
    fig.add_annotation(x=0.5, y=21.6, text="far field, κ′ = 2·10⁻³", showarrow=False, font={"color": "white"},
                       yanchor="top", row=1, col=1)
    fig.add_annotation(x=19.4, y=0.5, text="V = 0", showarrow=False, font={"color": INK}, row=1, col=1)
    fig.add_trace(go.Scatter(x=[R.x[0][2], R.x[1][2]], y=[R.x[0][0], R.x[1][0]], mode="lines", name="edge x₁x₂",
                             line={"color": ORANGE, "width": 2.5}, hoverinfo="name", showlegend=False), row=1, col=2)
    fig.add_annotation(x=0.55, y=0.45, text="edge x₁x₂", showarrow=False, xanchor="left", yanchor="top",
                       font={"color": INK}, row=1, col=2)
    _plotly(fig, "The displacement on the slice x = 0 (thin lines: the four light cones)", 560)
    for col in (1, 2):
        t, z = panels[col - 1][1], panels[col - 1][2]
        fig.update_xaxes(title="z", showgrid=False, range=[z[0], z[-1]], constrain="domain", row=1, col=col)
        fig.update_yaxes(title="t", showgrid=False, range=[t[0], t[-1]], constrain="domain",
                         scaleanchor="x" if col == 1 else "x2", row=1, col=col)
    save_html(fig, "contour_field")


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
    if HTML:
        _html_phase_map(R, t, z, phase)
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


def _html_phase_map(R, t, z, phase, step=3):
    import plotly.graph_objects as go

    colours = ["#1b64be", "#9dc8f7", "#efefef", "#f4a9a9", "#c9302f"]
    scale = []
    for k, c in enumerate(colours):                       # five bins, as BoundaryNorm in the PNG
        scale += [[k / 5, c], [(k + 1) / 5, c]]
    t, z, ph = t[::step], z[::step], phase[::step, ::step].astype(np.float32)
    fig = go.Figure(go.Heatmap(x=z, y=t, z=ph, colorscale=scale, zmin=-2.5, zmax=2.5,
                               colorbar={"title": {"text": "arg z on<br>the contour", "side": "top"},
                                         "tickvals": [-2, -1, 0, 1, 2], "ticktext": ["−2π", "−π", "0", "π", "2π"],
                                         "outlinewidth": 0, "len": 0.85},
                               hovertemplate="z %{x:.4f}, t %{y:.4f}<br><b>arg z = %{z:.3f} π</b><extra></extra>"))
    for trace in _cone_traces(R, t, z):
        fig.add_trace(trace)
    fig.add_trace(go.Scatter(x=[R.x[0][2], R.x[1][2]], y=[R.x[0][0], R.x[1][0]], mode="lines", name="edge x₁x₂",
                             line={"color": INK, "width": 2.5}, hoverinfo="name", showlegend=False))
    _plotly(fig, "The phase of z on the slice x = 0: it reaches ±2π", 640)
    fig.update_xaxes(title="z", showgrid=False, range=[z[0], z[-1]], constrain="domain")
    fig.update_yaxes(title="t", showgrid=False, range=[t[0], t[-1]], constrain="domain", scaleanchor="x")
    save_html(fig, "phase_map")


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
    left = []
    for T, colour, marker in ((0.25, BLUE, "o"), (1.7, ORANGE, "s"), (10.0, AQUA, "D")):
        values = []
        for eta in etas:
            A = cl.edge_piece_one_dim(mp.mpf(p), mp.mpf(eta), mp.mpf(T) / (mp.mpf(T) + 1), dps=20)
            kappa = -mp.pi ** (1 + eta) / mp.gamma(1 + eta)
            J = A / (kappa * (-2j * mp.sin(mp.pi * p)))
            values.append(float(mp.re(eta * (J - j2 / eta ** 2))))
        ax.plot(etas, values, color=colour, linewidth=2, marker=marker, markersize=6, markeredgecolor="white",
                markeredgewidth=1.2, label=f"T = t/s = {T:g}")
        left.append((T, colour, marker, values))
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
    if HTML:
        _html_single_pole(p, etas, exact, left, rows)


def _html_single_pole(p, etas, exact, left, rows):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(rows=1, cols=2, column_widths=[0.5, 0.5], horizontal_spacing=0.24,
                        subplot_titles=["The single pole of an edge piece does not depend on the square",
                                        "j₁ as a sum over the faces of the keyhole chain"])
    symbols = {"o": "circle", "s": "square", "D": "diamond"}
    for T, colour, marker, values in left:
        name = f"T = t/s = {T:g}"
        fig.add_trace(go.Scatter(x=etas, y=values, mode="lines+markers", name=name, line={"color": colour, "width": 2},
                                 marker=_marker(colour, symbols[marker]),
                                 hovertemplate="η = %{x:.4g}: <b>%{y:.6f}</b><extra>" + name + "</extra>"),
                      row=1, col=1)
    fig.add_hline(y=exact, line={"color": MUTED, "width": 1, "dash": "dash"}, row=1, col=1)
    fig.add_annotation(x=np.log10(0.19), y=exact + 0.06, text="j₁ = 2(ψ(1) − ψ(1 − p)) / |p|", showarrow=False,
                       xanchor="left", yanchor="bottom", font={"color": INK}, row=1, col=1)
    labels = [r[0] for r in rows]
    values = [r[1] for r in rows]
    fig.add_trace(go.Bar(x=values, y=labels, orientation="h", showlegend=False,
                         marker={"color": [INK if l.startswith("sum") else BLUE for l in labels],
                                 "line": {"color": "white", "width": 2}, "cornerradius": 4},
                         text=["0" if abs(v) < 5e-5 else f"{v:+.4f}" for v in values], textposition="outside",
                         textfont={"color": INK}, cliponaxis=False,
                         hovertemplate="%{y}: <b>%{x:+.6f}</b><extra></extra>"), row=1, col=2)
    fig.add_vline(x=0, line={"color": MUTED, "width": 1}, row=1, col=2)
    fig.add_vline(x=exact, line={"color": MUTED, "width": 1, "dash": "dash"}, row=1, col=2)
    fig.add_annotation(x=exact, y=labels[1], text="exact j₁", showarrow=False, xanchor="left", xshift=4,
                       font={"color": MUTED}, row=1, col=2)
    _plotly(fig, f"Edge piece of zᵖ:  J = j₂/η² + j₁/η + O(1),  j₂ = 2/|p|   (p = {p:g})", 520)
    fig.update_xaxes(type="log", range=[np.log10(0.26), np.log10(0.0016)], title="η", exponentformat="power",
                     row=1, col=1)
    fig.update_yaxes(title="η (J − j₂/η²)", row=1, col=1)
    fig.update_xaxes(range=[-3.4, 2.6], title=f"contribution to j₁  (p = {p:g}, T = 1.7)", row=1, col=2)
    fig.update_yaxes(autorange="reversed", showgrid=False, ticks="", tickfont={"color": INK}, row=1, col=2)
    fig.update_layout(legend={"x": 0.42, "xanchor": "right", "y": 0.05, "yanchor": "bottom"})
    for a in fig.layout.annotations[:2]:
        a.update(font={"size": 13, "color": INK})
    save_html(fig, "single_pole")


FIGURES = {"direct_integral": direct_integral, "collinear_law": collinear_law, "uniformity": uniformity,
           "contour_field": contour_field, "phase_map": phase_map, "single_pole": single_pole}

if __name__ == "__main__":
    args = sys.argv[1:]
    if "--html" in args:
        HTML = True
        args = [a for a in args if a != "--html"]
    names = args or list(FIGURES)
    unknown = [n for n in names if n not in FIGURES]
    if unknown:
        sys.exit("unknown figure: " + ", ".join(unknown) + "; choose from " + ", ".join(FIGURES))
    for name in names:
        FIGURES[name]()
