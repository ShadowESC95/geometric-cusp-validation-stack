"""Interactive HTML figures with Plotly: every scene in 3D (rotate, zoom, hover), and the L-plane figure in 2D.

The same Scene objects as the other backends: meshes become Mesh3d (polygons fanned into triangles), polylines
Scatter3d lines (dashed where the scene says so), markers Scatter3d points with their labels on hover. Groups become
legend entries that can be switched on and off. The files are self-contained (plotly.js embedded, so they open
without a network connection) unless `include_js="cdn"` is asked for, which makes them about 3.5 MB smaller.
"""
from __future__ import annotations

import importlib.util
import math
import textwrap
from pathlib import Path

from .scene import PALETTE, Scene


def available() -> bool:
    return importlib.util.find_spec("plotly") is not None


def _rgb(color, alpha: float | None = None) -> str:
    r, g, b = (int(round(255 * float(c))) for c in color[:3])
    return f"rgba({r},{g},{b},{alpha})" if alpha is not None else f"rgb({r},{g},{b})"


def _triangles(faces):
    out = []
    for f in faces:
        f = list(f)
        for k in range(1, len(f) - 1):
            out.append((f[0], f[k], f[k + 1]))
    return out


def _eye(azimuth: float, elevation: float, zoom: float = 1.0) -> dict:
    a, e, d = math.radians(azimuth), math.radians(elevation), 2.0 / max(zoom, 1e-6)
    return {"x": d * math.cos(e) * math.cos(a), "y": d * math.cos(e) * math.sin(a), "z": d * math.sin(e)}


def scene_figure(scene: Scene, labels: bool = True, title: bool = True, caption: bool = True,
                 azimuth: float | None = None, elevation: float | None = None, zoom: float = 1.0):
    """A plotly Figure of a 3D scene."""
    import plotly.graph_objects as go

    traces, seen = [], set()

    def legend(group, name):
        key = group or name
        show = key not in seen
        seen.add(key)
        return {"legendgroup": key, "name": key, "showlegend": show}

    for m in scene.meshes:
        tris = _triangles(m.faces)
        if not tris:
            continue
        xs, ys, zs = zip(*[tuple(v) for v in m.vertices])
        i, j, k = zip(*tris)
        kw = dict(x=xs, y=ys, z=zs, i=i, j=j, k=k, opacity=float(m.opacity), flatshading=not m.smooth,
                  hovertext=m.name, hoverinfo="text", **legend(m.group, m.name))
        if m.vertex_colors:
            kw["vertexcolor"] = [_rgb(c) for c in m.vertex_colors]
        else:
            kw["color"] = _rgb(m.color)
        traces.append(go.Mesh3d(**kw))
    for line in scene.lines:
        pts = [tuple(p) for p in line.points]
        if line.closed and pts:
            pts = pts + [pts[0]]
        if len(pts) < 2:
            continue
        xs, ys, zs = zip(*pts)
        traces.append(go.Scatter3d(x=xs, y=ys, z=zs, mode="lines", hovertext=line.name, hoverinfo="text",
                                   line={"color": _rgb(line.color), "width": max(1.0, 2.2 * float(line.width)),
                                         "dash": "dash" if line.dashed else "solid"},
                                   **legend(line.group, line.name)))
    for mk in scene.markers:
        x, y, z = (float(c) for c in mk.position)
        text = mk.label or mk.name
        traces.append(go.Scatter3d(x=[x], y=[y], z=[z], mode="markers+text" if (labels and mk.label) else "markers",
                                   text=[mk.label or ""], textposition="top center", hovertext=[text],
                                   hoverinfo="text", marker={"size": 5, "color": _rgb(mk.color)},
                                   **legend(mk.group, mk.name)))
    fig = go.Figure(traces)
    az = scene.view.get("azimuth", 35.0) if azimuth is None else azimuth
    el = scene.view.get("elevation", 22.0) if elevation is None else elevation
    axis = {"visible": False, "showbackground": False}
    fig.update_layout(scene={"aspectmode": "data", "xaxis": axis, "yaxis": axis, "zaxis": axis,
                             "camera": {"eye": _eye(az, el, zoom)}},
                      margin={"l": 0, "r": 0, "t": 60 if title else 10, "b": 80 if caption else 10},
                      legend={"itemsizing": "constant", "font": {"size": 11}}, paper_bgcolor="white")
    if title:
        fig.update_layout(title={"text": scene.title, "x": 0.01, "xanchor": "left"})
    if caption and scene.caption:
        lines = textwrap.wrap(scene.caption, 150)
        fig.update_layout(margin={"b": 20 + 17 * len(lines)})
        fig.add_annotation(text="<br>".join(lines), xref="paper", yref="paper", x=0.0, y=0.0, xanchor="left",
                           yanchor="top", showarrow=False, align="left", font={"size": 11, "color": "#333333"})
    return fig


def lplane_figure(beta: float = 0.3, poles=(), computed=None):
    """The plane of L = log z, as in mpl.draw_lplane: the strip, the lips, the two one-sided paths, the quarter
    strips R1 and R2, and the poles with the residue rule (n predicted; the computed coefficient on hover)."""
    import plotly.graph_objects as go

    from .mpl import predicted_n

    pi, c = math.pi, -math.log(1 - beta)
    xmin, xmax = -4.0, 4.0
    fig = go.Figure()
    shapes = [
        dict(type="rect", x0=xmin, x1=xmax, y0=-pi, y1=pi, fillcolor="#ececec", line_width=0, layer="below"),
        dict(type="rect", x0=c, x1=xmax, y0=-pi, y1=0, fillcolor=_rgb(PALETTE["blue"], 0.16), line_width=0,
             layer="below"),
        dict(type="rect", x0=xmin, x1=c, y0=0, y1=pi, fillcolor=_rgb(PALETTE["orange"], 0.18), line_width=0,
             layer="below"),
        dict(type="line", x0=xmin, x1=xmax, y0=pi, y1=pi, line={"color": "#555555", "dash": "dash", "width": 1}),
        dict(type="line", x0=xmin, x1=xmax, y0=-pi, y1=-pi, line={"color": "#555555", "dash": "dash", "width": 1}),
        dict(type="line", x0=c, x1=c, y0=-pi, y1=pi, line={"color": _rgb(PALETTE["dark"]), "width": 3}),
    ]
    fig.update_layout(shapes=shapes)
    notes = [((xmin + 0.1, pi + 0.25), "upper lip: z = -1 approached from above", "#444444"),
             ((xmin + 0.1, -pi - 0.35), "lower lip: z = -1 approached from below", "#444444"),
             ((c + 0.08, 0.5), "the path between the lips (the unit circle)", "#222222"),
             ((xmax - 0.15, -pi + 0.6), "R1: +residue", _rgb(PALETTE["blue"])),
             ((xmin + 0.15, pi - 0.6), "R2: -residue", _rgb(PALETTE["orange"]))]
    for (x, y), text, colour in notes:
        fig.add_annotation(x=x, y=y, text=text, showarrow=False, xanchor="right" if text.startswith("R1") else "left",
                           font={"size": 11, "color": colour})
    for (x0, y0), (x1, y1), colour, label in (((c, -pi + 0.05), (xmax - 0.2, -pi + 0.05), PALETTE["blue"], "k+"),
                                              ((xmax - 0.2, 0.05), (c + 0.05, 0.05), PALETTE["blue"], ""),
                                              ((c, pi - 0.05), (xmin + 0.2, pi - 0.05), PALETTE["orange"], "k-"),
                                              ((xmin + 0.2, -0.05), (c - 0.05, -0.05), PALETTE["orange"], "")):
        fig.add_annotation(x=x1, y=y1, ax=x0, ay=y0, xref="x", yref="y", axref="x", ayref="y", showarrow=True,
                           arrowhead=2, arrowsize=1.2, arrowwidth=1.6, arrowcolor=_rgb(colour), text="")
    found = {complex(r["pole"]): r for r in (computed or [])}
    for pole in poles:
        pole = complex(pole)
        n = predicted_n(pole, beta)
        inside = abs(pole.imag) < pi
        colour = {1: _rgb(PALETTE["blue"]), -1: _rgb(PALETTE["orange"]), 0: "#666666"}[n]
        hover = f"pole {pole.real:+.3f}{pole.imag:+.3f}i<br>predicted n = {n:+d}" if n else \
            f"pole {pole.real:+.3f}{pole.imag:+.3f}i<br>predicted n = 0"
        if pole in found:
            hover += f"<br>computed {found[pole]['computed'].real:+.6f}"
        if not inside:
            hover += "<br>(another sheet: does not enter)"
        fig.add_trace(go.Scatter(x=[pole.real], y=[pole.imag], mode="markers+text", text=[f"n = {n:+d}" if n else "n = 0"],
                                 textposition="top right", hovertext=[hover], hoverinfo="text", showlegend=False,
                                 marker={"size": 11, "color": colour if inside else "rgba(0,0,0,0)",
                                         "line": {"color": colour, "width": 2}}))
    fig.update_layout(title={"text": f"The quarter-strip rule at beta = {beta:g}: poles in R1 add their residue, "
                                     "poles in R2 subtract it, poles on other sheets (hollow) do not enter",
                             "x": 0.01, "xanchor": "left", "font": {"size": 13}},
                      template="none", plot_bgcolor="white", paper_bgcolor="white",
                      font={"family": "system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif", "color": "#191919"},
                      hoverlabel={"bgcolor": "white", "bordercolor": "#c8c8c8"},
                      margin={"l": 70, "r": 30, "t": 80, "b": 60})
    axis = dict(zeroline=False, showgrid=False, showline=True, linecolor="#c8c8c8", ticks="outside",
                tickcolor="#c8c8c8", automargin=True, tickfont={"color": "#666666"}, title_font={"color": "#666666"})
    fig.update_xaxes(title="Re L", range=[xmin, xmax], **axis)
    fig.update_yaxes(title="Im L", range=[-6.5, 6.5], **axis)
    return fig


def render(scene: Scene | None, outdir, width: int = 1400, height: int = 1000, labels: bool = True,
           azimuth: float | None = None, elevation: float | None = None, zoom: float = 1.0, title: bool = True,
           caption: bool = True, lplane: dict | None = None, include_js="embed") -> dict:
    """Write the interactive figure to an HTML file. Returns ok, image (None: there is no raster), files, message.
    The page fills the browser window; width and height set the size of the PNG that its camera button saves."""
    if not available():
        return {"ok": False, "image": None, "files": [], "log": "", "message": "the plotly package is not installed"}
    outdir = Path(outdir)
    if lplane is not None:
        from .mpl import compute_rule, parse_poles

        poles = parse_poles(lplane.get("poles", ()))
        computed = compute_rule(poles, lplane["beta"], lplane.get("psi", 0.05)) if lplane.get("compute") else None
        fig = lplane_figure(lplane["beta"], poles, computed)
        path = outdir / "lplane-plotly.html"
    else:
        fig = scene_figure(scene, labels=labels, title=title, caption=caption, azimuth=azimuth, elevation=elevation,
                           zoom=zoom)
        path = outdir / f"{scene.key}-plotly.html"
    fig.write_html(str(path), include_plotlyjs=True if include_js == "embed" else "cdn", full_html=True,
                   default_width="100%", default_height="100vh",
                   config={"displaylogo": False, "responsive": True,
                           "toImageButtonOptions": {"format": "png", "width": width, "height": height,
                                                    "filename": path.stem}})
    return {"ok": True, "image": None, "files": [str(path)], "log": "",
            "message": f"interactive figure: {path.name} (open in a browser)"}
