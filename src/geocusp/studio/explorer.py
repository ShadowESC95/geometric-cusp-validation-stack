"""The n-dimensional explorer: a function on R^n seen along a line (1D), on a plane (2D), on three planes through a
point (3D), and objects of R^4 rotated and projected (4D). Zero sets (light cones, the cap z = -1) are drawn as level
curves; roots along the line and Newton solutions of chosen equations are computed on demand."""
from __future__ import annotations

import math
import tkinter as tk
from pathlib import Path
from tkinter import ttk

import numpy as np

from ..render import tools
from ..render.api import default_output_dir
from ..render.scenes import parse_param
from . import fields as F
from .pages import Page, open_path
from .widgets import buttons, check, choice, entry, heading, slider

ZERO_COLOURS = ["#0072b2", "#e69f00", "#009e73", "#cc79a7", "#d55e00", "#56b4e9", "#222222", "#f0e442"]
CMAPS = ("viridis", "magma", "coolwarm", "twilight", "cividis")


class ExplorerPage(Page):
    title = "n-dimensional explorer: lines, slices and rotations"
    intro = ("Pick a space and a function on it, then look at it along a line (1D), on a plane (2D), on three planes "
             "through a point (3D), or rotate objects of R^4 (4D). The light cones and the cap z = -1 are drawn as zero "
             "sets. Click in a 2D slice to move the point. 'Roots' solves along the line; 'Newton' solves chosen "
             "equations for chosen coordinates from the current point.")
    controls_width = 390

    def build(self):
        L = self.left
        heading(L, 0, "Space and function")
        self.field_key = choice(L, 1, "space", [t for t, _, _ in F.FIELDS.values()], F.FIELDS["position"][0],
                                self.field_changed)
        self.form = ttk.Frame(L)
        self.form.grid(row=2, column=0, columnspan=3, sticky="ew")
        self.form.columnconfigure(1, weight=1)
        buttons(L, 3, [("Apply", self.field_changed)])
        heading(L, 4, "View")
        self.mode = choice(L, 5, "view", ("1D line", "2D slice", "3D slices", "4D rotation"), "2D slice", self.redraw)
        self.axis_frame = ttk.Frame(L)
        self.axis_frame.grid(row=6, column=0, columnspan=3, sticky="ew")
        self.axis_frame.columnconfigure(1, weight=1)
        self.res = slider(L, 7, "resolution", 20, 600, 220, self.later, integer=True)
        self.zoom = slider(L, 8, "zoom", .1, 4.0, 1.0, self.later, log=True)
        self.clip = choice(L, 9, "clip colours", ("1-99 %", "5-95 %", "none"), "1-99 %", self.redraw)
        self.cmap = choice(L, 10, "colours", CMAPS, "viridis", self.redraw)
        heading(L, 11, "Point (the slice passes through it)")
        self.point_frame = ttk.Frame(L)
        self.point_frame.grid(row=12, column=0, columnspan=3, sticky="ew")
        self.point_frame.columnconfigure(1, weight=1)
        heading(L, 13, "Zero sets drawn")
        self.zero_frame = ttk.Frame(L)
        self.zero_frame.grid(row=14, column=0, columnspan=3, sticky="ew")
        heading(L, 15, "4D rotation")
        self.obj = choice(L, 16, "object", list(F.OBJECTS), list(F.OBJECTS)[0], self.redraw)
        self.angles = [slider(L, 17 + k, f"rotate in plane {'xyzw'[i]}{'xyzw'[j]}", -180, 180, 0, self.later)
                       for k, (i, j) in enumerate(F.PLANES)]
        self.proj = choice(L, 23, "projection", ("perspective", "orthographic"), "perspective", self.redraw)
        self.labels4 = check(L, 24, "labels", True, self.redraw)
        heading(L, 25, "Solve")
        self.eqs = tk.Listbox(L, selectmode="multiple", height=5, exportselection=False)
        self.eqs.grid(row=26, column=0, columnspan=3, sticky="ew")
        ttk.Label(L, text="equations (zero sets) above; unknowns below:", style="Intro.TLabel").grid(
            row=27, column=0, columnspan=3, sticky="w")
        self.unknowns = tk.Listbox(L, selectmode="multiple", height=4, exportselection=False)
        self.unknowns.grid(row=28, column=0, columnspan=3, sticky="ew")
        buttons(L, 29, [("Update (Ctrl+R)", self.redraw), ("Roots along the line", self.roots),
                        ("Newton solve", self.solve), ("Reset the point", self.reset_point),
                        ("Export slice to VTK", self.export_vtk), ("Contour in ParaView", self.paraview)])
        self.fig = self.panel(0, (7.2, 5.6), weight=4)
        self.fig.canvas.mpl_connect("button_press_event", self.clicked)
        self.out = self.table(1, ("item", "value"), (300, 520), 7)
        self.field = None
        self.point_vars = []
        self.zero_vars = {}
        self._pending = None
        self.field_changed()

    # -- field and controls
    def field_key_name(self):
        title = self.field_key.get()
        return next(k for k, (t, _, _) in F.FIELDS.items() if t == title)

    def field_changed(self):
        key = self.field_key_name()
        _, builder, params = F.FIELDS[key]
        old = {name: var.get() for name, var in getattr(self, "fvars", {}).items()} \
            if getattr(self, "fkey", None) == key else {}
        for w in self.form.winfo_children():
            w.destroy()
        self.fvars = {}
        for row, p in enumerate(params):
            value = old.get(p.name, p.default)
            if p.kind == "choice":
                self.fvars[p.name] = choice(self.form, row, p.label, p.choices, str(value))
            elif p.kind in ("float", "int") and p.low is not None:
                self.fvars[p.name] = slider(self.form, row, p.label, p.low, p.high, float(value), lambda: None,
                                            integer=p.kind == "int")
            else:
                self.fvars[p.name] = entry(self.form, row, p.label, value)
        self.fkey = key
        try:
            self.field = builder(**{p.name: parse_param(p, self.fvars[p.name].get()) for p in params})
        except Exception as error:
            self.app.status(f"cannot build the field: {error}")
            return
        self.rebuild_axes()

    def rebuild_axes(self):
        f = self.field
        for frame in (self.axis_frame, self.point_frame, self.zero_frame):
            for w in frame.winfo_children():
                w.destroy()
        n = len(f.axes)
        defaults = list(range(min(3, n)))
        self.axis_vars = [choice(self.axis_frame, k, f"axis {k + 1}", f.axes, f.axes[defaults[k] if k < len(defaults)
                                                                                   else 0], self.redraw)
                          for k in range(3)]
        self.point_vars = [slider(self.point_frame, k, f.axes[k], lo, hi, f.point[k], self.later)
                           for k, (lo, hi) in enumerate(f.ranges)]
        self.zero_vars = {}
        for k, name in enumerate(f.zero_sets):
            self.zero_vars[name] = check(self.zero_frame, k, name, True, self.redraw)
        self.eqs.delete(0, "end")
        for name in f.zero_sets:
            self.eqs.insert("end", name)
        self.unknowns.delete(0, "end")
        for a in f.axes:
            self.unknowns.insert("end", a)
        ttk.Label(self.zero_frame, text=f.description, wraplength=350, justify="left", style="Intro.TLabel").grid(
            row=len(f.zero_sets), column=0, columnspan=3, sticky="w", pady=(4, 0))
        self.redraw()

    def later(self):
        if self._pending:
            self.after_cancel(self._pending)
        self._pending = self.after(180, self.redraw)

    def point(self):
        return np.array([v.get() for v in self.point_vars], float)

    def set_point(self, p):
        for var, x in zip(self.point_vars, p):
            var.set(float(x), notify=False)

    def reset_point(self):
        self.set_point(self.field.point)
        self.redraw()

    def chosen_axes(self, k):
        names = [v.get() for v in self.axis_vars[:k]]
        idx = [self.field.axes.index(n) for n in names]
        if len(set(idx)) < len(idx):
            idx = list(dict.fromkeys(idx + list(range(len(self.field.axes)))))[:k]
        return idx

    def span(self, axis):
        lo, hi = self.field.ranges[axis]
        c = self.point()[axis]
        half = (hi - lo) / 2 / self.zoom.get()
        return c - half, c + half

    def sample(self, axes, n):
        p = self.point()
        spans = [np.linspace(*self.span(a), n) for a in axes]
        mesh = np.meshgrid(*spans, indexing="ij")
        P = np.broadcast_to(p, mesh[0].shape + (len(p),)).copy()
        for a, m in zip(axes, mesh):
            P[..., a] = m
        return spans, P

    def limits(self, V):
        finite = V[np.isfinite(V)]
        if finite.size == 0:
            return None, None
        q = {"1-99 %": (1, 99), "5-95 %": (5, 95)}.get(self.clip.get())
        return (np.percentile(finite, q[0]), np.percentile(finite, q[1])) if q else (finite.min(), finite.max())

    # -- drawing
    def redraw(self):
        self._pending = None
        if self.field is None:
            return
        self.fig.clear()
        mode = self.mode.get()
        try:
            if mode == "1D line":
                self.draw1()
            elif mode == "2D slice":
                self.draw2()
            elif mode == "3D slices":
                self.draw3()
            else:
                self.draw4()
        except Exception as error:
            self.app.status(f"cannot draw: {error}")
            self.app.log(f"explorer: {error!r}", "error")
        self.fig.draw()

    def active_zeros(self):
        return [(name, g) for name, g in self.field.zero_sets.items() if self.zero_vars.get(name) and
                self.zero_vars[name].get()]

    def draw1(self):
        a = self.chosen_axes(1)[0]
        n = int(self.res.get()) * 4
        (t,), P = self.sample([a], n)
        V = np.asarray(self.field.value(P), float)
        ax = self.fig.figure.add_subplot(111)
        ax.plot(t, np.where(np.isfinite(V), V, np.nan), color="#0072b2", lw=1.4)
        lo, hi = self.limits(V)
        if lo is not None and lo < hi:
            pad = 0.05 * (hi - lo)
            ax.set_ylim(lo - pad, hi + pad)
        rows = []
        for k, (name, g) in enumerate(self.active_zeros()):
            for r in F.roots_on_line(g, P, t):
                ax.axvline(r, color=ZERO_COLOURS[k % 8], lw=1, ls="--")
                rows.append((f"{name}: root at {self.field.axes[a]}", f"{r:.12g}"))
        ax.axvline(self.point()[a], color="#888888", lw=0.8)
        ax.set_xlabel(self.field.axes[a])
        ax.set_ylabel(self.field.quantity)
        ax.set_title(f"{self.field.title}: along {self.field.axes[a]} through the point", fontsize=9, loc="left")
        self.results = {"view": "1D", "axis": self.field.axes[a], "point": self.point().tolist(), "roots": rows}
        self.out.fill(rows or [("roots", "none of the drawn zero sets crosses this line")])

    def draw2(self):
        a, b = self.chosen_axes(2)
        n = int(self.res.get())
        (u, v), P = self.sample([a, b], n)
        V = np.asarray(self.field.value(P), float)
        lo, hi = self.limits(V)
        ax = self.fig.figure.add_subplot(111)
        im = ax.imshow(np.clip(V, lo, hi).T if lo is not None else V.T, origin="lower", aspect="auto",
                       extent=(u[0], u[-1], v[0], v[-1]), cmap=self.cmap.get())
        self.fig.figure.colorbar(im, ax=ax, label=self.field.quantity, shrink=.85)
        from matplotlib.lines import Line2D

        handles = []
        for k, (name, g) in enumerate(self.active_zeros()):
            G = np.asarray(g(P), float)
            if np.nanmin(G) < 0 < np.nanmax(G):
                ax.contour(u, v, G.T, levels=[0], colors=[ZERO_COLOURS[k % 8]], linewidths=1.6)
                handles.append(Line2D([], [], color=ZERO_COLOURS[k % 8], lw=1.6, label=name))
        p = self.point()
        ax.plot(p[a], p[b], "+", color="white", ms=12, mew=2)
        if handles:
            ax.legend(handles=handles, fontsize=7.5, loc="upper right", framealpha=.85)
        ax.set_xlabel(self.field.axes[a])
        ax.set_ylabel(self.field.axes[b])
        others = ", ".join(f"{self.field.axes[k]} = {p[k]:.4g}" for k in range(len(p)) if k not in (a, b))
        ax.set_title(f"{self.field.title}" + (f"   ({others})" if others else ""), fontsize=9, loc="left")
        self.results = {"view": "2D", "axes": [self.field.axes[a], self.field.axes[b]], "point": p.tolist()}
        finite = V[np.isfinite(V)]
        self.out.fill([("point", tuple(round(float(x), 6) for x in p)),
                       ("value at the point", float(np.asarray(self.field.value(p[None, :]), float)[0])),
                       ("range on the slice", (float(finite.min()), float(finite.max())) if finite.size else "none")])

    def draw3(self):
        import matplotlib
        from matplotlib.figure import Figure

        axes3 = self.chosen_axes(3)
        if len(axes3) < 3:
            self.app.status("this space has fewer than three coordinates: use 1D or 2D")
            return self.draw2() if len(self.field.axes) >= 2 else self.draw1()
        n = max(20, int(self.res.get()) // 3)
        p = self.point()
        ax = self.fig.figure.add_subplot(111, projection="3d")
        cmap = matplotlib.colormaps[self.cmap.get()]
        planes = []
        for fixed in range(3):
            shown = [axes3[k] for k in range(3) if k != fixed]
            (u, v), P = self.sample(shown, n)
            planes.append((fixed, shown, u, v, P, np.asarray(self.field.value(P), float)))
        allv = np.concatenate([pl[5].ravel() for pl in planes])
        lo, hi = self.limits(allv)
        scratch = Figure().add_subplot(111)
        for fixed, shown, u, v, P, V in planes:
            coords = [None, None, None]
            U, W = np.meshgrid(u, v, indexing="ij")
            coords[[k for k in range(3) if k != fixed][0]] = U
            coords[[k for k in range(3) if k != fixed][1]] = W
            coords[fixed] = np.full_like(U, p[axes3[fixed]])
            norm = np.clip((V - lo) / ((hi - lo) or 1), 0, 1)
            colours = cmap(np.where(np.isfinite(norm), norm, 0))
            ax.plot_surface(*coords, facecolors=colours, rstride=1, cstride=1, shade=False, linewidth=0, alpha=.9)
            for k, (name, g) in enumerate(self.active_zeros()):
                G = np.asarray(g(P), float)
                if not (np.nanmin(G) < 0 < np.nanmax(G)):
                    continue
                cs = scratch.contour(u, v, G.T, levels=[0])
                for seg in cs.allsegs[0]:
                    xyz = [None, None, None]
                    xyz[[j for j in range(3) if j != fixed][0]] = seg[:, 0]
                    xyz[[j for j in range(3) if j != fixed][1]] = seg[:, 1]
                    xyz[fixed] = np.full(len(seg), p[axes3[fixed]])
                    ax.plot(*xyz, color=ZERO_COLOURS[k % 8], lw=1.8)
        ax.set_xlabel(self.field.axes[axes3[0]])
        ax.set_ylabel(self.field.axes[axes3[1]])
        ax.set_zlabel(self.field.axes[axes3[2]])
        others = ", ".join(f"{self.field.axes[k]} = {p[k]:.4g}" for k in range(len(p)) if k not in axes3)
        ax.set_title(f"three planes through the point" + (f"   ({others})" if others else ""), fontsize=9, loc="left")
        self.results = {"view": "3D", "axes": [self.field.axes[a] for a in axes3], "point": p.tolist()}
        self.out.fill([("point", tuple(round(float(x), 6) for x in p)), ("zero sets", ", ".join(
            n for n, _ in self.active_zeros()) or "none")])

    def draw4(self):
        obj = F.OBJECTS[self.obj.get()]()
        angles = [math.radians(s.get()) for s in self.angles]
        centred = obj.vertices - obj.vertices.mean(axis=0)      # rotate about the centroid
        centred = centred / (np.max(np.linalg.norm(centred, axis=1)) or 1.0)
        rotated = F.rotate(centred, angles)
        V3 = F.project(rotated, self.proj.get())
        W = rotated[:, 3]
        ax = self.fig.figure.add_subplot(111, projection="3d")
        import matplotlib

        depth = matplotlib.colormaps["cividis"]
        wn = (W - W.min()) / ((W.max() - W.min()) or 1)
        for i, j in obj.edges:
            ax.plot(*np.array([V3[i], V3[j]]).T, color=depth(0.5 * (wn[i] + wn[j])), lw=1.2)
        ax.scatter(*V3.T, c=obj.colours, s=28, depthshade=False)
        if self.labels4.get():
            for (x, y, z), lab in zip(V3, obj.labels):
                if lab:
                    ax.text(x, y, z, " " + lab, fontsize=7.5)
        r = float(np.max(np.abs(V3))) or 1.0
        for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            setter(-r, r)
        ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        import textwrap

        ax.set_title("\n".join(textwrap.wrap(obj.title + ". Edge colour: the fourth coordinate after rotation.", 90)),
                     fontsize=9, loc="left")
        self.results = {"view": "4D", "object": self.obj.get(), "angles_degrees": [s.get() for s in self.angles]}
        self.out.fill([("vertices", len(obj.vertices)), ("edges", len(obj.edges)), ("note", obj.note or "")])

    # -- interaction and solving
    def clicked(self, event):
        if self.mode.get() != "2D slice" or event.inaxes is None or event.xdata is None:
            return
        toolbar = getattr(self.fig.canvas, "toolbar", None)
        if toolbar is not None and getattr(toolbar, "mode", ""):
            return
        a, b = self.chosen_axes(2)
        p = self.point()
        p[a], p[b] = event.xdata, event.ydata
        self.set_point(p)
        self.redraw()

    def roots(self):
        self.mode.set("1D line")
        self.redraw()

    def solve(self):
        names = [self.eqs.get(i) for i in self.eqs.curselection()]
        unknowns = [self.field.axes.index(self.unknowns.get(i)) for i in self.unknowns.curselection()]
        if not names or len(names) != len(unknowns):
            self.app.status("choose as many unknowns as equations (for example two cones and two coordinates)")
            return
        out = F.newton([self.field.zero_sets[n] for n in names], self.point(), unknowns)
        if out["converged"]:
            self.set_point(out["point"])
            self.redraw()
        self.results = {"newton": out, "equations": names, "unknowns": [self.field.axes[u] for u in unknowns]}
        rows = [("equations", ", ".join(names)), ("unknowns", ", ".join(self.field.axes[u] for u in unknowns)),
                ("converged", out["converged"]), ("residual", out["residual"]), ("iterations", out["iterations"])]
        rows += [(f"solution: {self.field.axes[k]}", x) for k, x in enumerate(out["point"])]
        self.out.fill(rows)
        self.app.log(f"Newton: {'converged' if out['converged'] else 'did not converge'}, residual {out['residual']:.3g}",
                     "ok" if out["converged"] else "error")

    def volume(self):
        mode = self.mode.get()
        k = 3 if mode == "3D slices" and len(self.field.axes) >= 3 else min(2, len(self.field.axes))
        axes = self.chosen_axes(k)
        n = min(int(self.res.get()), 96 if k == 3 else 400)
        spans, P = self.sample(axes, n)
        arrays = {"value": np.asarray(self.field.value(P), float)}
        for name, g in self.field.zero_sets.items():
            arrays[name.split(" (")[0].replace(" ", "_")] = np.asarray(g(P), float)
        return axes, spans, arrays, n

    def export_vtk(self):
        axes, spans, arrays, n = self.volume()
        folder = Path(default_output_dir()) / "explorer"
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"{self.field.key}-{'-'.join(self.field.axes[a].split()[0] for a in axes)}.vti"
        F.write_vti(path, [(s[0], s[-1]) for s in spans], [n] * len(axes), arrays)
        self.app.log(f"wrote {path} (open it in ParaView)", "ok")
        self.results = {"vtk": str(path)}
        return path

    def paraview(self):
        path = self.export_vtk()
        pv = tools.find("pvbatch")
        if not pv:
            self.app.status("pvbatch not found; the .vti file is written")
            return
        arrays = [name.split(" (")[0].replace(" ", "_") for name in self.field.zero_sets]
        image, state = path.with_suffix(".png"), path.with_suffix(".pvsm")
        script = path.with_name(path.stem + "-paraview.py")
        script.write_text(_PV_SCRIPT.format(vti=repr(str(path)), arrays=repr(arrays), image=repr(str(image)),
                                            state=repr(str(state)), colours=repr(ZERO_COLOURS)))

        def job(cancel):
            out = tools.run(tools.command("pvbatch", pv) + [str(script)], cwd=path.parent, timeout=600,
                            env=tools.headless_env(), cancel=cancel, log_path=path.with_suffix(".log"))
            return {"ok": image.exists() and out.code == 0, "image": str(image), "state": str(state),
                    "log": out.output[-3000:]}

        def done(r):
            self.app.log(f"ParaView: {'contoured' if r['ok'] else 'failed'}; {r['image']}", "ok" if r["ok"] else "error")
            if r["ok"]:
                open_path(r["image"])

        self.submit("ParaView contours of the slice", job, {}, done, mode="thread")

    def run(self):
        self.redraw()


_PV_SCRIPT = r'''
from paraview.simple import *
data = XMLImageDataReader(FileName=[{vti}])
view = CreateView("RenderView")
view.ViewSize = [1400, 1050]
for name, value in (("OrientationAxesVisibility", 1), ("UseColorPaletteForBackground", 0), ("Background", [1, 1, 1])):
    try:
        setattr(view, name, value)
    except Exception:
        pass
shown = Show(data, view)
shown.SetRepresentationType("Slice")
ColorBy(shown, ("POINTS", "value"))
lut = GetColorTransferFunction("value")
try:
    lut.ApplyPreset("Viridis (matplotlib)", True)
except Exception:
    pass
outline = Show(Outline(Input=data), view)
for k, name in enumerate({arrays}):
    c = Contour(registrationName=name, Input=data)
    c.ContourBy = ["POINTS", name]
    c.Isosurfaces = [0.0]
    d = Show(c, view)
    d.DiffuseColor = [int({colours}[k % 8][i:i + 2], 16) / 255 for i in (1, 3, 5)]
    d.AmbientColor = d.DiffuseColor
    d.Opacity = 0.75
b = data.GetDataInformation().GetBounds()
centre = [(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2]
size = max(b[1] - b[0], b[3] - b[2], b[5] - b[4]) or 1.0
view.CameraFocalPoint = centre
if b[5] > b[4]:
    view.CameraPosition = [centre[0] + 1.3 * size, centre[1] - 1.6 * size, centre[2] + 1.1 * size]
    view.CameraViewUp = [0, 0, 1]
else:
    view.CameraPosition = [centre[0], centre[1], centre[2] + 3 * size]
    view.CameraViewUp = [0, 1, 0]
view.ResetCamera()
Render(view)
SaveScreenshot({image}, view, ImageResolution=[1400, 1050])
SaveState({state})
print("GEOCUSP_PARAVIEW_DONE")
'''
