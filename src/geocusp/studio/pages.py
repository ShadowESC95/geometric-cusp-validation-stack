"""The pages of the desktop window that go beyond the original solver window."""
from __future__ import annotations

import math
import subprocess
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, ttk

import numpy as np

from ..render import api as render_api
from ..render import tools
from ..render.mpl import draw_lplane, draw_scene, parse_poles, predicted_n
from ..render.scenes import FAN_KINDS, SCENES, capped_cycle, fan_section, parse_param
from . import tasks
from .widgets import (FigurePanel, ImagePreview, ResultTable, Scrollable, buttons, check, choice, entry, flatten,
                      fmt, heading, slider)

BLUE, ORANGE, GREY, RED = "#0072b2", "#e69f00", "#898781", "#d55e00"


def open_path(path) -> None:
    """Open a file or folder with the desktop's default program."""
    opener = "open" if sys.platform == "darwin" else "xdg-open"
    try:
        subprocess.Popen([opener, str(path)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except OSError:
        pass


class Page(ttk.Frame):
    title = ""
    intro = ""
    controls_width = 340

    def __init__(self, app, parent):
        super().__init__(parent, padding=(12, 8))
        self.app = app
        self.results = {}
        self.panels = []
        self.columnconfigure(1, weight=1)
        self.rowconfigure(2, weight=1)
        ttk.Label(self, text=self.title, style="PageTitle.TLabel").grid(row=0, column=0, columnspan=2, sticky="w")
        if self.intro:
            ttk.Label(self, text=self.intro, style="Intro.TLabel", wraplength=1000, justify="left").grid(
                row=1, column=0, columnspan=2, sticky="w", pady=(2, 8))
        self.scroll = Scrollable(self, self.controls_width)
        self.scroll.grid(row=2, column=0, sticky="nsw", padx=(0, 12))
        self.left = self.scroll.inner
        self.right = ttk.Frame(self)
        self.right.grid(row=2, column=1, sticky="nsew")
        self.right.columnconfigure(0, weight=1)
        self.build()

    # -- helpers
    def panel(self, row, size=(6.4, 3.8), weight=1):
        fp = FigurePanel(self.right, size)
        fp.grid(row=row, column=0, sticky="nsew", pady=(6, 0))
        self.right.rowconfigure(row, weight=weight)
        self.panels.append(fp)
        return fp

    def table(self, row, columns=("Quantity", "Value"), widths=(300, 460), height=8):
        t = ResultTable(self.right, columns, widths, height)
        t.grid(row=row, column=0, sticky="nsew", pady=(6, 0))
        return t

    def figures(self) -> list:
        return [p.figure for p in self.panels]

    def submit(self, label, target, kwargs, on_done, mode="process"):
        self.app.log(f"started: {label}")
        self.app.status(f"running: {label}")

        def done(result):
            self.app.log(f"finished: {label}", "ok")
            self.app.status(f"done: {label}")
            on_done(result)

        def failed(name, text):
            self.app.log(f"{name}: {'cancelled' if text == 'cancelled' else 'failed'}\n{'' if text == 'cancelled' else text}",
                         "info" if text == "cancelled" else "error")
            self.app.status(f"{'cancelled' if text == 'cancelled' else 'failed'}: {name}")

        return self.app.runner.submit(label, target, kwargs, done, failed, mode, owner=self)

    def run(self):
        """Ctrl+R: the page's main computation."""

    def build(self):
        raise NotImplementedError

    def export(self) -> dict:
        return tasks.plain(self.results)


# --------------------------------------------------------------------------- the quarter-strip rule

class QuarterStripPage(Page):
    title = "Which weights the rule needs: the quarter-strip rule"
    intro = ("For the weight f(L) = 1/(L - pole), the collinear coefficient is the unit-circle mean plus the residues "
             "in R1 = {Re L > -log(1-beta), -pi < Im L < 0} minus those in R2 = {Re L < -log(1-beta), 0 < Im L < pi}. "
             "Poles on other sheets (|Im L| > pi) do not enter. 'Compute' checks this by quadrature, pole by pole.")
    STANDARD = [complex(1.2, -1.5), complex(-1.5, 1.5), complex(1.0, 1.5), complex(-1.0, -1.5), complex(0.5, -4.0),
                complex(-0.5, 4.5), complex(0.3, 5.5)]

    def build(self):
        L = self.left
        heading(L, 0, "Parameters")
        self.beta = slider(L, 1, "beta (position on the edge)", .005, .95, .3, self.redraw, log=True)
        self.psi = slider(L, 2, "psi (rotation for -i0)", .005, .9, .05, lambda: None, log=True)
        self.tol = entry(L, 3, "pass tolerance", "1e-4")
        heading(L, 4, "Poles L*")
        self.poles = ttk.Treeview(L, columns=("Re", "Im", "region"), show="headings", height=8)
        for c, w in (("Re", 70), ("Im", 70), ("region", 140)):
            self.poles.heading(c, text=c)
            self.poles.column(c, width=w)
        self.poles.grid(row=5, column=0, columnspan=3, sticky="ew")
        self.new_re, self.new_im = entry(L, 6, "new pole: Re", "0.8"), entry(L, 7, "new pole: Im", "-2.0")
        buttons(L, 8, [("Add pole", self.add), ("Remove selected", self.remove),
                       ("Standard set", self.standard), ("Clear", lambda: self.set_poles([]))])
        buttons(L, 9, [("Compute (Ctrl+R)", self.run), ("Redraw", self.redraw)])
        self.fig = self.panel(0, (7.0, 4.6), weight=3)
        self.out = self.table(1, ("pole L*", "region", "predicted n", "computed c - M[F]", "|difference|", "verdict"),
                              (130, 120, 90, 200, 110, 80), 7)
        self.standard()

    def pole_list(self):
        return [complex(float(self.poles.item(i, "values")[0]), float(self.poles.item(i, "values")[1]))
                for i in self.poles.get_children()]

    def region(self, pole):
        if abs(pole.imag) >= math.pi:
            return "other sheet"
        n = predicted_n(pole, self.beta.get())
        return {1: "R1 (+1)", -1: "R2 (-1)", 0: "strip, no residue"}[n]

    def set_poles(self, poles):
        self.poles.delete(*self.poles.get_children())
        for p in poles:
            self.poles.insert("", "end", values=(f"{p.real:g}", f"{p.imag:g}", self.region(p)))
        self.redraw()

    def standard(self):
        self.set_poles(self.STANDARD)

    def add(self):
        try:
            p = complex(float(self.new_re.get()), float(self.new_im.get()))
        except ValueError:
            self.app.status("the new pole is not a number")
            return
        self.set_poles(self.pole_list() + [p])

    def remove(self):
        for i in self.poles.selection():
            self.poles.delete(i)
        self.redraw()

    def redraw(self, computed=None):
        poles = self.pole_list() if hasattr(self, "poles") else []
        if hasattr(self, "poles"):
            for i, p in zip(self.poles.get_children(), poles):
                self.poles.set(i, "region", self.region(p))
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111)
        draw_lplane(ax, self.beta.get(), poles, computed)
        self.fig.draw()

    def run(self):
        poles = self.pole_list()
        beta, psi = self.beta.get(), self.psi.get()
        self.submit(f"quarter-strip rule, {len(poles)} poles", "geocusp.studio.tasks:pole_rule",
                    {"poles": [[p.real, p.imag] for p in poles], "beta": beta, "psi": psi}, self.show)

    def show(self, result):
        self.results = result
        tol = float(self.tol.get() or 1e-4)
        rows, computed = [], []
        for r in result["rows"]:
            pole = complex(*r["pole"])
            got = complex(*r["computed"])
            diff = abs(got - r["predicted"])
            rows.append((pole, self.region(pole), r["predicted"], got, diff, "pass" if diff < tol else "FAIL"))
            computed.append({"pole": pole, "computed": got})
        self.out.fill(rows)
        self.redraw(computed)
        if result["psi"] > 0.3:
            self.app.log("note: at large psi the rotated path can cross a pole in R2 and the value is off by one "
                         "residue (CUSP_LOCAL_MODEL section 12); the rule holds as psi -> 0.")


# --------------------------------------------------------------------------- the double pole

class DoublePolePage(Page):
    title = "The double pole, three ways, and its uniformity"
    intro = ("eps^2 s t times the regulated integral of z^p tends to 4 M[z^p] = 4 sin(pi p)/(pi p). Three ways: "
             "Feynman parameters, Mellin-Barnes, and the form continued through eta = 0; with python-flint, a rigorous "
             "ball around the value. The scan shows the approach as eta -> 0; the uniformity check runs over squares "
             "of every shape (|s/t| from 10^-12 to 10^12).")

    def build(self):
        L = self.left
        heading(L, 0, "Weight z^p and regulator")
        self.p = slider(L, 1, "Re p", -.45, .45, .2, lambda: None)
        self.pim = entry(L, 2, "Im p (scan, uniformity)", "0")
        self.eta = slider(L, 3, "eta", 1e-4, .4, .01, lambda: None, log=True)
        self.ratio = slider(L, 4, "|s/t|", 1e-3, 1e3, 2.5, lambda: None, log=True)
        self.timelike = check(L, 5, "timelike diagonal (t > 0)", False)
        heading(L, 6, "Scan in eta")
        self.eta_lo, self.eta_hi, self.eta_n = entry(L, 7, "eta from", "1e-4"), entry(L, 8, "eta to", "0.3"), \
            entry(L, 9, "points", "12")
        heading(L, 10, "Uniformity over squares")
        self.region = choice(L, 11, "region", ("--", "+-", "-+"), "--")
        self.decades = entry(L, 12, "log10 |s/t|", "-12 -6 -2 0 2 6 12")
        heading(L, 13, "Single pole")
        self.T = entry(L, 14, "T = t/s", "1.7")
        buttons(L, 15, [("Three ways (Ctrl+R)", self.run), ("Scan in eta", self.scan),
                        ("Uniformity", self.uniform), ("Single pole", self.single)])
        self.fig = self.panel(0, (7.0, 3.8), weight=2)
        self.out = self.table(1, height=9)

    def pval(self):
        return complex(self.p.get(), float(self.pim.get() or 0))

    def run(self):
        self.submit("double pole, three ways", "geocusp.studio.tasks:box_three_ways",
                    {"p": self.p.get(), "eta": self.eta.get(), "ratio": self.ratio.get(),
                     "timelike": self.timelike.get()}, self.show_three)

    def show_three(self, r):
        self.results = {"three_ways": r}
        rows = [("Feynman parameters", complex(*r["feynman_parameters"])), ("Mellin-Barnes", complex(*r["mellin_barnes"])),
                ("continued through eta = 0", complex(*r["continued"])),
                ("limit 4 sin(pi p)/(pi p)", r["limit_eta_to_0"]), ("largest difference", r["largest_difference"])]
        if r.get("rigorous_enclosure"):
            rows += flatten(r["rigorous_enclosure"], "rigorous / ")
        self.out.fill(rows)
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111)
        names = ["Feynman", "Mellin-Barnes", "continued"]
        vals = [complex(*r[k]) for k in ("feynman_parameters", "mellin_barnes", "continued")]
        ax.bar(names, [v.real for v in vals], color=[BLUE, ORANGE, GREY])
        ax.axhline(r["limit_eta_to_0"], color=RED, lw=1.5, ls="--", label="limit 4 M[z^p]")
        ax.set_ylabel("Re of eps^2 s t I")
        ax.legend(frameon=False)
        ax.set_title(f"p = {r['p']}, eta = {r['eta']}, |s/t| = {r['ratio']:.4g}", fontsize=9, loc="left")
        self.fig.draw()

    def scan(self):
        lo, hi, n = float(self.eta_lo.get()), float(self.eta_hi.get()), int(self.eta_n.get())
        etas = list(np.geomspace(lo, hi, n))
        p = self.pval()
        self.submit("double pole: scan in eta", "geocusp.studio.tasks:eta_scan",
                    {"p": [p.real, p.imag], "ratio": self.ratio.get(), "timelike": self.timelike.get(), "etas": etas},
                    self.show_scan)

    def show_scan(self, r):
        self.results = {"scan": r}
        vals = [complex(*v) for v in r["values"]]
        limit = complex(*r["limit"])
        self.out.fill([(f"eta = {e:.4g}", v) for e, v in zip(r["etas"], vals)] + [("limit", limit)])
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111)
        ax.semilogx(r["etas"], [v.real for v in vals], "o-", color=BLUE, label="Re")
        ax.semilogx(r["etas"], [v.imag for v in vals], "s-", color=ORANGE, label="Im")
        ax.axhline(limit.real, color=RED, ls="--", lw=1.2, label="Re of the limit 4 M[z^p]")
        ax.set_xlabel("eta")
        ax.legend(frameon=False)
        ax.set_title("The continued form tends to 4 M[z^p] as eta -> 0", fontsize=9, loc="left")
        self.fig.draw()

    def uniform(self):
        p = self.pval()
        decades = [float(x) for x in self.decades.get().split()]
        self.submit("uniformity over squares", "geocusp.studio.tasks:uniformity",
                    {"p": [p.real, p.imag], "eta": self.eta.get(), "region": self.region.get(), "decades": decades},
                    self.show_uniform)

    def show_uniform(self, r):
        self.results = {"uniformity": r}
        rows = [(f"log10 |s/t| = {row['log10_ratio']:g}", f"value {fmt(complex(*row['value']))}   "
                 f"ratio {row['ratio']:.4g}") for row in r["rows"]]
        rows += [("largest ratio (bounded = uniform)", r["largest_ratio"]), ("reflection defect", r["reflection_defect"])]
        self.out.fill(rows)
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111)
        ax.plot([row["log10_ratio"] for row in r["rows"]], [row["ratio"] for row in r["rows"]], "o-", color=BLUE)
        ax.set_xlabel("log10 |s/t|")
        ax.set_ylabel("|eps^2 s t I - 4M| / (eta (1+|log x|) e^(pi|Im p|))")
        ax.set_title("Theorem U: the remainder stays bounded over all squares", fontsize=9, loc="left")
        self.fig.draw()

    def single(self):
        self.submit("single pole", "geocusp.studio.tasks:single_pole",
                    {"p": self.p.get(), "T": float(self.T.get()), "eta": min(self.eta.get(), .1)}, self.show_single)

    def show_single(self, r):
        self.results = {"single_pole": r}
        self.out.fill(flatten(r))


# --------------------------------------------------------------------------- the Coulomb mass

class MassPage(Page):
    title = "A uniform mass as the regulator"
    intro = ("With a uniform Coulomb-branch mass M, the integral of z^p is S(L) = c0 L^2/2 + ... with L = log M^2 "
             "(Mellin-Barnes in the mass), up to O(M^2 L^2). The table compares direct quadrature Q with S(L); the "
             "ratio |Q - S|/(M^2 L^2) should stay bounded as M -> 0. At p = 0 this is the one-loop result of Alday, "
             "Henn, Plefka and Schuster.")

    def build(self):
        L = self.left
        heading(L, 0, "Weight and kinematics")
        self.p = slider(L, 1, "p", -.45, .45, .2, lambda: None)
        self.S, self.T = entry(L, 2, "S", "1.0928077571488455"), entry(L, 3, "T", "2.9071922428511545")
        heading(L, 4, "Masses")
        self.lo, self.hi, self.n = entry(L, 5, "log10 M^2 from", "-7"), entry(L, 6, "log10 M^2 to", "-2"), \
            entry(L, 7, "points", "6")
        self.quad = slider(L, 8, "quadrature points", 40, 400, 120, lambda: None, integer=True)
        buttons(L, 9, [("Compare (Ctrl+R)", self.run)])
        self.fig = self.panel(0, (7.0, 4.0), weight=2)
        self.out = self.table(1, ("M^2", "Q (quadrature)", "S(L) (expansion)", "|Q-S|/(M^2 L^2)", "converged"),
                              (90, 230, 230, 130, 80), 7)

    def run(self):
        m2s = list(10 ** np.linspace(float(self.lo.get()), float(self.hi.get()), int(self.n.get())))
        self.submit("mass regulator", "geocusp.studio.tasks:mass_scan",
                    {"p": self.p.get(), "S": float(self.S.get()), "T": float(self.T.get()), "m2s": m2s,
                     "n": int(self.quad.get())}, self.show)

    def show(self, r):
        self.results = r
        rows = r["rows"]
        self.out.fill([(row["M2"], complex(*row["Q"]), complex(*row["S"]), row["ratio"], row["converged"]) for row in rows])
        self.fig.clear()
        a1, a2 = self.fig.figure.subplots(1, 2)
        x = [math.log10(row["M2"]) for row in rows]
        a1.plot(x, [row["Q"][0] for row in rows], "o", color=BLUE, label="Re Q")
        a1.plot(x, [row["S"][0] for row in rows], "-", color=RED, label="Re S(L)")
        a1.set_xlabel("log10 M^2")
        a1.legend(frameon=False)
        a2.semilogy(x, [max(row["ratio"], 1e-300) for row in rows], "o-", color=ORANGE)
        a2.set_xlabel("log10 M^2")
        a2.set_title("|Q - S| / (M^2 L^2)", fontsize=9)
        self.fig.draw()


class TimelikePage(Page):
    title = "Timelike diagonal with a mass"
    intro = ("With a timelike diagonal the transverse base is rotated by nu, and the rotation has to be switched off "
             "near two chords. With a uniform mass M the chord coincidences exist only for nu above "
             "nu* = sqrt(M^2/(T(1-T) + M^2)); below it a constant rotation works everywhere.")

    def build(self):
        L = self.left
        self.T = slider(L, 0, "T", .05, .95, .4, lambda: None)
        self.m2 = slider(L, 1, "M^2", 1e-7, 1e-1, 1e-3, lambda: None, log=True)
        self.numax, self.nun = entry(L, 2, "nu up to", "0.3"), entry(L, 3, "points", "10")
        self.rays = slider(L, 4, "rays", 8, 192, 48, lambda: None, integer=True)
        self.steps = slider(L, 5, "steps per ray", 50, 1200, 300, lambda: None, integer=True)
        buttons(L, 6, [("Count coincidences (Ctrl+R)", self.run)])
        self.fig = self.panel(0, (7.0, 3.8), weight=2)
        self.out = self.table(1, ("nu", "wrong-order coincidences"), (160, 220), 8)

    def run(self):
        nus = list(np.linspace(0.0, float(self.numax.get()), int(self.nun.get())))
        self.submit("timelike chords", "geocusp.studio.tasks:timelike_scan",
                    {"T": self.T.get(), "m2": self.m2.get(), "nus": nus, "rays": int(self.rays.get()),
                     "steps": int(self.steps.get())}, self.show)

    def show(self, r):
        self.results = r
        self.out.fill(list(zip(r["nus"], r["counts"])) + [("nu*", r["nu_star"])])
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111)
        ax.plot(r["nus"], r["counts"], "o-", color=BLUE)
        ax.axvline(r["nu_star"], color=RED, ls="--", label=f"nu* = {r['nu_star']:.4g}")
        ax.set_xlabel("rotation nu")
        ax.set_ylabel("coincidences")
        ax.legend(frameon=False)
        self.fig.draw()


# --------------------------------------------------------------------------- geometry

class GeometryPage(Page):
    title = "Fans, the global resolved space and the null lines"
    intro = ("The resolutions at an edge and at a cusp, as fans; the global space (the octahedral blow-up of G(2,4)); "
             "and the first attempt that failed its criterion. The picture is the fan cut by a simplex (rotate it with "
             "the mouse). 'Report' runs the exact checks: smoothness, normal crossings, log poles, symmetry.")
    KINDS = {**{k: v for k, v in FAN_KINDS.items()}, **{k: k for k in tasks.EDGE_KINDS}}

    def build(self):
        L = self.left
        heading(L, 0, "Fan")
        self.kind = choice(L, 1, "which fan", list(self.KINDS), "global", self.redraw)
        self.explode = slider(L, 2, "shrink cells", 0.0, .6, .22, self.redraw)
        self.tie = check(L, 3, "show the tie hyperplane", True, self.redraw)
        self.labels = choice(L, 4, "labels", ("corners", "corners and rays carrying z", "none"), "corners", self.redraw)
        buttons(L, 5, [("Report (Ctrl+R)", self.run), ("Lemma N (null lines)", self.lemma),
                       ("Line junctions", self.junctions), ("Render this fan...", self.to_render)])
        self.fig = self.panel(0, (6.6, 4.4), weight=3)
        self.out = self.table(1, height=8)
        self.rays = self.table(2, ("ray", "tie", "pole order", "z a coordinate", "fixed by b<->c"),
                               (150, 60, 90, 120, 110), 6)
        self.redraw()

    def redraw(self):
        kind = self.kind.get()
        self.fig.clear()
        if kind in tasks.EDGE_KINDS:
            self.draw_edge(kind)
        else:
            ax = self.fig.figure.add_subplot(111, projection="3d")
            scene = fan_section(kind, self.explode.get(), self.tie.get(), self.labels.get())
            draw_scene(ax, scene, labels=self.labels.get() != "none", legend=True)
            ax.set_title(f"{scene.params['cones']} cones, {scene.params['rays']} rays, "
                         f"{scene.params['crossing_cones']} crossing the tie hyperplane", fontsize=9, loc="left")
        self.fig.draw()

    def draw_edge(self, kind):
        from .. import pinch_regions as pr

        cones = getattr(pr, tasks.EDGE_KINDS[kind])
        corner = {(1, 0, 0): (0.0, 0.0), (0, 1, 0): (1.0, 0.0), (0, 0, 1): (0.5, math.sqrt(3) / 2)}

        def point(v):
            s = sum(v)
            return sum(np.array(corner[e]) * (x / s) for e, x in zip(corner, v))

        ax = self.fig.figure.add_subplot(111)
        for c in cones:
            P = np.array([point(v) for v in c])
            t = [v[2] - v[0] - v[1] for v in c]
            colour = BLUE if min(t) >= 0 else ORANGE if max(t) <= 0 else RED
            ax.fill(P[:, 0], P[:, 1], color=colour, alpha=.55, ec="k", lw=1)
        for v in sorted({v for c in cones for v in c}):
            q = point(v)
            ax.plot(*q, "o", color="k" if v[2] != v[0] + v[1] else RED)
            ax.annotate(str(v), q, xytext=(4, 4), textcoords="offset points", fontsize=8)
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(f"{kind}: cones in (w_b, w_c, w_d), blue where the form has a log pole (w_d >= w_b + w_c)",
                     fontsize=9, loc="left")

    def run(self):
        self.submit(f"fan report: {self.kind.get()}", "geocusp.studio.tasks:fan_report", {"kind": self.kind.get()},
                    self.show)

    def show(self, r):
        self.results = r
        self.out.fill(flatten(r["report"]) + ([("cones crossing the tie hyperplane", r["crossing_cones"])]
                                              if "crossing_cones" in r else []))
        self.rays.fill([(tuple(x["ray"]), x["tie"], x["pole_order"], x["z_coordinate"], x["fixed_by_real_structure"])
                        for x in r["rays"]])

    def lemma(self):
        self.submit("Lemma N: blow-ups along the null lines", "geocusp.studio.tasks:lemma_n", {},
                    lambda r: (setattr(self, "results", {"lemma_n": r}), self.out.fill(flatten(r))))

    def junctions(self):
        self.submit("junctions of the null lines with the cusps", "geocusp.studio.tasks:junctions", {},
                    lambda r: (setattr(self, "results", {"junctions": r}), self.out.fill(flatten(r))))

    def to_render(self):
        kind = self.kind.get()
        if kind in tasks.EDGE_KINDS:
            self.app.status("the edge fans are two-dimensional pictures; render a cusp fan instead")
            return
        self.app.show_page("render")
        page = self.app.pages.get("render")
        if page is not None:
            page.preset("fan", {"kind": kind, "explode": self.explode.get(), "tie_plane": self.tie.get(),
                                "label_rays": self.labels.get()})


# --------------------------------------------------------------------------- cycles

class CyclesPage(Page):
    title = "Cycles: degrees, the sign against example 36, weights with branches"
    intro = ("The compact tori of the Lorentzian chain against the tube over example 36's capped cycle. 'Degrees': "
             "the degree of each torus onto the tube. 'Sign': the class in H_4 of the complement of the four cones. "
             "'Weights with branches': the periods of z^p and log weights over the lifted chain and the lifted tube "
             "(eta = 0; near end, or a far-end corner). 'Segment lift': the checks of Lemma P. 'Boundary': the "
             "normal-crossings checks of Lemma C (needs Singular). 'Baikov basis': the dimension 3 and the double "
             "pole. The picture is the capped cycle, coloured by Im z^p.")

    def build(self):
        L = self.left
        heading(L, 0, "Chain")
        self.n = slider(L, 1, "points per angle", 6, 24, 8, lambda: None, integer=True)
        self.R = slider(L, 2, "torus radius R", .005, .1, .02, lambda: None, log=True)
        self.region = choice(L, 3, "region (s < 0 needed for the sign)", ("--", "-+", "+-"), "--")
        self.angle = slider(L, 4, "shape of the square", .4, 2.9, 1.1, lambda: None)
        heading(L, 5, "Weights")
        self.ps = entry(L, 6, "exponents p", "0.3, -0.4, 0.25+0.3j, 0.7, -0.85")
        self.corner = choice(L, 7, "far-end corner", ("1", "2"), "1")
        buttons(L, 8, [("Degrees", self.degrees), ("Sign vs example 36 (Ctrl+R)", self.run),
                       ("Weights with branches", self.lifted), ("Far-end charts", self.far)])
        buttons(L, 9, [("Far-end lifted periods", self.far_lifted), ("Segment lift (Lemma P)", self.segment),
                       ("Boundary (Lemma C)", self.boundary), ("Baikov basis", self.basis)])
        self.fig = self.panel(0, (6.4, 3.8), weight=2)
        self.out = self.table(1, height=10)
        self.draw_cycle()

    def first_p(self):
        try:
            return complex(self.ps.get().split(",")[0].strip().replace("i", "j"))
        except ValueError:
            return 0.3

    def draw_cycle(self):
        self.fig.clear()
        ax = self.fig.figure.add_subplot(111, projection="3d")
        draw_scene(ax, capped_cycle(self.first_p(), n_phi=96, n_theta=28), legend=True)
        self.fig.draw()

    def common(self):
        return {"n": int(self.n.get()), "R": self.R.get(), "region": self.region.get(), "angle": self.angle.get()}

    def degrees(self):
        self.submit("torus degrees", "geocusp.studio.tasks:torus_degrees", self.common(),
                    lambda r: (setattr(self, "results", {"degrees": r}), self.out.fill(flatten(r))))

    def run(self):
        self.submit("sign against example 36", "geocusp.studio.tasks:example36", self.common(), self.show_sign)

    def show_sign(self, r):
        self.results = {"sign": r}
        self.out.fill([("example 36's tube / (2 pi i)^4", r["example36"]),
                       ("Lorentzian near-end chain / (2 pi i)^4", r["lorentzian"]),
                       ("orientation of the real chain", r["orientation_of_real_chain"]),
                       ("eps (the class: +1 means the same oriented cycle)", r["eps"])] + flatten(r["chart_ratios"],
                                                                                                    "chart form ratio / "))

    def lifted(self):
        ps = [complex(t.strip().replace("i", "j")) for t in self.ps.get().split(",") if t.strip()]
        kw = self.common()
        self.draw_cycle()
        self.submit("weights with branches (lifted periods)", "geocusp.studio.tasks:lifted_periods",
                    {"ps": [[p.real, p.imag] for p in ps], "n": kw["n"], "nxi": 2 * kw["n"], "R": kw["R"],
                     "region": kw["region"], "angle": kw["angle"]}, self.show_lifted)

    def show_lifted(self, r):
        self.results = {"lifted": r}
        rows = [(f"{k}: near-end chain / (2 pi i)^4 M[F]", complex(*v)) for k, v in r["lorentzian"].items()]
        rows += [(f"{k}: lifted tube / (2 pi i)^4 M[F]", complex(*v)) for k, v in r["example36"].items()]
        rows += [("max |Re L| on the chain", r["max_abs_re_L"]), ("max |Im L| - pi on the chain", r["max_im_L_minus_pi"])]
        self.out.fill(rows)

    def far(self):
        self.submit("far-end chart dictionary", "geocusp.studio.tasks:far_end",
                    {"corner": int(self.corner.get()), "points": 20},
                    lambda r: (setattr(self, "results", {"far_end": r}), self.out.fill(flatten(r))))

    def far_lifted(self):
        ps = [complex(t.strip().replace("i", "j")) for t in self.ps.get().split(",") if t.strip()]
        self.submit("far-end lifted periods", "geocusp.studio.tasks:far_lifted_periods",
                    {"corner": int(self.corner.get()), "ps": [[p.real, p.imag] for p in ps], "n": int(self.n.get())},
                    lambda r: (setattr(self, "results", {"far_lifted": r}), self.out.fill(flatten(r))))

    def segment(self):
        self.submit("segment lift (Lemma P)", "geocusp.studio.tasks:segment_lift", {"eta": 0.3, "T": 1.7},
                    lambda r: (setattr(self, "results", {"segment": r}), self.out.fill(flatten(r))))

    def boundary(self):
        self.submit("boundary (Lemma C)", "geocusp.studio.tasks:boundary", {},
                    lambda r: (setattr(self, "results", {"boundary": r}), self.out.fill(flatten(r))))

    def basis(self):
        self.submit("Baikov basis", "geocusp.studio.tasks:twisted_basis", {"q": self.first_p().real},
                    lambda r: (setattr(self, "results", {"basis": r}), self.out.fill(flatten(r))))


# --------------------------------------------------------------------------- rendering

class RenderPage(Page):
    title = "Render studio"
    intro = ("Draw the geometry with matplotlib, VTK, ParaView or Blender, or export it as exact solids through SALOME "
             "or FreeCAD (STEP, BREP, STL, and a document to open in the program). Every program draws the same scene, "
             "so the pictures mean the same thing. Missing programs are greyed out; set their paths on the Backends page.")
    controls_width = 380

    def build(self):
        L = self.left
        heading(L, 0, "Scene")
        self.scene = choice(L, 1, "scene", [s.title for s in SCENES.values()], SCENES["octahedron"].title,
                            self.scene_changed)
        self.summary = ttk.Label(L, wraplength=340, justify="left", style="Intro.TLabel")
        self.summary.grid(row=2, column=0, columnspan=3, sticky="w")
        self.form = ttk.Frame(L)
        self.form.grid(row=3, column=0, columnspan=3, sticky="ew")
        self.form.columnconfigure(1, weight=1)
        heading(L, 4, "Program")
        self.backend = tk.StringVar(value="matplotlib")
        self.backend_buttons = {}
        avail = render_api.available_backends(tools.load_settings())
        for k, (key, (name, kind, note)) in enumerate(render_api.BACKENDS.items()):
            ok, why = avail[key]
            b = ttk.Radiobutton(L, text=f"{name}  [{kind}]", value=key, variable=self.backend,
                                state="normal" if ok else "disabled")
            b.grid(row=5 + k, column=0, columnspan=3, sticky="w")
            self.backend_buttons[key] = (b, why)
        heading(L, 12, "Image and export")
        self.width, self.height = entry(L, 13, "width", "1600"), entry(L, 14, "height", "1200")
        self.samples = entry(L, 15, "Blender samples", "48")
        self.azimuth, self.elevation = entry(L, 16, "azimuth (blank: scene's)", ""), entry(L, 17, "elevation", "")
        self.zoom = slider(L, 18, "zoom", .4, 3.0, 1.0, lambda: None)
        self.transparent = check(L, 19, "transparent background", False)
        self.labels = check(L, 20, "labels", True)
        self.titles = check(L, 21, "title and caption (matplotlib, ParaView)", True)
        self.gmsh = check(L, 22, "CAD: also mesh the STEP with Gmsh", False)
        self.outdir = entry(L, 23, "output folder", str(render_api.default_output_dir()))
        buttons(L, 24, [("Choose folder...", self.choose), ("Render (Ctrl+R)", self.run),
                        ("Every available program", self.run_all), ("Cancel (Esc)", self.cancel),
                        ("Open folder", lambda: open_path(self.outdir.get())), ("Open in the program", self.open_native)])
        self.preview = ImagePreview(self.right)
        self.preview.grid(row=0, column=0, sticky="nsew")
        self.right.rowconfigure(0, weight=4)
        self.files = self.table(1, ("file", "size"), (520, 100), 5)
        self.files.tree.bind("<Double-1>", lambda e: self.open_selected())
        self.logtext = tk.Text(self.right, height=7, wrap="word", font="TkFixedFont")
        self.logtext.grid(row=2, column=0, sticky="nsew", pady=(6, 0))
        self.right.rowconfigure(2, weight=1)
        self.last = None
        self.params = {}
        self.scene_changed()

    def key(self):
        title = self.scene.get()
        return next(k for k, s in SCENES.items() if s.title == title)

    def scene_changed(self, values=None):
        spec = SCENES[self.key()]
        self.summary.configure(text=spec.summary)
        for w in self.form.winfo_children():
            w.destroy()
        self.params = {}
        values = values or {}
        for row, p in enumerate(spec.params):
            default = values.get(p.name, p.default)
            if p.kind == "choice":
                self.params[p.name] = choice(self.form, row, p.label, p.choices, str(default))
            elif p.kind == "bool":
                self.params[p.name] = check(self.form, row, p.label, bool(default))
            elif p.kind in ("float", "int") and p.low is not None:
                self.params[p.name] = slider(self.form, row, p.label, p.low, p.high, float(default), lambda: None,
                                             integer=p.kind == "int")
            else:
                self.params[p.name] = entry(self.form, row, p.label, default if not isinstance(default, complex)
                                            else f"{default.real:g}{default.imag:+g}j")
        for key, (button, why) in self.backend_buttons.items():
            usable = str(button.cget("state")) != "disabled" and (not spec.two_d or key in ("matplotlib", "plotly"))
            button.configure(state="normal" if usable else "disabled")
        if spec.two_d:
            self.backend.set("matplotlib")

    def preset(self, key, values):
        self.scene.set(SCENES[key].title)
        self.scene_changed(values)

    def param_values(self):
        spec = SCENES[self.key()]
        return {p.name: parse_param(p, self.params[p.name].get()) for p in spec.params}

    def options(self):
        num = lambda var: float(var.get()) if var.get().strip() else None
        return render_api.RenderOptions(width=int(self.width.get()), height=int(self.height.get()),
                                        samples=int(self.samples.get()), azimuth=num(self.azimuth),
                                        elevation=num(self.elevation), zoom=self.zoom.get(),
                                        transparent=self.transparent.get(), labels=self.labels.get(),
                                        title=self.titles.get(), caption=self.titles.get(), gmsh=self.gmsh.get())

    def choose(self):
        path = filedialog.askdirectory(initialdir=self.outdir.get() or str(Path.home()))
        if path:
            self.outdir.set(path)
            settings = tools.load_settings()
            settings["output_dir"] = path
            tools.save_settings(settings)

    def run(self, backend=None):
        key, backend = self.key(), backend or self.backend.get()
        params, options, outdir = self.param_values(), self.options(), self.outdir.get()
        settings = tools.load_settings()

        def job(cancel):
            return render_api.render(key, backend, outdir, options, params, cancel=cancel, settings=settings)

        self.submit(f"render {key} with {backend}", job, {}, self.show, mode="thread")

    def run_all(self):
        spec = SCENES[self.key()]
        for key, (button, _) in self.backend_buttons.items():
            if str(button.cget("state")) != "disabled" and (not spec.two_d or key in ("matplotlib", "plotly")):
                self.run(key)

    def cancel(self):
        n = self.app.runner.cancel_owner(self)
        self.app.status(f"cancelled {n} job(s)")

    def show(self, result):
        self.last = result
        self.results = result
        if result.get("image"):
            self.preview.show(result["image"])
        self.files.fill([(f, f"{Path(f).stat().st_size / 1024:.0f} kB" if Path(f).exists() else "")
                         for f in result.get("files", [])])
        self.logtext.delete("1.0", "end")
        self.logtext.insert("end", f"{result['backend']}: {result['message']} ({result.get('seconds', 0):.1f} s)\n\n"
                            + (result.get("log") or "")[-4000:])
        self.app.log(f"render {result.get('scene')} with {result['backend']}: {result['message']}",
                     "ok" if result.get("ok") else "error")

    def open_selected(self):
        sel = self.files.tree.selection()
        if sel:
            open_path(self.files.tree.item(sel[0], "values")[0])

    def open_native(self):
        """Open the saved state in its program: ParaView (.pvsm), Blender (.blend) or FreeCAD (.FCStd)."""
        if not self.last:
            return
        files = self.last.get("files", [])
        for suffix, key, args in ((".pvsm", "paraview", ["--state"]), (".blend", "blender", []),
                                  (".FCStd", "freecad-gui", [])):
            target = next((f for f in files if f.endswith(suffix)), None)
            path = tools.find(key) if target else None
            if target and path:
                cmd = [path] + ([f"--state={target}"] if key == "paraview" else [target])
                subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                self.app.log(f"opened {Path(target).name} in {key}")
                return
        if files:
            open_path(files[0])


class BackendsPage(Page):
    title = "Programs and packages"
    intro = ("What this machine has, and what each is used for here. Blender and ParaView render; SALOME, FreeCAD and "
             "Gmsh export geometry. OpenFOAM, Elmer, Code_Saturne and FDS are detected and listed, but nothing here uses "
             "them: the integrals are complex contour integrals and algebraic geometry, not flow, structural or fire "
             "problems. A path set here is saved in your settings, outside the repository.")

    def build(self):
        L = self.left
        buttons(L, 0, [("Refresh (Ctrl+R)", self.run), ("Test the selected program", self.test),
                       ("Set path of selected...", self.set_path), ("Clear its path", self.clear_path)])
        ttk.Label(L, text="Environment variables override everything: GEOCUSP_BLENDER, GEOCUSP_PVBATCH, "
                          "GEOCUSP_SALOME, GEOCUSP_FREECAD, GEOCUSP_GMSH, ...", wraplength=320, justify="left",
                  style="Intro.TLabel").grid(row=1, column=0, columnspan=3, sticky="w", pady=(8, 0))
        self.out = self.table(0, ("program", "category", "status", "version", "location", "used for"),
                              (150, 80, 150, 80, 300, 330), 12)
        self.right.rowconfigure(0, weight=2)
        self.pk = self.table(1, ("package", "installed", "version", "used for"), (140, 80, 100, 400), 9)
        self.tool_keys = []
        self.run()

    def run(self):
        self.submit("detect programs", "geocusp.studio.tasks:tool_status", {}, self.show)

    def show(self, r):
        self.results = r
        self.tool_keys = [t["key"] for t in r["tools"]]
        self.out.fill([(t["name"], t["category"], t["status"], t["version"] or "", t["shown_path"], t["purpose"])
                       for t in r["tools"]])
        self.pk.fill([(p["package"], p["installed"], p["version"] or "", p["purpose"]) for p in r["packages"]])

    def selected_key(self):
        sel = self.out.tree.selection()
        if not sel:
            self.app.status("select a program first")
            return None
        return self.tool_keys[self.out.tree.index(sel[0])]

    def test(self):
        key = self.selected_key()
        backend = {"blender": "blender", "pvbatch": "paraview", "paraview": "paraview", "salome": "salome",
                   "freecad": "freecad", "freecad-gui": "freecad"}.get(key)
        if backend is None:
            self.app.status(f"{key}: detected only; there is nothing to test here")
            return
        outdir = Path(render_api.default_output_dir()) / "tests"
        options = render_api.RenderOptions(width=480, height=360, samples=8, timeout=600)

        def job(cancel):
            return render_api.render("octahedron", backend, outdir, options, cancel=cancel)

        self.submit(f"test {backend}", job, {}, lambda r: (self.app.log(f"test {backend}: {r['message']} "
                                                                        f"({r.get('seconds', 0):.1f} s)",
                                                                        "ok" if r["ok"] else "error"),
                                                           self.app.status(f"test {backend}: {r['message']}")),
                    mode="thread")

    def set_path(self):
        key = self.selected_key()
        if not key:
            return
        path = filedialog.askopenfilename(title=f"Path of {key}")
        if path:
            settings = tools.load_settings()
            settings.setdefault("tool_paths", {})[key] = path
            tools.save_settings(settings)
            self.run()

    def clear_path(self):
        key = self.selected_key()
        if key:
            settings = tools.load_settings()
            settings.get("tool_paths", {}).pop(key, None)
            tools.save_settings(settings)
            self.run()


class LedgerPage(Page):
    title = "Where the main theorem stands"
    intro = ("The ledger of what is still missing for the chain-level identity (Gate 6, condition 2), read from "
             "docs/GATE_6_PROOF.md, so it is always the current text.")
    controls_width = 220

    def build(self):
        buttons(self.left, 0, [("Reload (Ctrl+R)", self.run), ("Open the document", self.open_doc)])
        self.text = tk.Text(self.right, wrap="word", font="TkFixedFont")
        bar = ttk.Scrollbar(self.right, orient="vertical", command=self.text.yview)
        self.text.configure(yscrollcommand=bar.set)
        self.text.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=0, column=1, sticky="ns")
        self.right.rowconfigure(0, weight=1)
        self.run()

    def doc(self):
        return Path(__file__).resolve().parents[3] / "docs" / "GATE_6_PROOF.md"

    def run(self):
        path = self.doc()
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        if not path.exists():
            self.text.insert("end", "docs/GATE_6_PROOF.md is not available (installed without the documents).")
        else:
            body = path.read_text()
            start = body.find("*What is missing for condition 2")
            end = body.find("**So condition 2 with spacelike diagonals is not closed.**")
            end = body.find("\n\n", end) if end >= 0 else -1
            while end >= 0 and body[end + 2:].startswith(("Remaining", "In place", "- ")):
                end = body.find("\n\n", end + 2)          # the status paragraph and its two lists
            self.text.insert("end", body[start:end] if start >= 0 else body[:6000])
            self.results = {"ledger": body[start:end] if start >= 0 else ""}
        self.text.configure(state="disabled")

    def open_doc(self):
        if self.doc().exists():
            open_path(self.doc())
