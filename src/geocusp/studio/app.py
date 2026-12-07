"""Cusp Studio: one window for the solver pages, the newer results, the n-dimensional explorer and the renders."""
from __future__ import annotations

import argparse
import json
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from tkinter import font as tkfont

from .. import solver_gui
from ..render import tools
from . import explorer, pages
from .jobs import JobRunner
from .widgets import LogConsole


class LegacyPages(solver_gui.SolverApp):
    """The pages of the original solver window, built on demand inside the studio."""

    def __init__(self, root):                               # no window of its own: the studio places the pages
        self.root = root
        self.pending = {}
        self.results = {}
        style = ttk.Style(root)
        self.big_font = tkfont.nametofont(solver_gui.MONO).copy()
        self.big_font.configure(size=16)
        style.configure("Big.TLabel", font=self.big_font)
        style.configure("Cap.TLabel", foreground=solver_gui.GREY, font=("TkDefaultFont", 8))
        style.configure("Treeview", font=solver_gui.MONO, rowheight=24)
        self.figures = {}
        self.current = None

    def figure(self, parent, row, size):
        fig, canvas = super().figure(parent, row, size)
        self.figures.setdefault(self.current, []).append(fig)
        return fig, canvas


LEGACY = {"functional": ("build_functional", "update_functional"), "edge": ("build_edge", "update_edge"),
          "contour": ("build_contour", None), "position": ("build_position", None),
          "cd": ("build_cd", "update_cd"), "rim": ("build_rim", "update_rim")}

SECTIONS = [
    ("Functionals and the edge", [("functional", "Functional solver"), ("edge", "Lorentzian edge chain"),
                                  ("poles", "Quarter-strip rule")]),
    ("Double pole and regulators", [("double", "Double pole, three ways"), ("mass", "Coulomb mass"),
                                    ("timelike", "Timelike with a mass")]),
    ("Spaces, 1D to nD", [("explorer", "n-dimensional explorer"), ("contour", "Integration contour"),
                          ("position", "Position space")]),
    ("Geometry and cycles", [("fans", "Fans and the global space"), ("cycles", "Cycles and orientation")]),
    ("Earlier programme", [("cd", "CD weight at a point"), ("rim", "Rim collision explorer")]),
    ("Figures and programs", [("render", "Render studio"), ("backends", "Programs and packages")]),
    ("Status", [("ledger", "Where the theorem stands")]),
]

PAGE_CLASSES = {"poles": pages.QuarterStripPage, "double": pages.DoublePolePage, "mass": pages.MassPage,
                "timelike": pages.TimelikePage, "fans": pages.GeometryPage, "cycles": pages.CyclesPage,
                "render": pages.RenderPage, "backends": pages.BackendsPage, "ledger": pages.LedgerPage,
                "explorer": explorer.ExplorerPage}

FONTS = ("TkDefaultFont", "TkTextFont", "TkFixedFont", "TkMenuFont", "TkHeadingFont", "TkCaptionFont",
         "TkSmallCaptionFont", "TkIconFont", "TkTooltipFont")


class StudioApp:
    def __init__(self, root: tk.Tk, start_page: str | None = None):
        self.root = root
        self.settings = tools.load_settings()
        root.title("Cusp Studio")
        sw, sh = root.winfo_screenwidth(), root.winfo_screenheight()
        root.geometry(self.settings.get("geometry") or f"{min(1500, sw - 60)}x{min(940, sh - 80)}")
        root.minsize(min(1000, sw - 40), min(640, sh - 80))
        self.style = ttk.Style(root)
        theme = self.settings.get("theme", "clam")
        if theme in self.style.theme_names():
            self.style.theme_use(theme)
        self._base_fonts = {n: tkfont.nametofont(n).cget("size") for n in FONTS if n in tkfont.names()}
        self.font_delta = 0
        self.change_font(int(self.settings.get("font_delta", 0)))
        self._styles()
        self.runner = JobRunner(root, on_change=self._jobs_changed)
        self.legacy = LegacyPages(root)
        self.pages, self.titles, self.current = {}, {}, None
        self._menu()
        self._layout()
        self._keys()
        root.protocol("WM_DELETE_WINDOW", self.quit)
        all_keys = [k for _, items in SECTIONS for k, _ in items]
        start = start_page if start_page in all_keys else self.settings.get("last_page", "functional")
        self.show_page(start if start in all_keys else "functional")
        self.log("Cusp Studio ready. Ctrl+R runs the page, Esc cancels its jobs, Ctrl+S saves its figure, "
                 "Ctrl+E exports its results.")

    # -- layout
    def _styles(self):
        base = tkfont.nametofont("TkDefaultFont")
        self.style.configure("PageTitle.TLabel", font=(base.cget("family"), abs(base.cget("size")) + 5, "bold"))
        self.style.configure("Section.TLabel", font=(base.cget("family"), abs(base.cget("size")) + 1, "bold"))
        self.style.configure("Intro.TLabel", foreground="#555555")
        self.style.configure("Status.TLabel", foreground="#333333")

    def _menu(self):
        bar = tk.Menu(self.root)
        file = tk.Menu(bar, tearoff=False)
        file.add_command(label="Export results of this page...", accelerator="Ctrl+E", command=self.export_results)
        file.add_command(label="Save figure of this page...", accelerator="Ctrl+S", command=self.save_figure)
        file.add_command(label="Open the render folder", command=self.open_render_folder)
        file.add_separator()
        file.add_command(label="Quit", accelerator="Ctrl+Q", command=self.quit)
        run = tk.Menu(bar, tearoff=False)
        run.add_command(label="Run this page", accelerator="Ctrl+R", command=self.run_page)
        run.add_command(label="Cancel this page's jobs", accelerator="Esc", command=self.cancel_page)
        run.add_command(label="Cancel all jobs", command=lambda: self.status(f"cancelled {self.runner.cancel_all()} job(s)"))
        view = tk.Menu(bar, tearoff=False)
        view.add_command(label="Larger text", accelerator="Ctrl+=", command=lambda: self.change_font(1))
        view.add_command(label="Smaller text", accelerator="Ctrl+-", command=lambda: self.change_font(-1))
        view.add_command(label="Show or hide the log", accelerator="F12", command=self.toggle_log)
        themes = tk.Menu(view, tearoff=False)
        for t in self.style.theme_names():
            themes.add_command(label=t, command=lambda t=t: self.set_theme(t))
        view.add_cascade(label="Theme", menu=themes)
        go = tk.Menu(bar, tearoff=False)
        for section, items in SECTIONS:
            for key, title in items:
                go.add_command(label=f"{section}: {title}", command=lambda k=key: self.show_page(k))
        help_ = tk.Menu(bar, tearoff=False)
        help_.add_command(label="Guide (docs/STUDIO.md)", command=self.open_guide)
        help_.add_command(label="About", command=self.about)
        for label, menu in (("File", file), ("Run", run), ("View", view), ("Go", go), ("Help", help_)):
            bar.add_cascade(label=label, menu=menu)
        self.root.configure(menu=bar)

    def _layout(self):
        self.outer = ttk.PanedWindow(self.root, orient="horizontal")
        self.outer.pack(fill="both", expand=True)
        nav = ttk.Frame(self.outer, padding=(6, 6, 0, 6))
        self.nav = ttk.Treeview(nav, show="tree", selectmode="browse")
        self.nav.pack(fill="both", expand=True)
        for section, items in SECTIONS:
            sid = self.nav.insert("", "end", text=section, open=True)
            for key, title in items:
                self.nav.insert(sid, "end", iid=key, text=title)
                self.titles[key] = title
        self.nav.bind("<<TreeviewSelect>>", self._nav_selected)
        self.outer.add(nav, weight=0)
        self.right = ttk.PanedWindow(self.outer, orient="vertical")
        self.content = ttk.Frame(self.right)
        self.content.rowconfigure(0, weight=1)
        self.content.columnconfigure(0, weight=1)
        self.right.add(self.content, weight=5)
        self.logbox = LogConsole(self.right, height=6)
        self.right.add(self.logbox, weight=1)
        self.log_visible = True
        self.outer.add(self.right, weight=1)
        status = ttk.Frame(self.root, padding=(8, 2))
        status.pack(fill="x", side="bottom")
        self.status_label = ttk.Label(status, text="", style="Status.TLabel")
        self.status_label.pack(side="left")
        ttk.Button(status, text="Cancel page jobs", command=self.cancel_page).pack(side="right")
        self.jobs_label = ttk.Label(status, text="no jobs running", style="Status.TLabel")
        self.jobs_label.pack(side="right", padx=8)
        self.progress = ttk.Progressbar(status, mode="indeterminate", length=140)
        self.progress.pack(side="right", padx=8)

    def _keys(self):
        r = self.root
        for seq, fn in (("<Control-r>", self.run_page), ("<Escape>", self.cancel_page), ("<Control-s>", self.save_figure),
                        ("<Control-e>", self.export_results), ("<Control-q>", self.quit), ("<F12>", self.toggle_log),
                        ("<Control-equal>", lambda: self.change_font(1)), ("<Control-plus>", lambda: self.change_font(1)),
                        ("<Control-minus>", lambda: self.change_font(-1))):
            r.bind_all(seq, lambda e, fn=fn: fn())

    # -- pages
    def _nav_selected(self, _):
        sel = self.nav.selection()
        if sel and sel[0] in self.titles and sel[0] != self.current:
            self.show_page(sel[0])

    def _make(self, key):
        if key in LEGACY:
            frame = ttk.Frame(self.content, padding=12)
            frame.columnconfigure(1, weight=1)
            frame.rowconfigure(0, weight=1)
            builder, updater = LEGACY[key]
            self.legacy.current = key
            getattr(self.legacy, builder)(frame)
            if updater:
                getattr(self.legacy, updater)()
            return frame
        return PAGE_CLASSES[key](self, self.content)

    def show_page(self, key: str):
        if key not in self.titles:
            return
        if self.current in self.pages:
            self.pages[self.current].grid_remove()
        if key not in self.pages:
            try:
                self.pages[key] = self._make(key)
            except Exception as error:                      # show the problem instead of a blank page
                import traceback

                frame = ttk.Frame(self.content, padding=20)
                ttk.Label(frame, text=f"This page could not be built: {error}", wraplength=800).pack(anchor="w")
                self.pages[key] = frame
                self.log(traceback.format_exc(), "error")
        self.pages[key].grid(row=0, column=0, sticky="nsew")
        self.current = key
        if self.nav.selection() != (key,):
            self.nav.selection_set(key)
            self.nav.see(key)
        self.status(self.titles[key])

    @property
    def page(self):
        return self.pages.get(self.current)

    # -- actions
    def log(self, message: str, level: str = "info"):
        self.logbox.write(message, level)

    def status(self, message: str):
        self.status_label.configure(text=message)

    def _jobs_changed(self, jobs):
        if jobs:
            self.jobs_label.configure(text=f"{len(jobs)} job(s): " + ", ".join(j.label for j in jobs)[:90])
            self.progress.start(12)
        else:
            self.jobs_label.configure(text="no jobs running")
            self.progress.stop()

    def run_page(self):
        page = self.page
        if isinstance(page, pages.Page):
            page.run()
        else:
            self.status("this page updates as you move its controls")

    def cancel_page(self):
        page = self.page
        n = self.runner.cancel_owner(page) if page is not None else 0
        self.status(f"cancelled {n} job(s)" if n else "no jobs of this page are running")

    def _figures(self):
        page = self.page
        if isinstance(page, pages.Page):
            return page.figures()
        return self.legacy.figures.get(self.current, [])

    def save_figure(self):
        figs = self._figures()
        if not figs:
            self.status("this page has no figure")
            return
        path = filedialog.asksaveasfilename(defaultextension=".png", initialfile=f"{self.current}.png",
                                            filetypes=[("PNG", "*.png"), ("SVG", "*.svg"), ("PDF", "*.pdf")])
        if not path:
            return
        p = Path(path)
        for k, fig in enumerate(figs):
            target = p if k == 0 else p.with_name(f"{p.stem}-{k + 1}{p.suffix}")
            fig.savefig(target, dpi=200)
        self.log(f"saved {len(figs)} figure(s) to {p.parent}", "ok")

    def export_results(self):
        page = self.page
        data = page.export() if isinstance(page, pages.Page) else self.legacy.results
        if not data:
            self.status("nothing to export yet: run the page first")
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", initialfile=f"{self.current}.json",
                                            filetypes=[("JSON", "*.json")])
        if path:
            from .tasks import plain

            Path(path).write_text(json.dumps(plain(data), indent=1, default=str))
            self.log(f"exported results to {path}", "ok")

    def open_render_folder(self):
        from ..render.api import default_output_dir

        folder = default_output_dir()
        folder.mkdir(parents=True, exist_ok=True)
        pages.open_path(folder)

    def open_guide(self):
        guide = Path(__file__).resolve().parents[3] / "docs" / "STUDIO.md"
        if guide.exists():
            pages.open_path(guide)
        else:
            self.status("docs/STUDIO.md is not available")

    def about(self):
        messagebox.showinfo("Cusp Studio", "Cusp Studio: the four-point light-like Wilson loop with a Lagrangian "
                            "insertion, the unit-circle rule for the cusp anomalous dimension, and the geometry behind "
                            "it. All numbers are computed by the geocusp package in this repository.")

    def set_theme(self, name: str):
        self.style.theme_use(name)
        self._styles()
        self.settings["theme"] = name

    def change_font(self, delta: int):
        self.font_delta = max(-4, min(10, self.font_delta + delta))
        for name, size in self._base_fonts.items():
            f = tkfont.nametofont(name)
            f.configure(size=size + self.font_delta if size >= 0 else size - self.font_delta)
        if hasattr(self, "style"):
            self._styles()

    def toggle_log(self):
        if self.log_visible:
            self.right.forget(self.logbox)
        else:
            self.right.add(self.logbox, weight=1)
        self.log_visible = not self.log_visible

    def quit(self):
        settings = tools.load_settings()
        settings.update({"geometry": self.root.geometry(), "last_page": self.current, "font_delta": self.font_delta,
                         "theme": self.style.theme_use()})
        try:
            tools.save_settings(settings)
        except OSError:
            pass
        self.runner.shutdown()
        self.root.destroy()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="geocusp-studio", description="Cusp Studio: the desktop window.")
    parser.add_argument("--page", help="open this page first")
    parser.add_argument("--list-pages", action="store_true")
    args = parser.parse_args(argv)
    if args.list_pages:
        for section, items in SECTIONS:
            print(section)
            for key, title in items:
                print(f"  {key:11s} {title}")
        return 0
    try:
        root = tk.Tk()
    except tk.TclError as error:
        print(f"No display is available for the window ({error}). The render command works without one: "
              "geocusp-render.", file=sys.stderr)
        return 1
    StudioApp(root, args.page)
    root.mainloop()
    return 0


if __name__ == "__main__":
    sys.exit(main())
