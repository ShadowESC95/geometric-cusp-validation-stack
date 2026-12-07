"""Widgets shared by the pages of the desktop window."""
from __future__ import annotations

import csv
import time
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

from ..solver_gui import Control

MONO = "TkFixedFont"


class Scrollable(ttk.Frame):
    """A vertically scrolling frame; put widgets in `.inner`."""

    def __init__(self, parent, width: int = 340):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, width=width, highlightthickness=0, borderwidth=0)
        bar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.columnconfigure(1, weight=1)
        self._window = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.configure(yscrollcommand=bar.set)
        self.canvas.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=0, column=1, sticky="ns")
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._window, width=e.width))
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.inner.bind_all(seq, self._wheel, add="+")

    def _wheel(self, event):
        widget = self.winfo_containing(event.x_root, event.y_root)
        while widget is not None and widget is not self:
            widget = widget.master
        if widget is None:
            return
        step = -1 if (getattr(event, "num", 0) == 4 or getattr(event, "delta", 0) > 0) else 1
        self.canvas.yview_scroll(step, "units")


class FigurePanel(ttk.Frame):
    """A matplotlib figure with its toolbar (zoom, pan, save)."""

    def __init__(self, parent, size=(6.4, 3.8), toolbar: bool = True):
        super().__init__(parent)
        self.figure = Figure(figsize=size, dpi=100, layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.figure, master=self)
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        if toolbar:
            bar = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
            bar.update()
            bar.pack(side="bottom", fill="x")

    def clear(self):
        self.figure.clear()

    def draw(self):
        self.canvas.draw_idle()


class ResultTable(ttk.Frame):
    """A table of results with copy (Ctrl+C) and CSV export (right click)."""

    def __init__(self, parent, columns=("Quantity", "Value"), widths=(260, 420), height: int = 8):
        super().__init__(parent)
        self.tree = ttk.Treeview(self, show="headings", height=height)
        ys = ttk.Scrollbar(self, orient="vertical", command=self.tree.yview)
        xs = ttk.Scrollbar(self, orient="horizontal", command=self.tree.xview)
        self.tree.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        self.tree.grid(row=0, column=0, sticky="nsew")
        ys.grid(row=0, column=1, sticky="ns")
        xs.grid(row=1, column=0, sticky="ew")
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.set_columns(columns, widths)
        menu = tk.Menu(self, tearoff=False)
        menu.add_command(label="Copy all rows", command=self.copy)
        menu.add_command(label="Save as CSV...", command=self.save_csv)
        self.tree.bind("<Button-3>", lambda e: menu.tk_popup(e.x_root, e.y_root))
        self.tree.bind("<Control-c>", lambda e: self.copy())

    def set_columns(self, columns, widths=None):
        self.columns = list(columns)
        self.tree.configure(columns=self.columns)
        for k, c in enumerate(self.columns):
            self.tree.heading(c, text=c)
            self.tree.column(c, width=(widths[k] if widths and k < len(widths) else 140), anchor="w", stretch=True)

    def fill(self, rows):
        self.tree.delete(*self.tree.get_children())
        for row in rows:
            self.tree.insert("", "end", values=[fmt(v) for v in row])

    def rows(self) -> list:
        return [self.tree.item(i, "values") for i in self.tree.get_children()]

    def copy(self):
        text = "\t".join(self.columns) + "\n" + "\n".join("\t".join(map(str, r)) for r in self.rows())
        self.clipboard_clear()
        self.clipboard_append(text)

    def save_csv(self):
        path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if path:
            with open(path, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(self.columns)
                w.writerows(self.rows())


def fmt(value, digits: int = 10) -> str:
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    if isinstance(value, complex):
        return f"{value.real:.{digits}g} {'-' if value.imag < 0 else '+'} {abs(value.imag):.{digits}g}i"
    if isinstance(value, (list, tuple)) and len(value) == 2 and all(isinstance(x, float) for x in value):
        return fmt(complex(*value), digits)
    if isinstance(value, (list, tuple)):
        return "(" + ", ".join(fmt(v, digits) for v in value) + ")"
    return str(value)


def flatten(data, prefix: str = "") -> list:
    """Nested results as (name, value) rows."""
    rows = []
    if isinstance(data, dict):
        for k, v in data.items():
            name = f"{prefix}{k}"
            if isinstance(v, dict):
                rows += flatten(v, name + " / ")
            elif isinstance(v, list) and v and isinstance(v[0], dict):
                for i, item in enumerate(v):
                    rows += flatten(item, f"{name}[{i}] / ")
            else:
                rows.append((name, v))
    else:
        rows.append((prefix or "value", data))
    return rows


class LogConsole(ttk.Frame):
    def __init__(self, parent, height: int = 6):
        super().__init__(parent)
        self.text = tk.Text(self, height=height, wrap="word", font=MONO, state="disabled", borderwidth=0)
        bar = ttk.Scrollbar(self, orient="vertical", command=self.text.yview)
        self.text.configure(yscrollcommand=bar.set)
        self.text.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=0, column=1, sticky="ns")
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.text.tag_configure("error", foreground="#b0281a")
        self.text.tag_configure("ok", foreground="#1d6b2f")

    def write(self, message: str, level: str = "info"):
        self.text.configure(state="normal")
        self.text.insert("end", time.strftime("%H:%M:%S  ") + message.rstrip() + "\n", level)
        self.text.see("end")
        self.text.configure(state="disabled")


class ImagePreview(ttk.Frame):
    """Shows an image file scaled to fit."""

    def __init__(self, parent):
        super().__init__(parent)
        self.label = ttk.Label(self, anchor="center", text="(no image yet)")
        self.label.pack(fill="both", expand=True)
        self.path = None
        self._photo = None
        self.bind("<Configure>", lambda e: self._refresh())

    def show(self, path):
        self.path = Path(path) if path else None
        self._refresh()

    def _refresh(self):
        if not self.path or not self.path.exists():
            self.label.configure(image="", text="(no image yet)")
            return
        w, h = max(self.winfo_width(), 100), max(self.winfo_height(), 100)
        try:
            from PIL import Image, ImageTk

            img = Image.open(self.path)
            img.thumbnail((w - 8, h - 8))
            self._photo = ImageTk.PhotoImage(img)
        except ImportError:
            photo = tk.PhotoImage(file=str(self.path))
            factor = max(1, int(max(photo.width() / w, photo.height() / h)) + 1)
            self._photo = photo.subsample(factor, factor)
        self.label.configure(image=self._photo, text="")


def slider(parent, row, label, low, high, value, on_change=lambda: None, digits=4, log=False, integer=False):
    return Control(parent, row, label, low, high, value, on_change, digits=digits, integer=integer, log=log)


def entry(parent, row, label, value, width: int = 16):
    var = tk.StringVar(value=str(value))
    ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=(0, 8), pady=2)
    ttk.Entry(parent, textvariable=var, width=width, font=MONO).grid(row=row, column=1, columnspan=2, sticky="ew",
                                                                      pady=2)
    return var


def choice(parent, row, label, values, value, on_change=None):
    var = tk.StringVar(value=value)
    ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=(0, 8), pady=2)
    box = ttk.Combobox(parent, textvariable=var, values=list(values), state="readonly")
    box.grid(row=row, column=1, columnspan=2, sticky="ew", pady=2)
    if on_change:
        box.bind("<<ComboboxSelected>>", lambda e: on_change())
    return var


def check(parent, row, label, value: bool, on_change=None):
    var = tk.BooleanVar(value=value)
    ttk.Checkbutton(parent, text=label, variable=var, command=on_change).grid(row=row, column=0, columnspan=3,
                                                                              sticky="w", pady=2)
    return var


def heading(parent, row, text):
    ttk.Label(parent, text=text, style="Section.TLabel").grid(row=row, column=0, columnspan=3, sticky="w",
                                                              pady=(10, 2))


def buttons(parent, row, specs):
    frame = ttk.Frame(parent)
    frame.grid(row=row, column=0, columnspan=3, sticky="ew", pady=(6, 2))
    out = []
    for k, (text, command) in enumerate(specs):
        b = ttk.Button(frame, text=text, command=command)
        b.grid(row=k // 2, column=k % 2, sticky="ew", padx=(0, 4), pady=2)
        frame.columnconfigure(k % 2, weight=1)
        out.append(b)
    return out
