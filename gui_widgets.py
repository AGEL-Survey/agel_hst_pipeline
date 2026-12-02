"""Reusable Tk widgets for hst_gui.py: embedded matplotlib figures, a log pane, remembered folders.

A FigureFrame with the standard navigation toolbar and a LogPane that colours warnings/errors.
"""
from __future__ import annotations

import os
import tkinter as tk
from tkinter import ttk

GREY = "#5a5a5a"

_LAST_DIR = {"path": ""}


def remember_dir(path: str) -> None:
    """Remember the folder of a chosen file/folder so the NEXT dialog opens there."""
    if not path:
        return
    p = os.path.expanduser(str(path))
    d = p if os.path.isdir(p) else os.path.dirname(p)
    if d and os.path.isdir(d):
        _LAST_DIR["path"] = d


def start_dir(current: str = "") -> str:
    """Where a dialog should open: the folder already in the field, else the last-used one, else home."""
    p = os.path.expanduser(str(current or ""))
    if p:
        d = p if os.path.isdir(p) else os.path.dirname(p)
        if d and os.path.isdir(d):
            return d
    return _LAST_DIR["path"] or os.path.expanduser("~")


class FigureFrame(ttk.Frame):
    """Embeds a matplotlib Figure (created without pyplot) with the standard navigation toolbar."""

    def __init__(self, master, placeholder="(nothing to show yet)", toolbar=True):
        super().__init__(master)
        self._toolbar = toolbar
        self.canvas = None
        self.toolbar = None
        self._click_cb = None
        self.placeholder = ttk.Label(self, text=placeholder, foreground=GREY)
        self.placeholder.pack(expand=True)

    def show(self, fig) -> None:
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        for w in self.winfo_children():
            w.destroy()
        self.canvas = FigureCanvasTkAgg(fig, master=self)
        if self._toolbar:
            self.toolbar = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
            self.toolbar.update()
            self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        if self._click_cb:
            self.canvas.mpl_connect("button_press_event", self._click_cb)
        self.canvas.draw()

    def clear(self, message: str = "(nothing to show yet)") -> None:
        for w in self.winfo_children():
            w.destroy()
        self.canvas = None
        self.toolbar = None
        ttk.Label(self, text=message, foreground=GREY).pack(expand=True)

    def redraw(self) -> None:
        if self.canvas is not None:
            self.canvas.draw_idle()


class LogPane(ttk.Frame):
    """Scrolling read-only log. Warnings are orange, failures red."""

    def __init__(self, master, height=9):
        super().__init__(master)
        font = ("Menlo", 9) if os.name != "nt" else ("Consolas", 9)
        self.text = tk.Text(self, height=height, wrap="word", state="disabled", font=font)
        sb = ttk.Scrollbar(self, command=self.text.yview)
        self.text.configure(yscrollcommand=sb.set)
        self.text.pack(side="left", fill="both", expand=True)
        sb.pack(side="right", fill="y")
        self.text.tag_configure("warn", foreground="#b36b00")
        self.text.tag_configure("err", foreground="#b00020")
        self.text.tag_configure("ok", foreground="#1b6e2d")

    def write(self, msg: str) -> None:
        low = msg.lower()
        if "failed" in low or "traceback" in low or "error" in low:
            tag = "err"
        elif "warn" in low:
            tag = "warn"
        elif "complete" in low or " pass " in low or "pass --" in low:
            tag = "ok"
        else:
            tag = None
        self.text.configure(state="normal")
        self.text.insert("end", msg + "\n", tag)
        self.text.see("end")
        self.text.configure(state="disabled")

    def clear(self) -> None:
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        self.text.configure(state="disabled")
