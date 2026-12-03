#!/usr/bin/env python
"""hst_gui.py -- a small graphical front end for the HST pipeline.

    python hst_gui.py                       # uses $AGEL_HST_SETTINGS or ./pipeline_settings.yaml
    python hst_gui.py --settings /path/to/pipeline_settings.yaml --parent-catalogue /path/to/Parent_Catalogue.csv

A start-up window asks for every path (settings file, parent catalogue, data directory and the optional
folders / CSVs), writes them into the settings file's `paths:` block and restarts with --settings and
--parent-catalogue. Passing both flags skips the window. Last session's choices are remembered in
~/.hst_pipeline_gui.json and pre-fill it.

Tabs
  1 Batch         the batch tracker as a table; run the next N pending / selected / re-run / remake stamps
  2 Target        one target: coordinates (catalogue vs CSV vs pinned -- a pin sets `source: user`, the only
                  setting under which the pipeline keeps a hand-edited position), exposures (used / excluded /
                  rejected), products, compliance, the latest stamp, and the per-target reduction parameters
                  (driz_cr grow, N=2 L.A.Cosmic switch, pairwise k / robust sigma / protection / band defaults,
                  pixfrac, cutout size) read from and saved to its pipeline_config.yaml
  3 Stamp tuner   live preview (same linear stretch as the stamp) of the colour limits -- or, for a one-filter
                  target, the two greyscale panels' gray1 / gray2 limits -- plus the skip flag; saves to
                  postage_stamp_config.csv
  4 Settings      read-only view of the settings in force, including the code defaults of the reduction

The GUI contains no science. It reads the files the pipeline writes (tracker, stamp config, each
target's pipeline_config.yaml and products) and runs `batch_runner.py` / `hst_products.py` as
subprocesses, streaming their status lines into the log pane. Every file it edits is backed up first
(MAIN_DIR/.gui_backups/) and the complete output of each run is kept in MAIN_DIR/gui_logs/.
Heavy work runs in a worker thread; the log pane has a Cancel button and the window stays responsive.
"""
from __future__ import annotations

import argparse
import os
import queue
import subprocess
import sys
import threading
import traceback
try:
    import tkinter as tk
except ImportError:                                                    # pragma: no cover
    raise SystemExit('hst_gui.py needs Tkinter (bundled with python.org / conda Python; on Debian/Ubuntu: '
                     'sudo apt install python3-tk).')
from pathlib import Path
from tkinter import messagebox, simpledialog, ttk
from typing import Callable, List, Optional

import numpy as np

import config
import gui_backend as gb
from gui_widgets import FigureFrame, GREY, LogPane

STATUS_COLOURS = {'complete': '#1b6e2d', 'failed': '#b00020', 'bad_data': '#b00020', 'pending': '#5a5a5a',
                  'running': '#1f4e79'}


def open_path(path) -> None:
    """Open a file or folder with the system's default application."""
    p = str(path)
    if sys.platform == 'darwin':
        subprocess.Popen(['open', p])
    elif os.name == 'nt':
        os.startfile(p)                                                # noqa: S606
    else:
        subprocess.Popen(['xdg-open', p])


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title('AGEL HST pipeline')
        self.geometry('1500x950')
        self.minsize(1100, 700)
        self.msgq: 'queue.Queue' = queue.Queue()
        self.busy = False
        self.runner: Optional[gb.Runner] = None
        self.target_var = tk.StringVar()
        self.tuner_target = tk.StringVar()
        self._build()
        self.after(100, self._poll)
        self.refresh_tracker()

    # ── layout ────────────────────────────────────────────────────────────────
    def _build(self):
        menu = tk.Menu(self)
        fm = tk.Menu(menu, tearoff=0)
        fm.add_command(label='Reload tracker', command=self.refresh_tracker)
        fm.add_command(label='Open data folder', command=lambda: open_path(gb.main_dir()))
        fm.add_command(label='Open settings file', command=lambda: open_path(config.SETTINGS_PATH))
        fm.add_separator()
        fm.add_command(label='Quit', command=self.destroy)
        menu.add_cascade(label='File', menu=fm)
        rm = tk.Menu(menu, tearoff=0)
        rm.add_command(label='Cancel running task', command=self.cancel)
        menu.add_cascade(label='Run', menu=rm)
        hm = tk.Menu(menu, tearoff=0)
        hm.add_command(label='About', command=lambda: messagebox.showinfo(
            'About', 'Front end for the AGEL HST pipeline.\nIt only reads/edits the pipeline\'s own files '
                     'and runs its command-line tools; see the module docstring of hst_gui.py.'))
        menu.add_cascade(label='Help', menu=hm)
        self.config(menu=menu)

        paned = ttk.PanedWindow(self, orient='vertical')
        paned.pack(fill='both', expand=True)
        top = ttk.Frame(paned)
        paned.add(top, weight=5)
        self.nb = ttk.Notebook(top)
        self.nb.pack(fill='both', expand=True)
        bottom = ttk.Frame(paned)
        paned.add(bottom, weight=1)
        bar = ttk.Frame(bottom)
        bar.pack(fill='x')
        self.progress = ttk.Progressbar(bar, mode='indeterminate', length=200)
        self.progress.pack(side='left', padx=4, pady=2)
        self.status = ttk.Label(bar, text='Ready.', foreground=GREY)
        self.status.pack(side='left', padx=6)
        ttk.Button(bar, text='Cancel', command=self.cancel).pack(side='right', padx=4)
        ttk.Button(bar, text='Clear log', command=lambda: self.log.clear()).pack(side='right', padx=4)
        self.log = LogPane(bottom, height=10)
        self.log.pack(fill='both', expand=True)

        self.tab_batch = ttk.Frame(self.nb)
        self.tab_target = ttk.Frame(self.nb)
        self.tab_tuner = ttk.Frame(self.nb)
        self.tab_settings = ttk.Frame(self.nb)
        self.nb.add(self.tab_batch, text='1  Batch')
        self.nb.add(self.tab_target, text='2  Target')
        self.nb.add(self.tab_tuner, text='3  Stamp tuner')
        self.nb.add(self.tab_settings, text='4  Settings')
        self._tab_batch()
        self._tab_target()
        self._tab_tuner()
        self._tab_settings()

    @staticmethod
    def _btn(parent, text, cmd, **kw):
        b = ttk.Button(parent, text=text, command=cmd, **kw)
        b.pack(side='left', padx=3, pady=3)
        return b

    # ── background tasks ──────────────────────────────────────────────────────
    def write(self, msg: str):
        self.log.write(msg)

    def _poll(self):
        try:
            while True:
                kind, payload = self.msgq.get_nowait()
                if kind == 'log':
                    self.write(payload)
                elif kind == 'done':
                    fn, ok = payload
                    self.busy = False
                    self.progress.stop()
                    self.status.configure(text='Ready.' if ok else 'Finished with errors -- see log.')
                    if fn:
                        try:
                            fn(ok)
                        except Exception:                                  # noqa: BLE001
                            self.write('GUI error:\n' + traceback.format_exc())
        except queue.Empty:
            pass
        self.after(100, self._poll)

    def cancel(self):
        if self.busy and self.runner:
            self.write('Cancelling ... (the current command is terminated)')
            self.runner.cancel()

    def run_commands(self, label: str, commands: List[list], done: Optional[Callable] = None):
        """Run pipeline commands one after another in a worker thread; stream their status lines."""
        if self.busy:
            messagebox.showinfo('Busy', 'A task is already running.')
            return
        self.busy = True
        self.status.configure(text=label + ' ...')
        self.progress.start(15)
        self.runner = gb.Runner(lambda m: self.msgq.put(('log', m)))

        def work():
            ok = True
            try:
                for cmd in commands:
                    rc = self.runner.run(cmd)
                    if rc != 0:
                        ok = False
                        if self.runner._cancel.is_set():
                            break
            except Exception as exc:                                       # noqa: BLE001
                ok = False
                self.msgq.put(('log', f'FAILED: {type(exc).__name__}: {exc}'))
            self.msgq.put(('done', (done, ok)))
        threading.Thread(target=work, daemon=True).start()

    # ── 1  Batch ──────────────────────────────────────────────────────────────
    def _tab_batch(self):
        t = self.tab_batch
        bar = ttk.Frame(t)
        bar.pack(fill='x', padx=4, pady=4)
        ttk.Label(bar, text='Proposal').pack(side='left')
        self.f_prop = ttk.Combobox(bar, width=8, state='readonly',
                                   values=['all'] + sorted({p for p, _, _ in config.ALL_PROPOSALS}))
        self.f_prop.set('all')
        self.f_prop.pack(side='left', padx=(2, 10))
        ttk.Label(bar, text='Status').pack(side='left')
        self.f_status = ttk.Combobox(bar, width=10, state='readonly',
                                     values=['all', 'pending', 'complete', 'failed', 'bad_data', 'running'])
        self.f_status.set('all')
        self.f_status.pack(side='left', padx=(2, 10))
        ttk.Label(bar, text='Search').pack(side='left')
        self.f_text = tk.StringVar()
        e = ttk.Entry(bar, textvariable=self.f_text, width=22)
        e.pack(side='left', padx=(2, 10))
        for w in (self.f_prop, self.f_status):
            w.bind('<<ComboboxSelected>>', lambda ev: self.refresh_tracker())
        e.bind('<KeyRelease>', lambda ev: self.refresh_tracker())
        self._btn(bar, 'Reload', self.refresh_tracker)
        self.counts = ttk.Label(bar, text='', foreground=GREY)
        self.counts.pack(side='right', padx=8)

        cols = ('proposal', 'target', 'filters', 'status', 'batch', 'completed', 'notes')
        fr = ttk.Frame(t)
        fr.pack(fill='both', expand=True, padx=4)
        self.tree = ttk.Treeview(fr, columns=cols, show='headings', selectmode='extended')
        widths = {'proposal': 70, 'target': 190, 'filters': 110, 'status': 80, 'batch': 60, 'completed': 160, 'notes': 600}
        for c in cols:
            self.tree.heading(c, text=c)
            self.tree.column(c, width=widths[c], anchor='w')
        sb = ttk.Scrollbar(fr, command=self.tree.yview)
        self.tree.configure(yscrollcommand=sb.set)
        self.tree.pack(side='left', fill='both', expand=True)
        sb.pack(side='right', fill='y')
        for st, col in STATUS_COLOURS.items():
            self.tree.tag_configure(st, foreground=col)
        self.tree.bind('<Double-1>', lambda ev: self.open_selected_in_target())

        act = ttk.Frame(t)
        act.pack(fill='x', padx=4, pady=4)
        ttk.Label(act, text='Next').pack(side='left')
        self.n_next = tk.IntVar(value=5)
        ttk.Spinbox(act, from_=1, to=50, textvariable=self.n_next, width=4).pack(side='left', padx=2)
        self._btn(act, 'Run next N pending', self.run_next)
        self._btn(act, 'Run selected', lambda: self.run_selected(rerun=False))
        self._btn(act, 'Re-run selected', lambda: self.run_selected(rerun=True))
        self._btn(act, 'Remake stamps (selected)', self.remake_stamps)
        self._btn(act, 'Seed tracker (proposal)', self.seed_tracker)
        self._btn(act, 'Open in Target tab', self.open_selected_in_target)
        ttk.Label(t, foreground=GREY, wraplength=1400, justify='left',
                  text='Raw data must already be in HST/{filter}/{pid}_{filter}/ (any older-layout folders moved, MAST '
                       'compared with disk) before a target is run. "Run selected" only processes pending rows; '
                       '"Re-run" also re-processes complete/failed ones.').pack(anchor='w', padx=6, pady=(0, 4))

    def refresh_tracker(self):
        df = gb.load_tracker()
        self.counts.configure(text='   '.join(f'{k}: {v}' for k, v in gb.status_counts(df).items()))
        p, s, q = self.f_prop.get(), self.f_status.get(), self.f_text.get().strip().lower()
        if p != 'all':
            df = df[df['proposal_id'] == p]
        if s != 'all':
            df = df[df['status'] == s]
        if q:
            df = df[df['objname'].str.lower().str.contains(q, regex=False)]
        self.tree.delete(*self.tree.get_children())
        for i, r in df.iterrows():
            self.tree.insert('', 'end', iid=str(i), tags=(r['status'],),
                             values=(r['proposal_id'], r['objname'], r['filters'], r['status'], r['batch_number'],
                                     r['completed_at'], r['notes'] or r['raw_data_source']))
        self.target_choices = gb.all_targets()
        self.cb_target['values'] = self.target_choices
        self.cb_tuner['values'] = self.target_choices

    def _selected_rows(self):
        return [self.tree.item(i, 'values') for i in self.tree.selection()]

    def _confirm_run(self, what, rows) -> bool:
        names = ', '.join(r[1] for r in rows[:8]) + (f' ... (+{len(rows) - 8})' if len(rows) > 8 else '')
        return messagebox.askyesno('Confirm', f'{what} for {len(rows)} target(s)?\n\n{names}\n\n'
                                              'This rewrites those targets\' output files.')

    def run_next(self):
        pid = self.f_prop.get()
        if pid == 'all':
            messagebox.showinfo('Choose a proposal', 'Pick a proposal in the filter first.')
            return
        n = int(self.n_next.get())
        df = gb.load_tracker()
        pend = df[(df['proposal_id'] == pid) & (df['status'] == 'pending')].head(n)
        if pend.empty:
            messagebox.showinfo('Nothing to do', f'No pending targets for {pid}.')
            return
        rows = [(r['proposal_id'], r['objname']) for _, r in pend.iterrows()]
        if not self._confirm_run(f'Run the next {len(rows)} pending', [(a, b) for a, b in rows]):
            return
        self.run_commands('Batch', [gb.batch_cmd(pid, targets=[r[1] for r in rows])],
                          lambda ok: self.refresh_tracker())

    def run_selected(self, rerun: bool):
        rows = self._selected_rows()
        if not rows:
            messagebox.showinfo('Select rows', 'Select one or more rows first.')
            return
        if not self._confirm_run('Re-run' if rerun else 'Run', rows):
            return
        by_pid = {}
        for r in rows:
            by_pid.setdefault(r[0], []).append(r[1])
        cmds = [gb.batch_cmd(pid, targets=t, rerun=rerun) for pid, t in by_pid.items()]
        self.run_commands('Re-run' if rerun else 'Run', cmds, lambda ok: self.refresh_tracker())

    def remake_stamps(self):
        rows = self._selected_rows()
        if not rows:
            messagebox.showinfo('Select rows', 'Select one or more rows first.')
            return
        cmds = [gb.products_cmd(r[1], r[0], '3') for r in rows]
        self.run_commands('Stamps', cmds, lambda ok: self.refresh_tracker())

    def seed_tracker(self):
        pid = self.f_prop.get()
        if pid == 'all':
            messagebox.showinfo('Choose a proposal', 'Pick a proposal in the filter first.')
            return
        if messagebox.askyesno('Seed tracker', f'Add every target of proposal {pid} missing from the tracker as '
                                               'a pending row?'):
            self.run_commands('Seed', [gb.batch_cmd(pid, seed=True)], lambda ok: self.refresh_tracker())

    def open_selected_in_target(self):
        rows = self._selected_rows()
        if rows:
            self.target_var.set(rows[0][1])
            self.nb.select(self.tab_target)
            self.load_target()

    # ── 2  Target ─────────────────────────────────────────────────────────────
    def _tab_target(self):
        t = self.tab_target
        bar = ttk.Frame(t)
        bar.pack(fill='x', padx=4, pady=4)
        ttk.Label(bar, text='Target').pack(side='left')
        self.cb_target = ttk.Combobox(bar, textvariable=self.target_var, width=26, values=[])
        self.cb_target.pack(side='left', padx=4)
        self.cb_target.bind('<<ComboboxSelected>>', lambda ev: self.load_target())
        self.cb_target.bind('<Return>', lambda ev: self.load_target())
        self._btn(bar, 'Load', self.load_target)
        self._btn(bar, 'Open folder', lambda: self._open_target('.'))
        self._btn(bar, 'Open README', lambda: self._open_target('README.md'))
        self._btn(bar, 'Remake stamp', lambda: self._run_target_cmd('3', 'Stamp'))
        self._btn(bar, 'Rebuild cutouts + stamp', lambda: self._run_target_cmd('13', 'Cutouts + stamp'))
        self._btn(bar, 'Reprocess everything', self.reprocess_target)

        body = ttk.PanedWindow(t, orient='horizontal')
        body.pack(fill='both', expand=True)
        left = ttk.Frame(body, width=620)
        body.add(left, weight=2)
        right = ttk.Frame(body)
        body.add(right, weight=3)

        self.info = tk.Text(left, height=9, wrap='word', font=('Menlo', 10) if os.name != 'nt' else ('Consolas', 10))
        self.info.pack(fill='x', padx=4)
        self.info.configure(state='disabled')
        # The left column is a notebook so the exposure table and its Exclude / Include buttons are always
        # visible (stacked under the settings boxes they fell off the bottom of a normal-height window).
        lnb = ttk.Notebook(left)
        lnb.pack(fill='both', expand=True, padx=4, pady=2)
        ex_tab = ttk.Frame(lnb)
        set_tab = ttk.Frame(lnb)
        lnb.add(ex_tab, text='Exposures')
        lnb.add(set_tab, text='Stamp centre + reduction parameters')
        cb = ttk.LabelFrame(set_tab, text='Stamp centre')
        cb.pack(fill='x', padx=4, pady=4)
        ttk.Label(cb, foreground=GREY, wraplength=580, justify='left',
                  text='The pipeline uses (1) coordinates pinned in the target\'s pipeline_config.yaml, else (2) the '
                       'parent catalogue, else (3) the proposal CSV. Pin the one that sits on the lens, then rebuild '
                       'cutouts + stamp.').pack(anchor='w', padx=4, pady=2)
        row = ttk.Frame(cb)
        row.pack(fill='x')
        self._btn(row, 'Pin catalogue', lambda: self.pin('catalogue'))
        self._btn(row, 'Pin proposal CSV', lambda: self.pin('csv'))
        self._btn(row, 'Pin measured peak', lambda: self.pin('peak'))

        rp = ttk.LabelFrame(set_tab, text='Reduction parameters (this target, pipeline_config.yaml)')
        rp.pack(fill='x', padx=4, pady=4)
        self.rvars = {}
        for i, (path, label, kind) in enumerate(gb.REDUCTION_PARAMS):
            ttk.Label(rp, text=label).grid(row=i, column=0, sticky='w', padx=4, pady=1)
            if kind is bool:
                v = tk.BooleanVar()
                ttk.Checkbutton(rp, variable=v).grid(row=i, column=1, sticky='w')
            else:
                v = tk.StringVar()
                ttk.Entry(rp, textvariable=v, width=10).grid(row=i, column=1, sticky='w')
            self.rvars[path] = (v, kind)
        rb = ttk.Frame(rp)
        rb.grid(row=len(gb.REDUCTION_PARAMS), column=0, columnspan=2, sticky='w', pady=3)
        self._btn(rb, 'Save parameters', self.save_reduction)
        self._btn(rb, 'Save + re-reduce', lambda: self.save_reduction(rerun=True))
        ttk.Label(rp, foreground=GREY, wraplength=580, justify='left',
                  text='Code defaults: grow 3, k 5 robust + protection 5; F606W follows the September pairwise '
                       '(k 4, plain sigma, no protection) while "use the per-filter defaults" is on. Changes apply '
                       'on the next reduction of the target; stamp limits are edited in the Stamp tuner tab.'
                  ).grid(row=len(gb.REDUCTION_PARAMS) + 1, column=0, columnspan=2, sticky='w', padx=4)

        ttk.Label(ex_tab, text='Exposures on disk').pack(anchor='w', padx=4)
        ef = ttk.Frame(ex_tab)
        ef.pack(fill='both', expand=True, padx=4)
        self.exp_tree = ttk.Treeview(ef, columns=('band', 'pid', 'file', 'state', 'reason'), show='headings', height=12)
        for c, w in (('band', 60), ('pid', 55), ('file', 150), ('state', 70), ('reason', 400)):
            self.exp_tree.heading(c, text=c)
            self.exp_tree.column(c, width=w, anchor='w')
        self.exp_tree.tag_configure('EXCLUDED', foreground='#b00020')
        self.exp_tree.tag_configure('rejected', foreground='#b00020')
        self.exp_tree.tag_configure('accepted', foreground='#b36b00')
        sb = ttk.Scrollbar(ef, command=self.exp_tree.yview)
        self.exp_tree.configure(yscrollcommand=sb.set)
        self.exp_tree.pack(side='left', fill='both', expand=True)
        sb.pack(side='right', fill='y')
        xb = ttk.Frame(ex_tab)
        xb.pack(fill='x', padx=4, pady=2)
        self._btn(xb, 'Exclude selected from mosaic', self.exclude_selected)
        self._btn(xb, 'Include selected again', self.include_selected)
        self._btn(xb, 'Re-reduce target', self.reprocess_target)
        ttk.Label(ex_tab, foreground=GREY, wraplength=580, justify='left',
                  text='Select one or more exposures (Ctrl/Shift-click), then exclude them: they are written to the '
                       'target\'s pipeline_config.yaml (exposure_screen.excluded_exposures) and left out of every '
                       'combination on the next reduction. By default the excluded raw frames are also deleted from '
                       'the {pid}_{filter} folder after a successful run (delete_excluded_raw); the downloaded '
                       'copies in HST_raw are not touched.').pack(anchor='w', padx=4)

        rn = ttk.Notebook(right)
        rn.pack(fill='both', expand=True)
        self.fig_stamp = FigureFrame(rn, 'Latest stamp appears here', toolbar=False)
        self.fig_coord = FigureFrame(rn, 'Coordinate check appears here')
        rn.add(self.fig_stamp, text='Latest stamp')
        rn.add(self.fig_coord, text='Coordinate check')
        self._coord_measure = None
        self._coord_sources = None

    def _set_info(self, text: str):
        self.info.configure(state='normal')
        self.info.delete('1.0', 'end')
        self.info.insert('1.0', text)
        self.info.configure(state='disabled')

    def _open_target(self, rel):
        o = self.target_var.get().strip()
        if o:
            p = gb.target_dir(o) / rel
            if p.exists():
                open_path(p)
            else:
                messagebox.showinfo('Not found', f'{p} does not exist.')

    def _run_target_cmd(self, steps, label):
        o = self.target_var.get().strip()
        if not o:
            return
        self.run_commands(f'{label}: {o}', [gb.products_cmd(o, gb.proposal_of(o), steps)],
                          lambda ok: self.load_target())

    def reprocess_target(self):
        o = self.target_var.get().strip()
        if not o:
            return
        df = gb.load_tracker()
        rows = df[df['objname'] == o]
        if rows.empty:
            messagebox.showinfo('Not in tracker', f'{o} has no tracker row; seed the proposal first.')
            return
        if not messagebox.askyesno('Reprocess', f'Re-run the full pipeline for {o} '
                                                f'({", ".join(rows["proposal_id"] + " " + rows["filters"])})?\n\n'
                                                'This rewrites its output files.'):
            return
        cmds = [gb.batch_cmd(r['proposal_id'], targets=[o], rerun=True) for _, r in rows.iterrows()]
        self.run_commands(f'Reprocess {o}', cmds, lambda ok: (self.refresh_tracker(), self.load_target()))

    def load_target(self):
        o = self.target_var.get().strip()
        if not o:
            return
        if not gb.target_dir(o).is_dir():
            self._set_info(f'{o}: no folder in {gb.main_dir()} yet.')
            return
        lines = [o]
        try:
            cs = gb.coordinate_sources(o)
            self._coord_sources = cs
            lines.append('')
            lines.append('Coordinates (deg):')
            fmt = lambda c: f'{c[0]:.6f} {c[1]:+.6f}' if c else '--'                  # noqa: E731
            lines.append(f"  pinned    : {fmt(cs['pinned'])}")
            lines.append(f"  catalogue : {fmt(cs['catalogue'])}")
            for pid, c in sorted(cs['csv'].items()):
                lines.append(f'  CSV {pid:6s}: {fmt(c)}')
            lines.append(f"  IN USE    : {fmt(cs['used'])}   [{cs['used_source']}]")
            if cs['catalogue'] and cs['csv']:
                c0 = sorted(cs['csv'].items())[0][1]
                lines.append(f"  catalogue-vs-CSV separation: {gb.sep_arcsec(cs['catalogue'], c0):.1f} arcsec")
        except Exception as exc:                                                       # noqa: BLE001
            cs = None
            lines.append(f'coordinates: {type(exc).__name__}: {exc}')
        try:
            st = gb.read_stamp_row(o)
            lines.append('')
            lines.append(f"Stamp config: size {st['thumb_size_arcsec']:g}\""
                         + ('' if st['in_config'] else '  (no row yet -> defaults)'))
            lines.append('  r %g..%g   g %g..%g   b %g..%g' % (st['vmin_r'], st['vmax_r'], st['vmin_g'], st['vmax_g'],
                                                              st['vmin_b'], st['vmax_b']))
        except Exception as exc:                                                       # noqa: BLE001
            lines.append(f'stamp config: {type(exc).__name__}: {exc}')
        prods = gb.product_list(o)
        lines.append('')
        lines.append('Products: ' + ('; '.join(f'{b}' for b, _, _ in prods) if prods else 'none'))
        comp = gb.compliance_summary(o)
        if comp.get('status') in ('pass', 'warn', 'fail'):
            lines.append(f"Compliance: {comp['status'].upper()}  ({comp['n_pass']}/{comp['n_checked']} files clean)")
            for f, sev, code, _m in comp['issues'][:4]:
                lines.append(f'   {sev}: {f} ({code})')
        else:
            lines.append(f"Compliance: {comp.get('message', comp.get('status'))}")
        self._set_info('\n'.join(lines))

        self.exp_tree.delete(*self.exp_tree.get_children())
        try:
            for band, pid, name, state, why in gb.exposure_table(o):
                self.exp_tree.insert('', 'end', values=(band, pid, name, state, why), tags=(state,))
        except Exception as exc:                                                       # noqa: BLE001
            self.write(f'exposure table: {type(exc).__name__}: {exc}')
        self.show_stamp(o)
        self.show_coord_check(o, cs)
        self.load_reduction(o)
        self.tuner_target.set(o)

    def load_reduction(self, o):
        vals = gb.read_reduction_params(o)
        for path, (var, kind) in self.rvars.items():
            val = vals.get(path)
            if kind is bool:
                var.set(bool(val))
            else:
                var.set('' if val is None else str(val))

    def _exposure_roots(self):
        """[(rootname, state)] of the selected rows in the exposure table."""
        out = []
        for iid in self.exp_tree.selection():
            band, pid, name, state, why = self.exp_tree.item(iid, 'values')
            out.append((str(name).split('_')[0].split(' ')[0], state))
        return out

    def exclude_selected(self):
        o = self.target_var.get().strip()
        sel = [r for r, s in self._exposure_roots() if s != 'EXCLUDED']
        if not o or not sel:
            messagebox.showinfo('Exclude exposures', 'Select one or more exposures that are not already excluded.')
            return
        reason = simpledialog.askstring('Exclude exposures', f'Reason for excluding {len(sel)} exposure(s) '
                                        f'({", ".join(sel[:4])}{"..." if len(sel) > 4 else ""}):',
                                        initialvalue='excluded in GUI', parent=self)
        if reason is None:
            return
        empty = gb.bands_left_empty(gb.exposure_table(o), sel)
        if empty:
            if not messagebox.askyesno(
                    'No exposures left in a filter',
                    'Excluding these leaves NO usable exposure in: ' + ', '.join(empty) + '.\n\n'
                    'On the next re-reduction the reduced products of that filter are REMOVED (mosaics, cutouts, '
                    'scaled images, and any colour stamp that includes it; raw exposures are kept). If no filter '
                    'is left the tracker row becomes bad_data.\n\nExclude anyway?'):
                return
        try:
            cur = gb.excluded_roots(o)
            cur.update({r: reason.strip() or 'excluded in GUI' for r in sel})
            self.write(gb.set_excluded_exposures(o, cur))
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not save', f'{type(exc).__name__}: {exc}')
            return
        self.load_target()
        if messagebox.askyesno('Re-reduce now?', 'Saved. The mosaic only changes after the target is re-reduced '
                                                 '(a filter with no exposure left loses its reduced products). '
                                                 'Re-reduce now?'):
            self.reprocess_target()

    def include_selected(self):
        o = self.target_var.get().strip()
        sel = [r for r, s in self._exposure_roots() if s == 'EXCLUDED']
        if not o or not sel:
            messagebox.showinfo('Include exposures', 'Select one or more EXCLUDED exposures.')
            return
        cur = gb.excluded_roots(o)
        gone = [r for r in sel if r not in cur]
        if gone:
            messagebox.showinfo('Include exposures', 'Not excluded through the target\'s pipeline_config.yaml '
                                f'(set in the global settings file instead): {", ".join(gone)}')
        sel = [r for r in sel if r in cur]
        if not sel:
            return
        try:
            for r in sel:
                cur.pop(r)
            self.write(gb.set_excluded_exposures(o, cur))
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not save', f'{type(exc).__name__}: {exc}')
            return
        self.load_target()
        messagebox.showinfo('Include exposures', 'Saved. If a raw frame was deleted after an earlier run '
                                                 '(delete_excluded_raw), re-download or restore it from HST_raw '
                                                 'before re-reducing.')

    def save_reduction(self, rerun=False):
        o = self.target_var.get().strip()
        if not o:
            return
        out = {}
        try:
            for path, (var, kind) in self.rvars.items():
                if kind is bool:
                    out[path] = bool(var.get())
                elif kind == 'optfloat':
                    t = var.get().strip()
                    out[path] = float(t) if t else None
                elif kind is str:
                    out[path] = var.get().strip()
                else:
                    out[path] = kind(var.get())
        except ValueError as exc:
            messagebox.showerror('Invalid value', str(exc))
            return
        if not out[('processing', 'uv_drizzle', 'driz_cr_scale')]:
            messagebox.showerror('Invalid value', 'driz_cr scale must be two numbers, e.g. 0.9 0.6')
            return
        if not messagebox.askyesno('Save parameters', f'Write these values into {o}\'s pipeline_config.yaml '
                                                       '(the old file is backed up)?'):
            return
        try:
            msg = gb.save_reduction_params(o, out)
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not save', f'{type(exc).__name__}: {exc}')
            return
        self.write(msg)
        if rerun:
            self.reprocess_target()

    def show_stamp(self, o):
        from matplotlib.figure import Figure
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        p = gb.latest_stamp(o)
        if p is None:
            self.fig_stamp.clear('No stamp for this target yet.')
            return
        im = Image.open(p).convert('RGB')
        im.thumbnail((1100, 1100))
        fig = Figure(figsize=(7, 7), dpi=100)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.imshow(np.asarray(im))
        ax.axis('off')
        self.fig_stamp.show(fig)

    def show_coord_check(self, o, cs):
        from matplotlib.figure import Figure
        self._coord_measure = None
        if not cs or not cs['used']:
            self.fig_coord.clear('No coordinates for this target.')
            return
        try:
            ref = gb.reference_image(o)
            if ref is None:
                self.fig_coord.clear('No reduced image yet -- nothing to check the coordinates against.')
                return
            data, wcs, band = ref
            from astropy.coordinates import SkyCoord
            ps = float(np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600)
            ra0, dec0 = cs['used']
            x0, y0 = (float(v) for v in wcs.world_to_pixel(SkyCoord(ra0, dec0, unit='deg')))
            half = int(14 / ps)
            xa, xb = int(x0) - half, int(x0) + half
            ya, yb = int(y0) - half, int(y0) + half
            pts = [('in use', cs['used'], 'cyan', '+')]
            if cs['catalogue']:
                pts.append(('catalogue', cs['catalogue'], 'yellow', 'x'))
            for pid, c in sorted(cs['csv'].items()):
                pts.append((f'CSV {pid}', c, 'magenta', 's'))
            m = gb.measure_peak(o, ra0, dec0, radius_arcsec=6.0)
            self._coord_measure = m
            if m:
                pts.append(('brightest peak near in-use', (m['ra'], m['dec']), 'lime', 'o'))
            fig = Figure(figsize=(7, 7), dpi=100)
            ax = fig.add_subplot(111)
            ys0, xs0 = max(ya, 0), max(xa, 0)
            sub = data[ys0:max(yb, 0), xs0:max(xb, 0)]
            if sub.size == 0:
                self.fig_coord.clear('The in-use position is off the reduced image.')
                return
            lo, hi = np.percentile(sub, [5, 99.7])
            ax.imshow(np.arcsinh((sub - lo) / max(hi - lo, 1e-9) * 10), origin='lower', cmap='gray',
                      extent=(xs0 - .5, xs0 + sub.shape[1] - .5, ys0 - .5, ys0 + sub.shape[0] - .5))
            for lab, (ra, dec), col, mk in pts:
                x, y = (float(v) for v in wcs.world_to_pixel(SkyCoord(ra, dec, unit='deg')))
                ax.plot([x], [y], mk, color=col, ms=12, mew=2, mfc='none', label=lab)
            ax.set_xlim(xs0 - .5, xs0 + sub.shape[1] - .5)
            ax.set_ylim(ys0 - .5, ys0 + sub.shape[0] - .5)
            ax.legend(loc='upper right', fontsize=8)
            ttl = f'{o}  ({band} mosaic, 28" field)'
            if m:
                ttl += f"\nnearest bright peak is {m['sep_arcsec']:.2f}\" from the in-use position"
            ax.set_title(ttl, fontsize=9)
            ax.set_xticks([])
            ax.set_yticks([])
            fig.tight_layout()
            self.fig_coord.show(fig)
        except Exception as exc:                                                       # noqa: BLE001
            self.fig_coord.clear(f'coordinate check failed: {type(exc).__name__}: {exc}')

    def pin(self, which: str):
        o = self.target_var.get().strip()
        cs = self._coord_sources
        if not o or not cs:
            return
        if which == 'catalogue':
            pos = cs['catalogue']
        elif which == 'csv':
            pos = sorted(cs['csv'].items())[0][1] if cs['csv'] else None
        else:
            m = self._coord_measure
            pos = (m['ra'], m['dec']) if m else None
        if not pos:
            messagebox.showinfo('Nothing to pin', f'No {which} position is available for {o}.')
            return
        if not messagebox.askyesno('Pin coordinates', f'Pin {o} at RA {pos[0]:.7f}, Dec {pos[1]:+.7f} '
                                                      f'({which})?\n\nThis edits its pipeline_config.yaml '
                                                      '(source: user; the old file is backed up).'):
            return
        try:
            msg = gb.pin_coordinates(o, *pos)
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not pin', f'{type(exc).__name__}: {exc}')
            return
        self.write(msg)
        self.load_target()
        if messagebox.askyesno('Rebuild now?', 'Rebuild this target\'s cutouts and stamp with the new centre now?'):
            self._run_target_cmd('13', 'Cutouts + stamp')

    # ── 3  Stamp tuner ────────────────────────────────────────────────────────
    def _tab_tuner(self):
        t = self.tab_tuner
        bar = ttk.Frame(t)
        bar.pack(fill='x', padx=4, pady=4)
        ttk.Label(bar, text='Target').pack(side='left')
        self.cb_tuner = ttk.Combobox(bar, textvariable=self.tuner_target, width=26, values=[])
        self.cb_tuner.pack(side='left', padx=4)
        self.cb_tuner.bind('<<ComboboxSelected>>', lambda ev: self.tuner_load())
        self.cb_tuner.bind('<Return>', lambda ev: self.tuner_load())
        self._btn(bar, 'Load', self.tuner_load)
        self.tuner_note = ttk.Label(bar, text='', foreground=GREY)
        self.tuner_note.pack(side='left', padx=10)

        body = ttk.Frame(t)
        body.pack(fill='both', expand=True)
        left = ttk.Frame(body, width=380)
        left.pack(side='left', fill='y', padx=6)
        left.pack_propagate(False)
        self.fig_tuner = FigureFrame(body, 'Load a target to preview its stamp', toolbar=False)
        self.fig_tuner.pack(side='left', fill='both', expand=True)

        self.tvars = {}
        r = 0
        ttk.Label(left, text='Colour limits (linear stretch, e-/s per pixel)',
                  font=('TkDefaultFont', 10, 'bold')).grid(row=r, column=0, columnspan=3, sticky='w', pady=(4, 6))
        r += 1
        names = {'r': 'red   (IR)', 'g': 'green', 'b': 'blue  (UV/opt)'}
        for ch in 'rgb':
            ttk.Label(left, text=names[ch]).grid(row=r, column=0, sticky='w', pady=2)
            for j, kind in enumerate(('vmin', 'vmax')):
                v = tk.StringVar()
                key = f'{kind}_{ch}'
                self.tvars[key] = v
                sp = ttk.Spinbox(left, textvariable=v, width=9, from_=-100, to=100, increment=0.05,
                                 command=self.tuner_update)
                sp.grid(row=r, column=1 + j, padx=3)
                sp.bind('<Return>', lambda ev: self.tuner_update())
                sp.bind('<FocusOut>', lambda ev: self.tuner_update())
            r += 1
        ttk.Label(left, text='             min             max', foreground=GREY).grid(row=r, column=0, columnspan=3, sticky='w')
        r += 1
        ttk.Label(left, text='Greyscale limits (one-filter targets)',
                  font=('TkDefaultFont', 10, 'bold')).grid(row=r, column=0, columnspan=3, sticky='w', pady=(10, 2))
        r += 1
        for g, name in (('1', 'left panel'), ('2', 'right panel')):
            ttk.Label(left, text=name).grid(row=r, column=0, sticky='w', pady=2)
            for j, kind in enumerate(('vmin', 'vmax')):
                v = tk.StringVar()
                key = f'{kind}_gray{g}'
                self.tvars[key] = v
                sp = ttk.Spinbox(left, textvariable=v, width=9, from_=-100, to=100, increment=0.05,
                                 command=self.tuner_update)
                sp.grid(row=r, column=1 + j, padx=3)
                sp.bind('<Return>', lambda ev: self.tuner_update())
                sp.bind('<FocusOut>', lambda ev: self.tuner_update())
            r += 1
        self.tvars['skip'] = tk.BooleanVar(value=False)
        ttk.Checkbutton(left, text='skip this target (no stamp is made)', variable=self.tvars['skip']
                        ).grid(row=r, column=0, columnspan=3, sticky='w', pady=(6, 0))
        r += 1
        ttk.Label(left, text='Stamp size (arcsec)').grid(row=r, column=0, sticky='w', pady=(10, 2))
        self.tvars['thumb'] = tk.StringVar(value='20')
        sp = ttk.Spinbox(left, textvariable=self.tvars['thumb'], width=9, from_=5, to=120, increment=1,
                         command=self.tuner_update_size)
        sp.grid(row=r, column=1, padx=3)
        sp.bind('<Return>', lambda ev: self.tuner_update_size())
        r += 1
        bf = ttk.Frame(left)
        bf.grid(row=r, column=0, columnspan=3, sticky='w', pady=10)
        self._btn(bf, 'Save to config', self.tuner_save)
        self._btn(bf, 'Save + remake stamp', lambda: self.tuner_save(remake=True))
        bf2 = ttk.Frame(left)
        bf2.grid(row=r + 1, column=0, columnspan=3, sticky='w')
        self._btn(bf2, 'Reset to saved', self.tuner_load)
        self._btn(bf2, 'Use default preset', self.tuner_defaults)
        self.tuner_stats = ttk.Label(left, text='', foreground=GREY, justify='left', wraplength=350)
        self.tuner_stats.grid(row=r + 2, column=0, columnspan=3, sticky='w', pady=12)
        ttk.Label(left, foreground=GREY, wraplength=350, justify='left',
                  text='The preview applies the same linear stretch as the stamp to the stamp\'s own input images, '
                       'so it is instant but approximate (the stamp itself is drawn with aplpy). '
                       '"Save" edits only this target\'s row in postage_stamp_config.csv (backed up first).'
                  ).grid(row=r + 3, column=0, columnspan=3, sticky='w')
        self._tuner_cut = None
        self._tuner_labels = None

    def tuner_load(self):
        o = self.tuner_target.get().strip()
        if not o:
            return
        try:
            row = gb.read_stamp_row(o)
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Stamp config', f'{type(exc).__name__}: {exc}')
            return
        for k in gb.CLIM_KEYS + gb.GRAY_KEYS:
            self.tvars[k].set(f'{row[k]:g}')
        self.tvars['skip'].set(bool(row.get('skip')))
        self.tvars['thumb'].set(f"{row['thumb_size_arcsec']:g}")
        self.tuner_note.configure(text=('' if row['in_config'] else 'no row in the config yet (defaults shown)'))
        self.tuner_reload_cutouts()

    def tuner_reload_cutouts(self):
        o = self.tuner_target.get().strip()
        try:
            size = float(self.tvars['thumb'].get())
            labels, cut, centre = gb.preview_cutouts(o, size)
        except Exception as exc:                                                       # noqa: BLE001
            self._tuner_cut = None
            self.fig_tuner.clear(f'No preview: {type(exc).__name__}: {exc}')
            return
        self._tuner_cut, self._tuner_labels = cut, labels
        self.tuner_update()

    def tuner_update_size(self):
        self.tuner_reload_cutouts()

    def _tuner_clims(self):
        return {k: float(self.tvars[k].get()) for k in gb.CLIM_KEYS + gb.GRAY_KEYS}

    def tuner_update(self):
        if not self._tuner_cut:
            return
        try:
            cl = self._tuner_clims()
        except ValueError:
            return
        from matplotlib.figure import Figure
        if 'gray' in self._tuner_cut:                       # one-filter target: two inverted greyscale panels
            g = self._tuner_cut['gray']
            fig = Figure(figsize=(10, 5), dpi=100)
            for i, ax in enumerate((fig.add_axes([0.005, 0.005, 0.49, 0.99]), fig.add_axes([0.505, 0.005, 0.49, 0.99])), 1):
                lo, hi = cl[f'vmin_gray{i}'], cl[f'vmax_gray{i}']
                ax.imshow(np.clip((g - lo) / max(hi - lo, 1e-9), 0, 1), origin='lower', cmap='gray_r', vmin=0, vmax=1)
                ax.axis('off')
                ax.text(0.01, 0.99, f'{self._tuner_labels[0]}  gray{i}', transform=ax.transAxes, va='top', fontsize=9,
                        bbox=dict(facecolor='white', alpha=0.7, pad=2))
            self.fig_tuner.show(fig)
            a = g[g != 0]
            if a.size:
                p = np.percentile(a, [50, 95, 99.9])
                self.tuner_stats.configure(text='Image levels in the stamp field:\n'
                                           f'{self._tuner_labels[0]}: median {p[0]:.3g}   p95 {p[1]:.3g}   p99.9 {p[2]:.3g}')
            return
        rgb = gb.render_rgb(self._tuner_cut, cl)
        fig = Figure(figsize=(7, 7), dpi=100)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.imshow(rgb, origin='lower')
        ax.axis('off')
        ax.text(0.01, 0.99, '  /  '.join(self._tuner_labels), color='white', transform=ax.transAxes, va='top',
                fontsize=9, bbox=dict(facecolor='black', alpha=0.5, pad=2))
        self.fig_tuner.show(fig)
        st = []
        for c, name in zip('rgb', ('red', 'green', 'blue')):
            a = self._tuner_cut[c]
            a = a[a != 0]
            if a.size:
                p = np.percentile(a, [50, 95, 99.9])
                st.append(f'{name}: median {p[0]:.3g}   p95 {p[1]:.3g}   p99.9 {p[2]:.3g}')
        self.tuner_stats.configure(text='Image levels in the stamp field:\n' + '\n'.join(st))

    def tuner_defaults(self):
        for k in gb.CLIM_KEYS + gb.GRAY_KEYS:
            self.tvars[k].set(f'{config.DEFAULT_STAMP_CLIMS[k]:g}')
        self.tuner_update()

    def tuner_save(self, remake=False):
        o = self.tuner_target.get().strip()
        if not o:
            return
        try:
            cl = self._tuner_clims()
            size = float(self.tvars['thumb'].get())
        except ValueError:
            messagebox.showerror('Invalid value', 'All limits and the size must be numbers.')
            return
        if any(cl[f'vmax_{c}'] <= cl[f'vmin_{c}'] for c in ('r', 'g', 'b', 'gray1', 'gray2')):
            messagebox.showerror('Invalid limits', 'Each vmax must be larger than its vmin.')
            return
        try:
            msg = gb.save_stamp_row(o, size, cl, skip=bool(self.tvars['skip'].get()))
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not save', f'{type(exc).__name__}: {exc}')
            return
        self.write(msg)
        if remake:
            self.run_commands(f'Stamp: {o}', [gb.products_cmd(o, gb.proposal_of(o), '3')],
                              lambda ok: (self.target_var.get() == o and self.load_target()))

    # ── 4  Settings ───────────────────────────────────────────────────────────
    def _tab_settings(self):
        t = self.tab_settings
        bar = ttk.Frame(t)
        bar.pack(fill='x', padx=4, pady=4)
        self._btn(bar, 'Open settings file', lambda: open_path(config.SETTINGS_PATH))
        self._btn(bar, 'Open data folder', lambda: open_path(gb.main_dir()))
        self._btn(bar, 'Open gui_logs folder', lambda: open_path(gb.main_dir() / 'gui_logs'))
        ttk.Label(bar, foreground=GREY,
                  text='Read-only view. Edit pipeline_settings.yaml in your editor, then restart the GUI.').pack(side='left', padx=10)
        txt = tk.Text(t, wrap='word', font=('Menlo', 10) if os.name != 'nt' else ('Consolas', 10))
        txt.pack(fill='both', expand=True, padx=6, pady=4)
        for name, val in gb.settings_summary():
            txt.insert('end', f'{name}\n', 'h')
            txt.insert('end', f'    {val}\n'.replace('\n', '\n    ').rstrip() + '\n\n')
        txt.tag_configure('h', font=('TkDefaultFont', 11, 'bold'), foreground='#1f4e79')
        txt.configure(state='disabled')


_REMEMBER_FILE = Path.home() / '.hst_pipeline_gui.json'


def remembered_settings() -> Optional[Path]:
    """The settings file used the last time the GUI started, if it still exists."""
    try:
        import json
        p = Path(json.loads(_REMEMBER_FILE.read_text()).get('settings', ''))
        return p if p.is_file() else None
    except Exception:                                                  # noqa: BLE001
        return None


def _remembered() -> dict:
    try:
        import json
        return json.loads(_REMEMBER_FILE.read_text())
    except (OSError, ValueError):
        return {}


def remember_settings(path, catalogue=None) -> None:
    try:
        import json
        d = _remembered()
        d['settings'] = str(Path(path).resolve())
        if catalogue:
            d['parent_catalogue'] = str(Path(catalogue).resolve())
        _REMEMBER_FILE.write_text(json.dumps(d))
    except OSError:
        pass


def _restart_with(settings: Path, catalogue: Optional[Path] = None) -> None:
    """config reads --settings / --parent-catalogue when it is imported, so start over with the chosen files."""
    argv = [sys.executable, str(Path(__file__).resolve()), '--settings', str(settings)]
    if catalogue is not None:
        argv += ['--parent-catalogue', str(catalogue)]
    os.execv(sys.executable, argv)


class StartupDialog:
    """The window shown at start-up: every location the pipeline needs is chosen here, so no path is assumed.
    On Start the choices are written into the settings file's `paths:` block (a backup is kept) and the GUI
    restarts with --settings and --parent-catalogue so every module, and every command the GUI launches,
    sees the same paths."""

    def __init__(self, settings=None, catalogue=None):
        from tkinter import filedialog
        self._fd = filedialog
        self.root = tk.Tk()
        self.root.title('HST pipeline: choose your paths')
        self.result = None
        mem = _remembered()
        self.v_settings = tk.StringVar(value=str(settings or mem.get('settings') or ''))
        self.v_cat = tk.StringVar(value=str(catalogue or mem.get('parent_catalogue') or ''))
        self.v = {k: tk.StringVar() for k, *_ in gb.PATH_FIELDS}
        self.hints = {}
        self.root.columnconfigure(1, weight=1)
        r = 0
        ttk.Label(self.root, text='Required', font=('TkDefaultFont', 11, 'bold')).grid(row=r, column=0, sticky='w', padx=8, pady=(8, 2))
        r += 1
        r = self._row(r, 'Settings file (pipeline_settings.yaml)', self.v_settings, self._browse_settings, new=True)
        r = self._row(r, 'Parent catalogue CSV (coordinates, redshifts)', self.v_cat,
                      lambda: self._pick_file(self.v_cat, 'Select the parent catalogue CSV'))
        for key, label, kind, req, _d in gb.PATH_FIELDS:
            if key == 'main_dir':
                r = self._row(r, label, self.v[key], lambda k=key: self._pick_dir(k), key=key)
        ttk.Label(self.root, text='Optional (blank = the default shown; {data_directory} = the data directory above)',
                  font=('TkDefaultFont', 11, 'bold')).grid(row=r, column=0, columnspan=3, sticky='w', padx=8, pady=(10, 2))
        r += 1
        for key, label, kind, req, _d in gb.PATH_FIELDS:
            if key != 'main_dir':
                r = self._row(r, label, self.v[key], (lambda k=key: self._pick_dir(k)) if kind == 'dir'
                              else (lambda k=key: self._pick_csv(k)), key=key)
        bar = ttk.Frame(self.root)
        bar.grid(row=r, column=0, columnspan=3, sticky='e', padx=8, pady=10)
        ttk.Button(bar, text='Cancel', command=self.root.destroy).pack(side='right', padx=4)
        ttk.Button(bar, text='Start', command=self.start).pack(side='right')
        self.v_settings.trace_add('write', lambda *a: self._refresh_hints())
        self.v['main_dir'].trace_add('write', lambda *a: self._refresh_hints())
        self._load_from_settings()
        self.root.minsize(760, 0)

    def _row(self, r, label, var, browse, key=None, new=False):
        ttk.Label(self.root, text=label).grid(row=r, column=0, sticky='w', padx=8, pady=2)
        ttk.Entry(self.root, textvariable=var, width=70).grid(row=r, column=1, sticky='we', padx=4)
        bf = ttk.Frame(self.root)
        bf.grid(row=r, column=2, padx=4)
        ttk.Button(bf, text='Browse...', command=browse).pack(side='left')
        if new:
            ttk.Button(bf, text='New...', command=self._new_settings).pack(side='left', padx=2)
        if key and key != 'main_dir':
            h = ttk.Label(self.root, foreground=GREY)
            h.grid(row=r + 1, column=1, sticky='w', padx=6)
            self.hints[key] = h
            return r + 2
        return r + 1

    def _refresh_hints(self):
        for key, label, kind, req, d in gb.PATH_FIELDS:
            if key in self.hints:
                self.hints[key].configure(text='default: {data_directory}' + (f'/{d}' if d else ''))

    def _load_from_settings(self):
        sp = self.v_settings.get().strip()
        cur = gb.read_path_settings(sp) if sp and Path(sp).is_file() else {}
        main = cur.get('main_dir', '')
        for k, var in self.v.items():
            var.set(cur.get(k, '') if k == 'main_dir' else gb.condense_path(cur.get(k, ''), main))
        self._refresh_hints()

    def _start_dir(self, text):
        main = self.v['main_dir'].get().strip()
        p = (gb.resolve_path(text.strip(), main) if main else Path(text).expanduser()) if text.strip() else None
        while p is not None and not p.exists() and p != p.parent:
            p = p.parent
        return str(p if p is not None and p.exists() else Path.home())

    def _browse_settings(self):
        c = self._fd.askopenfilename(title='Select pipeline_settings.yaml', parent=self.root,
                                     initialdir=self._start_dir(self.v_settings.get()),
                                     filetypes=[('YAML', '*.yaml *.yml'), ('All files', '*')])
        if c:
            self.v_settings.set(c)
            self._load_from_settings()

    def _new_settings(self):
        c = self._fd.asksaveasfilename(title='Create a new settings file', parent=self.root,
                                       initialdir=self._start_dir(self.v_settings.get()),
                                       initialfile='pipeline_settings.yaml', defaultextension='.yaml')
        if c:
            self.v_settings.set(c)
            self._load_from_settings()

    def _pick_file(self, var, title):
        c = self._fd.askopenfilename(title=title, parent=self.root, initialdir=self._start_dir(var.get()),
                                     filetypes=[('CSV', '*.csv'), ('All files', '*')])
        if c:
            var.set(c)

    def _pick_csv(self, key):
        c = self._fd.asksaveasfilename(title='Choose the CSV (existing or new)', parent=self.root,
                                       initialdir=self._start_dir(self.v[key].get()), defaultextension='.csv')
        if c:
            self.v[key].set(gb.condense_path(c, self.v['main_dir'].get().strip()))

    def _pick_dir(self, key):
        c = self._fd.askdirectory(title='Choose a folder', parent=self.root,
                                  initialdir=self._start_dir(self.v[key].get()), mustexist=False)
        if c:
            self.v[key].set(c if key == 'main_dir' else gb.condense_path(c, self.v['main_dir'].get().strip()))

    def start(self):
        sp, cat = self.v_settings.get().strip(), self.v_cat.get().strip()
        vals = {k: var.get().strip() for k, var in self.v.items()}
        main = vals['main_dir']
        for k in vals:                                           # absolute paths inside the data directory -> {data_directory}/...
            if k != 'main_dir':
                vals[k] = gb.condense_path(vals[k], main)
        err = None
        if not sp:
            err = 'Choose or create the settings file.'
        elif not cat:
            err = 'Choose the parent catalogue CSV.'
        elif not vals['main_dir']:
            err = 'Choose the data directory.'
        elif not Path(vals['main_dir']).expanduser().is_dir():
            err = f"The data directory does not exist:\n{vals['main_dir']}"
        else:
            err = config.check_parent_catalogue(cat)
        if err is None:
            for key, label, kind, req, _d in gb.PATH_FIELDS:
                v = vals[key]
                if key in ('hst_data_cache',) and v and not gb.resolve_path(v, main).is_dir():
                    err = f'{label}: folder does not exist:\n{v}'
                    break
        if err:
            messagebox.showerror('Check your paths', err, parent=self.root)
            return
        try:
            msg = gb.write_path_settings(Path(sp).expanduser(), vals)
        except Exception as exc:                                                       # noqa: BLE001
            messagebox.showerror('Could not write the settings file', f'{type(exc).__name__}: {exc}', parent=self.root)
            return
        if msg.startswith('created'):
            messagebox.showinfo('New settings file', msg, parent=self.root)
        self.result = (Path(sp).expanduser(), Path(cat).expanduser())
        self.root.destroy()

    def run(self):
        self.root.mainloop()
        return self.result


def launch():
    ap = argparse.ArgumentParser(description='Graphical front end for the HST pipeline')
    ap.add_argument('--settings', default=None, help='path to pipeline_settings.yaml')
    ap.add_argument('--parent-catalogue', default=None, metavar='CSV',
                    help='parent catalogue CSV (target coordinates and redshifts). When BOTH --settings and '
                         '--parent-catalogue are given the start-up window is skipped; otherwise it opens, '
                         'pre-filled, so you choose every path')
    args = ap.parse_args()
    if not (args.settings and args.parent_catalogue):
        chosen = StartupDialog(args.settings or config.SETTINGS_PATH, args.parent_catalogue
                               or config.PARENT_CATALOGUE_CSV).run()
        if chosen is None:
            raise SystemExit('Cancelled: no paths chosen.')
        _restart_with(*chosen)
    config.require_settings()
    remember_settings(config.SETTINGS_PATH, config.PARENT_CATALOGUE_CSV)
    App().mainloop()


if __name__ == '__main__':
    launch()
