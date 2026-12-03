"""Logic behind hst_gui.py -- no Tk in here, so it can be tested without a display.

The GUI is a thin layer over the pipeline's own files and command-line tools: the tracker CSV,
postage_stamp_config.csv, each target's pipeline_config.yaml and README, and `batch_runner.py` /
`hst_products.py` run as subprocesses. Nothing here re-implements science; it reads what the pipeline
already wrote and edits only the same plain-text inputs a user would edit by hand (always keeping a
backup of the previous version).
"""
from __future__ import annotations

import csv
import io
import os
import json
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

import config
import layout

HERE = Path(__file__).resolve().parent
CLIM_KEYS = ['vmin_r', 'vmax_r', 'vmin_g', 'vmax_g', 'vmin_b', 'vmax_b']
# single-filter stamps are two greyscale panels: panel 1 = gray1, panel 2 (harder stretch) = gray2
GRAY_KEYS = ['vmin_gray1', 'vmax_gray1', 'vmin_gray2', 'vmax_gray2']
TRACKER_COLUMNS = ['proposal_id', 'objname', 'catalogue_objname', 'filters', 'camera', 'batch_number',
                   'status', 'raw_data_source', 'started_at', 'completed_at', 'notes']


# ── small helpers ─────────────────────────────────────────────────────────────

def main_dir() -> Path:
    return Path(config.MAIN_DIR)


def target_dir(objname: str) -> Path:
    return main_dir() / objname


def backup_file(path: Path) -> Path | None:
    """Copy `path` into MAIN_DIR/.gui_backups/ with a timestamp (keeps the newest 30 per file name)."""
    path = Path(path)
    if not path.exists():
        return None
    bdir = main_dir() / '.gui_backups'
    bdir.mkdir(exist_ok=True)
    dest = bdir / f"{path.name}.{datetime.now():%Y%m%d_%H%M%S_%f}"
    shutil.copy2(path, dest)
    old = sorted(bdir.glob(f'{path.name}.*'))
    for p in old[:-30]:
        p.unlink()
    return dest


# ── tracker ───────────────────────────────────────────────────────────────────

def load_tracker() -> pd.DataFrame:
    p = Path(config.BATCH_TRACKER_CSV)
    if not p.exists():
        return pd.DataFrame(columns=TRACKER_COLUMNS)
    return pd.read_csv(p, dtype=str).fillna('')


def status_counts(df: pd.DataFrame) -> dict:
    return df['status'].value_counts().to_dict() if len(df) else {}


def all_targets() -> list:
    names = set(load_tracker()['objname'])
    p = Path(config.POSTAGE_STAMP_CONFIG_CSV)
    if p.exists():
        names |= set(pd.read_csv(p)['objname'])
    return sorted(names)


# ── running the pipeline's own command-line tools ─────────────────────────────

_NOISE = re.compile(r'(Warning|WARNING: Astropy|VerifyWarning|Data->Brightness|Driz_CR|Create Median|Blot|'
                    r'^\s*-+\s*$|^\s*$|Step .* was skipped|^\s*[\d.]+ sec)', re.I)
_KEEP = re.compile(r'(^===|^\s*\[|FAILED|Traceback|Error|complete|compliance|Defect|offset|building cutout|'
                   r'STEP|postage|stamp|Batch|EXCLUDING|\[WARN\]|exposure|raw|skipped)', re.I)


def want_line(line: str) -> bool:
    """Keep the pipeline's own status lines; drop astropy/drizzlepac chatter (the full output is saved)."""
    if re.search(r'Traceback|FAILED|Error', line):
        return True
    if _NOISE.search(line):
        return False
    return bool(_KEEP.search(line))


class Runner:
    """Run one pipeline command in a subprocess, streaming useful lines to `log`.

    The command runs in a fresh empty directory (TweakReg drops ancillary files in the working
    directory) with AGEL_HST_SETTINGS pointing at the settings file in use. The complete,
    unfiltered output is written to MAIN_DIR/gui_logs/.
    """

    def __init__(self, log):
        self.log = log
        self.proc = None
        self._cancel = threading.Event()

    def cancel(self):
        self._cancel.set()
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()

    def run(self, args: list) -> int:
        self._cancel.clear()
        env = dict(os.environ)
        if config.SETTINGS_PATH:
            env['AGEL_HST_SETTINGS'] = str(config.SETTINGS_PATH)
        if config.PARENT_CATALOGUE_CSV:
            env['AGEL_HST_PARENT_CATALOGUE'] = str(config.PARENT_CATALOGUE_CSV)
        env['PYTHONUNBUFFERED'] = '1'
        logdir = main_dir() / 'gui_logs'
        logdir.mkdir(exist_ok=True)
        logfile = logdir / f"{datetime.now():%Y%m%d_%H%M%S}.log"
        args = list(args)
        if config.PARENT_CATALOGUE_CSV and '--parent-catalogue' not in args:
            args[1:1] = ['--parent-catalogue', str(config.PARENT_CATALOGUE_CSV)]   # the scripts require the flag
        cmd = [sys.executable, '-u'] + [str(a) for a in args]
        self.log('$ ' + ' '.join(Path(cmd[2]).name if i == 2 else c for i, c in enumerate(cmd[1:], 1)))
        with tempfile.TemporaryDirectory(prefix='hst_gui_run_') as cwd, open(logfile, 'w') as lf:
            self.proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, text=True, bufsize=1)
            for raw in self.proc.stdout:
                lf.write(raw)
                line = raw.rstrip('\n')
                if want_line(line):
                    self.log(line)
            rc = self.proc.wait()
        self.log(f"[exit {rc}{' (cancelled)' if self._cancel.is_set() else ''}]  full output: {logfile}")
        return rc


def batch_cmd(proposal: str, targets=None, rerun=False, batch_size=None, seed=False) -> list:
    a = [HERE / 'batch_runner.py', '--proposal', proposal]
    if seed:
        return a + ['--seed']
    if targets:
        a += ['--targets', ','.join(targets)]
        if rerun:
            a.append('--rerun')
    elif batch_size:
        a += ['--batch-size', str(batch_size)]
    return a


def products_cmd(objname: str, proposal: str, steps='3') -> list:
    return [HERE / 'hst_products.py', '--steps', steps, '--target', objname, '--proposal-id', proposal]


def proposal_of(objname: str) -> str:
    """Proposal to pass to hst_products for a target: its first tracker row, else the active proposal."""
    t = load_tracker()
    rows = t[t['objname'] == objname]
    if len(rows):
        return str(rows.iloc[0]['proposal_id'])
    return str(getattr(config, 'ACTIVE_PROPOSAL_ID', '') or '')


def load_target_cfg(objname: str) -> dict | None:
    """Read {target}/pipeline_config.yaml (read-only) into target_config's registry so that
    target_config.user_coords()/screen_settings() see the file's current contents. Never writes
    (target_config.ensure() can rewrite the file, which a viewer must not do)."""
    import types
    import yaml
    import target_config
    p = target_dir(objname) / 'pipeline_config.yaml'
    if not p.exists():
        target_config._CFGS.pop(objname, None)
        return None
    try:
        data = yaml.safe_load(p.read_text()) or {}
    except Exception:                                                    # noqa: BLE001
        target_config._CFGS.pop(objname, None)
        return None
    target_config._CFGS[objname] = types.SimpleNamespace(data=data)
    return data


# ── coordinates ───────────────────────────────────────────────────────────────

def coordinate_sources(objname: str) -> dict:
    """Every coordinate the pipeline could use for a target, and which one it does use."""
    import agel_targets
    import target_config
    out = {'pinned': None, 'catalogue': None, 'csv': {}, 'used': None, 'used_source': 'none'}
    load_target_cfg(objname)
    pinned = target_config.user_coords(objname)
    if pinned:
        out['pinned'] = pinned[:2]
    row = agel_targets.catalogue_row(objname)
    if row is not None:
        try:
            out['catalogue'] = (float(row['RAJ2000']), float(row['DECJ2000']))
        except (KeyError, TypeError, ValueError):
            pass
    for pid, p in config.PROPOSAL_CSVS.items():
        try:
            d = pd.read_csv(p)
            m = d[d['objname'] == objname]
            if len(m):
                out['csv'][pid] = (float(m.iloc[0]['RAJ2000']), float(m.iloc[0]['DECJ2000']))
        except Exception:                                              # noqa: BLE001
            continue
    fallback = None
    if out['csv']:
        pid0 = sorted(out['csv'])[0]
        fallback = {'RAJ2000': out['csv'][pid0][0], 'DECJ2000': out['csv'][pid0][1]}
    ra, dec, src = agel_targets.target_coords(objname, fallback)
    if ra is not None:
        out['used'], out['used_source'] = (ra, dec), src
    return out


def sep_arcsec(a, b) -> float:
    dra = (a[0] - b[0]) * np.cos(np.radians((a[1] + b[1]) / 2)) * 3600
    ddec = (a[1] - b[1]) * 3600
    return float(np.hypot(dra, ddec))


def _read_image(path):
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path) as h:
        hd = next(x for x in h if x.data is not None and x.data.ndim == 2)
        return np.nan_to_num(hd.data.astype(float)), WCS(hd.header)


def reference_image(objname: str):
    """(data, wcs, label) of the target's IR (else first) reduced image, for coordinate checks and previews."""
    prods = layout.discover_products(target_dir(objname))
    if not prods:
        return None
    order = sorted(prods, key=lambda b: (not config.is_ir_filter(b), b))
    for b in order:
        p = prods[b]
        img = p.path('img') if p.path('img').exists() else p.sci
        if Path(img).exists():
            d, w = _read_image(img)
            return d, w, b
    return None


def measure_peak(objname: str, ra: float, dec: float, radius_arcsec=6.0):
    """Brightest smooth peak within `radius_arcsec` of (ra, dec) in the reference image.
    Returns dict(ra, dec, sep_arcsec, peak) or None if the position is off the image."""
    from astropy.coordinates import SkyCoord
    from scipy import ndimage as ndi
    ref = reference_image(objname)
    if ref is None:
        return None
    d, w, _ = ref
    ps = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600)
    x, y = (float(v) for v in w.world_to_pixel(SkyCoord(ra, dec, unit='deg')))
    if not (0 <= x < d.shape[1] and 0 <= y < d.shape[0]):
        return None
    sm = ndi.gaussian_filter(d, 3)
    r = max(int(radius_arcsec / ps), 3)
    xi, yi = int(x), int(y)
    y0, x0 = max(yi - r, 0), max(xi - r, 0)
    sub = sm[y0:yi + r, x0:xi + r]
    if sub.size == 0:
        return None
    yy, xx = np.unravel_index(np.argmax(sub), sub.shape)
    by, bx = y0 + yy, x0 + xx
    k = max(int(1.5 / ps), 2)
    cut = d[max(by - k, 0):by + k, max(bx - k, 0):bx + k]
    cy, cx = ndi.center_of_mass(np.clip(cut - np.median(cut), 0, None))
    cy += max(by - k, 0)
    cx += max(bx - k, 0)
    s = w.pixel_to_world(cx, cy)
    return {'ra': float(s.ra.deg), 'dec': float(s.dec.deg), 'peak': float(sm[by, bx]),
            'sep_arcsec': float(np.hypot(bx - xi, by - yi) * ps)}


_COORD_RE = re.compile(r'(\n  coordinates:\n    ra_deg: )[^\n]*(\n    dec_deg: )[^\n]*(\n    source: )[^\n]*')


def pin_coordinates(objname: str, ra: float, dec: float) -> str:
    """Pin the target's stamp/cutout centre in its pipeline_config.yaml (`source: user`).
    Text edit of the three lines only, so comments in the file survive; the old file is backed up."""
    p = target_dir(objname) / 'pipeline_config.yaml'
    if not p.exists():
        raise FileNotFoundError(f"{p} does not exist yet -- process the target once first")
    s = p.read_text()
    if len(_COORD_RE.findall(s)) != 1:
        raise RuntimeError("could not find the `target.coordinates` block in pipeline_config.yaml; "
                           "edit it by hand (set `source: user`)")
    backup_file(p)
    p.write_text(_COORD_RE.sub(lambda m: f"{m.group(1)}{ra:.7f}{m.group(2)}{dec:.7f}{m.group(3)}user", s))
    import yaml
    yaml.safe_load(p.read_text())          # still valid YAML
    return f"pinned {objname} at RA {ra:.7f}, Dec {dec:+.7f} (source: user); re-run cutouts + stamp to use it"


# ── exposures, products, compliance ───────────────────────────────────────────

def exposure_table(objname: str) -> list:
    """[(band, pid, file name, state, reason)] for every raw exposure on disk.
    state: used | EXCLUDED | accepted | rejected (by the header screen)."""
    import target_config as tcfg
    td = target_dir(objname)
    rows = []
    load_target_cfg(objname)
    settings = tcfg.screen_settings(objname)
    hst = td / 'HST'
    if not hst.is_dir():
        return rows
    for fdir in sorted(d for d in hst.iterdir() if d.is_dir() and layout.is_filter_dir(d.name)):
        for pdir in sorted(d for d in fdir.iterdir() if d.is_dir() and layout._LEGACY_DIR.match(d.name)):
            pid, band = layout._LEGACY_DIR.match(pdir.name).groups()
            for f in sorted(pdir.glob(config.raw_glob(band))):
                if f.name.startswith('._'):
                    continue
                try:
                    why = layout.exposure_problem(f, objname, settings)
                except Exception as exc:                                   # noqa: BLE001
                    why = f'check failed ({type(exc).__name__})'
                acc = layout.accepted_reason(f, objname, settings)
                if why and why.startswith('manually excluded'):
                    state = 'EXCLUDED'
                elif why:
                    state = 'rejected'
                elif acc:
                    state = 'accepted'
                else:
                    state = 'used'
                rows.append((band, pid, f.name, state, why or acc or ''))
    # excluded roots whose raw file is gone (delete_excluded_raw removes them after a run) stay listed,
    # so the exclusion can still be lifted
    seen = {r[2].split('_')[0] for r in rows}
    for root, why in excluded_roots(objname).items():
        if root not in seen:
            rows.append(('', '', root + ' (not on disk)', 'EXCLUDED', f'manually excluded: {why}'))
    return rows


def excluded_roots(objname: str) -> dict:
    """{rootname: reason} of the target's exposure_screen.excluded_exposures (pipeline_config.yaml)."""
    data = load_target_cfg(objname) or {}
    ex = _yaml_get(data, ('exposure_screen', 'excluded_exposures'))
    return {str(k): str(v) for k, v in ex.items()} if isinstance(ex, dict) else {}


def bands_left_empty(rows: list, roots_to_exclude) -> dict:
    """{band: n_exposures} of the filters that would have NO usable exposure left if the exposures with
    these root names were excluded. `rows` is exposure_table(): states used/accepted count as usable."""
    roots = set(roots_to_exclude)
    usable, hit = {}, set()
    for band, pid, name, state, why in rows:
        if not band or state not in ('used', 'accepted'):
            continue
        if name.split('_')[0] in roots:
            hit.add(band)
        else:
            usable[band] = usable.get(band, 0) + 1
    return {b: sum(1 for r in rows if r[0] == b and r[3] in ('used', 'accepted')) for b in sorted(hit)
            if usable.get(b, 0) == 0}


def set_excluded_exposures(objname: str, excluded: dict) -> str:
    """Rewrite the target's `exposure_screen.excluded_exposures` ({rootname: reason}) in pipeline_config.yaml.
    Text edit of that one block (comments elsewhere survive); backed up first; the file must stay valid YAML.
    Excluded exposures are dropped from every combination on the next reduction of the target."""
    import json
    import yaml
    p = target_dir(objname) / 'pipeline_config.yaml'
    if not p.exists():
        raise FileNotFoundError(f'{p} does not exist yet -- process the target once first')
    lines = p.read_text().split('\n')
    start = None
    in_screen = False
    for i, ln in enumerate(lines):
        if ln.startswith('exposure_screen:'):
            in_screen = True
        elif in_screen and ln and not ln.startswith(' '):
            break
        elif in_screen and ln.startswith('  excluded_exposures:'):
            start = i
            break
    if start is None:
        raise RuntimeError("could not find `exposure_screen.excluded_exposures` in pipeline_config.yaml; "
                           "add it by hand")
    end = start + 1
    while end < len(lines) and (not lines[end].strip() or lines[end].startswith('    ')):
        end += 1
    if excluded:
        new = ['  excluded_exposures:'] + [f'    {json.dumps(k)}: {json.dumps(v)}' for k, v in sorted(excluded.items())]
    else:
        new = ['  excluded_exposures: {}']
    text = '\n'.join(lines[:start] + new + lines[end:])
    got = yaml.safe_load(text)['exposure_screen']['excluded_exposures']
    if {str(k): str(v) for k, v in (got or {}).items()} != {str(k): str(v) for k, v in excluded.items()}:
        raise RuntimeError('edited YAML did not round-trip; nothing written')
    backup_file(p)
    p.write_text(text)
    return (f'{objname}: {len(excluded)} exposure(s) excluded from the combined mosaic '
            f'(re-reduce the target to apply)')


def product_list(objname: str) -> list:
    out = []
    for band, prod in layout.discover_products(target_dir(objname)).items():
        out.append((band, prod.label, prod.sci.name if prod.sci.exists() else '(missing)'))
    return out


def compliance_summary(objname: str):
    try:
        import agel_compliance
        res = agel_compliance.check_target(objname, target_dir(objname))
    except Exception as exc:                                               # noqa: BLE001
        return {'status': 'error', 'message': f'{type(exc).__name__}: {exc}', 'issues': []}
    if res is None:
        return {'status': 'unavailable', 'message': 'agel-data-compliance is not installed', 'issues': []}
    return res


def latest_stamp(objname: str):
    d = Path(config.POSTAGE_STAMP_DIR)
    files = sorted(d.glob(f'{objname}_*arcs_image_L3*.png'), key=lambda p: p.stat().st_mtime)
    return files[-1] if files else None


# ── stamp config (clims, size) ────────────────────────────────────────────────

def read_stamp_row(objname: str) -> dict:
    import agel_targets
    df = agel_targets.read_stamp_config().drop_duplicates('objname').set_index('objname')
    if objname in df.index:
        r = df.loc[objname]
        out = {k: float(r[k]) for k in CLIM_KEYS}
        for k in GRAY_KEYS:
            out[k] = float(r[k]) if k in r.index and str(r[k]).strip() not in ('', 'nan') else float(config.DEFAULT_STAMP_CLIMS[k])
        out['thumb_size_arcsec'] = float(r['thumb_size_arcsec'])
        out['skip'] = str(r['skip']).strip().upper() == 'TRUE' if 'skip' in r.index else False
        out['in_config'] = True
        return out
    out = {k: float(config.DEFAULT_STAMP_CLIMS[k]) for k in CLIM_KEYS + GRAY_KEYS}
    out.update(thumb_size_arcsec=20.0, skip=False, in_config=False)
    return out


def save_stamp_row(objname: str, thumb_size: float, clims: dict, skip=None) -> str:
    """Write size, the six colour limits and (if given in `clims`) the four greyscale limits of one target, plus
    the `skip` flag when `skip` is not None, into postage_stamp_config.csv.
    Only that row's cells change (other rows and the file's formatting are untouched); backed up first."""
    p = Path(config.POSTAGE_STAMP_CONFIG_CSV)
    with open(p, newline='') as fh:
        raw = fh.read()
    nl = '\r\n' if '\r\n' in raw else '\n'
    rows = list(csv.reader(io.StringIO(raw)))
    hdr = rows[0]
    keys = CLIM_KEYS + [k for k in GRAY_KEYS if k in clims and k in hdr]
    ix = {k: hdr.index(k) for k in keys + ['thumb_size_arcsec']}
    if skip is not None:
        ix['skip'] = hdr.index('skip')
    fmt = lambda v: str(int(v)) if float(v) == int(v) else repr(round(float(v), 6))     # noqa: E731
    hit = [r for r in rows[1:] if r and r[0] == objname]
    if len(hit) > 1:
        raise RuntimeError(f"{objname} appears {len(hit)} times in {p.name}; fix the duplicate by hand")
    backup_file(p)
    if hit:
        r = hit[0]
        r[ix['thumb_size_arcsec']] = fmt(thumb_size)
        for k in keys:
            r[ix[k]] = fmt(clims[k])
        if skip is not None:
            r[ix['skip']] = 'TRUE' if skip else 'FALSE'
        verb = 'updated'
    else:
        newrow = [''] * len(hdr)
        newrow[0] = objname
        base = {'skip': 'FALSE'}
        for i, h in enumerate(hdr):
            if h in base:
                newrow[i] = base[h]
            elif h in config.DEFAULT_STAMP_CLIMS:
                newrow[i] = fmt(config.DEFAULT_STAMP_CLIMS[h])
        newrow[ix['thumb_size_arcsec']] = fmt(thumb_size)
        for k in keys:
            newrow[ix[k]] = fmt(clims[k])
        if skip is not None:
            newrow[ix['skip']] = 'TRUE' if skip else 'FALSE'
        rows.append(newrow)
        verb = 'added'
    out = io.StringIO()
    csv.writer(out, lineterminator=nl).writerows(rows)
    with open(p, 'w', newline='') as fh:
        fh.write(out.getvalue())
    return f"{verb} {objname} in {p.name}"


# ── stamp preview ─────────────────────────────────────────────────────────────

def stamp_channels(objname: str):
    """(labels, {'r','g','b': Path}) -- the three input images the stamp step would use (standard mode)."""
    import hst_products as hp
    prods = layout.discover_products(target_dir(objname))
    uv_order = hp._uv_order()
    filts = sorted(prods, key=lambda b: (not config.is_ir_filter(b),
                                         uv_order.index(b) if b in uv_order else len(uv_order), b))
    if len(filts) == 2:
        p1, p2 = prods[filts[0]], prods[filts[1]]
        return filts, {'r': hp._stamp_image(p1), 'g': p2.path('green'), 'b': hp._stamp_image(p2)}
    if len(filts) >= 3:
        chosen = {c: next((f for f in cands if f in filts), None) for c, cands in config.RGB_CHANNEL_FILTERS.items()}
        if None in chosen.values():
            raise RuntimeError(f'filters {filts} do not cover every RGB channel')
        labels = [chosen['red'], chosen['green'], chosen['blue']]
        return labels, {'r': hp._stamp_image(prods[labels[0]]), 'g': hp._stamp_image(prods[labels[1]]),
                        'b': hp._stamp_image(prods[labels[2]])}
    raise RuntimeError('fewer than two reduced filters -- no colour stamp for this target')


_PREVIEW_CACHE = {}


def preview_gray(objname: str, thumb_size: float, max_pix=700):
    """(labels, {'gray': array}, (ra, dec)) -- the single filter image of a one-filter target cut around the
    stamp centre, for the two-panel greyscale preview. Same file the stamp step reads (`*_img_L1`, else `sci`)."""
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.nddata import Cutout2D
    from astropy.wcs import WCS
    ra, dec = coordinate_sources(objname)['used']
    prods = layout.discover_products(target_dir(objname))
    if len(prods) != 1:
        raise RuntimeError('not a single-filter target')
    band = next(iter(prods))
    prod = prods[band]
    img = prod.path('img') if prod.path('img').exists() else prod.sci
    if not Path(img).exists():
        raise FileNotFoundError(f'stamp input missing: {Path(img).name}')
    with fits.open(img) as h:
        hd = next(x for x in h if x.data is not None and x.data.ndim == 2)
        data, w = hd.data.astype(float), WCS(hd.header)
    ps = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600)
    n = int(thumb_size / ps)
    cut = Cutout2D(data, SkyCoord(ra, dec, unit='deg'), (n, n), wcs=w, mode='partial', fill_value=np.nan)
    step = max(1, int(np.ceil(n / max_pix)))
    return [band], {'gray': np.nan_to_num(cut.data[::step, ::step])}, (ra, dec)


def preview_cutouts(objname: str, thumb_size: float, max_pix=700):
    """Three aligned cutouts (r, g, b) around the target centre, on the red image's grid, for fast
    slider previews. Cached per (target, size, centre). Approximates the final stamp (aplpy)."""
    from astropy.coordinates import SkyCoord
    from astropy.nddata import Cutout2D
    from reproject import reproject_interp
    ra, dec = coordinate_sources(objname)['used']
    key = (objname, round(thumb_size, 3), round(ra, 6), round(dec, 6))
    if key in _PREVIEW_CACHE:
        return _PREVIEW_CACHE[key]
    if len(layout.discover_products(target_dir(objname))) == 1:
        return preview_gray(objname, thumb_size, max_pix)
    labels, files = stamp_channels(objname)
    missing = [Path(f).name for f in files.values() if not Path(f).exists()]
    if missing:
        raise FileNotFoundError(f'stamp input(s) missing: {missing}')
    from astropy.io import fits
    img = {}
    for c, f in files.items():
        with fits.open(f) as h:
            hd = next(x for x in h if x.data is not None and x.data.ndim == 2)
            img[c] = (hd.data.astype(float), hd.header)
    from astropy.wcs import WCS
    rd, rh = img['r']
    wr = WCS(rh)
    ps = float(np.sqrt(abs(np.linalg.det(wr.pixel_scale_matrix))) * 3600)
    n = int(thumb_size / ps)
    cut = Cutout2D(rd, SkyCoord(ra, dec, unit='deg'), (n, n), wcs=wr, mode='partial', fill_value=np.nan)
    out = {'r': cut.data}
    hdr = cut.wcs.to_header()
    hdr['NAXIS1'], hdr['NAXIS2'] = n, n
    for c in ('g', 'b'):
        d, h = img[c]
        arr, _ = reproject_interp((d, WCS(h)), cut.wcs, shape_out=(n, n), order='bilinear')
        out[c] = arr
    step = max(1, int(np.ceil(n / max_pix)))
    out = {c: np.nan_to_num(a[::step, ::step]) for c, a in out.items()}
    res = (labels, out, (ra, dec))
    _PREVIEW_CACHE[key] = res
    if len(_PREVIEW_CACHE) > 6:
        _PREVIEW_CACHE.pop(next(iter(_PREVIEW_CACHE)))
    return res


def render_rgb(cutouts: dict, clims: dict) -> np.ndarray:
    """Linear stretch per channel exactly like aplpy.make_rgb_image(stretch='linear'): (x-vmin)/(vmax-vmin)."""
    chans = []
    for c in 'rgb':
        lo, hi = float(clims[f'vmin_{c}']), float(clims[f'vmax_{c}'])
        if hi <= lo:
            hi = lo + 1e-9
        chans.append(np.clip((cutouts[c] - lo) / (hi - lo), 0, 1))
    return np.dstack(chans)


# ── per-target reduction parameters (pipeline_config.yaml) ──────────────────────
# (yaml path, label, kind). The file stores the full effective values, so what is shown is what the
# next run uses. A value equal to the code default follows the default if it changes later.
REDUCTION_PARAMS = [
    (('processing', 'uv_drizzle', 'driz_cr_grow'), 'driz_cr grow (px)', int),
    (('processing', 'uv_drizzle', 'driz_cr_scale'), 'driz_cr scale', str),
    (('processing', 'uv_drizzle', 'n2_lacosmic'), 'N=2 L.A.Cosmic path (False = standard driz_cr)', bool),
    (('processing', 'uv_n2_cosmic_rays', 'pairwise', 'threshold_k'), 'pairwise k', float),
    (('processing', 'uv_n2_cosmic_rays', 'pairwise', 'robust_sigma'), 'pairwise robust sigma (MAD)', bool),
    (('processing', 'uv_n2_cosmic_rays', 'pairwise', 'protect_min_nsigma'), 'pairwise protect nsigma (blank = off)', 'optfloat'),
    (('processing', 'uv_n2_cosmic_rays', 'pairwise', 'band_defaults'), 'use the per-filter pairwise defaults (F606W: Sept.)', bool),
    (('processing', 'uv_core_protection', 'enabled'), 'bright-core protection ON (clear archive CR flags on bright cores)', bool),
    (('processing', 'uv_core_protection', 'min_area_px'), '  core: min flagged area (px)', int),
    (('processing', 'uv_core_protection', 'max_elongation'), '  core: max elongation (round = 1)', float),
    (('processing', 'uv_core_protection', 'min_peak_sigma'), '  core: min peak (sky sigma)', float),
    (('processing', 'uv_core_protection', 'faint_min_area_px'), '  faint-core rule: min area px (0 = off; IR filters only unless set per filter)', int),
    (('processing', 'uv_core_protection', 'faint_max_elongation'), '  faint-core rule: max elongation', float),
    (('processing', 'uv_drizzle', 'final_pixfrac_final'), 'final pixfrac', float),
    (('products', 'cutout_size_arcsec'), 'cutout size (arcsec)', float),
]


def _yaml_get(data, path):
    for k in path:
        if not isinstance(data, dict) or k not in data:
            return None
        data = data[k]
    return data


def read_reduction_params(objname: str) -> dict:
    """{label: value} from the target's pipeline_config.yaml; {} if the file does not exist yet."""
    data = load_target_cfg(objname)
    if not data:
        return {}
    return {path: _yaml_get(data, path) for path, _l, _k in REDUCTION_PARAMS}


def _yaml_set_scalar(text: str, path, literal: str) -> str:
    """Replace one scalar's value in YAML text by walking the indentation path (comments survive)."""
    lines = text.split('\n')
    lo, hi, indent = 0, len(lines), -1
    for depth, key in enumerate(path):
        hit = None
        for i in range(lo, hi):
            ln = lines[i]
            st = ln.lstrip(' ')
            if not st or st.startswith('#'):
                continue
            ind = len(ln) - len(st)
            if ind <= indent:
                break                                              # left the parent block
            if ind == indent + 2 if depth else ind == 0:
                if st.startswith(key + ':'):
                    hit = i
                    break
        if hit is None:
            raise KeyError('.'.join(path))
        if depth == len(path) - 1:
            ln = lines[hit]
            head = ln.split(':', 1)[0]
            lines[hit] = f'{head}: {literal}'
            return '\n'.join(lines)
        indent = len(lines[hit]) - len(lines[hit].lstrip(' '))
        lo = hit + 1
        hi = len(lines)
    raise KeyError('.'.join(path))


def save_reduction_params(objname: str, values: dict) -> str:
    """Write {yaml path tuple: python value} into the target's pipeline_config.yaml (backed up first).
    Only `processing` / `products` values are touched; the file stays valid YAML or nothing is written."""
    import yaml
    p = target_dir(objname) / 'pipeline_config.yaml'
    if not p.exists():
        raise FileNotFoundError(f'{p} does not exist yet -- process the target once first')
    text = p.read_text()
    for path, val in values.items():
        if val is None:
            lit = 'null'
        elif isinstance(val, bool):
            lit = 'true' if val else 'false'
        else:
            lit = str(val)
        text = _yaml_set_scalar(text, path, lit)
    yaml.safe_load(text)
    backup_file(p)
    p.write_text(text)
    return f'saved {len(values)} reduction parameter(s) for {objname} (re-run the target to use them)'


# ── start-up paths (the `paths:` block of pipeline_settings.yaml) ───────────────
# (key, label, kind, required, default relative to the data directory). Nothing here is an absolute path:
# the user chooses every location in the start-up window and it is written to the settings file.
PATH_FIELDS = [
    ('main_dir', 'Data directory (per-target folders, {pid}_targets.csv)', 'dir', True, None),
    ('data_dir', 'Cutout output directory', 'dir', False, ''),
    ('postage_stamp_dir', 'Postage-stamp directory', 'dir', False, 'postage_stamps'),
    ('lens_proc_dir', 'PSF models directory (psf_model_<band>.h5)', 'dir', False, 'lens_processing'),
    ('hst_data_cache', 'Raw-data cache (optional; checked before MAST)', 'dir', False, 'HST_data'),
    ('postage_stamp_config_csv', 'Stamp-config CSV', 'csv', False, 'postage_stamp_config.csv'),
    ('batch_tracker_csv', 'Batch tracker CSV', 'csv', False, 'batch_processing_tracker.csv'),
]
EXAMPLE_SETTINGS = HERE / 'pipeline_settings.example.yaml'


def resolve_path(value: str, main_dir: str) -> Path:
    """A path as typed in the start-up window / stored in the settings: `{data_directory}` and relative
    paths are taken relative to the data directory (same rule as config._path)."""
    p = Path(str(value).replace(config.DATA_DIRECTORY_TOKEN, str(main_dir))).expanduser()
    return p if p.is_absolute() else Path(main_dir) / p


def condense_path(value: str, main_dir: str) -> str:
    """Absolute path inside the data directory -> `{data_directory}/...` (anything else unchanged)."""
    v = str(value).strip()
    if not v or not main_dir:
        return v
    try:
        rel = Path(v).expanduser().relative_to(Path(main_dir).expanduser())
    except ValueError:
        return v
    return config.DATA_DIRECTORY_TOKEN + ('' if str(rel) == '.' else '/' + rel.as_posix())


def read_path_settings(settings_file) -> dict:
    """{key: str} of the `paths:` block of a settings file ({} if it is missing or unreadable)."""
    import yaml
    try:
        data = yaml.safe_load(Path(settings_file).read_text()) or {}
    except (OSError, yaml.YAMLError):
        return {}
    paths = data.get('paths') or {}
    return {k: str(v) for k, v in paths.items() if v}


def _set_paths_text(text: str, values: dict) -> str:
    """Set/clear keys of the top-level `paths:` block in YAML text, keeping comments and other lines.
    A non-empty value replaces the key's active line (or is added after its commented example / at the end
    of the block); an empty value comments the active line out."""
    import re
    lines = text.split('\n')
    i0 = next((i for i, l in enumerate(lines) if re.match(r'paths:\s*(#.*)?$', l)), None)
    if i0 is None:
        at = next((i + 1 for i, l in enumerate(lines) if l.startswith('settings_version')), 0)
        lines[at:at] = ['', 'paths:']
        i0 = at + 1
    for key, val in values.items():
        end = i0 + 1
        while end < len(lines) and (not lines[end].strip() or lines[end].startswith((' ', '\t'))):
            end += 1
        last = max([i0] + [i for i in range(i0 + 1, end) if lines[i].strip()])
        act = next((i for i in range(i0 + 1, end) if re.match(rf'\s+{key}:(\s|$)', lines[i])), None)
        if val:
            new = f'  {key}: {json.dumps(str(val))}'
            if act is not None:
                lines[act] = new
            else:
                com = next((i for i in range(i0 + 1, end) if re.match(rf'\s+#\s*{key}:\s*\S', lines[i])), None)
                lines.insert((com if com is not None else last) + 1, new)
        elif act is not None:
            lines[act] = '  # ' + lines[act].lstrip()
    return '\n'.join(lines)


def write_path_settings(settings_file, values: dict) -> str:
    """Write the chosen paths into `settings_file` (created from the shipped example if it does not exist).
    An existing file is copied to `<name>.bak_<timestamp>` next to it first, and only when something changes.
    Returns a one-line description of what happened."""
    import yaml
    p = Path(settings_file)
    created = not p.exists()
    old = EXAMPLE_SETTINGS.read_text() if created else p.read_text()
    cur = (yaml.safe_load(old) or {}).get('paths') or {}
    changed = {k: v for k, v in values.items() if str(cur.get(k) or '') != str(v or '')}   # untouched keys keep their text
    new = _set_paths_text(old, changed)
    got = (yaml.safe_load(new) or {}).get('paths') or {}
    for k, v in values.items():
        if (str(got.get(k) or '') != str(v or '')):
            raise RuntimeError(f"could not write paths.{k} into {p}")
    if not created and new == old:
        return f'{p.name}: paths unchanged'
    if created:
        p.parent.mkdir(parents=True, exist_ok=True)
    else:
        shutil.copy2(p, p.with_name(f"{p.name}.bak_{datetime.now():%Y%m%d_%H%M%S}"))
    p.write_text(new)
    return (f'created {p} from the example (add your `proposals:` entries before running)' if created
            else f'saved the paths into {p} (previous copy kept as {p.name}.bak_*)')


# ── settings summary ──────────────────────────────────────────────────────────

def settings_summary() -> list:
    """[(section, text)] read-only view of the settings in force."""
    s = []
    s.append(('Settings file', str(config.SETTINGS_PATH or '(none found)')))
    s.append(('Parent catalogue', str(config.PARENT_CATALOGUE_CSV or '(none chosen)')))
    s.append(('main_dir', str(config.MAIN_DIR)))
    s.append(('postage stamps', str(config.POSTAGE_STAMP_DIR)))
    s.append(('raw-data cache', str(getattr(config, 'HST_DATA_CACHE', ''))))
    s.append(('tracker', str(config.BATCH_TRACKER_CSV)))
    s.append(('stamp config', str(config.POSTAGE_STAMP_CONFIG_CSV)))
    s.append(('proposals', '\n'.join(f'{p}  {b}  {c}' for p, b, c in config.ALL_PROPOSALS)))
    s.append(('default stamp clims', ', '.join(f'{k}={config.DEFAULT_STAMP_CLIMS[k]}' for k in CLIM_KEYS)))
    s.append(('excluded exposures', '\n'.join(f'{o} {r}: {w}'[:150] for (o, r), w in
                                               config.EXCLUDED_EXPOSURES.items()) or '(none)'))
    s.append(('accepted exposures', '\n'.join(f'{o} {r}: {w}'[:150] for (o, r), w in
                                               config.ACCEPTED_EXPOSURES.items()) or '(none)'))
    ud, n2 = config.UV_DRIZZLE_DEFAULTS, config.PAIRWISE_CR_DEFAULTS
    s.append(('UV/optical drizzle defaults', f"n2_lacosmic={ud['n2_lacosmic']}  driz_cr_scale={ud['driz_cr_scale']}  "
                                             f"driz_cr_grow={ud['driz_cr_grow']}  pixfrac={ud['final_pixfrac_initial']}/{ud['final_pixfrac_final']}  "
                                             f"pixel={ud['pixel_size']}\"  tolerance={ud['tolerance']}"))
    s.append(('IR drizzle defaults', f"pixel={config.IR_DRIZZLE_DEFAULTS['pixel_size']}\"  tolerance={config.IR_DRIZZLE_DEFAULTS['tolerance']}  "
                                     f"threshold={config.IR_DRIZZLE_DEFAULTS['tweak_threshold']}"))
    s.append(('N=2 pairwise CR defaults', f"k={n2['threshold_k']}  robust_sigma={n2['robust_sigma']}  protect_min_nsigma={n2['protect_min_nsigma']}  "
                                          f"dilation={n2['dilation_px']}  band_defaults={n2['band_defaults']}"))
    s.append(('per-filter pairwise defaults', '\n'.join(f'{b}: {v}' for b, v in config.PAIRWISE_CR_BAND_DEFAULTS.items()) or '(none)'))
    s.append(('per-filter drizzle defaults', str(config.UV_BAND_DEFAULTS or '(none)')))
    s.append(('faint-core rule', str(config.CORE_PROTECTION_DEFAULTS.get('faint_core_by_filter') or 'automatic: ON for IR filters, OFF for UV/optical')))
    s.append(('default cutout size (arcsec)', str(config.DEFAULT_CUTOUT_SIZE_ARCSEC)))
    s.append(('delete_excluded_raw', str(getattr(config, 'DELETE_EXCLUDED_RAW', True))))
    return s
