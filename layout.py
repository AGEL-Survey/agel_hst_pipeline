"""
layout.py — where per-filter, multi-PID products live and what they are called.

Directory layout, per target (MAIN_DIR/{objname}/HST/):

    {filter}/                          the COMBINED products of that filter: all exposures
        |                              from ALL proposals drizzled together; every file name
        |                              carries every contributing PID, e.g.
        |   AGEL020613-011417A_F200LP_WFC3_16773-18479_drc_sci_L2.fits
        +-- {pid}_{filter}/            the raw exposures (FLT/FLC) of ONE proposal, directly
                                       inside this directory (no raw_data/ level), limited to
                                       the exposures actually used in the processing

File names follow the AGEL data guidelines (the agel-data-compliance package, rules.py):
{agelname}_{filter}_{camera}_{PIDs}_..._L{level}.fits, with a data-level flag:
  L1  combined exposures from ONE visit
  L2  combined mosaic spanning several visits (and/or proposals)
  L3  derived products (reprojected/green images, cutouts, figures)

Older layouts are still READ so earlier targets keep working:
  * HST/{pid}_{filter}/raw_data/      raw exposures in the previous (flat) layout
  * HST/{pid}_{filter}/{obj}_{filter}_{camera}_{drz|drc}_sci.fits   per-proposal products
    from before filters were combined (new output for such a product keeps its old names)
Only the nested layout above is written by the pipeline; raw exposures of an older
layout are never deleted.
"""

import re
from dataclasses import dataclass
from pathlib import Path

from astropy.io import fits

import camera_detect

import numpy as np
from astropy.stats import sigma_clipped_stats

from config import (ACCEPTED_EXPOSURES, DATA_QUALITY_CHECK, EXCLUDED_EXPOSURES, EXPFLAG_ALLOWED, FGSLOCK_REJECT,
                    STREAK_F5_ABSOLUTE, STREAK_F5_ABSOLUTE_ALONE, STREAK_F5_RATIO, STREAK_MIN_SIBLINGS,
                    STREAK_NSIGMA, camera_for, drizzle_suffix, raw_glob)

FILTER_RE = r'F\d{3,4}[A-Z]{1,2}'
_FILTER_DIR = re.compile(rf'^{FILTER_RE}$')
_LEGACY_DIR = re.compile(rf'^(\d+)_({FILTER_RE})$')
# what follows "{target}_{band}_" in a combined science file name
_COMBINED_TAIL = re.compile(r'^(?P<cam>[A-Za-z0-9]+)_(?P<pids>(?:PID)?\d+(?:-\d+)*)_(?P<sfx>drz|drc)_sci_L(?P<lvl>\d)\.fits$')
_LEGACY_TAIL = re.compile(r'^(?P<cam>[A-Za-z0-9]+)_(?P<sfx>drz|drc)_sci\.fits$')


def info_path(target_dir, name, migrate=False):
    """Path of a target's pipeline_config.yaml / README.md: {target}/HST/{name}.

    A file still in the target directory itself (the earlier layout) is returned as it is,
    or, with migrate=True (writers), moved into HST/ first."""
    target_dir = Path(target_dir)
    new, old = target_dir / 'HST' / name, target_dir / name
    if migrate:
        new.parent.mkdir(parents=True, exist_ok=True)
        if old.is_file() and not new.exists():
            old.replace(new)
    elif old.is_file() and not new.exists():
        return old
    return new


def pid_tag(pids):
    """'16773-18479' from any iterable of proposal IDs (numeric order, de-duplicated)."""
    return '-'.join(str(p) for p in sorted({int(p) for p in pids}))


def pids_from_tag(tag):
    """Proposal ids in a tag ('16773-18479'; an old-style 'PID16773-18479' is accepted too)."""
    return [p for p in tag.replace('PID', '').split('-') if p]


def is_filter_dir(name):
    return bool(_FILTER_DIR.match(name))


# ── raw-exposure inventory and data level ───────────────────────────────────

def raw_pid_dir(target_dir, pid, band):
    """The directory the pipeline writes one proposal's raw exposures of a filter to:
    HST/{band}/{pid}_{band}/ (files directly inside)."""
    return Path(target_dir) / 'HST' / band / f'{pid}_{band}'


def raw_files_of(target_dir, pid, band):
    """Raw FLT/FLC files of one proposal+filter wherever they are: the nested
    HST/{band}/{pid}_{band}/ first, else the older flat HST/{pid}_{band}/raw_data/."""
    nested = raw_pid_dir(target_dir, pid, band)
    for d in (nested, nested / 'raw_data', Path(target_dir) / 'HST' / f'{pid}_{band}' / 'raw_data'):
        files = [f for f in sorted(d.glob(raw_glob(band))) if not f.name.startswith('._')]
        if files:
            return files
    return []


def pid_of_raw(path):
    """Proposal id of a raw exposure from the directory it sits in ({pid}_{band}/, or
    the older {pid}_{band}/raw_data/)."""
    p = Path(path)
    for d in (p.parent, p.parent.parent):          # {pid}_{band}/ or {pid}_{band}/raw_data/
        m = _LEGACY_DIR.match(d.name)
        if m:
            return m.group(1)
    return '?'


def is_nested_raw_dir(path):
    """True if `path` (a file or directory) lies inside a nested raw directory
    HST/{band}/{pid}_{band}/."""
    parts = Path(path).parts
    return any(_FILTER_DIR.match(a) and _LEGACY_DIR.match(b) and b.endswith('_' + a)
               for a, b in zip(parts, parts[1:]))


def raw_inventory(target_dir, band, camera=None):
    """[(pid, path)] of every raw exposure of `band` across all proposals (nested
    HST/{band}/{pid}_{band}/, or the older HST/{pid}_{band}/raw_data/). If `camera`
    is given, proposals whose exposures were taken with a different camera
    (confirmed from the raw headers by camera_detect; config.ALL_PROPOSALS only as fallback) are skipped -- exposures from different cameras are never
    combined."""
    hst = Path(target_dir) / 'HST'
    pids = set()
    for d in list((hst / band).glob(f'*_{band}')) + list(hst.glob(f'*_{band}')):
        m = _LEGACY_DIR.match(d.name)
        if m and m.group(2) == band and d.is_dir():
            pids.add(m.group(1))
    out = []
    for pid in sorted(pids, key=int):
        files = raw_files_of(target_dir, pid, band)
        if camera is not None:
            # the raw headers decide (camera_detect); the registry is only the fallback
            cam, _ = camera_detect.camera_of_files(files)
            if (cam or camera_for(pid, band)) != camera:
                continue
        out += [(pid, f) for f in files]
    return out


def _screen_cfg(settings):
    """config.py screen constants, overridden by a per-target settings dict (target_config)."""
    c = {'data_quality_check': DATA_QUALITY_CHECK, 'expflag_allowed': EXPFLAG_ALLOWED,
         'fgslock_reject': FGSLOCK_REJECT, 'streak_nsigma': STREAK_NSIGMA,
         'streak_f5_absolute': STREAK_F5_ABSOLUTE, 'streak_f5_ratio': STREAK_F5_RATIO,
         'streak_min_siblings': STREAK_MIN_SIBLINGS, 'streak_f5_absolute_alone': STREAK_F5_ABSOLUTE_ALONE,
         'excluded_exposures': {}, 'accepted_exposures': {}}
    c.update(settings or {})
    return c


def accepted_reason(path, target=None, settings=None):
    """Reason string if the user explicitly accepted this exposure despite its header flags
    (config.ACCEPTED_EXPOSURES / the target's exposure_screen.accepted_exposures), else None."""
    root = Path(path).name.split('_')[0]
    return ACCEPTED_EXPOSURES.get((target, root)) or _screen_cfg(settings)['accepted_exposures'].get(root)


def exposure_problem(path, target=None, settings=None):
    """Reason string if a raw exposure should be excluded from processing, else None.

    Checks config.EXCLUDED_EXPOSURES (manual), then the archive header: EXPTIME,
    EXPFLAG (config.EXPFLAG_ALLOWED) and FGSLOCK (config.FGSLOCK_REJECT). The file
    is only read, never changed. `settings` (optional) overrides those constants for this
    target and adds its own excluded_exposures {rootname: reason}."""
    cfg = _screen_cfg(settings)
    root = Path(path).name.split('_')[0]
    manual = EXCLUDED_EXPOSURES.get((target, root)) or cfg['excluded_exposures'].get(root)
    if manual:
        return f'manually excluded: {manual}'
    try:
        hdr = fits.getheader(path, 0)
    except Exception as exc:                                          # noqa: BLE001
        return f'header unreadable ({type(exc).__name__})'
    exptime = hdr.get('EXPTIME')
    if exptime is not None and float(exptime) <= 0:
        return f'EXPTIME={exptime}'
    if accepted_reason(path, target, settings):
        return None            # header flags overridden by an explicit, recorded user decision
    flag = str(hdr.get('EXPFLAG', 'NORMAL')).strip()
    if flag not in cfg['expflag_allowed']:
        return f'EXPFLAG={flag!r} (allowed: {sorted(cfg["expflag_allowed"])})'
    lock = str(hdr.get('FGSLOCK', '')).strip()
    if lock in cfg['fgslock_reject']:
        return f'FGSLOCK={lock!r} (guide-star lock lost)'
    return None


# per-file pixel-quality metrics from the most recent screen (path -> dict), so the
# caller can log them
QUALITY_METRICS = {}


def bright_pixel_fraction(path, nsigma=STREAK_NSIGMA, step=4):
    """f5-style streak metric: fraction of finite pixels more than `nsigma`
    robust sigmas above the sky median, over all SCI extensions (every `step`-th
    pixel). Returns (fraction, sky_median, sky_sigma). The file is only read."""
    n_bright = n_valid = 0
    meds, sigs = [], []
    with fits.open(path, memmap=True) as hdul:
        n_sci = sum(1 for h in hdul if h.name == 'SCI')
        for ext in range(1, n_sci + 1):
            sci = np.asarray(hdul['SCI', ext].data[::step, ::step], dtype=float)
            # Deliberately NOT DQ-masked: the archive pipeline flags much of a streak
            # (and of a scattered-light arc) as bad/CR pixels, so masking would hide
            # exactly the signal this metric exists to find. Sibling exposures see
            # the same unmasked cosmic-ray/hot-pixel baseline, so the ratio test is fair.
            vals = sci[np.isfinite(sci)]
            if vals.size < 100:
                continue
            _, med, sd = sigma_clipped_stats(vals, sigma=3.0, maxiters=5)
            if not np.isfinite(sd) or sd <= 0:
                continue
            n_bright += int((vals > med + nsigma * sd).sum())
            n_valid += int(vals.size)
            meds.append(med); sigs.append(sd)
    if n_valid == 0:
        return float('nan'), float('nan'), float('nan')
    return n_bright / n_valid, float(np.median(meds)), float(np.median(sigs))


def screen_exposures(inventory, target=None, settings=None):
    """Split a raw_inventory() list (one filter/camera) into (kept, excluded);
    excluded is [(pid, path, reason)]. Exposures are never deleted or modified.

    Two stages: (1) header/manual rules (exposure_problem: EXPTIME, EXPFLAG, FGSLOCK,
    config.EXCLUDED_EXPOSURES); (2) if config.DATA_QUALITY_CHECK, a pixel-based
    streak test on the survivors (config.STREAK_*): an exposure whose bright-pixel
    fraction is far above its siblings' -- the signature of a guide-star failure --
    is excluded. Metrics for every measured file land in layout.QUALITY_METRICS.
    `settings` = per-target overrides of the config.py constants (target_config.screen_settings)."""
    cfg = _screen_cfg(settings)
    kept, excluded = [], []
    for pid, f in inventory:
        why = exposure_problem(f, target, settings)
        (excluded.append((pid, f, why)) if why else kept.append((pid, f)))

    if cfg['data_quality_check'] and kept:
        metrics = {}
        for pid, f in kept:
            try:
                frac, med, sd = bright_pixel_fraction(f, nsigma=cfg['streak_nsigma'])
            except Exception as exc:                                   # noqa: BLE001
                frac, med, sd = float('nan'), float('nan'), float('nan')
                metrics[f] = {'f5': frac, 'median': med, 'sigma': sd, 'error': type(exc).__name__}
                continue
            metrics[f] = {'f5': frac, 'median': med, 'sigma': sd}
        QUALITY_METRICS.update({str(k): v for k, v in metrics.items()})
        survivors = []
        for pid, f in kept:
            m = metrics[f]
            frac = m['f5']
            if not np.isfinite(frac):
                survivors.append((pid, f))
                continue
            sib = [metrics[g]['f5'] for _, g in kept if g != f and np.isfinite(metrics[g]['f5'])]
            if len(sib) >= cfg['streak_min_siblings']:
                sib_med = float(np.median(sib))
                bad = frac > cfg['streak_f5_absolute'] and frac > cfg['streak_f5_ratio'] * sib_med
                detail = f'{frac * 100:.1f}% of pixels > {cfg["streak_nsigma"]:g} sigma vs {sib_med * 100:.1f}% median of {len(sib)} sibling exposures'
            else:
                bad = frac > cfg['streak_f5_absolute_alone']
                detail = f'{frac * 100:.1f}% of pixels > {cfg["streak_nsigma"]:g} sigma (too few siblings to compare; limit {cfg["streak_f5_absolute_alone"] * 100:.0f}%)'
            if bad:
                excluded.append((pid, f, 'streaks/scattered light (likely guide-star failure): ' + detail))
            else:
                survivors.append((pid, f))
        kept = survivors
    return kept, excluded


def visit_of(path):
    """Visit id from an HST rootname (ipppssoot: characters 5-6 are the visit)."""
    return Path(path).name.split('_')[0][4:6]


def data_level(inventory):
    """AGEL data level of a combination: 1 if every exposure is from one visit of
    one proposal, else 2 (multi-visit / multi-proposal mosaic)."""
    visits = {(pid, visit_of(f)) for pid, f in inventory}
    return 1 if len(visits) <= 1 else 2


# ── products ────────────────────────────────────────────────────────────────

@dataclass
class Product:
    target: str
    band: str
    camera: str
    dir: Path
    legacy: bool
    sfx: str               # 'drz' (IR) or 'drc' (UV/optical)
    pid_tag: str = ''      # combined products: '16773-18479'
    level: int = 1         # combined products: data level of the mosaic
    pid: str = ''          # legacy products: the proposal directory's ID

    @property
    def pids(self):
        return [self.pid] if self.legacy else pids_from_tag(self.pid_tag)

    @property
    def prefix(self):
        base = f'{self.target}_{self.band}_{self.camera}'
        return base if self.legacy else f'{base}_{self.pid_tag}'

    def path(self, kind):
        """Path of one product. kinds: sci wht ctx img scaled green cutout_h5 cutout_fits."""
        p, s = self.prefix, self.sfx
        lv = '' if self.legacy else f'_L{self.level}'
        name = {
            'sci':         f'{p}_{s}_sci{lv}.fits',
            'wht':         f'{p}_{s}_wht{lv}.fits',
            'ctx':         f'{p}_{s}_ctx{lv}.fits',
            'img':         f'{p}_{s}_img_L{1 if self.legacy else self.level}.fits',
            'scaled':      f'{p}_{s}_img_scaled_L3.fits',
            'green':       f'{p}_green_img_scaled_L3.fits',
            'cutout_h5':   f'{p}_cutout_L3.h5',
            'cutout_fits': f'{p}_cutout_L3.fits',
        }[kind]
        return self.dir / name

    @property
    def sci(self):
        return self.path('sci')

    @property
    def wht(self):
        return self.path('wht')

    @property
    def label(self):
        return f"{self.band} ({'/'.join(self.pids)}{', legacy layout' if self.legacy else ''})"


def combined_product(target, band, camera, pids, level, target_dir):
    return Product(target, band, camera, Path(target_dir) / 'HST' / band, False,
                   drizzle_suffix(band), pid_tag=pid_tag(pids), level=int(level))


def find_product(target_dir, band, target=None):
    """The reduced product of `band` for one target: the combined {band}/ product if
    present, else the newest-proposal legacy {pid}_{band}/ product, else None."""
    target_dir = Path(target_dir)
    target = target or target_dir.name
    sfx = drizzle_suffix(band)
    hst = target_dir / 'HST'

    fdir = hst / band
    if fdir.is_dir():
        head = f'{target}_{band}_'
        cands = []
        for p in fdir.glob(f'{head}*_{sfx}_sci_L[0-9].fits'):
            m = _COMBINED_TAIL.match(p.name[len(head):])
            if m and m.group('sfx') == sfx:
                cands.append((p.stat().st_mtime, m))
        if cands:
            m = max(cands, key=lambda c: c[0])[1]
            return Product(target, band, m.group('cam'), fdir, False, sfx,
                           pid_tag=m.group('pids'), level=int(m.group('lvl')))

    legacy = []
    for d in hst.glob(f'*_{band}') if hst.is_dir() else []:
        m = _LEGACY_DIR.match(d.name)
        if m and m.group(2) == band:
            legacy.append((int(m.group(1)), d))
    for pid, d in sorted(legacy, reverse=True):          # newest proposal first
        head = f'{target}_{band}_'
        for p in sorted(d.glob(f'{head}*_{sfx}_sci.fits')):
            m = _LEGACY_TAIL.match(p.name[len(head):])
            if m and m.group('sfx') == sfx:
                return Product(target, band, m.group('cam'), d, True, sfx, pid=str(pid))
    return None


def discover_products(target_dir):
    """{band: Product} for every reduced filter of a target (combined preferred)."""
    hst = Path(target_dir) / 'HST'
    bands = set()
    if hst.is_dir():
        for d in hst.iterdir():
            if not d.is_dir():
                continue
            if is_filter_dir(d.name):
                bands.add(d.name)
            else:
                m = _LEGACY_DIR.match(d.name)
                if m:
                    bands.add(m.group(2))
    out = {}
    for b in sorted(bands):
        prod = find_product(target_dir, b)
        if prod is not None:
            out[b] = prod
    return out


def remove_filter_products(target_dir, band):
    """Delete every reduced product of one filter (the files directly in HST/{band}/: mosaics, weights,
    context, scaled / green images, cutouts). The raw exposures live in the {pid}_{band}/ sub-folders
    and are never touched. Returns the removed file names."""
    fdir = Path(target_dir) / 'HST' / band
    removed = []
    if fdir.is_dir():
        for p in sorted(fdir.iterdir()):
            if p.is_file() and not p.name.startswith('.'):
                p.unlink()
                removed.append(p.name)
    return removed


def remove_stale(out_dir, target, band, camera, keep_prefix):
    """Delete products of an earlier combination of this target/band (different
    PID set) so a filter directory only ever holds the current one. Returns the
    removed file names."""
    out_dir = Path(out_dir)
    base = f'{target}_{band}_{camera}_'
    removed = []
    for p in sorted(out_dir.glob(f'{base}[0-9]*')):         # PID-tagged products only
        if p.is_file() and not p.name.startswith(keep_prefix + '_'):
            p.unlink()
            removed.append(p.name)
    return removed
