"""
hst_reduction.py — HST data reduction pipeline

Runs four steps in sequence for the proposal defined in config.py:
  1. Download  : fetch FLC/FLT files from MAST
  2. Drizzle   : align and drizzle IR (F140W etc.) and UV/optical (all other) exposures
  3. Reproject : resample UV frames onto the IR pixel grid, rename to *_L1.fits
  4. Green     : build synthetic green image from IR + UV for RGB composites

Usage:
    python hst_reduction.py [--steps 1234] [--target AGEL...] [--interactive]

    --steps        string of step numbers to run (default: all, e.g. '234' skips download)
    --target       run only one target (useful for testing / re-running a single object)
    --interactive, -i
                   review/override AstroDrizzle+TweakReg parameters before step 2 runs,
                   and confirm (or skip) each target's drizzle interactively
"""

import argparse
import gc
import glob
import os
import re
import shutil
import stat
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp

import config
from config import (
    ACTIVE_CAMERA,
    ACTIVE_FILTERS,
    ACTIVE_PROPOSAL_ID,
    ACTIVE_TARGETS_CSV,
    IR_DRIZZLE_DEFAULTS,
    LACOSMIC_DEFAULTS,
    MAIN_DIR,
    PAIRWISE_CR_DEFAULTS,
    SHIFTFILE_QC_RAISE,
    SOURCE_PROTECTION_DEFAULTS,
    TWEAK_PARAM_OVERRIDES,
    UV_DRIZZLE_DEFAULTS,
    camera_for,
    drizzle_suffix,
    ir_entries,
    is_ir_filter,
    uv_entries,
)
import agel_compliance
import camera_detect
import layout
import pipeline_qc
import target_config as tcfg
from agel_targets import resolve_z
import target_log as tlog
from stwcs.wcsutil import altwcs as stwcs_altwcs

# ── Interactive helpers ─────────────────────────────────────────────────────────

def _prompt_yes_no(prompt: str, default: bool = True) -> bool:
    suffix = '[Y/n]' if default else '[y/N]'
    ans = input(f"{prompt} {suffix}: ").strip().lower()
    if ans == '':
        return default
    return ans in ('y', 'yes')


def _prompt_download_dir(default_dir: Path) -> Path:
    """Confirm (or override) the base directory downloaded data will be stored under."""
    print(f"\nData will be downloaded to: {default_dir}")
    raw = input("Press Enter to accept, or type a different path: ").strip()
    if raw == '':
        return default_dir
    return Path(raw).expanduser()


def _prompt_edit_params(label: str, defaults: dict) -> dict:
    """Show each default value and let the user override it (Enter keeps default)."""
    print(f"\n--- {label} drizzle/tweakreg parameters (Enter to keep default) ---")
    params = dict(defaults)
    for key, val in defaults.items():
        raw = input(f"  {key} [{val}]: ").strip()
        if raw == '':
            continue
        if isinstance(val, bool):
            params[key] = raw.lower() in ('1', 'true', 'y', 'yes')
        elif isinstance(val, int) and not isinstance(val, bool):
            try:
                params[key] = int(raw)
            except ValueError:
                params[key] = raw
        elif isinstance(val, float):
            try:
                params[key] = float(raw)
            except ValueError:
                params[key] = raw
        else:
            params[key] = raw
    return params

# ── Utility helpers ────────────────────────────────────────────────────────────

def _fix_perms_and_retry(func, path, exc_info):
    try:
        os.chmod(path, stat.S_IWRITE | stat.S_IREAD | stat.S_IEXEC)
    except Exception:
        pass
    try:
        func(path)
    except Exception:
        pass


def ensure_cwd_not_inside(target: Path):
    try:
        if Path.cwd().resolve().is_relative_to(target.resolve()):
            os.chdir(target.parent.as_posix())
    except AttributeError:
        cwd = Path.cwd().resolve()
        tgt = target.resolve()
        try:
            cwd.relative_to(tgt)
            os.chdir(tgt.parent.as_posix())
        except ValueError:
            pass


# Ancillary files drizzlepac/TweakReg/AstroDrizzle may drop in the *current working directory*
# (not in the temp dir). Only files matching these names AND created/modified during the
# current drizzle call are ever removed from the cwd.
_CWD_ANCILLARY_PATTERNS = ('*_xy_catalog.coo', '*_sky_catalog.coo', '*_catalog_fit.match', '*_catalog.match',
                           '*.coo', '*.match', '*.list', '*.log', '*.png',
                           '*_crclean.fits', '*_med.fits', '*_staticMask.fits', '*_single_*.fits',
                           '*_prelim_*.fits')


def clean_mac_junk_recursive(root: Path, delete_cwd_ancillary: bool = True,
                              ancillary_exts=None, since_epoch: float = None) -> int:
    """Remove macOS junk (._* / .DS_Store) under `root`, plus -- only when `since_epoch` is
    given -- ancillary files that this drizzle call dropped in the current directory.

    A cwd file is deleted ONLY if it matches _CWD_ANCILLARY_PATTERNS and was created or
    modified at/after `since_epoch` (the start of the call); anything that existed before the
    call and was not touched by it (a mosaic, a shiftfile, a user's .png or .fits) is never
    removed. Without `since_epoch` no cwd file is deleted at all. Removed names are printed."""
    removed = 0
    for patt in ("**/._*", "**/.DS_Store"):
        for p in root.rglob(patt):
            try:
                p.unlink()
                removed += 1
            except FileNotFoundError:
                pass
    if not delete_cwd_ancillary or since_epoch is None:
        return removed
    cwd = Path(os.getcwd()).resolve()
    try:
        if cwd == root.resolve():
            return removed
    except Exception:
        pass
    gone = []
    for patt in (ancillary_exts and [f'*.{e}' for e in ancillary_exts]) or _CWD_ANCILLARY_PATTERNS:
        for f in cwd.glob(patt):
            try:
                if f.is_file() and f.stat().st_mtime >= since_epoch and f.name not in gone:
                    f.unlink()
                    gone.append(f.name)
            except FileNotFoundError:
                pass
    if gone:
        print(f"  [CLEAN] removed {len(gone)} ancillary file(s) created by this run in {cwd}: "
              + ', '.join(sorted(gone)[:8]) + (' ...' if len(gone) > 8 else ''))
    return removed + len(gone)


def safe_rmtree(p: Path, retries: int = 3, delay: float = 0.25):
    p = Path(p)
    try:
        if Path.cwd().resolve().is_relative_to(p.resolve()):
            raise RuntimeError(f"CWD is inside {p}; refusing to remove")
    except AttributeError:
        cwd = Path.cwd().resolve()
        try:
            cwd.relative_to(p.resolve())
            raise RuntimeError(f"CWD is inside {p}; refusing to remove")
        except ValueError:
            pass
    for i in range(retries + 1):
        try:
            shutil.rmtree(p, onerror=_fix_perms_and_retry)
            return
        except FileNotFoundError:
            return
        except OSError:
            if i == retries:
                raise
            time.sleep(delay)


def list_fits(dirpath: Path, pattern: str):
    return [p.as_posix() for p in dirpath.glob(pattern) if not p.name.startswith('._')]


def derive_rootname(fpath: str):
    try:
        return fits.getval(fpath, 'ROOTNAME')
    except Exception:
        return Path(fpath).name.split('_')[0]


# ── Step 1: Download ───────────────────────────────────────────────────────────

def download(lens_name: str, target_name: str, band: str, proposal_id: str, base_dir: Path = None):
    """Download FLC/FLT files for one target from MAST. base_dir defaults to
    MAIN_DIR *at call time* (not import time), so overriding hst_reduction.MAIN_DIR
    redirects downloads too."""
    from astroquery.mast import Observations  # import here so the rest of the script works without astroquery
    if base_dir is None:
        base_dir = MAIN_DIR

    # nested layout: HST/{band}/{pid}_{band}/ with the FLT/FLC files directly inside
    download_dir = layout.raw_pid_dir(base_dir / lens_name, proposal_id, band)
    download_dir.mkdir(parents=True, exist_ok=True)

    obs_table = Observations.query_criteria(
        proposal_id=proposal_id, target_name=target_name, filters=band)
    print(obs_table)

    file_format = ['FLT'] if is_ir_filter(band) else ['FLC']
    n_obs = len(obs_table) if obs_table is not None else 0
    download_tab = Observations.download_products(
        obs_table['obsid'], mrp_only=False,
        download_dir=str(download_dir),
        productSubGroupDescription=file_format)

    science_files = glob.glob(
        str(download_dir / 'mastDownload' / 'HST' / '*' / '*fits'))
    for im in science_files:
        shutil.copy(im, str(download_dir))

    shutil.rmtree(str(download_dir / 'mastDownload'))
    for fp in glob.glob(str(download_dir / 'hst*')):
        try:
            os.remove(fp)
        except Exception as e:
            print(f"Could not delete {fp}: {e}")

    print(f"  Saved to: {download_dir.resolve()}")
    got = sorted(p.name for p in download_dir.glob('*.fits'))
    tlog.set_items(lens_name, f'{proposal_id} {band} — download',
                   mast_target_name=target_name, mast_observations_matched=n_obs,
                   file_type=file_format[0], saved_to=download_dir)
    tlog.add_files(lens_name, f'{proposal_id} {band} — download',
                   'Raw exposures downloaded', got)
    if n_obs == 0 or not got:
        tlog.warn(lens_name, f'{proposal_id}/{band}: MAST returned {n_obs} observation(s) and '
                             f'{len(got)} file(s) for target name {target_name!r} '
                             '(check catalogue_objname / proprietary period)')


def run_step1(targets, filters, proposal_id):
    print("\n=== STEP 1: Download ===")
    base_dir = _prompt_download_dir(MAIN_DIR)
    for row in targets:
        agel_name, mast_name = row[0], row[1]
        if agel_name.endswith('B'):
            continue
        tlog.begin(agel_name, MAIN_DIR, entry_point='hst_reduction.py (step 1)',
                   proposal_id=proposal_id, filters=filters, download_dir=base_dir)
        for band in filters:
            print(f"  Downloading {agel_name} / {band}")
            download(agel_name, mast_name, band, proposal_id, base_dir=base_dir)

# ── Step 2: Drizzle ────────────────────────────────────────────────────────────

def _run_tweakreg(tweakreg, object_name, *args, **kwargs):
    """tweakreg.TweakReg with fallbacks for two known, data-dependent drizzlepac failures.
    Each fallback is applied only on its specific error, logged in the target README,
    and any other error propagates unchanged.

    1. spherical_geometry MalformedPolygonError. TweakReg outlines each chip as the
       convex hull of its *detected sources* (imgclasses.IMAGE_USE_CONVEX_HULL); with
       only a handful of sources on a chip that hull can be degenerate and the polygon
       union raises before any fit is attempted. Retry once with plain chip footprints
       (hull off); the flag is restored afterwards.
    2. RuntimeError 'Number of output coordinates exceeded allocation'. stsci.stimage's
       xyxymatch overflows its output buffer (sized by the smaller catalogue) when a
       sparse field and a loose `tolerance` produce more candidate pairs than it can
       hold (see the tweak_separation note in config.py). Retry with a tighter
       tolerance, 5 -> 2 -> 1 px (only values below the one requested): exposures of
       one proposal are offset by fractions of a pixel, so nothing real is lost.
    """
    from drizzlepac import imgclasses
    from spherical_geometry.polygon import MalformedPolygonError

    tol0 = kwargs.get('tolerance')
    ladder = [t for t in (5.0, 2.0, 1.0) if tol0 is not None and t < tol0]
    hull0 = imgclasses.IMAGE_USE_CONVEX_HULL
    try:
        while True:
            try:
                return tweakreg.TweakReg(*args, **kwargs)
            except MalformedPolygonError as exc:
                if not imgclasses.IMAGE_USE_CONVEX_HULL:
                    raise
                print(f"  [WARN] TweakReg footprint polygon failed ({exc}); retrying with chip footprints "
                      "instead of source convex hulls")
                tlog.warn(object_name, 'TweakReg: degenerate source-hull footprint (MalformedPolygonError, too few '
                                       'sources on a chip) -- retried with plain chip footprints '
                                       '(imgclasses.IMAGE_USE_CONVEX_HULL=False); alignment otherwise unchanged')
                imgclasses.IMAGE_USE_CONVEX_HULL = False
            except RuntimeError as exc:
                if 'exceeded allocation' not in str(exc) or not ladder:
                    raise
                tol = ladder.pop(0)
                print(f"  [WARN] TweakReg xyxymatch buffer overflow ({exc}); retrying with tolerance={tol}")
                tlog.warn(object_name, f'TweakReg: xyxymatch output-buffer overflow in a sparse field with '
                                       f'tolerance={kwargs.get("tolerance")} -- retried with tolerance={tol}')
                kwargs = dict(kwargs, tolerance=tol)
    finally:
        imgclasses.IMAGE_USE_CONVEX_HULL = hull0


# crclean path -> primary WCSNAME of that exposure BEFORE TweakReg (filled by _align_groups)
_ORIG_WCSNAME = {}


def _archived_wcsname(crclean, orig):
    """Name under which TweakReg archived the exposure's pre-TweakReg primary WCS `orig`.
    Normally `orig` itself; if the file already held an alternate WCS with that very name
    (e.g. WFC3/IR 'IDC_w3m18525i-GSC240' is both the primary and alternate 'B') TweakReg
    makes the archived copy unique by appending '-1', '-2', ... """
    names = stwcs_altwcs.wcsnames(str(crclean), ext=('SCI', 1))
    alts = [v for k, v in names.items() if k != ' ']          # everything except the (new) primary
    if orig in alts:
        return orig
    cands = sorted(v for v in alts if re.fullmatch(re.escape(orig) + r'-\d+', v))
    return cands[-1] if cands else None


def _tweakback(tweakback, crclean, flc, wcsname):
    """tweakback.tweakback with the starting WCS stated explicitly.

    By default tweakback derives the exposure's "original" WCS itself (the first alternate
    WCS whose name begins 'IDC_') and labels the result with the last alternate's name.
    On exposures whose archive primary WCS is an a posteriori fit (e.g.
    'IDC_2731450pi-FIT_REL_GSC242') that default picked the wrong starting solution:
    tweakback moved the FLC frames by 107-133 mas from their archive WCS (measured on
    AGEL020613's 16773 frames) although TweakReg itself had shifted them by <1 mas, and
    renamed the WCS 'OPUS' -- silently discarding the Gaia/GSC fit. Passing origwcs (the
    primary WCSNAME recorded before TweakReg) and newname keeps the archive solution plus
    only TweakReg's own shift (verified: <1 mas)."""
    orig = _ORIG_WCSNAME.get(str(crclean))
    if not orig:
        raise RuntimeError(f"no pre-TweakReg WCSNAME recorded for {crclean}; refusing to run tweakback "
                           "with its default (wrong) starting WCS")
    archived = _archived_wcsname(crclean, orig)
    if archived is None:
        raise RuntimeError(f"{crclean}: the pre-TweakReg WCS {orig!r} was not archived by TweakReg "
                           "(alternate WCS names: "
                           f"{list(stwcs_altwcs.wcsnames(str(crclean), ext=('SCI', 1)).values())}); "
                           "refusing to run tweakback with its default (wrong) starting WCS")
    tweakback.tweakback(str(crclean), input=flc, wcsname=wcsname, origwcs=archived, newname=wcsname)


def _align_groups(tweakreg, object_name, section, label, temp_dir, group_of_root, shiftfile_path,
                  qc_fit=False, **tweak_kwargs):
    """Align the *_crclean.fits exposures in `temp_dir` with TweakReg, one proposal
    at a time, and return the crclean files that were actually aligned.

    Why per proposal: when a filter combines exposures from several proposals the
    proposals can be pointed at different parts of the field (e.g. a lens placed in
    a detector corner), so only a handful of sources overlap between them -- far
    too few for a trustworthy cross-proposal fit (every cross fit came back NaN on
    the real AGEL020613 test). Exposures of ONE proposal still overlap almost
    completely and are tied together exactly as before. The proposals are then tied
    to each other through their archive WCS, which for HST is already an a
    posteriori Gaia/GSC fit for SOME proposals only (others are a priori); they are
    therefore tied to each other afterwards by _align_proposals, which measures,
    applies (if significant) and verifies a shift.

    With a single proposal this is exactly one TweakReg call, as before.
    A proposal with a single exposure has nothing to align and keeps its archive WCS.
    Returns only the crclean files that need tweakback (the reference exposure of each group,
    with an identity solution, is left out). Raises (after logging) on a NaN fit; with
    qc_fit also on an implausible IR fit.
    """
    crs = sorted(list_fits(temp_dir, '*crclean.fits'))
    groups = {}
    for c in crs:
        groups.setdefault(group_of_root.get(Path(c).name.split('_')[0], '?'), []).append(c)
    multi = len(groups) > 1
    if multi:
        tlog.add_line(object_name, section, 'exposures aligned per proposal: ' +
                      ', '.join(f'{pid}: {len(fs)} exposure(s)' for pid, fs in sorted(groups.items())) +
                      ' -- proposals are tied to each other afterwards by _align_proposals (measured on '
                      'per-proposal mosaics)')
    aligned = []
    for pid, files in sorted(groups.items()):
        if len(files) < 2:
            tlog.add_line(object_name, section, f'proposal {pid}: single exposure ({Path(files[0]).name}) -- '
                                                'no relative alignment, stays on its archive WCS')
            continue
        sf = shiftfile_path.replace('.txt', f'_{pid}.txt') if multi else shiftfile_path
        for c in files:
            try:
                _ORIG_WCSNAME[str(c)] = fits.getval(c, 'WCSNAME', ('SCI', 1))
            except Exception:                                          # noqa: BLE001
                pass
        names = sorted({_ORIG_WCSNAME.get(str(c), '?') for c in files})
        tlog.add_line(object_name, section, f'proposal {pid}: archive WCS kept as the starting solution for '
                                            f'tweakback: {", ".join(names)}')
        kw = dict(tweak_kwargs)
        if 'skysigma' in kw.get('imagefindcfg', {}):
            # Sky sigma (Defect 6) measured on THIS proposal's exposures only: a
            # value pooled with another proposal's different depth changes which
            # sources are detected, and tipped a marginal frame (15 matches when
            # aligned alone) into a failed fit when two proposals were combined.
            sig = pipeline_qc.compute_skysigma(files, dq_mask_bits=~kw['imagefindcfg']['dqbits'])
            kw['imagefindcfg'] = dict(kw['imagefindcfg'], skysigma=sig)
            if 'refimagefindcfg' in kw:
                kw['refimagefindcfg'] = dict(kw['refimagefindcfg'], skysigma=sig)
            if multi:
                tlog.add_line(object_name, section, f'proposal {pid}: TweakReg skysigma {sig:.5f} '
                                                    '(measured on this proposal\'s exposures only)')
        t0 = time.time()
        _run_tweakreg(tweakreg, object_name, files, outshifts=sf, **kw)
        _log_tweakreg_results(object_name, section, sf, t0, [temp_dir, Path.cwd()])
        try:
            pipeline_qc.check_shiftfile_for_nan(sf)
        except Exception as exc:
            tlog.warn(object_name, f'{label}: TweakReg fit FAILED (NaN solution) -- {exc}')
            raise
        if qc_fit:
            try:
                suspect = pipeline_qc.check_shiftfile_fit_quality(sf, raise_on_fail=tcfg.shiftfile_qc_raise(object_name))
            except Exception as exc:
                tlog.warn(object_name, f'{label}: implausible TweakReg fit rejected '
                                       f'(SHIFTFILE_QC_RAISE=True) -- {str(exc).splitlines()[0]}')
                raise
            for _name, _why, _line in suspect:
                tlog.warn(object_name, f'{label}: implausible TweakReg fit for {_name}: {_why}')
        # TweakReg's reference exposure comes out with an identity solution: nothing to apply to
        # the FLC/FLT, so it is NOT passed to tweakback (the old default 'updated' these frames
        # too, relabelling them 'OPUS' and moving them off their archive WCS). Its header keeps
        # the archive solution.
        identity = {r['name'] for r in tlog.parse_shiftfile(sf)
                    if (r['xshift'], r['yshift'], r['rot'], r['scale']) == (0.0, 0.0, 0.0, 1.0)}
        aligned += [c for c in files if Path(c).name not in identity]

    return aligned


# Cross-proposal alignment thresholds (see _align_proposals)
XALIGN_NSIGMA_LADDER = (8.0, 6.0, 5.0)        # source-detection depth, shallow -> deep
XALIGN_GOOD_MATCHES = 20      # stop deepening once this many matched sources are found
XALIGN_MIN_MATCHES = 12       # fewer than this -> measurement too weak to apply
XALIGN_MIN_SIGNIF = 3.0       # apply only if |offset| > this x its standard error
XALIGN_MIN_MAS = 5.0          # ... and larger than this (mas)


def _shift_wcs(files, dra_arcsec, ddec_arcsec):
    """Shift the WCS of exposures by (dRA*cos(dec), dDec) via CRVAL of every SCI
    extension (the same convention as pipeline_qc._apply_crval_shift). Returns the
    original (file, ext, CRVAL1, CRVAL2) values so the shift can be undone."""
    saved = []
    for f in files:
        with fits.open(f, mode='update') as hdul:
            for hdu in hdul:
                if hdu.name != 'SCI' or 'CRVAL1' not in hdu.header:
                    continue
                saved.append((f, hdu.ver, hdu.header['CRVAL1'], hdu.header['CRVAL2']))
                dec0 = hdu.header['CRVAL2']
                hdu.header['CRVAL1'] += dra_arcsec / 3600.0 / np.cos(np.radians(dec0))
                hdu.header['CRVAL2'] += ddec_arcsec / 3600.0
            hdul.flush()
    return saved


def _restore_wcs(saved):
    for f, ver, c1, c2 in saved:
        with fits.open(f, mode='update') as hdul:
            hdul['SCI', ver].header['CRVAL1'] = c1
            hdul['SCI', ver].header['CRVAL2'] = c2
            hdul.flush()


def _align_proposals(object_name, section, temp_dir, files, group_of_root, raw_files, pixfrac, pixel_size,
                     band=None, stage=''):
    """Tie the proposals of a combined filter to one another, before the final drizzle.

    Called TWICE per filter: (1) BEFORE the first cosmic-ray pass, on the raw archive-WCS
    mosaics, because driz_cr builds its median over ALL proposals' exposures -- with proposals
    about a pixel apart it clips real stellar cores and starves TweakReg of sources (an
    injected-offset test failed with NaN TweakReg fits exactly this way); (2) AFTER the
    within-proposal alignment, as a polish/verification (normally 'not significant').

    Within a proposal TweakReg aligns the exposures (_align_groups). Between
    proposals only the archive WCS links them, and that is NOT uniformly good: e.g. one
    proposal's exposures carry an a posteriori solution fit to GSC242 while another's
    only an a priori GSC240 one (WCSTYPE keyword), and they can disagree by tens of mas
    -- most of an output pixel. Proposals share too few sources for a TweakReg fit, so:

      1. drizzle each proposal's (already internally aligned) exposures on their own;
      2. measure the matched-source centroid offset between the proposals' mosaics
         (pipeline_qc.measure_filter_offset, source depth deepened until enough
         sources match) -- with its standard error;
      3. if it is significant (> XALIGN_MIN_SIGNIF sigma and > XALIGN_MIN_MAS) and well
         measured (>= XALIGN_MIN_MATCHES sources), shift every other proposal's
         exposures onto the reference proposal (the one whose raw WCS is an a
         posteriori fit if exactly one is, else the proposal with most exposures);
      4. re-drizzle and re-measure; keep the shift only if the offset shrank.

    Everything is recorded in the README. A weak or insignificant measurement changes
    nothing. Failures are logged, never raised.
    """
    groups = {}
    for f in files:
        groups.setdefault(group_of_root.get(Path(f).name.split('_')[0], '?'), []).append(f)
    if len(groups) < 2:
        return
    try:
        from drizzlepac import astrodrizzle

        # which proposals carry an a posteriori archive WCS (judged on the RAW files)
        raw_by_pid = {}
        for rf in raw_files:
            raw_by_pid.setdefault(layout.pid_of_raw(rf), []).append(rf)
        wcs_kind, frac_post = {}, {}
        for pid in groups:
            flags = [pipeline_qc.classify_wcs(rf)['is_a_posteriori'] for rf in raw_by_pid.get(pid, [])]
            kinds = {('a posteriori' if k else 'a priori') for k in flags}
            wcs_kind[pid] = '/'.join(sorted(kinds)) or 'unknown'
            frac_post[pid] = (sum(flags) / len(flags)) if flags else 0.0
        # reference: the proposal whose exposures most consistently carry an a posteriori
        # (Gaia/GSC-fit) archive WCS -- highest FRACTION of such exposures, then the most
        # exposures; if no proposal has any, simply the one with most exposures
        best = max(frac_post.values())
        if best > 0:
            pool = [p for p in groups if frac_post[p] == best]
            ref = max(pool, key=lambda k: len(groups[k]))
            why = (f'{best * 100:.0f}% of its exposures carry an a posteriori archive WCS' +
                   (', the most exposures among the proposals tied at that fraction' if len(pool) > 1 else
                    ', the highest fraction of any proposal'))
        else:
            ref, why = max(groups, key=lambda k: len(groups[k])), 'no proposal has an a posteriori archive WCS; most exposures'
        tlog.add_line(object_name, section,
                      f'cross-proposal alignment{stage}: archive WCS per proposal: ' +
                      ', '.join(f'{pid} = {wcs_kind[pid]} ({frac_post[pid] * 100:.0f}% a posteriori)'
                                for pid in sorted(groups)) + f'; reference = {ref} ({why})')

        def drizzle_group(pid, tag):
            prefix = str(Path(temp_dir) / f'xalign_{pid}_{tag}')
            astrodrizzle.AstroDrizzle(
                groups[pid], output=prefix, resetbits=0, driz_cr_corr=False, preserve=False, build=False,
                final_wht_type='EXP', final_pixfrac=pixfrac, final_wcs=True, final_scale=pixel_size)
            hit = glob.glob(prefix + '_dr?_sci.fits')
            if not hit:
                raise FileNotFoundError(f'no per-proposal mosaic written for {pid}')
            return hit[0]

        def measure(ref_sci, mov_sci):
            """Offset of mov relative to ref (same filter) from forced centroids of sources
            selected on BOTH mosaics, shallow -> deep detection until enough match."""
            best = None
            for ns in XALIGN_NSIGMA_LADDER:
                try:
                    dra, ddec, n, sra, sdec = pipeline_qc.measure_offset_forced(
                        ref_sci, mov_sci, [ref_sci, mov_sci], min_matches=8, detect_nsigma=ns)
                except RuntimeError:
                    continue
                err = float(np.hypot(sra, sdec) / np.sqrt(max(n, 1)))
                best = (dra, ddec, n, err, ns)
                if n >= XALIGN_GOOD_MATCHES:
                    break
            return best

        ref_sci = drizzle_group(ref, 'ref')
        for pid in sorted(groups):
            if pid == ref:
                continue
            mov_sci = drizzle_group(pid, 'pre')
            m = measure(ref_sci, mov_sci)
            if m is None:
                tlog.add_line(object_name, section, f'cross-proposal alignment{stage}: proposal {pid} vs {ref}: offset '
                                                    'not measurable (too few shared sources) -- not corrected')
                continue
            dra, ddec, n, err, ns = m
            mag = float(np.hypot(dra, ddec)) * 1000
            err_mas = err * 1000
            summary = (f'proposal {pid} vs {ref}: offset dRA={dra * 1000:+.1f}, dDec={ddec * 1000:+.1f} mas '
                       f'(|{mag:.1f}| mas = {mag / 1000 / pixel_size:.2f} output px; {n} matched sources at '
                       f'{ns:g} sigma, standard error ~{err_mas:.1f} mas)')
            if n < XALIGN_MIN_MATCHES:
                tlog.add_line(object_name, section, f'cross-proposal alignment{stage}: {summary} -- too few sources to '
                                                    f'trust (< {XALIGN_MIN_MATCHES}); NOT corrected')
                tlog.warn(object_name, f'{section}: proposals {pid} and {ref} could not be tied together reliably '
                                       f'(only {n} shared sources); offset {mag:.0f} +/- {err_mas:.0f} mas left uncorrected')
                continue
            if mag < max(XALIGN_MIN_SIGNIF * err_mas, XALIGN_MIN_MAS):
                tlog.add_line(object_name, section, f'cross-proposal alignment{stage}: {summary} -- not significant; '
                                                    'no correction needed')
                continue
            # apply, re-measure, and apply the residual again (up to 3 passes) so a small
            # offset-proportional bias of the centroid estimator does not survive
            saved = []
            tot = [0.0, 0.0]
            cur = (dra, ddec)
            a = None
            for k in range(1, 4):
                saved += _shift_wcs(groups[pid], cur[0], cur[1])
                tot[0] += cur[0]; tot[1] += cur[1]
                after_sci = drizzle_group(pid, f'post{k}')
                a = measure(ref_sci, after_sci)
                if not a:
                    break
                cur = (a[0], a[1])
                if float(np.hypot(*cur)) * 1000 < max(XALIGN_MIN_SIGNIF * a[3] * 1000, XALIGN_MIN_MAS):
                    break
            after_mag = float(np.hypot(a[0], a[1])) * 1000 if a else float('inf')
            if a and after_mag < mag:
                tlog.add_line(object_name, section,
                              f'cross-proposal alignment{stage}: {summary} -> CORRECTED: proposal {pid} shifted by '
                              f'dRA={tot[0] * 1000:+.1f}, dDec={tot[1] * 1000:+.1f} mas onto {ref} in {k} pass(es); '
                              f'residual afterwards |{after_mag:.1f}| mas ({a[2]} matched sources, standard error '
                              f'~{a[3] * 1000:.1f} mas)')
                print(f"  [align] proposal {pid} shifted onto {ref} by ({tot[0] * 1000:+.1f}, {tot[1] * 1000:+.1f}) mas "
                      f"in {k} pass(es); residual {after_mag:.1f} mas")
            else:
                _restore_wcs(list(reversed(saved)))
                tlog.add_line(object_name, section, f'cross-proposal alignment{stage}: {summary} -- the shift did not '
                                                    'reduce the offset, REVERTED')
                tlog.warn(object_name, f'{section}: cross-proposal shift for {pid} did not improve agreement with '
                                       f'{ref} and was reverted (offset {mag:.0f} mas remains)')
    except Exception as exc:                                           # noqa: BLE001
        tlog.add_line(object_name, section, f'cross-proposal alignment could not run ({type(exc).__name__}: '
                                            f'{str(exc).splitlines()[0][:110] if str(exc) else ""})')


_TWEAK_KEYS = ('tweak_threshold', 'tweak_conv_width', 'tweak_refconv_width', 'tweak_searchrad',
               'tweak_ylimit', 'tweak_use2dhist', 'tweak_xoffset', 'tweak_yoffset',
               'tolerance', 'tweak_separation', 'tweak_minobj')


def _log_tweakreg_results(object_name, section, shiftfile, t0, search_dirs):
    """Record per-exposure TweakReg solutions plus detected/matched source counts.
    Must run before the temp directory (and cwd ancillary files) are cleaned up."""
    rows = tlog.parse_shiftfile(shiftfile)
    counts = tlog.count_tweakreg_catalogs(search_dirs, t0)
    for r in rows:
        tlog.add_line(object_name, section,
                      f"TweakReg solution `{r['name']}`: shift=({r['xshift']:+.3f}, {r['yshift']:+.3f}) px, "
                      f"rot={r['rot']:.4f} deg, scale={r['scale']:.6f}, "
                      f"rms=({r['xrms']:.3f}, {r['yrms']:.3f}) px")
    n_det = [v for v in counts['detected'].values() if v is not None]
    if n_det:
        tlog.set_item(object_name, section, 'TweakReg sources detected (all chips/exposures)', sum(n_det))
    for name, n in sorted(counts['matched'].items()):
        tlog.add_line(object_name, section, f"TweakReg sources matched/used in fit `{name}`: {n}")
    if not rows:
        tlog.warn(object_name, f'{section}: TweakReg wrote no shiftfile rows')
    if not counts['matched'] and not counts['detected']:
        tlog.add_line(object_name, section,
                      'TweakReg catalog files not found -- source counts unavailable')

def _protect_source_cores(object_name, band, sec, files):
    """Clear the archive cosmic-ray flag (DQ bit 4096) on the CORES of bright, smooth sources in the
    working copies `files` (raw files are never touched). The archive flags those cores as cosmic rays;
    where no other exposure covers them they become zero-weight holes in the mosaic. Used for every UV/optical
    target and for a lone IR exposure (its AstroDrizzle pass that resets bit 4096 is skipped, so the
    archive flags would otherwise stay). See config.CORE_PROTECTION_DEFAULTS."""
    cp = tcfg.core_protection_params(object_name, band)
    if not cp.get('enabled', True):
        return
    tot = {'regions_cleared': 0, 'pixels_cleared': 0, 'regions_flagged': 0, 'pixels_flagged': 0}
    for f in files:
        r = pipeline_qc.unflag_source_cores(f, bit=int(cp['bit']), min_area_px=int(cp['min_area_px']),
                                            max_elongation=float(cp['max_elongation']),
                                            min_peak_sigma=float(cp['min_peak_sigma']),
                                            faint_min_area_px=int(cp.get('faint_min_area_px', 0)),
                                            faint_max_elongation=float(cp.get('faint_max_elongation', 2.0)))
        for k in tot:
            tot[k] += r[k]
    print(f"  [core protection] {object_name} {band}: cleared the archive CR flag on {tot['regions_cleared']} "
          f"bright-source core region(s) ({tot['pixels_cleared']} px of {tot['pixels_flagged']} flagged px)")
    tlog.add_line(object_name, sec, f"archive cosmic-ray flags (DQ bit {cp['bit']}) cleared on {tot['regions_cleared']} "
                                    f"bright-source core region(s) = {tot['pixels_cleared']} px of {tot['pixels_flagged']} flagged "
                                    f"in {len(files)} exposure(s) (round, >= {cp['min_area_px']} px, >= "
                                    f"{cp['min_peak_sigma']:g} sigma peak"
                                    + (f"; faint-core rule ON: round >= {cp['faint_min_area_px']} px, any peak"
                                       if int(cp.get('faint_min_area_px', 0)) > 0 else '; faint-core rule off')
                                    + "); working copies only, raw files untouched")


def ir_drizzler(object_name: str, band: str, camera: str, raw_files: list, output_data_dir: Path,
                output_name: str, pids: list, params: dict = None):
    """Drizzle IR (WFC3/IR FLT) exposures -- `raw_files` may come from several
    proposals (`pids`); they are drizzled together into `output_data_dir` as
    `{output_name}_drz_*.fits`."""
    from drizzlepac import astrodrizzle, tweakreg, tweakback

    _t_drizzle_start = time.time()
    pid_label = '+'.join(str(x) for x in pids)
    p = dict(IR_DRIZZLE_DEFAULTS)
    if params:
        p.update(params)
    # Per-target TweakReg overrides win over both the defaults and the run-wide
    # (interactive) params -- they exist because a specific target's field is
    # too sparse for the shared values. See TWEAK_PARAM_OVERRIDES in config.py.
    # Keyed by (proposal_id, objname); every contributing proposal's entry applies.
    # When the target has a pipeline_config.yaml these overrides are already in `params` (the
    # file seeds them from config.py and the user may have edited them), so config.py must not
    # be applied again on top.
    target_override = {}
    if tcfg.get(object_name) is None:
        for pid in pids:
            target_override.update(TWEAK_PARAM_OVERRIDES.get((str(pid), object_name), {}))
    if target_override:
        print(f"[INFO] Applying per-target TweakReg override for {object_name} "
              f"({pid_label}): {target_override}")
        p.update(target_override)

    output_data_dir = Path(output_data_dir)
    output_data_dir.mkdir(parents=True, exist_ok=True)

    temp_dir = output_data_dir / 'temp'
    safe_rmtree(temp_dir)
    temp_dir.mkdir(parents=True, exist_ok=True)

    for src in raw_files:
        shutil.copy(Path(src).as_posix(), temp_dir.as_posix())
    # rootname -> proposal id, from the {pid}_{band}/ directory each exposure came from
    group_of_root = {Path(f).name.split('_')[0]: layout.pid_of_raw(f) for f in raw_files}

    flt_files = list_fits(temp_dir, '*flt.fits')
    if not flt_files:
        raise FileNotFoundError(f"No *flt.fits in {temp_dir}")

    output_prefix = (output_data_dir / output_name).as_posix()

    sec = f'{band} (PIDs {pid_label}) — drizzle (IR)'
    # drizzle/TweakReg parameters are INPUTS: they live in the target's pipeline_config.yaml
    tlog.set_items(object_name, sec, n_exposures=len(flt_files),
                   parameters='see pipeline_config.yaml (processing.ir_drizzle / ir_tweak_overrides)')
    tlog.add_files(object_name, sec, 'Exposures drizzled', flt_files)
    if len(flt_files) < 2:
        # no first pass (it is the one that resets bit 4096) -> the archive CR flags would stay on bright cores
        _protect_source_cores(object_name, band, sec, flt_files)
        # ...and the flags that remain (small / faint-source pixels) would be zero-weight holes with no other
        # exposure to cover them (black dots in faint galaxies): interpolate them instead
        nfill = sum(pipeline_qc.fill_flagged_pixels(f, bit=int(tcfg.core_protection_params(object_name).get('bit', 4096)))
                    ['pixels_filled'] for f in flt_files)
        print(f"  [lone exposure] {object_name} {band}: interpolated {nfill} remaining archive-flagged px")
        tlog.add_line(object_name, sec, f"lone exposure: {nfill} remaining archive cosmic-ray-flagged px replaced by the "
                                        f"local interpolation of clean neighbours (otherwise zero-weight holes); working copies only")

    # tie the proposals to each other BEFORE the first cosmic-ray pass (no-op for one proposal)
    _align_proposals(object_name, sec, temp_dir, flt_files, group_of_root, raw_files,
                     p['final_pixfrac'], p['pixel_size'], band=band, stage=' [before CR rejection]')

    if len(flt_files) < 2:
        # A lone exposure has nothing to relatively align to -- no second
        # frame, and no external reference catalog is configured (refcat=
        # None). Measured directly against this exact failure
        # (a single raw exposure): TweakReg does
        # not raise or write a NaN row in this situation, it prints
        # "Fewer than two images available for alignment. Quitting..." and
        # exits WITHOUT writing a shiftfile at all, which made
        # check_shiftfile_for_nan's "missing file" branch fire on every
        # single-exposure target -- a structural certainty, not a fit
        # failure worth flagging. Skipping the call entirely leaves the
        # exposure on its native/archival WCS, which is what
        # reconcile_target_astrometry (run later, in run_step2) already
        # expects and corrects against the other filter's solution anyway.
        print(f"[WARN] Only {len(flt_files)} FLT file(s); skipping initial CR rejection "
              "and TweakReg (nothing to align a lone exposure against).")
        tlog.warn(object_name, f'{pid_label} {band}: only {len(flt_files)} FLT file(s) -- CR rejection and '
                               'TweakReg skipped; exposure left on its archival WCS')
    else:
        astrodrizzle.AstroDrizzle(
            flt_files, output=output_prefix,
            resetbits=4096, driz_cr_corr=True, preserve=False,
            final_wht_type=p['final_wht_type'], final_pixfrac=p['final_pixfrac'])
        tlog.set_item(object_name, sec, 'AstroDrizzle pass 1 (CR rejection)',
                      {'resetbits': 4096, 'driz_cr_corr': True, 'final_wht_type': p['final_wht_type'],
                       'final_pixfrac': p['final_pixfrac']})

        shiftfile = (temp_dir / 'shiftir_flt.txt').as_posix()
        # See pipeline_qc.compute_skysigma (Defect 6): drizzlepac's own
        # auto-sigma assumes raw counts, but these images are count-rate
        # (ELECTRONS/S) -- computesig=False + an empirically-measured
        # skysigma here bypasses that ~sqrt(exptime) threshold inflation.
        skysigma = pipeline_qc.compute_skysigma(
            list_fits(temp_dir, '*crclean.fits'), dq_mask_bits=4096)
        tlog.set_item(object_name, sec, 'TweakReg skysigma (measured, computesig=False)', round(skysigma, 5))
        aligned = _align_groups(tweakreg, object_name, sec, f'{pid_label} {band}', temp_dir,
                                group_of_root, shiftfile, True,
            # use_sharp_round=True added for the same reason as
            # above (belt-and-suspenders with the crclean images, which are
            # CR-interpolated but not CR-masked from source detection).
            imagefindcfg={'threshold': p['tweak_threshold'], 'conv_width': p['tweak_conv_width'],
                          'dqbits': ~4096, 'use_sharp_round': True,
                          'computesig': False, 'skysigma': skysigma},
            # Previously omitted (relying on drizzlepac's own refimagefindpars
            # defaults) -- but that default also has computesig=True, so the
            # reference image was just as affected by Defect 6 as every other
            # input image (confirmed: the original failure showed 0 objects
            # found in EVERY frame, including whichever was chosen as
            # reference). conv_width/dqbits/use_sharp_round mirror the
            # imagefindcfg values, matching the established pattern in the UV
            # branches below; 'threshold' is deliberately left at its own
            # default there too, same as those branches.
            refimagefindcfg={'conv_width': p['tweak_conv_width'], 'dqbits': ~4096,
                             'use_sharp_round': True,
                             'computesig': False, 'skysigma': skysigma},
            expand_refcat=True, enforce_user_order=False, shiftfile=True,
            searchrad=p['tweak_searchrad'], ylimit=p['tweak_ylimit'],
            use2dhist=p['tweak_use2dhist'], xoffset=p['tweak_xoffset'],
            yoffset=p['tweak_yoffset'], tolerance=p['tolerance'],
            separation=p['tweak_separation'], minobj=p['tweak_minobj'],
            updatehdr=True,
            reusename=True, wcsname='IR_FLT', interactive=False)
        for flt in flt_files:
            flid = derive_rootname(flt)
            crclean = temp_dir / f'{flid}_crclean.fits'
            if not crclean.exists():
                print(f"[WARN] Missing {crclean.name}; skipping tweakback.")
                tlog.warn(object_name, f'{pid_label} {band}: {crclean.name} missing -- tweakback skipped')
                continue
            if crclean.as_posix() not in aligned:
                continue       # lone exposure of its proposal: nothing was fit, keep its archive WCS
            _tweakback(tweakback, crclean.as_posix(), flt, 'IR_FLT')

    # tie the proposals to each other (no-op for a single proposal)
    _align_proposals(object_name, sec, temp_dir, flt_files, group_of_root, raw_files,
                     p['final_pixfrac'], p['pixel_size'], band=band, stage=' [polish after TweakReg]')

    astrodrizzle.AstroDrizzle(
        flt_files, output=output_prefix,
        resetbits=8192, driz_cr_corr=False, preserve=False,
        final_pixfrac=p['final_pixfrac'], final_wcs=True, final_scale=p['pixel_size'])
    tlog.set_item(object_name, sec, 'AstroDrizzle final pass',
                  {'resetbits': 8192, 'driz_cr_corr': False, 'final_pixfrac': p['final_pixfrac'],
                   'final_wcs': True, 'final_scale': p['pixel_size']})
    if len(flt_files) >= 2:
        frac = pipeline_qc.assert_dq_flag_fraction(
            flt_files, bit=4096, min_frac=0.0,
            label=f'{object_name} {band}: pre final IR drizzle')
        tlog.set_item(object_name, sec, 'DQ bit-4096 (CR) flagged fraction before final drizzle',
                      f'{frac * 100:.4f}%')
    tlog.set_item(object_name, sec, 'Output prefix', output_prefix)

    gc.collect()
    clean_mac_junk_recursive(temp_dir, since_epoch=_t_drizzle_start)
    ensure_cwd_not_inside(temp_dir)
    time.sleep(0.1)
    safe_rmtree(temp_dir)
    print(f"[CLEAN] Removed temp: {temp_dir}")


def uv_drizzler(object_name: str, band: str, camera: str, raw_files: list, output_data_dir: Path,
                output_name: str, pids: list, params: dict = None):
    """Drizzle UV/UVIS (ACS/WFC3 FLC) exposures -- `raw_files` may come from
    several proposals (`pids`); they are drizzled together into
    `output_data_dir` as `{output_name}_drc_*.fits`."""
    from drizzlepac import astrodrizzle, tweakreg, tweakback

    _t_drizzle_start = time.time()
    pid_label = '+'.join(str(x) for x in pids)
    p = dict(UV_DRIZZLE_DEFAULTS)
    if params:
        p.update(params)

    output_data_dir = Path(output_data_dir)
    output_data_dir.mkdir(parents=True, exist_ok=True)

    temp_dir = output_data_dir / 'temp'
    safe_rmtree(temp_dir)
    temp_dir.mkdir(parents=True, exist_ok=True)

    for src in raw_files:
        shutil.copy(Path(src).as_posix(), temp_dir.as_posix())
    # rootname -> proposal id, from the {pid}_{band}/ directory each exposure came from
    group_of_root = {Path(f).name.split('_')[0]: layout.pid_of_raw(f) for f in raw_files}

    flc_files = list_fits(temp_dir, '*flc.fits')
    if not flc_files:
        raise FileNotFoundError(f"No *flc.fits in {temp_dir}")

    output_prefix = (output_data_dir / output_name).as_posix()

    sec = f'{band} (PIDs {pid_label}) — drizzle (UV/optical)'
    _protect_source_cores(object_name, band, sec, flc_files)
    # drizzle/TweakReg parameters are INPUTS: they live in the target's pipeline_config.yaml
    tlog.set_items(object_name, sec, n_exposures=len(flc_files),
                   parameters='see pipeline_config.yaml (processing.uv_drizzle)')
    tlog.add_files(object_name, sec, 'Exposures drizzled', flc_files)

    # tie the proposals to each other BEFORE the first cosmic-ray pass (no-op for one proposal)
    _align_proposals(object_name, sec, temp_dir, flc_files, group_of_root, raw_files,
                     p['final_pixfrac_final'], p['pixel_size'], band=band, stage=' [before CR rejection]')

    if len(flc_files) < 2:
        print(f"[INFO] Single exposure — running AstroDrizzle without tweakreg.")
        tlog.set_item(object_name, sec, 'Path taken', 'single exposure: AstroDrizzle only, no TweakReg')
        tlog.warn(object_name, f'{pid_label} {band}: single exposure -- no cosmic-ray rejection against a '
                               'second frame (cosmic rays are flagged by L.A.Cosmic + a track pass instead, '
                               'sources vouched for by another filter) and no relative alignment')
        # No second exposure for driz_cr to reject against, so cosmic rays are flagged here
        # (L.A.Cosmic + track pass, sources vouched for by another filter's mosaic) into DQ bit 8192,
        # which is why this call must keep resetbits=0 when that ran.
        n1_done = _uv_single_exposure_cr(object_name, band, sec, flc_files)
        astrodrizzle.AstroDrizzle(
            flc_files, output=output_prefix, preserve=False,
            resetbits=0 if n1_done else 8192, driz_cr_scale=p['driz_cr_scale'], driz_cr_grow=p['driz_cr_grow'],
            final_wht_type=p['final_wht_type'], final_pixfrac=p['final_pixfrac_final'],
            final_wcs=True, final_scale=p['pixel_size'])
    elif len(flc_files) == 2 and p.get('n2_lacosmic', True):
        # (config.UV_BAND_DEFAULTS can switch a filter to the standard driz_cr + TweakReg path; it is empty now)
        # N=2 median-based driz_cr rejection degenerates to a
        # simple average and cannot reliably separate a cosmic ray from an
        # undersampled point source at this dither (~2.5 UVIS px). See
        # pipeline_qc.py and _uv_drizzle_n2 below for the full L.A.Cosmic +
        # source-protection + pairwise-rejection stack this case needs.
        tlog.set_item(object_name, sec, 'Path taken',
                      'N=2: L.A.Cosmic + source protection + minmed + pairwise rejection (_uv_drizzle_n2)')
        _uv_drizzle_n2(temp_dir, flc_files, output_prefix, p, object_name=object_name, section=sec,
                       group_of_root=group_of_root, raw_files=raw_files, band=band)
    else:
        tlog.set_item(object_name, sec, 'Path taken', f'N={len(flc_files)}: driz_cr + TweakReg + final drizzle')
        # resetbits=8192 (not the drizzlepac default of 4096)
        # deliberately leaves archive CR flags (bit 4096) untouched through
        # this call, so driz_cr's freshly-derived flags (also bit 4096,
        # crbit default) are added on top rather than replacing them.
        astrodrizzle.AstroDrizzle(
            flc_files, output=output_prefix,
            resetbits=8192, driz_cr_corr=True, preserve=False,
            driz_cr_scale=p['driz_cr_scale'], driz_cr_grow=p['driz_cr_grow'],
            final_wht_type=p['final_wht_type'], final_pixfrac=p['final_pixfrac_initial'])

        shiftfile = (temp_dir / 'shiftuv_flt.txt').as_posix()
        # See pipeline_qc.compute_skysigma (Defect 6): bypass drizzlepac's
        # count-rate-blind auto-sigma the same way as the IR branch above.
        skysigma = pipeline_qc.compute_skysigma(
            list_fits(temp_dir, '*crclean.fits'), dq_mask_bits=4096)
        tlog.set_item(object_name, sec, 'TweakReg skysigma (measured, computesig=False)', round(skysigma, 5))
        aligned = _align_groups(tweakreg, object_name, sec, f'{pid_label} {band}', temp_dir,
                                group_of_root, shiftfile, False,
            enforce_user_order=False,
            # dqbits ~4096, the bit driz_cr and the archive actually use, and added
            # use_sharp_round=True. refimagefindcfg now also carries both,
            # so the reference-image source catalog gets the same DQ
            # filtering as every other exposure (it previously had none).
            imagefindcfg={'threshold': p['tweak_threshold'], 'conv_width': p['tweak_conv_width'],
                          'dqbits': ~4096, 'use_sharp_round': True,
                          'computesig': False, 'skysigma': skysigma},
            refimagefindcfg={'conv_width': p['tweak_refconv_width'],
                             'dqbits': ~4096, 'use_sharp_round': True,
                             'computesig': False, 'skysigma': skysigma},
            shiftfile=True,
            searchrad=p['tweak_searchrad'], ylimit=p['tweak_ylimit'],
            use2dhist=p['tweak_use2dhist'], xoffset=p['tweak_xoffset'],
            yoffset=p['tweak_yoffset'], tolerance=p['tolerance'],
            separation=p['tweak_separation'], minobj=p['tweak_minobj'], updatehdr=True,
            wcsname='UVIS_FLC', reusename=True, interactive=False)
        for flc in flc_files:
            flid = derive_rootname(flc)
            crclean = temp_dir / f'{flid}_crclean.fits'
            if crclean.as_posix() not in aligned:
                continue       # lone exposure of its proposal: nothing was fit, keep its archive WCS
            _tweakback(tweakback, crclean.as_posix(), flc, 'UVIS_FLC')

        # tie the proposals to each other (no-op for a single proposal)
        _align_proposals(object_name, sec, temp_dir, flc_files, group_of_root, raw_files,
                         p['final_pixfrac_final'], p['pixel_size'], band=band, stage=' [polish after TweakReg]')

        astrodrizzle.AstroDrizzle(
            flc_files, output=output_prefix,
            resetbits=8192, driz_cr_corr=False, preserve=False,
            driz_cr_scale=p['driz_cr_scale'], driz_cr_grow=p['driz_cr_grow'],
            final_pixfrac=p['final_pixfrac_final'], final_wcs=True, final_scale=p['pixel_size'])
        frac = pipeline_qc.assert_dq_flag_fraction(
            flc_files, bit=4096, min_frac=0.0,
            label=f'{object_name} {band}: pre final UV drizzle')
        tlog.set_item(object_name, sec, 'DQ bit-4096 (CR) flagged fraction before final drizzle',
                      f'{frac * 100:.4f}%')

    tlog.set_item(object_name, sec, 'Output prefix', output_prefix)
    gc.collect()
    clean_mac_junk_recursive(temp_dir, since_epoch=_t_drizzle_start)
    ensure_cwd_not_inside(temp_dir)
    time.sleep(0.1)
    safe_rmtree(temp_dir)
    print(f"[CLEAN] Removed temp: {temp_dir}")


def _cr_reference_mosaic(object_name, band):
    """Another filter's CR-rejected mosaic of this target to vouch for real sources: the IR one
    (>= 2 exposures) preferred, else any other filter's. None if the target has no other product."""
    prods = layout.discover_products(MAIN_DIR / object_name)
    cands = [p for b, p in prods.items() if b != band and Path(p.sci).exists()]
    cands.sort(key=lambda p: (not is_ir_filter(p.band), p.band))
    return Path(cands[0].sci) if cands else None


def _uv_single_exposure_cr(object_name, band, sec, flc_files):
    """Flag cosmic rays in a lone UV exposure (DQ bit 8192, working copies only). Returns True if
    flags were written. See pipeline_qc.lacosmic_single_exposure and config.N1_COSMIC_RAY_DEFAULTS."""
    cp = tcfg.n1_cr_params(object_name)
    if not cp.get('enabled', True):
        tlog.add_line(object_name, sec, 'single-exposure cosmic-ray flagging disabled (uv_n1_cosmic_rays.enabled: false)')
        return False
    ref = _cr_reference_mosaic(object_name, band) if cp.get('protect_with_reference', True) else None
    if ref is None:
        tlog.warn(object_name, f'{band}: single exposure and no other-filter mosaic to vouch for real sources -- '
                               'cosmic rays flagged with no source protection (real compact sources may lose flux; '
                               'reduce another filter first)' if cp.get('protect_with_reference', True) else
                               f'{band}: single-exposure cosmic-ray flagging runs without source protection (disabled)')
    tlog.set_item(object_name, sec, 'Source-protection reference mosaic', ref.name if ref else 'none')
    tot = {'lacosmic_px': 0, 'track_px': 0, 'unflagged_protected_px': 0, 'final_px': 0}
    for flc in flc_files:
        with fits.open(flc) as hdul:
            n_sci = sum(1 for h in hdul if h.name == 'SCI')
            hdr0 = hdul[0].header
        rn = [hdr0.get(k) for k in ('READNSEA', 'READNSEB', 'READNSEC', 'READNSED') if hdr0.get(k) is not None]
        readnoise = float(np.mean(rn)) if rn else 3.1
        for ext_ver in range(1, n_sci + 1):
            with fits.open(flc) as hdul:
                data = np.asarray(hdul['SCI', ext_ver].data, dtype=float)
                dq = np.asarray(hdul['DQ', ext_ver].data)
                bunit = str(hdul['SCI', ext_ver].header.get('BUNIT', '')).upper()
            gain = 1.0 if 'ELECTRON' in bunit else float(hdr0.get('CCDGAIN', 1.0))   # FLC is in electrons
            bad = (dq & (1 | 4 | 16 | 32 | 256 | 512)) > 0
            protect = None
            if ref is not None:
                protect, covered = pipeline_qc.reference_protection_mask(
                    flc, ext_ver, ref, nsigma=cp['ref_nsigma'], grow=int(cp['ref_grow_px']))
                if not covered.all():
                    tlog.add_line(object_name, sec, f"`{Path(flc).name}[SCI,{ext_ver}]`: {100 * (1 - covered.mean()):.0f}% "
                                                     f"of the chip lies outside the reference mosaic (no source protection there)")
            mask, st = pipeline_qc.lacosmic_single_exposure(
                data, bad, gain=gain, readnoise=readnoise, sigclip=cp['sigclip'], objlim=cp['objlim'],
                sigfrac=cp['sigfrac'], passes=int(cp['passes']), grow=int(cp['grow']), fsmode=cp['fsmode'],
                protect=protect, track_nsigma=cp['track_nsigma'], track_min_area=int(cp['track_min_area']),
                track_min_elong=cp['track_min_elong'])
            n = pipeline_qc.apply_custom_cr_dq(flc, ext_ver, mask, protect_mask=None, bit=8192)
            for k in tot:
                tot[k] += st[k]
            print(f"    {Path(flc).name}[SCI,{ext_ver}]: {n} px flagged CR (bit 8192; L.A.Cosmic {st['lacosmic_px']}, "
                  f"tracks {st['track_px']}, un-flagged as real sources {st['unflagged_protected_px']})")
            tlog.add_line(object_name, sec, f"single-exposure CR `{Path(flc).name}[SCI,{ext_ver}]`: {n} px flagged "
                                            f"({100 * n / mask.size:.2f}%; bit 8192) -- L.A.Cosmic {st['lacosmic_px']} px, "
                                            f"tracks {st['track_px']} px, {st['unflagged_protected_px']} px un-flagged as real sources")
    tlog.set_item(object_name, sec, 'Single-exposure CR flagged (px)', tot['final_px'])
    return True


def _uv_drizzle_n2(temp_dir: Path, flc_files: list, output_prefix: str, p: dict,
                   object_name=None, section=None, group_of_root=None, raw_files=None, band=None):
    """
    Defect 5: F200LP-style N=2 drizzle with the full CR-rejection stack the
    audit called for, in order:
      (a) L.A.Cosmic in PSF-convolution mode, per exposure
      (b) source protection via repeat detection between the two exposures
          (un-flags anything seen in both -- can't be a cosmic ray)
      (c) AstroDrizzle driz_cr with combine_type='minmed' (pinned explicitly;
          it happens to already be drizzlepac's default, but pin it so a
          future drizzlepac upgrade can't silently change it)
      (d) pairwise rejection comparing the two single-exposure drizzles in
          the output frame, mapped back to detector coordinates and
          re-drizzled

    All custom CR flags go into DQ bit 8192, never 4096 (Defect 2) -- keeps
    them out of the way of archive/driz_cr flags and means every call below
    can safely use resetbits=0 without erasing anything.

    """
    from drizzlepac import astrodrizzle, tweakreg, tweakback

    la, sp, pw = tcfg.n2_cr_params(object_name, band)
    if section is None:
        section = 'N=2 UV drizzle'
    # L.A.Cosmic / source-protection / pairwise parameters: pipeline_config.yaml (processing.uv_n2_cosmic_rays)

    # --- (a)+(b): preliminary single-exposure drizzles for repeat detection
    # Built before any CR masking so the source catalog isn't biased by
    # asymmetric CR cleaning between the two exposures. Sky-based matching
    # (not pixel-grid matching) is used, so these don't need a shared grid.
    prelim_singles = []
    for flc in flc_files:
        prelim_prefix = str(Path(flc).with_name(f'{Path(flc).stem}_prelim'))
        astrodrizzle.AstroDrizzle(
            [flc], output=prelim_prefix, resetbits=0, driz_cr_corr=False,
            preserve=False, build=False, final_wht_type=p['final_wht_type'], final_wcs=True)
        match = glob.glob(prelim_prefix + '_dr?_sci.fits')
        if not match:
            raise FileNotFoundError(f"Expected preliminary single drizzle not found: {prelim_prefix}_dr?_sci.fits")
        prelim_singles.append(match[0])

    protect_sky = pipeline_qc.repeat_detected_protection_mask(
        prelim_singles[0], prelim_singles[1],
        match_radius_arcsec=sp['match_radius_arcsec'],
        fwhm=sp['detect_fwhm_px'], nsigma=sp['detect_nsigma'])
    print(f"  [Defect 5b] {len(protect_sky)} source(s) confirmed by repeat detection; "
          "protecting from CR flagging.")
    tlog.set_item(object_name, section, 'Repeat-detected sources protected from CR flagging', len(protect_sky))

    for flc in flc_files:
        with fits.open(flc) as hdul:
            n_sci = sum(1 for h in hdul if h.name == 'SCI')
            hdr0 = hdul[0].header
        readnoise_vals = [hdr0.get(k) for k in ('READNSEA', 'READNSEB', 'READNSEC', 'READNSED')
                          if hdr0.get(k) is not None]
        readnoise = float(np.mean(readnoise_vals)) if readnoise_vals else 3.1
        for ext_ver in range(1, n_sci + 1):
            with fits.open(flc) as hdul:
                data = np.asarray(hdul['SCI', ext_ver].data, dtype=float)
            cr_mask = pipeline_qc.lacosmic_flag(data, gain=1.0, readnoise=readnoise, **la)
            protect_mask = None
            if len(protect_sky):
                det_xy = pipeline_qc.sky_to_detector_pixels(protect_sky, flc)
                # sky_to_detector_pixels uses the SCI,1 WCS; for SCI,2 (chip
                # 2 of UVIS) re-resolve against that extension specifically.
                if ext_ver != 1:
                    with fits.open(flc) as hdul:
                        wcs_ext = WCS(hdul['SCI', ext_ver].header, hdul)
                    x, y = wcs_ext.world_to_pixel(protect_sky)
                    det_xy = np.column_stack([x, y])
                protect_mask = pipeline_qc.build_source_protection_mask(
                    data.shape, det_xy, radius_px=sp['protect_radius_px'])
            n = pipeline_qc.apply_custom_cr_dq(flc, ext_ver, cr_mask, protect_mask=protect_mask, bit=8192)
            print(f"    {Path(flc).name}[SCI,{ext_ver}]: {n} px flagged CR (bit 8192, protection applied)")
            tlog.add_line(object_name, section,
                          f"L.A.Cosmic `{Path(flc).name}[SCI,{ext_ver}]`: {n} px flagged CR (bit 8192), "
                          f"readnoise={readnoise:g}")

    # prelim_singles / their _wht/_context siblings live in temp_dir and are
    # removed along with everything else by uv_drizzler's safe_rmtree(temp_dir).

    # --- (c): driz_cr pass, combine_type pinned to minmed, protecting our
    # new bit-8192 flags AND the archive's bit-4096 flags (resetbits=0).
    astrodrizzle.AstroDrizzle(
        flc_files, output=output_prefix, preserve=False,
        resetbits=0, driz_cr_corr=True, combine_type='minmed',
        driz_cr_scale=p['driz_cr_scale'], driz_cr_grow=p['driz_cr_grow'],
        final_wht_type=p['final_wht_type'], final_pixfrac=p['final_pixfrac_initial'])
    pipeline_qc.assert_dq_flag_fraction(
        flc_files, bit=8192, min_frac=0.0, label='post L.A.Cosmic pass (bit 8192)')

    shiftfile = (temp_dir / 'shiftuv_flt.txt').as_posix()
    # See pipeline_qc.compute_skysigma (Defect 6): same count-rate/auto-sigma
    # fix as the other TweakReg call sites; dq_mask_bits matches this
    # branch's own dqbits (archive CR bit 4096 + our L.A.Cosmic bit 8192).
    skysigma = pipeline_qc.compute_skysigma(
        list_fits(temp_dir, '*crclean.fits'), dq_mask_bits=(4096 | 8192))
    tlog.set_item(object_name, section, 'TweakReg skysigma (measured, computesig=False)', round(skysigma, 5))
    aligned = _align_groups(tweakreg, object_name, section, section, temp_dir,
                            group_of_root or {}, shiftfile, False,
        enforce_user_order=False,
        imagefindcfg={'threshold': p['tweak_threshold'], 'conv_width': p['tweak_conv_width'],
                      'dqbits': ~(4096 | 8192), 'use_sharp_round': True,
                      'computesig': False, 'skysigma': skysigma},
        refimagefindcfg={'conv_width': p['tweak_refconv_width'],
                         'dqbits': ~(4096 | 8192), 'use_sharp_round': True,
                         'computesig': False, 'skysigma': skysigma},
        shiftfile=True,
        searchrad=p['tweak_searchrad'], ylimit=p['tweak_ylimit'],
        use2dhist=p['tweak_use2dhist'], xoffset=p['tweak_xoffset'],
        yoffset=p['tweak_yoffset'], tolerance=p['tolerance'],
        separation=p['tweak_separation'], minobj=p['tweak_minobj'], updatehdr=True,
        wcsname='UVIS_FLC', reusename=True, interactive=False)
    for flc in flc_files:
        flid = derive_rootname(flc)
        crclean = temp_dir / f'{flid}_crclean.fits'
        if crclean.as_posix() not in aligned:
            continue           # lone exposure of its proposal: nothing was fit, keep its archive WCS
        _tweakback(tweakback, crclean.as_posix(), flc, 'UVIS_FLC')

    # tie the proposals to each other (no-op for a single proposal)
    _align_proposals(object_name, section, temp_dir, flc_files, group_of_root or {}, raw_files or [],
                     p['final_pixfrac_final'], p['pixel_size'], band=band, stage=' [polish after TweakReg]')

    astrodrizzle.AstroDrizzle(
        flc_files, output=output_prefix, preserve=False,
        resetbits=0, driz_cr_corr=False, combine_type='minmed',
        final_pixfrac=p['final_pixfrac_final'], final_wcs=True, final_scale=p['pixel_size'])
    pipeline_qc.assert_dq_flag_fraction(
        flc_files, bit=8192, min_frac=0.0, label='pre pairwise-rejection combined UV drizzle')

    # --- (d): pairwise rejection in the output frame ------------------------
    combined_sci = glob.glob(output_prefix + '_dr?_sci.fits')
    if not combined_sci:
        raise FileNotFoundError(f"Expected combined drizzle not found: {output_prefix}_dr?_sci.fits")
    combined_sci = combined_sci[0]

    single_paths = []
    for flc in flc_files:
        single_prefix = str(Path(flc).with_name(f'{Path(flc).stem}_single'))
        astrodrizzle.AstroDrizzle(
            [flc], output=single_prefix, resetbits=0, driz_cr_corr=False,
            preserve=False, build=False, final_wht_type=p['final_wht_type'],
            final_pixfrac=p['final_pixfrac_final'],
            final_wcs=True, final_refimage=combined_sci)
        match = glob.glob(single_prefix + '_dr?_sci.fits')
        if not match:
            raise FileNotFoundError(f"Expected single-exposure drizzle not found: {single_prefix}_dr?_sci.fits")
        single_paths.append(match[0])

    n_flagged = pipeline_qc.pairwise_reject_output_frame(
        single_paths, flc_files,
        threshold_k=pw['threshold_k'], dilation_px=pw['dilation_px'],
        robust_sigma=pw.get('robust_sigma', False), protect_min_nsigma=pw.get('protect_min_nsigma'),
        # Reuse step (b)'s confirmed-source catalog: without this, a real
        # run showed this step clipping real flux from
        # sources that (a)-(c) had correctly protected -- see
        # pairwise_reject_output_frame's docstring.
        protect_sky=protect_sky, protect_radius_px=sp['protect_radius_px'])
    print(f"  [Defect 5d] pairwise output-frame rejection flagged "
          f"{n_flagged} detector pixel(s) per exposure (bit 8192)")
    tlog.set_item(object_name, section, 'Pairwise output-frame rejection flagged (detector px, per exposure)',
                  n_flagged)

    # --- final re-drizzle, now including the pairwise flags -----------------
    astrodrizzle.AstroDrizzle(
        flc_files, output=output_prefix, preserve=False,
        resetbits=0, driz_cr_corr=False, combine_type='minmed',
        final_pixfrac=p['final_pixfrac_final'], final_wcs=True, final_scale=p['pixel_size'])
    pipeline_qc.assert_dq_flag_fraction(
        flc_files, bit=8192, min_frac=0.0, label='final UV drizzle (post pairwise rejection)')


def _finalize_mosaic(prod):
    """Rename AstroDrizzle's {prefix}_{drz|drc}_{sci,wht,ctx}.fits to the AGEL names
    carrying the data-level flag, drop level-specific leftovers of earlier runs and
    delete AstroDrizzle intermediates that have non-compliant names."""
    removed = []
    for kind in ('sci', 'wht', 'ctx'):
        raw_name = prod.dir / f'{prod.prefix}_{prod.sfx}_{kind}.fits'
        if not raw_name.exists():
            if kind == 'sci':
                raise FileNotFoundError(f"AstroDrizzle did not write {raw_name}")
            continue
        for old in prod.dir.glob(f'{prod.prefix}_{prod.sfx}_{kind}_L[0-9].fits'):
            old.unlink()
            removed.append(old.name)
        raw_name.rename(prod.path(kind))
    for old in prod.dir.glob(f'{prod.prefix}_{prod.sfx}_img_L[0-9].fits'):
        old.unlink()
        removed.append(old.name)
    # AstroDrizzle's science image can carry non-zero flux in output pixels whose weight is
    # EXACTLY zero (every contributing input pixel was flagged). Measured on AGEL020613 F814W:
    # ~1,000-1,700 such pixels with bright single-pixel spikes (several e/s), which are the
    # bright "hot pixel / cosmic ray" dots visible in the colour stamp, and the more pixels the
    # cosmic-ray flagging masks the more of them there are. A pixel with no valid data behind it
    # is empty by definition, so its science value is set to 0 (the usual drizzle convention).
    # The weight map is left untouched.
    with fits.open(prod.sci, mode='update') as hs, fits.open(prod.wht) as hw:
        sdat, wdat = hs[0].data, hw[0].data
        bad = (wdat == 0) & (sdat != 0)
        n_zero = int(bad.sum())
        if n_zero:
            sdat[bad] = 0.0
            hs[0].header['HISTORY'] = f'pipeline: science set to 0 in {n_zero} zero-weight pixels'
            hs.flush()
    prod_zero_masked = n_zero
    _finalize_mosaic.last_zero_masked = prod_zero_masked
    for pat in ('*_med.fits', '*_staticMask.fits'):
        for junk in prod.dir.glob(pat):
            junk.unlink()
            removed.append(junk.name)
    return removed


# {target: {band}} filters whose every exposure was excluded in this process (their products were removed);
# read and cleared by pop_dropped_bands().
DROPPED_BANDS = {}


def pop_dropped_bands(object_name):
    return sorted(DROPPED_BANDS.pop(object_name, set()))


def combine_filter(object_name: str, band: str, camera: str, params: dict = None):
    """Drizzle EVERY exposure of one filter, from EVERY proposal staged for this
    target, together into MAIN_DIR/{object}/HST/{band}/.

    Raw exposures live in HST/{band}/{pid}_{band}/; the combined mosaic is named
    {object}_{band}_{camera}_{pid1}-{pid2}_{drz|drc}_sci_L{level}.fits (+ _wht_, _ctx_),
    so every contributing PID is in the file name. Exposures from a proposal whose
    registered camera for this filter differs are not combined. Products of an earlier
    combination with a different PID set are removed from the directory.

    Exposures rejected by the quality screen are deleted from their {pid}_{band}/
    directory once the new mosaic has been built successfully, so those directories
    hold exactly the exposures that were used (raw files of an older flat layout are
    never deleted). They can always be re-downloaded from MAST.

    Returns the layout.Product for the new mosaic, or None when no usable exposure is left for this
    filter (its reduced products are then removed and the band is recorded in DROPPED_BANDS).
    """
    target_dir = MAIN_DIR / object_name
    inv_all = layout.raw_inventory(target_dir, band, camera)
    if not inv_all:
        raise FileNotFoundError(f"No raw {band} exposures ({camera}) found under {target_dir}/HST/{band}/*_{band}/")
    # Quality screen: compromised exposures (guide-star failure, flagged EXPFLAG, ...)
    # are not drizzled, and are deleted from their {pid}_{band}/ directory after success.
    inv, excluded = layout.screen_exposures(inv_all, object_name, tcfg.screen_settings(object_name))
    for pid, f, why in excluded:
        print(f"  [combine] EXCLUDING {f.name} (PID {pid}): {why}")
        tlog.warn(object_name, f'{band}: exposure {f.name} (PID {pid}) EXCLUDED from processing -- {why}')
    metric_lines = [f"`{f.name}`: bright-pixel fraction {layout.QUALITY_METRICS[str(f)]['f5'] * 100:.2f}%"
                    for _, f in inv_all if str(f) in layout.QUALITY_METRICS
                    and layout.QUALITY_METRICS[str(f)]['f5'] == layout.QUALITY_METRICS[str(f)]['f5']]
    for pid, f in inv:
        why_ok = layout.accepted_reason(f, object_name, tcfg.screen_settings(object_name))
        if why_ok:
            hdr = fits.getheader(f, 0)
            msg = (f"exposure {Path(f).name} (PID {pid}) ACCEPTED despite header flags EXPFLAG={hdr.get('EXPFLAG')!r}, "
                   f"FGSLOCK={hdr.get('FGSLOCK')!r} -- user override: {why_ok}")
            print(f"  [combine] {msg}")
            tlog.warn(object_name, f'{band}: {msg}')
    if not inv:
        # No good exposure is left (all excluded by the user and/or the quality screen): the filter has no
        # valid data, so its reduced products are removed (raw exposures stay) and the target goes on
        # without it. The caller decides what that means for the target (batch_runner: bad_data if no
        # filter is left).
        sec = f'{band} — no usable exposures'
        removed = layout.remove_filter_products(target_dir, band)
        why_all = [(f.name, why) for _, f, why in excluded]
        print(f"  [combine] {object_name} {band}: ALL {len(inv_all)} exposure(s) excluded {why_all}; "
              f"removed {len(removed)} reduced product file(s) of this filter")
        tlog.warn(object_name, f'{band}: all {len(inv_all)} raw exposure(s) are excluded ({why_all}); the {band} '
                               f'reduced products were removed (raw exposures kept)')
        tlog.add_line(object_name, sec, f'removed reduced products: {removed or "none on disk"}')
        DROPPED_BANDS.setdefault(object_name, set()).add(band)
        return None
    pids = sorted({pid for pid, _ in inv}, key=int)
    level = layout.data_level(inv)
    prod = layout.combined_product(object_name, band, camera, pids, level, target_dir)
    prod.dir.mkdir(parents=True, exist_ok=True)

    sec = f'{band} (PIDs {"+".join(pids)}) — combination across proposals'
    visits = sorted({(pid, layout.visit_of(f)) for pid, f in inv})
    if metric_lines:
        tlog.add_line(object_name, sec, 'exposure quality screen (streak metric = fraction of pixels well above '
                      'the sky; header EXPTIME/EXPFLAG/FGSLOCK also checked): ' + '; '.join(metric_lines))
    if excluded:
        for pid, f, why in excluded:
            tlog.add_line(object_name, sec, f'**EXCLUDED exposure** `{f.name}` (PID {pid}; not drizzled): {why}')
    tlog.set_items(object_name, sec, proposals_combined=pids,
                   exposures_per_proposal={pid: sum(1 for p, _ in inv if p == pid) for pid in pids},
                   visits_combined=len(visits), agel_data_level=f'L{level}',
                   output_directory=prod.dir, output_file_prefix=prod.prefix)
    print(f"  [combine] {object_name} {band}: {len(inv)} exposure(s) from PID(s) {', '.join(pids)} "
          f"({len(visits)} visit(s)) -> Level {level}  {prod.dir.name}/{prod.prefix}")

    files = [f for _, f in inv]
    # per-target pipeline_config.yaml: values the user edited there win over the run-wide ones
    params = tcfg.drizzle_params(object_name, band, params if params is not None else
                                 (IR_DRIZZLE_DEFAULTS if is_ir_filter(band) else UV_DRIZZLE_DEFAULTS))
    try:
        if is_ir_filter(band):
            ir_drizzler(object_name, band, camera, files, prod.dir, prod.prefix, pids, params=params)
        else:
            uv_drizzler(object_name, band, camera, files, prod.dir, prod.prefix, pids, params=params)
    except BaseException:
        # Transactional: a failed combination must not leave half-written outputs,
        # and must not have touched the previous (valid) mosaic of this filter --
        # the earlier combination's products are only removed after success below.
        for junk in list(prod.dir.glob(f'{prod.prefix}_*')) + list(prod.dir.glob('*_staticMask.fits')) \
                + list(prod.dir.glob('*_med.fits')):
            if junk.is_file():
                junk.unlink()
        try:
            safe_rmtree(prod.dir / 'temp')
        except Exception:                                              # noqa: BLE001
            pass
        raise

    stale = layout.remove_stale(prod.dir, object_name, band, camera, prod.prefix)
    if stale:
        tlog.add_line(object_name, sec, f'removed products of an earlier combination (different PID set): {stale}')
        print(f"  [combine] removed stale products from an earlier PID combination: {stale}")
    removed = _finalize_mosaic(prod)
    tlog.add_line(object_name, sec, f'final science mosaic: `{prod.dir.name}/{prod.sci.name}`')
    tlog.add_line(object_name, sec, f'zero-weight pixels with non-zero science set to 0: '
                                    f'{getattr(_finalize_mosaic, "last_zero_masked", 0)}')
    # Only now that the mosaic exists: drop the unused exposures from the proposal
    # directories so they hold exactly what was processed.
    for pid, f, why in excluded:
        if config.DELETE_EXCLUDED_RAW and layout.is_nested_raw_dir(f) and Path(f).exists():
            Path(f).unlink()
            tlog.add_line(object_name, sec, f'deleted unused exposure `{layout.raw_pid_dir(target_dir, pid, band).name}/'
                                            f'{Path(f).name}` (re-download from MAST if ever needed)')
            print(f"  [combine] deleted unused exposure {Path(f).name} from {Path(f).parent.name}/")
            try:
                Path(f).parent.rmdir()          # only succeeds if the directory is now empty
            except OSError:
                pass
    if removed:
        tlog.add_line(object_name, sec, f'cleaned up leftovers: {removed}')
    return prod


# below this many shared compact sources, or above this standard error, a cross-filter offset is
# too uncertain to call the filters 'aligned' (sparse fields): reported as 'could not be verified'
WEAK_ALIGN_MIN_SOURCES = 12
WEAK_ALIGN_MAX_ERR_MAS = 25.0
# an a posteriori filter whose archive fit is more than this factor less certain than the best one's
# (standard error of the fit, see _fit_err_mas) is not used as the astrometric reference, however deep
# (e.g. an F140W fit to GSC242 with 128 mas rms / 42 stars = 20 mas, vs an F606W fit to Gaia eDR3 with
# 12 mas / 15 stars = 3 mas)
REF_FIT_ERR_FACTOR = 2.0
# ...and by more than this (mas): below the ~10 mas cross-filter floor the choice makes no difference
REF_FIT_ERR_MIN_GAIN_MAS = 10.0


def _fit_err_mas(raw_files):
    """Median standard error (mas) of the archive a posteriori fit over a filter's raw exposures:
    hypot(RMS_RA, RMS_DEC) / sqrt(NMATCHES), i.e. how well the fit's zero point is known (the raw rms
    alone mostly reflects pixel size). None when no exposure records it."""
    vals = []
    for f in raw_files:
        c = pipeline_qc.classify_wcs(f)
        if c['is_a_posteriori'] and None not in (c['rms_ra_mas'], c['rms_dec_mas']) and (c['nmatches'] or 0) > 0:
            vals.append(float(np.hypot(c['rms_ra_mas'], c['rms_dec_mas']) / np.sqrt(c['nmatches'])))
    return float(np.median(vals)) if vals else None


def _choose_reference(usable):
    """Astrometric reference filter from {band: {'n_exp', 'n_post', 'fit_err'}} (see
    reconcile_target_astrometry). Returns (ref_band, anchored, pool, worse): the filters with an
    a posteriori archive WCS, those the reference was chosen from, and those passed over because
    their archive fit is much less certain than the best one's."""
    anchored = {b: v for b, v in usable.items() if v['n_post'] > 0}
    pool = anchored or usable
    # a filter that records no fit statistics is kept: it cannot be judged
    known = [v['fit_err'] for v in anchored.values() if v.get('fit_err') is not None]
    worse = {b for b, v in anchored.items()
             if known and v.get('fit_err') is not None
             and v['fit_err'] > max(REF_FIT_ERR_FACTOR * min(known), min(known) + REF_FIT_ERR_MIN_GAIN_MAS)}
    if worse:
        pool = {b: v for b, v in anchored.items() if b not in worse}
    ref_band = max(pool, key=lambda b: (pool[b]['n_exp'], pool[b]['n_post']))
    return ref_band, anchored, pool, worse

def reconcile_target_astrometry(target: str):
    """
    Defect 1: once a target's filters have been drizzled, tie them together astrometrically.
    Works on every reduced filter of the target currently on disk (not just the ones
    processed in this run), because rebuilding one filter's mosaic -- e.g. F200LP after a
    new proposal added exposures -- can move it relative to filters reduced earlier.

    General for any mix of filters (IR and/or UV/optical, any number of each, any cameras):

      * REFERENCE: the filter whose raw exposures carry an a posteriori archive WCS
        (WCSTYPE keyword, read from the RAW files via pipeline_qc.classify_wcs -- a
        Gaia/GSC fit is the only absolute anchor); if several carry one, those whose
        archive fit standard error (RMS_RA/RMS_DEC/NMATCHES) is more than
        REF_FIT_ERR_FACTOR x (and REF_FIT_ERR_MIN_GAIN_MAS more than) the best one's are dropped and the deepest of the rest is used; if NONE does, the deepest filter
        overall and the README warns that absolute astrometry is untrusted (filters are
        still aligned relative to each other, which is what colour images and lens
        models need).
      * Every OTHER filter's native mosaic header is shifted onto the reference
        (pipeline_qc.reconcile_filter_astrometry: independent compact-source detection,
        iterated to convergence, verified, reverted if it did not help). An offset that
        is not significant (< 2 standard errors or < a few mas) is left alone.

    Single-filter targets need nothing. Failures to measure or align one filter are
    logged as warnings and do not stop the others.
    """
    sec = 'Astrometry (Defect 1 reconciliation)'
    target_dir = MAIN_DIR / target
    prods = layout.discover_products(target_dir)
    if len(prods) < 2:
        return

    def raws(prod):
        kept, _ = layout.screen_exposures(layout.raw_inventory(target_dir, prod.band, prod.camera), target,
                                          tcfg.screen_settings(target))
        return [str(f) for _, f in kept]

    info = {}
    for band, prod in prods.items():
        rf = raws(prod)
        kinds = [pipeline_qc.classify_wcs(f)['is_a_posteriori'] for f in rf]
        info[band] = {'prod': prod, 'n_exp': len(rf), 'n_post': int(sum(kinds)), 'raw': rf,
                      'fit_err': _fit_err_mas(rf)}
    tlog.set_item(target, sec, 'Archive WCS quality per filter (raw exposures)',
                  ', '.join(f"{b}: {v['n_post']}/{v['n_exp']} a posteriori"
                            + (f" (fit error {v['fit_err']:.1f} mas)" if v['fit_err'] is not None else '')
                            for b, v in info.items()))
    usable = {b: v for b, v in info.items() if v['n_exp'] > 0}
    if len(usable) < 2:
        print(f"  [Defect 1] {target}: raw exposures not found for at least two filters — skipping reconciliation.")
        tlog.warn(target, 'Astrometry: raw exposures not found for at least two filters -- '
                          'cross-filter reconciliation skipped')
        return

    ref_band, anchored, pool, worse = _choose_reference(usable)
    ref_p = usable[ref_band]['prod']
    if anchored:
        why = (f"{usable[ref_band]['n_post']}/{usable[ref_band]['n_exp']} of its exposures carry an a posteriori "
               "archive WCS" + (" (deepest of several such filters)" if len(pool) > 1 else
                                " (the only filter that does)" if len(anchored) == 1 else
                                f" (best archive fit: {usable[ref_band]['fit_err']:.1f} mas standard error vs "
                                + ', '.join(f"{b} {anchored[b]['fit_err']:.1f} mas" for b in sorted(worse)) + ")"))
    else:
        why = 'deepest filter; NO filter has an a posteriori archive WCS'
        print(f"  [Defect 1] {target}: no filter carries an a posteriori archive WCS -- aligning filters "
              f"relative to {ref_band}; absolute astrometry is untrusted")
        tlog.warn(target, f'Astrometry: no filter carries an a posteriori (Gaia/GSC-fit) archive WCS -- filters '
                          f'were aligned relative to {ref_band}, but the absolute astrometry is untrusted')
    print(f"  [Defect 1] {target}: astrometric reference = {ref_band} ({why})")
    tlog.set_item(target, sec, 'Astrometric reference filter', f'{ref_band} ({why})')

    for band, v in usable.items():
        if band == ref_band:
            continue
        mov_p = v['prod']
        try:
            before, after, applied, qi = pipeline_qc.reconcile_filter_astrometry(
                reference_sci_path=ref_p.sci, moving_sci_path=mov_p.sci)
            q = f"{qi['n_before']} matched sources, standard error ~{qi['err_before_mas']:.1f} mas, {qi['method']}"
            if applied:
                co = qi.get('coarse')
                if co and co.get('verified'):
                    q += (f"; includes a COARSE pre-alignment of dRA={co['dra_arcsec'] * 1000:+.0f} mas, "
                          f"dDec={co['ddec_arcsec'] * 1000:+.0f} mas from whole-field cross-correlation "
                          f"({co['n_quadrants_agree']}/4 quadrants agree), confirmed by {co['n_sources_after']} matched sources")
                    tlog.warn(target, f"Astrometry: {band} was {np.hypot(co['dra_arcsec'], co['ddec_arcsec']):.2f} arcsec "
                                      f"away from {ref_band} (WCS of the raw exposures disagree); corrected by coarse "
                                      "cross-correlation and verified with matched sources -- check the colour image")
                tlog.set_item(target, sec, f'Astrometric correction applied ({band} -> {ref_band})',
                              f"{band} header shifted by dRA={before[0] * 1000:+.1f} mas, "
                              f"dDec={before[1] * 1000:+.1f} mas ({q}); residual afterwards "
                              f"{float(np.hypot(*after)) * 1000:.2f} mas ({qi.get('n_after', '?')} sources)")
            elif qi['n_before'] < WEAK_ALIGN_MIN_SOURCES or qi['err_before_mas'] > WEAK_ALIGN_MAX_ERR_MAS:
                # too few shared compact sources for the offset to mean anything (sparse field):
                # NOT the same as 'verified aligned'
                tlog.set_item(target, sec, f'Astrometric check ({band} vs {ref_band})',
                              f"COULD NOT BE VERIFIED: only {qi['n_before']} shared compact sources, measured offset "
                              f"{float(np.hypot(*before)) * 1000:.0f} +/- {qi['err_before_mas']:.0f} mas -- "
                              "no correction applied")
                print(f"  [Defect 1] {target}: {band} vs {ref_band} alignment could not be verified "
                      f"({qi['n_before']} shared sources)")
                tlog.warn(target, f'Astrometry: alignment of {band} to {ref_band} could NOT be verified (only '
                                  f"{qi['n_before']} shared compact sources; offset {float(np.hypot(*before)) * 1000:.0f} "
                                  f"+/- {qi['err_before_mas']:.0f} mas) -- left uncorrected; check the colour image by eye")
            else:
                tlog.set_item(target, sec, f'Astrometric check ({band} vs {ref_band})',
                              f"offset {float(np.hypot(*before)) * 1000:.2f} mas is not significant ({q}) "
                              "-- no correction applied")
        except RuntimeError as exc:
            print(f"  [Defect 1] {target}: {band} could not be aligned to {ref_band}: {str(exc).splitlines()[0]}")
            tlog.warn(target, f'Astrometry: {band} could not be aligned to {ref_band} and was left unchanged '
                              f'(needs manual review): {str(exc).splitlines()[0]}')


def run_step2(targets, filters, proposal_id, camera, interactive=False):
    """Drizzle. For each requested filter ALL staged exposures of that filter, from
    every proposal on disk, are combined (see combine_filter); `proposal_id` only
    selects which proposal's filters/cameras this call was started for."""
    print("\n=== STEP 2: Drizzle (combined across proposals, per filter) ===")

    ir_params = dict(IR_DRIZZLE_DEFAULTS)
    uv_params = dict(UV_DRIZZLE_DEFAULTS)

    if interactive:
        print("\nThese AstroDrizzle/TweakReg settings apply to every target in this run.")
        print("(Defaults live in config.py — edit IR_DRIZZLE_DEFAULTS / UV_DRIZZLE_DEFAULTS")
        print("to change them permanently.)")
        if any(is_ir_filter(b) for b in filters) and _prompt_yes_no("Review IR drizzle parameters?", default=False):
            ir_params = _prompt_edit_params('IR', ir_params)
        if any(not is_ir_filter(b) for b in filters) and _prompt_yes_no("Review UV drizzle parameters?", default=False):
            uv_params = _prompt_edit_params('UV', uv_params)

    skip_confirm = not interactive
    for row in targets:
        target = row[0]
        if target.endswith('B'):
            continue
        tlog.begin(target, MAIN_DIR, entry_point='hst_reduction.py (step 2)',
                   proposal_id=proposal_id, filters=filters, camera=camera,
                   interactive_mode=interactive)
        for band in filters:
            # camera confirmed from the staged raw headers (camera_detect); registry = fallback
            band_camera, cam_msg = camera_detect.confirm_camera(
                layout.raw_files_of(MAIN_DIR / target, proposal_id, band), camera_for(proposal_id, band),
                label=f'{proposal_id}/{band}: ')
            if cam_msg:
                print(f"  [camera] {cam_msg}")
                tlog.warn(target, f'camera check: {cam_msg}')
            ir_msg = camera_detect.ir_mismatch(layout.raw_files_of(MAIN_DIR / target, proposal_id, band),
                                               is_ir_filter(band), label=f'{proposal_id}/{band}: ')
            if ir_msg:
                print(f"  [camera] {ir_msg}")
                tlog.warn(target, f'detector check: {ir_msg}')
            tlog.set_item(target, f'{band} — camera check', f'{proposal_id} raw headers',
                          camera_detect.camera_of_files(layout.raw_files_of(MAIN_DIR / target, proposal_id, band))[1])
            print(f"\n  Processing {target} {band} {band_camera}")

            if interactive and not skip_confirm:
                ans = input("    Proceed? [Y]es / [n]o (skip) / [a]ll (stop asking) / [q]uit: ").strip().lower()
                if ans == 'q':
                    print("  Stopping step 2 at user request.")
                    return
                if ans == 'n':
                    print(f"  Skipping {target} {band}.")
                    tlog.warn(target, f'{band}: skipped by user in interactive mode')
                    continue
                if ans == 'a':
                    skip_confirm = True

            combine_filter(target, band, band_camera,
                           params=ir_params if is_ir_filter(band) else uv_params)

        # Defect 1: only meaningful once every filter processed in this run
        # for this target has actually finished drizzling.
        reconcile_target_astrometry(target)

# ── Step 3: Reproject ──────────────────────────────────────────────────────────

def _ir_reference(prods):
    """The IR product used as the reprojection/green-image grid: the IR filter of
    the newest registered proposal (config.ir_entries order), else any IR filter."""
    ir = [p for b, p in prods.items() if is_ir_filter(b)]
    if not ir:
        return None
    order = [b for _, b, _ in ir_entries()]
    ir.sort(key=lambda p: order.index(p.band) if p.band in order else len(order))
    return ir[0]


def run_step3(target_filter=None):
    """
    Reproject every UV/optical mosaic of a target onto the pixel grid of its IR
    mosaic, and write a single-HDU copy ({...}_img_L{n}.fits) of every mosaic.

    Which filters exist is discovered from disk (layout.discover_products): the
    combined HST/{filter}/ mosaics, or -- for targets reduced before the combined
    layout existed -- the legacy HST/{pid}_{filter}/ ones (written back with their
    old file names).

    Defect 1 note: this always uses the IR native header as the resampling
    grid, which looks backwards given that the UV filter more often carries
    the trustworthy (a posteriori) astrometric solution for GO-16773. It's
    safe anyway: run_step2's reconcile_target_astrometry() already corrects
    the IR *native* _sci.fits header (the file this function reads as the
    reference) to agree with whichever filter's preflight check picked as
    reference, before this step ever runs. If step 2 was skipped for a target
    (e.g. `--steps 3` on its own) this reprojection inherits whatever
    astrometry the IR file already has -- run the preflight check manually
    first if you're not sure it was fixed.
    """
    print("\n=== STEP 3: Reproject UV → IR pixel scale ===")

    rename = True  # set False to skip the single-HDU _img_ copies
    sec = 'Reprojection (step 3)'

    for target_dir in sorted(p for p in MAIN_DIR.iterdir() if p.is_dir()):
        target = target_dir.name
        if target_filter and target != target_filter:
            continue

        prods = layout.discover_products(target_dir)
        ref = _ir_reference(prods)
        uvs = [p for b, p in prods.items() if not is_ir_filter(b)]

        if ref is not None:
            for uvp in uvs:
                out = uvp.path('scaled')
                with fits.open(ref.sci) as href, fits.open(uvp.sci) as huv:
                    array, _ = reproject_interp(huv[0], href[0].header)
                    fits.writeto(str(out), array, href[0].header, overwrite=True)
                print(f"  {target}: {uvp.band} ({'/'.join(uvp.pids)}) → {ref.band} grid reprojected")
                tlog.add_line(target, sec, f'{uvp.band} (PIDs {"+".join(uvp.pids)}) reprojected onto the '
                                           f'{ref.band} grid (`{uvp.dir.name}/{uvp.sci.name}` → '
                                           f'`{uvp.dir.name}/{out.name}`)')

        if rename:
            for prod in prods.values():
                if not prod.legacy:
                    for old in prod.dir.glob(f'{prod.prefix}_{prod.sfx}_img_L[0-9].fits'):
                        old.unlink()
                with fits.open(prod.sci) as hdul:
                    hdu = hdul[0]
                    fits.writeto(str(prod.path('img')), hdu.data, hdu.header, overwrite=True)

# ── Step 4: Green image ────────────────────────────────────────────────────────

def _uv_priority():
    """UV/optical filters in the order the green image prefers them: ALL_PROPOSALS
    order (F200LP, then F606W, then F814W for the shipped registry)."""
    return list(dict.fromkeys(b for _, b, _ in uv_entries()))


def run_step4(target_filter=None):
    """
    Create a synthetic green channel: green = sqrt(IR² + UV²).
    Requires the scaled mosaics produced by step 3.

    The IR reference is the same one step 3 used; the UV band is the first of
    config.ALL_PROPOSALS's UV filters (F200LP, F606W, F814W, ...) that has a
    scaled mosaic for the target. The green image is written next to that UV
    mosaic.
    """
    print("\n=== STEP 4: Green image ===")
    sec = 'Green image (step 4)'

    for target_dir in sorted(p for p in MAIN_DIR.iterdir() if p.is_dir()):
        target = target_dir.name
        if target_filter and target != target_filter:
            continue
        if target.endswith('B'):
            continue

        prods = layout.discover_products(target_dir)
        ref = _ir_reference(prods)
        if ref is None:
            print(f"  {target}: no IR (e.g. F140W) image found — skipping")
            continue

        order = _uv_priority()
        cands = sorted((p for b, p in prods.items() if not is_ir_filter(b)),
                       key=lambda p: order.index(p.band) if p.band in order else len(order))
        uvp = next((p for p in cands if p.path('scaled').exists()), None)
        if uvp is None:
            print(f"  {target}: no scaled UV file found — skipping")
            continue

        outfile = uvp.path('green')
        with fits.open(ref.sci) as hir, fits.open(uvp.path('scaled')) as huv:
            green = np.sqrt(hir[0].data**2 + huv[0].data**2)
            hdu = fits.PrimaryHDU(green)
            hdu.header.update(WCS(hir[0].header).to_header())
            fits.HDUList([hdu]).writeto(str(outfile), overwrite=True)
        print(f"  {target}: green image written")
        tlog.add_line(target, sec, f'green = sqrt(IR² + UV²) from `{ref.dir.name}/{ref.sci.name}` and '
                                   f'`{uvp.dir.name}/{uvp.path("scaled").name}` → `{uvp.dir.name}/{outfile.name}`')

# ── Entry point ────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='HST reduction pipeline')
    parser.add_argument('--settings', default=None,
                        help='path to pipeline_settings.yaml (otherwise $AGEL_HST_SETTINGS or ./pipeline_settings.yaml)')
    parser.add_argument('--parent-catalogue', required=config.PARENT_CATALOGUE_CSV is None, metavar='CSV',
                        help='REQUIRED: parent catalogue CSV with target coordinates (objname, RAJ2000, DECJ2000) '
                             'and redshifts')
    parser.add_argument('--steps', default='1234',
                        help='Steps to run, e.g. "234" to skip download (default: 1234)')
    parser.add_argument('--target', default=None,
                        help='Run only this target (AGEL name)')
    parser.add_argument('--interactive', '-i', action='store_true',
                        help='Prompt to review/override AstroDrizzle+TweakReg parameters '
                             'and confirm each target before drizzling (step 2)')
    args = parser.parse_args()
    config.require_settings()

    steps = set(args.steps)

    # Load target list from CSV
    if not ACTIVE_TARGETS_CSV.exists():
        raise SystemExit(
            f"Error: targets CSV not found at {ACTIVE_TARGETS_CSV}.\n"
            f"Check active_proposal_id in pipeline_settings.yaml (currently {ACTIVE_PROPOSAL_ID!r}) "
            f"and that {ACTIVE_PROPOSAL_ID}_targets.csv exists inside MAIN_DIR "
            f"({MAIN_DIR}). Copy targets_template.csv to create one.")
    df = pd.read_csv(ACTIVE_TARGETS_CSV)
    targets = []  # list of (agel_name, mast_name, ra, dec, z_def, z_src)
    for _, row in df.iterrows():
        agel = row['objname']
        mast = row['catalogue_objname']
        if args.target and agel != args.target:
            continue
        z_def, z_src = resolve_z(row)
        targets.append((agel, mast, row.get('RAJ2000'), row.get('DECJ2000'), z_def, z_src))

    if args.target and not targets:
        raise SystemExit(
            f"--target {args.target!r} not found in 'objname' column of {ACTIVE_TARGETS_CSV}. "
            f"Check for typos or a mismatched active_proposal_id in pipeline_settings.yaml.")

    print(f"Loaded {len(targets)} target(s) from {ACTIVE_TARGETS_CSV}")
    print(f"Proposal {ACTIVE_PROPOSAL_ID}  |  filters {ACTIVE_FILTERS}  |  camera {ACTIVE_CAMERA}")
    print(f"Running steps: {', '.join(sorted(steps))}")

    if args.interactive:
        if not _prompt_yes_no("\nProceed with this run?", default=True):
            print("Aborted.")
            return

    # Per-target README (MAIN_DIR/{objname}/README.md): create or read+summarise
    # before any step touches the target.
    for t in targets:
        if not t[0].endswith('B'):
            tlog.begin(t[0], MAIN_DIR, entry_point=f'hst_reduction.py --steps {args.steps}',
                       proposal_id=ACTIVE_PROPOSAL_ID, filters=ACTIVE_FILTERS, camera=ACTIVE_CAMERA,
                       steps=args.steps, targets_csv=ACTIVE_TARGETS_CSV,
                       )

    try:
        if '1' in steps:
            run_step1(targets, ACTIVE_FILTERS, ACTIVE_PROPOSAL_ID)
        if '2' in steps:
            run_step2(targets, ACTIVE_FILTERS, ACTIVE_PROPOSAL_ID, ACTIVE_CAMERA, interactive=args.interactive)
        if '3' in steps:
            run_step3(target_filter=args.target)
        if '4' in steps:
            run_step4(target_filter=args.target)
    except KeyboardInterrupt as exc:
        tlog.finish_all('interrupted', exc)
        raise
    except BaseException as exc:
        tlog.finish_all('failed', exc)
        raise
    for t in targets:
        if not t[0].endswith('B'):
            agel_compliance.log_to_readme(t[0], MAIN_DIR / t[0])
    tlog.finish_all('complete')

    print("\nReduction pipeline complete.")


if __name__ == '__main__':
    main()
