"""
config.py — package defaults + loader for the user's settings file.

This file ships with the pipeline and holds ONLY generic defaults (algorithm parameters,
thresholds, helper functions). Everything specific to a user / machine / dataset -- paths, the
proposal/filter/camera list, pixel scales, manual exposure exclusions, per-target TweakReg
overrides, and any default you want to change -- lives in the user's own settings file,
`pipeline_settings.yaml`, kept in their working data directory:

    layers (later wins):  package defaults (this file)
                          < pipeline_settings.yaml   (your data directory; run-level)
                          < {target}/HST/pipeline_config.yaml   (per target; target_config.py)

The settings file is found, in order, from
    1. --settings /path/to/pipeline_settings.yaml   (on any pipeline script's command line)
    2. the environment variable AGEL_HST_SETTINGS
    3. ./pipeline_settings.yaml in the directory you launch from
See pipeline_settings.example.yaml for every key. Without a settings file this module still
imports (so tests and `import` work) with placeholder paths, and the command-line entry points
stop with instructions via require_settings().

Other modules keep doing `from config import MAIN_DIR, ALL_PROPOSALS, ...`: this module defines
the same names as before, filled from the settings file.
"""

__version__ = '0.1.0'


import copy
import os
import sys
from pathlib import Path

import yaml

# ── Locate and read the user's settings file ──────────────────────────────────
SETTINGS_FILENAME = 'pipeline_settings.yaml'
_UNCONFIGURED = Path('.agel_hst_NO_SETTINGS_FILE_FOUND')

_KNOWN_KEYS = {'settings_version', 'paths', 'proposals', 'active_proposal_id', 'pixel_scales',
               'cutout_size_arcsec', 'rgb_channel_filters', 'excluded_exposures', 'accepted_exposures',
               'tweak_param_overrides', 'overrides'}
_PATH_KEYS = {'main_dir', 'data_dir', 'lens_proc_dir', 'postage_stamp_dir', 'hst_data_cache',
              'postage_stamp_config_csv', 'batch_tracker_csv'}
# `paths.parent_catalogue_csv` is no longer a setting: the parent catalogue is chosen per run
# (--parent-catalogue on every command line, or the file dialog of the GUI).


def _find_settings_file():
    argv = sys.argv[1:]
    for i, a in enumerate(argv):
        if a == '--settings' and i + 1 < len(argv):
            return Path(argv[i + 1]).expanduser(), '--settings'
        if a.startswith('--settings='):
            return Path(a.split('=', 1)[1]).expanduser(), '--settings'
    if os.environ.get('AGEL_HST_SETTINGS'):
        return Path(os.environ['AGEL_HST_SETTINGS']).expanduser(), 'AGEL_HST_SETTINGS'
    cwd = Path.cwd() / SETTINGS_FILENAME
    return (cwd, 'current directory') if cwd.exists() else (None, None)


def _find_parent_catalogue():
    """Parent-catalogue path from `--parent-catalogue PATH` (or `=PATH`) on the command line, else the
    AGEL_HST_PARENT_CATALOGUE environment variable (which the GUI sets for the commands it launches)."""
    argv = sys.argv[1:]
    for i, a in enumerate(argv):
        if a == '--parent-catalogue' and i + 1 < len(argv):
            return Path(argv[i + 1]).expanduser()
        if a.startswith('--parent-catalogue='):
            return Path(a.split('=', 1)[1]).expanduser()
    if os.environ.get('AGEL_HST_PARENT_CATALOGUE'):
        return Path(os.environ['AGEL_HST_PARENT_CATALOGUE']).expanduser()
    return None


def _load_settings():
    path, how = _find_settings_file()
    if path is None:
        return None, {}
    if path.is_dir():
        path = path / SETTINGS_FILENAME
    if not path.exists():
        raise FileNotFoundError(f"settings file given via {how} does not exist: {path}")
    data = yaml.safe_load(path.read_text()) or {}
    unknown = sorted(set(data) - _KNOWN_KEYS)
    if unknown:
        print(f"  [SETTINGS] WARNING: unrecognised top-level key(s) in {path.name} (ignored): {unknown}")
    bad = sorted(set(data.get('paths') or {}) - _PATH_KEYS)
    if bad:
        extra = (" 'parent_catalogue_csv' is no longer a setting: pass --parent-catalogue PATH instead."
                 if 'parent_catalogue_csv' in bad else '')
        print(f"  [SETTINGS] WARNING: unrecognised key(s) under 'paths' in {path.name} (ignored): {bad}.{extra}")
    return path.resolve(), data


SETTINGS_PATH, SETTINGS = _load_settings()


def require_settings():
    """Stop with instructions if no settings file or no parent catalogue was given (called by the
    command-line entry points)."""
    if SETTINGS_PATH is None:
        raise SystemExit(
            f"No {SETTINGS_FILENAME} found.\n"
            f"  Create one in your working data directory (copy pipeline_settings.example.yaml from the\n"
            f"  pipeline repository and edit it), then either run from that directory, pass\n"
            f"  --settings /path/to/{SETTINGS_FILENAME}, or set AGEL_HST_SETTINGS=/path/to/{SETTINGS_FILENAME}.")
    require_parent_catalogue()


def check_parent_catalogue(path):
    """Problem with a candidate parent catalogue (missing file, missing columns) as a message, else None."""
    path = Path(path).expanduser()
    if not path.is_file():
        return f"Parent catalogue not found: {path}"
    import csv
    try:
        with open(path, newline='', encoding='utf-8-sig') as fh:
            header = next(csv.reader(fh), [])
    except (OSError, UnicodeDecodeError) as exc:
        return f"Parent catalogue {path} cannot be read: {exc}"
    missing = [c for c in PARENT_CATALOGUE_REQUIRED_COLUMNS if c not in header]
    return f"Parent catalogue {path} lacks required column(s): {missing}" if missing else None


def require_parent_catalogue():
    """Stop unless --parent-catalogue names an existing CSV that has the columns the pipeline reads."""
    if PARENT_CATALOGUE_CSV is None:
        raise SystemExit(
            "No parent catalogue given. Pass --parent-catalogue /path/to/Parent_Catalogue.csv (the CSV with each\n"
            "  target's `objname`, RAJ2000, DECJ2000 and redshift columns).")
    problem = check_parent_catalogue(PARENT_CATALOGUE_CSV)
    if problem:
        raise SystemExit(problem)


DATA_DIRECTORY_TOKEN = '{data_directory}'


def _path(key, default, base=None):
    """A `paths:` entry. With `base` (the data directory) the entry may start with `{data_directory}` or be a
    relative path; both are resolved against it, so a settings file stays valid when the data move."""
    v = (SETTINGS.get('paths') or {}).get(key)
    if not v:
        return default
    if base is None:
        return Path(v).expanduser()
    p = Path(str(v).replace(DATA_DIRECTORY_TOKEN, str(base))).expanduser()
    return p if p.is_absolute() else Path(base) / p


# ── Directories (from the settings file; defaults derive from where the file lives) ────
# MAIN_DIR: root data directory with the per-target folders. Default: the folder that holds
# pipeline_settings.yaml, i.e. the working data directory itself.
MAIN_DIR = _path('main_dir', SETTINGS_PATH.parent if SETTINGS_PATH else _UNCONFIGURED)
DATA_DIR = _path('data_dir', MAIN_DIR, MAIN_DIR)                                   # cutout HDF5/FITS output
LENS_PROC_DIR = _path('lens_proc_dir', MAIN_DIR / 'lens_processing', MAIN_DIR)     # psf_model_<band>.h5
POSTAGE_STAMP_DIR = _path('postage_stamp_dir', MAIN_DIR / 'postage_stamps', MAIN_DIR)
# Local raw-data cache batch_runner.py checks before falling back to MAST (same layout as
# MAIN_DIR: {objname}/HST/{filter}/{pid}_{filter}/*.fl[tc].fits)
HST_DATA_CACHE = _path('hst_data_cache', MAIN_DIR, MAIN_DIR)      # default: the data directory itself (raw already fetched by an earlier run)

# ── Output pixel scales (arcsec/pixel) ────────────────────────────────────────
# THE place to set the drizzled output pixel scale. Nothing else in the code hardcodes one:
# IR_DRIZZLE_DEFAULTS / UV_DRIZZLE_DEFAULTS take their 'pixel_size' from here, each target's
# pipeline_config.yaml copies it (and may override it for that target), and cutouts / previews
# read the scale from the mosaic's own header, so they always match the image they are cut from.
PIXEL_SCALES = {'IR': 0.08, 'UV': 0.05}
PIXEL_SCALES.update(SETTINGS.get('pixel_scales') or {})     # settings: pixel_scales

# ── Proposal / filter / camera registry ───────────────────────────────────────
# THE single source of truth for which (proposal, filter, camera) combinations
# the pipeline knows about (read from the settings file). hst_reduction (reproject + green image),
# hst_products (camera lookup + 3-colour channel assignment) and batch_runner
# (PROPOSAL_META) all derive what they need from this list through the
# helpers further down -- there is no second hardcoded copy anywhere.
#
# To add a new proposal: add one {proposal_id, filter, camera} entry per filter
# under `proposals:` in pipeline_settings.yaml, and drop {proposal_id}_targets.csv into MAIN_DIR. Order matters
# within a proposal: the first filter listed is treated as the "red"/primary band.
# Format: (proposal_id, filter_name, camera)
ALL_PROPOSALS = [(str(r['proposal_id']), r['filter'], r['camera'])
                 for r in (SETTINGS.get('proposals') or [])]
# (settings file: `proposals:` -- one {proposal_id, filter, camera} entry per filter)

# WFC3/IR filters. These use *_flt.fits inputs, the IR drizzle recipe
# (IR_DRIZZLE_DEFAULTS) and *_drz_* output names; every other filter is
# treated as UV/optical (*_flc.fits, UV_DRIZZLE_DEFAULTS, *_drc_* names).
IR_FILTERS = {'F105W', 'F110W', 'F125W', 'F140W', 'F160W'}

# NOTE: the camera actually used is read from the raw exposures' INSTRUME/DETECTOR header
# keywords (camera_detect.py). The camera in ALL_PROPOSALS is only the EXPECTED value (a
# disagreement with the headers is warned about, and the headers win) and the fallback when no
# raw header can be read. There is no filter-name -> camera guess anywhere: a (proposal, filter)
# with neither a readable header nor an ALL_PROPOSALS row raises an error instead.
# Which filter fills each channel of the 3-colour postage stamp. Each list is
# in priority order: the first filter actually present for a target is used.
# (F606W is preferred over F814W for green, matching the original behaviour.)
RGB_CHANNEL_FILTERS = {
    'red':   ['F140W'],
    'green': ['F606W', 'F814W'],
    'blue':  ['F200LP'],
}

RGB_CHANNEL_FILTERS.update(SETTINGS.get('rgb_channel_filters') or {})     # settings: rgb_channel_filters

# ── Target-CSV redshift columns (agel_targets.resolve_z) ──────────────────────
# Tried in order; the first non-null value is used.
SRC_Z_COLUMNS = ['z_spec_SRC_Spectral_Observations_Tally', 'z_source (from DR2 Redshifts)', 'z_spec_SRC']
DEF_Z_COLUMNS = ['z_spec_DE_Spectral_Observations_Tally', 'z_deflector (from DR2 Redshifts)', 'z_spec_DE']

# ── Exposure quality screen (layout.screen_exposures) ─────────────────────────
# Raw exposures failing any rule are left on disk untouched but NOT drizzled; each
# exclusion and its reason is printed and recorded in the target's README.
#
# Automatic header rules (archive keywords of the raw FLT/FLC primary header):
#   EXPFLAG   must be one of EXPFLAG_ALLOWED -- anything else (e.g. 'TDF-DOWN AT
#             EXPSTART' = take-data flag down, the signature of a guide-star
#             problem; 'EXCESSIVE DOWNTIME'; ...) marks a compromised exposure
#   FGSLOCK   guide-star lock; values in FGSLOCK_REJECT mean guiding was lost
#             ('FINE', 'FINE/GYRO' are fine lock)
#   EXPTIME   must be > 0
# 'INDETERMINATE' = the archive could not determine the flag (seen on ~1.7% of 600 cached
# production exposures, all of which reduced normally); it is NOT evidence of a problem, and
# rejecting it would wrongly fail good exposures. The streak test below still
# guards against a genuinely compromised frame. 'TDF-DOWN ...' and 'EXCESSIVE DOWNTIME' stay rejected.
EXPFLAG_ALLOWED = {'NORMAL', 'INDETERMINATE'}
FGSLOCK_REJECT = {'COARSE', 'GYROS', 'UNKNOWN'}

# Automatic pixel-data rule, for compromised frames whose headers look normal (a
# guide-star failure smears bright streaks/arcs across the field; scattered light and
# trails look similar). For every exposure the pipeline measures f5 = the fraction of
# pixels (not DQ-masked: the archive flags much of a streak itself) more than STREAK_NSIGMA robust sigmas above the sky median
# (SCI extensions, every 4th pixel -- cheap and plenty for a fraction). An exposure
# is excluded when f5 exceeds BOTH
#   * STREAK_F5_ABSOLUTE (a floor so crowded fields are not penalised), and
#   * STREAK_F5_RATIO x the median f5 of its sibling exposures (same filter/camera),
#     applied only when there are at least STREAK_MIN_SIBLINGS other exposures; with
#     fewer siblings the absolute value alone must exceed STREAK_F5_ABSOLUTE_ALONE.
# Reference case (AGEL020613 F200LP): bad frame f5 = 6.9%, siblings 1.1-1.6%.
# Set DATA_QUALITY_CHECK = False to use only the header rules.
DATA_QUALITY_CHECK = True
STREAK_NSIGMA = 5.0
STREAK_F5_ABSOLUTE = 0.04
STREAK_F5_RATIO = 3.0
STREAK_MIN_SIBLINGS = 3
STREAK_F5_ABSOLUTE_ALONE = 0.10

# Manual exclusions, for frames the header flags do not catch (or to document a
# known-bad frame explicitly). Key: (objname, rootname) -> reason.
EXCLUDED_EXPOSURES = {(r['objname'], r['rootname']): r.get('reason', 'excluded in pipeline_settings.yaml')
                      for r in (SETTINGS.get('excluded_exposures') or [])}
# (settings file: `excluded_exposures:` -- {objname, rootname, reason} entries)

# Exposures the automatic HEADER screen (EXPFLAG / FGSLOCK) would reject but that you have inspected and
# want to keep. Key: (objname, rootname) -> reason. From the settings file (`accepted_exposures:`); each
# use is recorded in the target README. EXPTIME > 0 and the pixel-streak test still apply.
ACCEPTED_EXPOSURES = {(r['objname'], r['rootname']): r.get('reason', 'accepted in pipeline_settings.yaml')
                      for r in (SETTINGS.get('accepted_exposures') or [])}

# ── Active reduction run ───────────────────────────────────────────────────────
# Set ACTIVE_PROPOSAL_ID to the proposal you are currently downloading /
# drizzling. ACTIVE_FILTERS / ACTIVE_CAMERA default to whatever ALL_PROPOSALS
# lists for it; overwrite them with a literal (e.g. ['F606W']) to process only
# a subset of that proposal's filters.
# These are used by hst_reduction.py and hst_products.py.

_active = SETTINGS.get('active_proposal_id')
ACTIVE_PROPOSAL_ID = str(_active) if _active is not None else None   # settings: active_proposal_id


def known_proposals():
    """Proposal IDs in ALL_PROPOSALS, in first-seen order."""
    return list(dict.fromkeys(pid for pid, _, _ in ALL_PROPOSALS))


def proposal_filters(proposal_id):
    """Filters registered for one proposal, in ALL_PROPOSALS order."""
    return [b for pid, b, _ in ALL_PROPOSALS if pid == str(proposal_id)]


def proposal_camera(proposal_id):
    """Camera of the first filter registered for one proposal (batch_runner
    treats a proposal as having a single camera)."""
    for pid, _, cam in ALL_PROPOSALS:
        if pid == str(proposal_id):
            return cam
    raise KeyError(f"Proposal {proposal_id!r} is not in ALL_PROPOSALS (config.py)")


def camera_for(proposal_id, band):
    """EXPECTED camera for one (proposal, filter) from ALL_PROPOSALS, or None if it is not
    registered. Never guessed from the filter name: the raw headers decide (camera_detect.py)."""
    for pid, b, cam in ALL_PROPOSALS:
        if pid == str(proposal_id) and b == band:
            return cam
    return None


def is_ir_filter(band):
    return band in IR_FILTERS


def drizzle_suffix(band):
    """'drz' for IR (WFC3/IR) products, 'drc' for CTE-corrected UV/optical ones."""
    return 'drz' if is_ir_filter(band) else 'drc'


def raw_glob(band):
    """Glob for a band's raw archive exposures."""
    return '*flt.fits' if is_ir_filter(band) else '*flc.fits'


def ir_entries():
    """(proposal_id, filter, camera) rows for IR filters, newest proposal first
    -- the order in which reprojection/green-image steps pick a reference
    (16773's F140W before 15867's)."""
    rows = [r for r in ALL_PROPOSALS if is_ir_filter(r[1])]
    return sorted(rows, key=lambda r: int(r[0]), reverse=True)


def uv_entries():
    """(proposal_id, filter, camera) rows for non-IR filters, in ALL_PROPOSALS
    order. The green-image step uses the first one a target has data for."""
    return [r for r in ALL_PROPOSALS if not is_ir_filter(r[1])]


ACTIVE_FILTERS     = proposal_filters(ACTIVE_PROPOSAL_ID)   # list so multiple filters can be processed in one run
try:
    ACTIVE_CAMERA = proposal_camera(ACTIVE_PROPOSAL_ID)    # 'ACS' or 'WFC3'
except KeyError:
    ACTIVE_CAMERA = None           # no/unknown active proposal (set active_proposal_id + proposals in the settings file)

# CSV used for downloading and drizzling.
# Must contain columns: objname (AGEL name), catalogue_objname (MAST name),
# RAJ2000, DECJ2000, and redshift columns (see notebooks for exact column names).
ACTIVE_TARGETS_CSV = MAIN_DIR / f'{ACTIVE_PROPOSAL_ID}_targets.csv'    # {proposal}_targets.csv in MAIN_DIR

# Per-proposal target CSVs (used by batch_runner and the postage-stamp step to
# look up redshifts and a fallback position). Derived from ALL_PROPOSALS. NOTE:
# their RAJ2000/DECJ2000 can be HST field-of-view centres rather than the lens;
# cutouts and stamps take coordinates from PARENT_CATALOGUE_CSV (agel_targets.py).
PROPOSAL_CSVS = {pid: MAIN_DIR / f'{pid}_targets.csv' for pid in known_proposals()}

# ── Shared state files: postage-stamp config CSV and batch tracker ────────────
# Data about the dataset, so they live in the working data directory (MAIN_DIR) by default; both
# are created on first use if missing. Override under `paths:` in the settings file.
POSTAGE_STAMP_CONFIG_CSV = _path('postage_stamp_config_csv', MAIN_DIR / 'postage_stamp_config.csv', MAIN_DIR)
BATCH_TRACKER_CSV = _path('batch_tracker_csv', MAIN_DIR / 'batch_processing_tracker.csv', MAIN_DIR)

# Colour limits written into a NEW postage_stamp_config.csv row (batch_runner), and used for a
# target that has no row at all. Stamps are always drawn from the limits IN the CSV row; a
# blank limit there is an error (the target's stamp is skipped with a message), there are no
# built-in per-set presets any more.
DEFAULT_STAMP_CLIMS = {
    'vmin_r': -0.1, 'vmax_r': 0.8, 'vmin_g': -0.1, 'vmax_g': 1.0, 'vmin_b': -0.01, 'vmax_b': 0.1,
    'vmin_gray1': -0.05, 'vmax_gray1': 0.2, 'vmin_gray2': -0.05, 'vmax_gray2': 0.1,
}
STAMP_CLIM_COLUMNS = list(DEFAULT_STAMP_CLIMS)

# ── Parent catalogue ───────────────────────────────────────────────────────────
# Lens coordinates (cutout / stamp centre) and the redshifts printed on stamps (incl. the B entry's
# second-source z). Not a setting and not hardcoded: chosen on every run with --parent-catalogue PATH
# (the GUI asks for it at launch). None until given; require_settings() stops the command-line tools then.
PARENT_CATALOGUE_CSV = _find_parent_catalogue()
PARENT_CATALOGUE_REQUIRED_COLUMNS = ('objname', 'RAJ2000', 'DECJ2000')

# ── Cutout settings (used by hst_products.py step 1) ──────────────────────────
DEFAULT_CUTOUT_SIZE_ARCSEC = 25.0   # arcsec; per-target overrides go in targets CSV

# ── Offset-fitter settings (used by hst_products.py step 2) ───────────────────
DELETE_EXCLUDED_RAW = True   # delete exposures the screen/excluded_exposures dropped from {pid}_{filter}/ after a successful run
OFFSET_NUM_DUP = 4   # number of PSO repetitions for the 0.6-arcsec fitting stage

# ── Drizzle defaults (used by hst_reduction.py step 2) ─────────────────────────
# These are the starting values shown when running with --interactive; they are
# used as-is when --interactive is not passed. Edit here to change the defaults
# for every run, or override per-run at the prompt.

IR_DRIZZLE_DEFAULTS = {
    'pixel_size':              PIXEL_SCALES['IR'],   # final_scale, arcsec/pix
    'final_pixfrac':           1.0,
    'final_wht_type':          'EXP',
    'tweak_threshold':         5,      # multi-exposure imagefindcfg threshold
    # Audit defect 3: drizzlepac's imagefindpars conv_width default (3.5) is
    # tuned for well-sampled UVIS/ACS PSFs. WFC3/IR is undersampled at
    # ~1.2 px FWHM, so 3.5 over-smooths and biases/loses source detections
    # feeding TweakReg; 2.5 matches the IR PSF width.
    'tweak_conv_width':        2.5,
    'tweak_searchrad':         2.0,
    'tweak_ylimit':            0.3,
    # separation=0.5 px drops pathologically close duplicate detections before matching. drizzlepac's
    # default of 0.0 can overflow xyxymatch's output buffer in very sparse IR fields (TweakReg then
    # crashes with "Number of output coordinates exceeded allocation").
    'tweak_separation':        0.5,
    # Same 2dhist coarse-shift instability as UV_DRIZZLE_DEFAULTS below (see its comment). IR dithers
    # are also always sub-arcsec here, so use2dhist=False with an explicit (0, 0) guess and a
    # tolerance-bounded direct match is safe.
    'tweak_use2dhist':         False,
    'tweak_xoffset':           0.0,
    'tweak_yoffset':           0.0,
    # 1.0 px: larger values accept noise peaks as matches in sparse IR fields. UV_DRIZZLE_DEFAULTS
    # keeps its own tolerance, which is tied to use2dhist=False there.
    'tolerance':               1.0,
    # drizzlepac's own default (minobj=15) for the minimum number of matched
    # pairs a fit needs. Named here so TWEAK_PARAM_OVERRIDES can lower it per
    # target without touching the TweakReg call site.
    'tweak_minobj':            15,
}

# When True, pipeline_qc.check_shiftfile_fit_quality() RAISES on an implausible
# IR TweakReg fit (rms > 1 px, rot > 0.1 deg, |scale-1| > 1e-3 for same-visit
# exposures) instead of only printing a warning, so batch_runner marks the
# target 'failed' rather than shipping a mosaic aligned on matched noise.
# Set False to restore the old warn-only behaviour (e.g. to re-reduce a target
# reduced under the old loose tolerance and just inspect the result).
SHIFTFILE_QC_RAISE = True

# ── Per-target TweakReg overrides (used by hst_reduction.ir_drizzler) ──────────
# Keyed by (proposal_id, objname); merged over IR_DRIZZLE_DEFAULTS for that target only. They
# are dataset-specific, so they come from the settings file (`tweak_param_overrides:`), and each
# target's pipeline_config.yaml is seeded from them (processing.ir_tweak_overrides). Typical use:
# a sparse IR field where TweakReg needs a lower detection threshold / minobj -- see
# pipeline_settings.example.yaml for a worked example.
TWEAK_PARAM_OVERRIDES = {(str(r['proposal_id']), r['objname']): dict(r['params'])
                         for r in (SETTINGS.get('tweak_param_overrides') or [])}

UV_DRIZZLE_DEFAULTS = {
    # Exactly two exposures: True = N=2 L.A.Cosmic + source-protection + pairwise stack
    # (hst_reduction._uv_drizzle_n2, built for undersampled F200LP); False = standard driz_cr +
    # TweakReg path. (UV_BAND_DEFAULTS is currently empty.)
    'n2_lacosmic':         True,
    'pixel_size':          PIXEL_SCALES['UV'],   # final_scale, arcsec/pix
    'final_pixfrac_initial': 0.8,  # pixfrac for the CR-rejection drizzle pass
    'final_pixfrac_final':   1.0,  # pixfrac for the final drizzle pass
    'final_wht_type':      'EXP',
    'driz_cr_scale':       '0.9 0.6',
    'driz_cr_grow':        3,
    'tweak_threshold':     20,
    # UVIS/ACS are well-sampled, so the drizzlepac default of 3.5 is
    # appropriate here (unlike IR above) -- left unchanged.
    'tweak_conv_width':    3.5,
    'tweak_refconv_width': 2.5,
    'tweak_searchrad':     5.0,
    'tweak_ylimit':        0.6,
    # TweakReg's use2dhist=True (drizzlepac default) coarse-aligns the two exposures with a 2D-histogram
    # peak search over +/-searchrad (in ARCSECONDS, not pixels). Exposure pairs here are only ever dithered
    # by a fraction of an arcsec, so searchrad should matter little, but the histogram peak depends on
    # searchrad in a non-monotonic way in crowded/extended-source fields: no single value is safe for every
    # target. use2dhist=False skips the coarse search and matches directly around an explicit
    # (xoffset, yoffset) guess by tolerance-bounded nearest-neighbour matching (xyxymatch); since the true
    # offset is always small, (0, 0) is a safe guess.
    'tweak_use2dhist':     False,
    'tweak_xoffset':       0.0,
    'tweak_yoffset':       0.0,
    # Bounds the direct xyxymatch search around (xoffset, yoffset) now that
    # there's no coarse pre-alignment step to narrow it first. Every true
    # offset measured (via a fit or via POSTARG) has been under ~3 px;
    # 10 px gives generous headroom for that while staying tight enough
    # in a crowded field that it shouldn't cross-match unrelated sources.
    'tolerance':           10.0,
    # See IR_DRIZZLE_DEFAULTS['tweak_separation'] -- same xyxymatch output-
    # buffer overflow is possible here in principle (same underlying
    # drizzlepac/stsci.stimage code path). Not yet observed on the UV side,
    # applied defensively for the same near-zero cost.
    'tweak_separation':    0.5,
    # Matches TweakReg's own internal default -- added so uv_drizzler's
    # per-call `params` override (and a future TWEAK_PARAM_OVERRIDES-style
    # table, if one is ever added for the UV path) can lower it the same way
    # IR_DRIZZLE_DEFAULTS['tweak_minobj'] already does; this key was
    # previously silently unused by uv_drizzler's TweakReg call.
    'tweak_minobj':        15,
}

# Per-filter overrides of UV_DRIZZLE_DEFAULTS (applied by target_config.drizzle_params). Currently EMPTY: every
# filter uses the generic defaults above (two exposures -> N=2 L.A.Cosmic stack, driz_cr 0.9 0.6 / grow 3).
# A per-target yaml value only overrides a band default if it differs from the UV_DRIZZLE_DEFAULTS value above.
UV_BAND_DEFAULTS = {
}

# ── N=2 cosmic-ray rejection (used by hst_reduction.py's uv_drizzler when
# exactly 2 UV exposures are present; see audit defect 5) ─────────────────
# driz_cr's own median-based rejection degenerates to a simple average at
# N=2 and cannot reliably tell a cosmic ray from an undersampled point
# source. These parameters drive pipeline_qc.py's L.A.Cosmic + source-
# protection + pairwise-rejection pass that supplements (not replaces)
# driz_cr for that specific case.
LACOSMIC_DEFAULTS = {
    'sigclip':  4.0,    # safe to run aggressively once source protection is in place
    'objlim':   3.0,
    'psffwhm':  1.9,    # F200LP PSF width, px -- NOT astroscrappy's 2.5 default
}

# ── single-exposure cosmic-ray rejection (uv_drizzler, exactly 1 UV exposure) ──
# One frame leaves driz_cr nothing to compare against, so every cosmic ray survives into the
# mosaic. pipeline_qc.lacosmic_single_exposure flags them instead, and real sources are vouched for by an
# independent CR-clean mosaic of the same target (normally the IR one), never by the F200LP frame itself.
N1_COSMIC_RAY_DEFAULTS = {
    'enabled':         True,
    'sigclip':         4.0,
    'objlim':          5.0,     # median-mode: 3.0 flagged slightly more but is no safer; protection does the safeguarding
    'fsmode':          'median',
    'sigfrac':         0.3,
    'passes':          2,
    'grow':            1,       # px added around every flagged CR
    'track_nsigma':    5.0,     # long thin tracks the fine-structure test keeps (0 = off)
    'track_min_area':  4,
    'track_min_elong': 3.0,
    'protect_with_reference': True,   # vouch for sources using another filter's mosaic of this target
    'ref_nsigma':      2.5,
    'ref_grow_px':     2,
}

SOURCE_PROTECTION_DEFAULTS = {
    'match_radius_arcsec': 0.15,   # repeat-detection cross-match tolerance
    'protect_radius_px':   4,      # disc radius un-flagged around confirmed sources
    'detect_fwhm_px':      3.0,    # DAOStarFinder FWHM on the *drizzled* (0.05"/pix) grid
    # A low threshold with no shape filtering "confirms" many chance coincidences between cosmic-ray-driven
    # spurious detections in the two exposures (see pipeline_qc.detect_source_positions). 8.0 sigma plus
    # the sharpness/roundness cuts there removes most of them; it still over-protects a little, which is
    # the safer direction to err in.
    'detect_nsigma':       8.0,
}

# Archive cosmic-ray flags on bright-source cores (pipeline_qc.unflag_source_cores; UV/optical filters).
# The archive's reprocessed FLC files (calwf3 3.7) set DQ bit 4096 ("cosmic ray") not only on real
# cosmic rays but on the CORES of bright, smooth sources (round, elongation ~1-3, areas of
# 50-650 px on galaxy centres and star cores). A flagged pixel gets zero weight, so where no other exposure covers it the mosaic has a
# hole (set to 0) at the centre of the source. Real cosmic rays are small or thin tracks. A connected
# flagged region is therefore un-flagged (in the working copies only; raw files are never touched) when
# it is big (>= min_area_px), round (second-moment axis ratio <= max_elongation) and bright (peak
# >= min_peak_sigma sky sigmas above the sky). Saturated / bad / hot pixels keep their own flags.
CORE_PROTECTION_DEFAULTS = {
    'enabled': True,
    'bit': 4096,
    'min_area_px': 30,
    'max_elongation': 3.0,
    'min_peak_sigma': 10.0,
    # faint galaxy cores: any round region this big is cleared whatever its peak (0 = off)
    'faint_min_area_px': 10,
    'faint_max_elongation': 2.0,
    # Per-filter switch for the faint-core rule above, e.g. {F140W: true, F606W: false}. A filter that is not
    # listed uses the automatic setting: ON for IR filters (config.is_ir_filter), OFF for UV/optical ones. The
    # rule was written for lone WFC3/IR exposures; it made no measurable difference on F606W and has not
    # been tested on F200LP.
    'faint_core_by_filter': {},
}

# Pairwise output-frame rejection (pipeline_qc.pairwise_reject_output_frame).
#
# Parameters tuned on real two-exposure F814W and F200LP data. Metric 1: exposure-specific compact outliers left in the final
# mosaic (unflagged cosmic rays/hot pixels). Metric 2: aperture flux of sources confirmed
# real in an independent filter's mosaic.
#   F814W:  existing settings (plain std, k=4)        175 -> 158 outliers, flux exact
#           robust sigma, k=4..8, no extra protection  -> 50-71 outliers but real sources
#                                                         lost up to 26-41% flux (arcs/
#                                                         blends fail the source-shape cuts
#                                                         that choose the protected list)
#           robust sigma, k=5 + both-bright protection -> 64 outliers, real flux within 0.2%
#   F200LP: 245 -> 95 outliers, sky noise unchanged (0.0164 -> 0.0165); the one source
#           'losing' 27% had a surviving cosmic ray on it in the old mosaic (347 vs 253/276
#           in the two single exposures) -- the fix working.
# robust_sigma: sigma = 1.4826 x MAD of the a-b difference, not a plain standard deviation
#   (inflated by the very outliers being sought).
# protect_min_nsigma: a pixel more than this many (robust) sigma above sky in BOTH single
#   exposures is real signal (a cosmic ray cannot be in both) and is never flagged,
#   whatever its shape -- the shape-agnostic protection that stops arcs/blends being clipped.
PAIRWISE_CR_DEFAULTS = {
    'threshold_k':         5.0,
    'dilation_px':         1,
    'robust_sigma':        True,
    'protect_min_nsigma':  5.0,
    # True: this filter's entry in PAIRWISE_CR_BAND_DEFAULTS (below) applies on top of these values. That table is
    # empty, so every filter uses the values above. Set False in a target's yaml to ignore any per-filter entry.
    'band_defaults':       True,
}

# Per-filter overrides of PAIRWISE_CR_DEFAULTS (target_config.n2_cr_params). EMPTY on purpose: every filter,
# F606W included, uses PAIRWISE_CR_DEFAULTS above. (Until 2026-12-03 F606W was forced to k=4, plain sigma, no
# protection; those targets were re-run with the generic values.) Add {'FILTER': {...}} here only for a deliberate,
# documented per-filter rule.
PAIRWISE_CR_BAND_DEFAULTS = {}


def pixel_scale(band):
    """Drizzled output pixel scale (arcsec/pix) for a band, from the drizzle defaults."""
    return IR_DRIZZLE_DEFAULTS['pixel_size'] if is_ir_filter(band) else UV_DRIZZLE_DEFAULTS['pixel_size']


# ── Apply the settings file's `overrides:` on top of the defaults above ───────
# Dict-valued defaults are updated IN PLACE (modules that did `from config import X` see it);
# scalars are rebound here, before any other module imports them.
_DICT_OVERRIDES = {'ir_drizzle': IR_DRIZZLE_DEFAULTS, 'uv_drizzle': UV_DRIZZLE_DEFAULTS,
                   'lacosmic': LACOSMIC_DEFAULTS, 'n1_cosmic_rays': N1_COSMIC_RAY_DEFAULTS, 'source_protection': SOURCE_PROTECTION_DEFAULTS,
                   'pairwise_cr': PAIRWISE_CR_DEFAULTS, 'default_stamp_clims': DEFAULT_STAMP_CLIMS,
                   'core_protection': CORE_PROTECTION_DEFAULTS}
_SET_OVERRIDES = {'expflag_allowed': 'EXPFLAG_ALLOWED', 'fgslock_reject': 'FGSLOCK_REJECT',
                  'ir_filters': 'IR_FILTERS'}
_SCALAR_OVERRIDES = {'shiftfile_qc_raise': 'SHIFTFILE_QC_RAISE', 'offset_num_dup': 'OFFSET_NUM_DUP', 'delete_excluded_raw': 'DELETE_EXCLUDED_RAW',
                     'data_quality_check': 'DATA_QUALITY_CHECK', 'streak_nsigma': 'STREAK_NSIGMA',
                     'streak_f5_absolute': 'STREAK_F5_ABSOLUTE', 'streak_f5_ratio': 'STREAK_F5_RATIO',
                     'streak_min_siblings': 'STREAK_MIN_SIBLINGS',
                     'streak_f5_absolute_alone': 'STREAK_F5_ABSOLUTE_ALONE'}


def _apply_overrides():
    ov = SETTINGS.get('overrides') or {}
    if SETTINGS.get('cutout_size_arcsec') is not None:
        globals()['DEFAULT_CUTOUT_SIZE_ARCSEC'] = float(SETTINGS['cutout_size_arcsec'])
    applied, unknown = [], []
    for key, val in ov.items():
        if key in _DICT_OVERRIDES:
            _DICT_OVERRIDES[key].update(val or {})
        elif key in _SET_OVERRIDES:
            globals()[_SET_OVERRIDES[key]] = set(val or [])
        elif key in _SCALAR_OVERRIDES:
            globals()[_SCALAR_OVERRIDES[key]] = val
        else:
            unknown.append(key)
            continue
        applied.append(key)
    if unknown:
        print(f"  [SETTINGS] WARNING: unrecognised key(s) under 'overrides' (ignored): {unknown}")
    return applied


OVERRIDES_APPLIED = _apply_overrides()
