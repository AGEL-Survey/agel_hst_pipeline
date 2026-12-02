"""
agel_targets.py — target coordinates from the AGEL parent catalogue.

The RA/Dec in the per-proposal HST CSVs are the HST pointing (centre of the field
of view), which is NOT the lens position for observations where the target was
deliberately placed in a corner of the detector (chip degradation). Cutouts and
postage stamps must be centred on the lens, so they use the parent catalogue's
RAJ2000/DECJ2000 (the exported Airtable "Parent Catalog"), falling back to the
HST CSV row with a printed warning only when a target is missing from it.
"""

from pathlib import Path

import pandas as pd

import config

_CACHE = {}


def load_parent_catalogue():
    """Parent catalogue DataFrame (cached per path); empty if the file is missing."""
    path = config.PARENT_CATALOGUE_CSV
    key = str(path)
    if key not in _CACHE:
        if path is not None and Path(path).exists():
            _CACHE[key] = pd.read_csv(path, low_memory=False)
        else:
            print(f"  [WARN] parent catalogue not found at {path} -- target coordinates fall back "
                  "to the HST proposal CSVs (these may be field-of-view centres, not the lens)")
            _CACHE[key] = pd.DataFrame()
    return _CACHE[key]


def catalogue_row(objname):
    """First parent-catalogue row for `objname` (the catalogue has a few duplicates), or None."""
    df = load_parent_catalogue()
    if df.empty or 'objname' not in df.columns:
        return None
    m = df[df['objname'] == objname]
    return m.iloc[0] if len(m) else None


def target_coords(objname, fallback_row=None):
    """(ra_deg, dec_deg, source) for a target. `source` is 'parent catalogue' or
    'HST proposal CSV (fallback)'; (None, None, 'none') if neither has coordinates."""
    try:
        import target_config
        pinned = target_config.user_coords(objname)      # coordinates pinned in pipeline_config.yaml
    except Exception:                                    # noqa: BLE001
        pinned = None
    if pinned is not None:
        return pinned
    row = catalogue_row(objname)
    if row is not None:
        try:
            ra, dec = float(row['RAJ2000']), float(row['DECJ2000'])
            if pd.notna(ra) and pd.notna(dec):
                return ra, dec, 'parent catalogue'
        except (KeyError, TypeError, ValueError):
            pass
    if fallback_row is not None:
        try:
            ra, dec = float(fallback_row['RAJ2000']), float(fallback_row['DECJ2000'])
            if pd.notna(ra) and pd.notna(dec):
                print(f"  [WARN] {objname}: not in the parent catalogue -- using the HST CSV "
                      "coordinates (may be the field-of-view centre, not the lens)")
                return ra, dec, 'HST proposal CSV (fallback)'
        except (KeyError, TypeError, ValueError):
            pass
    return None, None, 'none'


def float_or_none(v):
    """float(v), or None for None / '' / 'none' / 'nan' / 'null' / unparsable values."""
    try:
        if v is None:
            return None
        t = str(v).strip()
        if t == "" or t.lower() in {"none", "nan", "null"}:
            return None
        return float(t)
    except Exception:
        return None


def resolve_z(row, src_cols=None, def_cols=None):
    """(z_deflector, z_source) from a CSV row (dict or Series): the first non-null value of
    config.DEF_Z_COLUMNS / config.SRC_Z_COLUMNS respectively."""
    src_cols = config.SRC_Z_COLUMNS if src_cols is None else src_cols
    def_cols = config.DEF_Z_COLUMNS if def_cols is None else def_cols
    z_src = next((float_or_none(row[c]) for c in src_cols if c in row and float_or_none(row[c]) is not None), None)
    z_def = next((float_or_none(row[c]) for c in def_cols if c in row and float_or_none(row[c]) is not None), None)
    return z_def, z_src


def read_stamp_config():
    """postage_stamp_config.csv as a DataFrame (columns: objname, thumb_size_arcsec, skip
    + config.STAMP_CLIM_COLUMNS). A missing file is not an error: an empty frame with those
    columns is returned (the file is created when the first row is added)."""
    cols = ['objname', 'thumb_size_arcsec', 'skip'] + list(config.STAMP_CLIM_COLUMNS)
    path = config.POSTAGE_STAMP_CONFIG_CSV
    if path is not None and Path(path).exists():
        return pd.read_csv(path)
    return pd.DataFrame(columns=cols)
