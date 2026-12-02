"""
camera_detect.py — confirm which HST camera made a set of raw exposures, from their headers.

The camera must not be guessed from the filter name (F814W, for instance, is on both ACS/WFC
and WFC3/UVIS, F606W likewise), nor trusted blindly from the registry in config.ALL_PROPOSALS.
The raw FLT/FLC primary header states it: INSTRUME ('ACS' / 'WFC3') and DETECTOR
('WFC' / 'HRC' / 'SBC' for ACS; 'UVIS' / 'IR' for WFC3). Only headers are read, never data.

camera_of_files() returns the camera of a group of exposures; the registry value in
config.py is only the expected value / fallback when no header can be read.
"""

from collections import Counter
from functools import lru_cache
from pathlib import Path

from astropy.io import fits


@lru_cache(maxsize=4096)
def _read(path):
    try:
        h = fits.getheader(path, 0)
    except Exception:                                                  # noqa: BLE001
        return None
    inst = str(h.get('INSTRUME', '')).strip().upper()
    det = str(h.get('DETECTOR', '')).strip().upper()
    filt = str(h.get('FILTER', h.get('FILTER1', ''))).strip().upper()
    return (inst, det, filt) if inst else None


def exposure_instrument(path):
    """{'instrument','detector','filter'} from one raw exposure's primary header, or None."""
    r = _read(str(path))
    return None if r is None else {'instrument': r[0], 'detector': r[1], 'filter': r[2]}


def camera_of_files(files):
    """-> (camera, detail). `camera` is the INSTRUME shared by the exposures ('ACS', 'WFC3', ...),
    or None if no header could be read. `detail` is a human-readable description, including
    a warning if the exposures disagree (the majority is returned)."""
    found = [exposure_instrument(f) for f in files]
    found = [f for f in found if f]
    if not found:
        return None, 'no readable raw header'
    count = Counter((f['instrument'], f['detector']) for f in found)
    (inst, det), n = count.most_common(1)[0]
    detail = f'{inst}/{det} ({n}/{len(found)} exposure(s))'
    if len(count) > 1:
        detail += ' -- MIXED instruments/detectors in this group: ' + ', '.join(
            f'{i}/{d} x{c}' for (i, d), c in count.items())
    return inst, detail


def confirm_camera(files, expected, label=''):
    """(camera_to_use, message_or_None). Uses the header's camera; if it differs from the
    `expected` (registry, may be None) camera, the header wins and a message says so. If no
    header can be read AND there is no registry value, raises -- the camera is never guessed
    from the filter name."""
    cam, detail = camera_of_files(files)
    if cam is None:
        if not expected:
            raise RuntimeError(f"{label}cannot determine the camera: no readable raw header ({detail}) and the "
                               "proposal/filter is not in config.ALL_PROPOSALS")
        return expected, (f'{label}camera could not be confirmed from headers ({detail}); '
                          f'using the registry value {expected!r}')
    if expected and cam != expected:
        return cam, (f'{label}registry says camera {expected!r} but the raw headers say {detail}; '
                     f'using {cam!r} -- update config.ALL_PROPOSALS')
    return cam, None


def ir_mismatch(files, is_ir_filter, label=''):
    """Message if the headers' detector contradicts config.IR_FILTERS (an IR-detector exposure of a
    filter not listed as IR would be processed with the wrong recipe, or the reverse); else None."""
    dets = {f['detector'] for f in (exposure_instrument(x) for x in files) if f}
    if not dets:
        return None
    on_ir = dets == {'IR'}
    on_other = 'IR' not in dets
    if is_ir_filter and not on_ir:
        return f'{label}listed in config.IR_FILTERS but the raw headers say detector(s) {sorted(dets)}'
    if not is_ir_filter and not on_other:
        return f'{label}not in config.IR_FILTERS but the raw headers say detector(s) {sorted(dets)} -- add it to IR_FILTERS'
    return None
