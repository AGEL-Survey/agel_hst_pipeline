"""
agel_compliance.py — check a target's pipeline products against the AGEL data guidelines and
record the verdict in the target's README.

The rules themselves live in the separate `agel-data-compliance` package (the same code the AGEL
TOM uses; it also has an `agel-check` command you can run on any files by hand). It is a pure
name checker: nothing is read from a TOM or database. If the package is not installed the check
is skipped with a note, never an error:

    pip install agel-data-compliance        # or: pip install -e /path/to/AGEL_data_compliance

Only the products the pipeline makes are checked (file names, plus the consistency of those names
with the HST/{filter}/{pid}_{filter}/ directory layout):

  *.fits (mosaics, scaled/green images, cutouts)   -> category 'agel_imaging'
  *.h5   (lenstronomy cutouts)                      -> category 'agel_model'
  *.png  (postage stamps / RGB images)              -> category 'agel_figure_table'

Not checked, by design: the raw-exposure directories HST/{filter}/{pid}_{filter}/ (Level 0
archive files keep their MAST names; older layouts: HST/{pid}_{filter}/raw_data/), temp/,
and non-product files. The directory pattern is not machine-checked; see layout.py for how
multi-proposal Level 2 products relate to it.
"""

from pathlib import Path

import layout
import target_log as tlog

try:
    import agel_data_compliance as adc
except ImportError:                                                # noqa: E722 -- optional dependency
    adc = None

INSTALL_HINT = 'pip install agel-data-compliance   (or: pip install -e /path/to/AGEL_data_compliance)'

_CATEGORY_BY_EXT = {'.fits': 'agel_imaging', '.h5': 'agel_model', '.hdf5': 'agel_model',
                    '.png': 'agel_figure_table'}


def product_files(target_dir):
    """Pipeline product files of a target to check (see module docstring)."""
    hst = Path(target_dir) / 'HST'
    if not hst.is_dir() or adc is None:
        return []
    # the package skips dot-files and raw_data/ temp/ directories; nested raw dirs are skipped here
    return [p for p in adc.iter_product_files([hst], skip_dir_if=layout.is_nested_raw_dir)
            if p.suffix.lower() in _CATEGORY_BY_EXT]


def check_target(target, target_dir):
    """-> dict(status, n_checked, n_pass, issues=[(file, severity, code, message)]) or
    None if the agel-data-compliance package is not installed."""
    if adc is None:
        return None
    files = product_files(target_dir)
    issues, n_pass = [], 0
    for p in files:
        cat = _CATEGORY_BY_EXT[p.suffix.lower()]
        # The AGEL name in the file name must match this target (figure names are looser).
        res = adc.check_filename(p.name, cat, target_name=target if cat != 'agel_figure_table' else None)
        if not res.problems:
            n_pass += 1
        for i in res.problems:
            issues.append((p.relative_to(Path(target_dir) / 'HST').as_posix(), i.severity, i.code, i.message))
    # directory-layout consistency (HST/{filter}/ vs the names in it); added in agel-data-compliance 0.2
    if hasattr(adc, 'check_hst_tree'):
        for rel, i in adc.check_hst_tree(target_dir):
            issues.append((rel, i.severity, i.code, i.message))
    status = ('fail' if any(i[1] == adc.BLOCK for i in issues)
              else 'warn' if issues else 'pass')
    return {'status': status, 'n_checked': len(files), 'n_pass': n_pass, 'issues': issues}


def log_to_readme(target, target_dir):
    """Run the check, print a one-line summary, and record it in the target README."""
    sec = 'AGEL data-compliance check'
    try:
        res = check_target(target, target_dir)
    except Exception as exc:                                       # noqa: BLE001
        print(f"  [compliance] {target}: check could not run: {type(exc).__name__}: {exc}")
        tlog.add_line(target, sec, f'check could not run: {type(exc).__name__}: {exc}')
        return None
    if res is None:
        tlog.add_line(target, sec, f'skipped -- the agel-data-compliance package is not installed ({INSTALL_HINT})')
        print(f"  [compliance] {target}: skipped (agel-data-compliance not installed: {INSTALL_HINT})")
        return None
    print(f"  [compliance] {target}: {res['status'].upper()} -- {res['n_pass']}/{res['n_checked']} "
          f"product files clean against the AGEL data guidelines")
    tlog.set_items(target, sec, rules_source=f'agel-data-compliance {adc.__version__} (AGEL Data Guidelines snapshot {adc.RULES_SNAPSHOT})',
                   result=res['status'].upper(),
                   product_files_checked=res['n_checked'], product_files_clean=res['n_pass'],
                   not_checked='raw-exposure directories {pid}_{filter}/ (Level 0 archive file names), temp/, non-product files')
    for f, sev, code, msg in res['issues']:
        tlog.add_line(target, sec, f'**{sev.upper()}** `{f}` — {code}: {msg}')
        if sev == 'block':
            tlog.warn(target, f'compliance BLOCK: {f}: {code}')
    return res
