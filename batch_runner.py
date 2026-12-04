"""
batch_runner.py — process the next N pending targets for one proposal, end to end.

For each target: stage raw data (reuse HST_data cache if present, else fall back to
a real MAST download), run hst_reduction steps 2-4 (drizzle/reproject/green), then
hst_products steps 1+3 (cutouts + postage stamps; offset-fitting/step 2 skipped by
design for this batch run). Progress is tracked in batch_processing_tracker.csv,
updated after every target so partial progress is always visible.

main() only ever picks up tracker rows already marked 'pending' -- it does not
create them. Run --seed first (once per proposal, and again any time targets
are added to an in-progress proposal's CSV, e.g. an ongoing GAP program) to add
any catalogue_objname entries missing from the tracker as new 'pending' rows.

Usage:
    python batch_runner.py --proposal 17307 --seed          # add new targets as 'pending'
    python batch_runner.py --proposal 17307 --batch-size 10 # process the next 10 pending
"""

import argparse
import shutil
import traceback
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

import config

import agel_compliance
from agel_targets import read_stamp_config
import layout
import hst_reduction
import hst_products
import target_log as tlog
from config import (
    BATCH_TRACKER_CSV,
    DEFAULT_STAMP_CLIMS,
    HST_DATA_CACHE,
    MAIN_DIR,
    POSTAGE_STAMP_CONFIG_CSV,
    PROPOSAL_CSVS,          # noqa: F401 -- re-exported; rerun_tolerance_fix.py imports it from here
    known_proposals,
    proposal_camera,
    proposal_filters,
    raw_glob,
)

TRACKER_PATH = BATCH_TRACKER_CSV      # config.py: where the tracker lives (see its note on MAIN_DIR)

# Derived from config.ALL_PROPOSALS -- add a new proposal there, not here.
PROPOSAL_META = {pid: {'filters': proposal_filters(pid), 'camera': proposal_camera(pid)}
                 for pid in known_proposals()}


def _now():
    return datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')


def _band_glob(band):
    return raw_glob(band)


def stage_raw_data(objname, catalogue_objname, proposal_id, band):
    """Make a proposal's raw exposures of one band exist exactly once, in HST/{band}/{pid}_{band}/
    (directly inside, no raw_data/ level). In order:
      1. raw files left in the older flat layout HST/{pid}_{band}/raw_data/ are MOVED into it
         (duplicates of files already there are deleted after a byte-for-byte check);
      2. any files still missing are copied from HST_DATA_CACHE (nested or older layout);
      3. if there are still none, they are downloaded from MAST.
    Returns 'existing', 'cached' or 'downloaded'."""
    target_dir = MAIN_DIR / objname
    dest_dir = layout.raw_pid_dir(target_dir, proposal_id, band)
    sec = f'{proposal_id} {band} — raw data staging'

    have = {f.name for f in layout.raw_files_of(target_dir, proposal_id, band)}

    cached_files = layout.raw_files_of(HST_DATA_CACHE / objname, proposal_id, band)
    missing = [f for f in cached_files if f.name not in have]
    src_dir = cached_files[0].parent if cached_files else HST_DATA_CACHE / objname / 'HST' / band / f'{proposal_id}_{band}'
    if missing:
        dest_dir.mkdir(parents=True, exist_ok=True)
        for f in missing:
            shutil.copy(str(f), str(dest_dir))
        tlog.set_item(objname, sec, 'Source', f'HST_DATA_CACHE copy from {src_dir}')
        tlog.add_files(objname, sec, 'Raw exposures staged', missing)
        return 'cached'
    if have:
        tlog.set_item(objname, sec, 'Source', 'already in the target directory (nothing to copy)')
        return 'existing'

    tlog.set_item(objname, sec, 'Source', f'MAST download (no cached files in {src_dir})')
    hst_reduction.download(objname, catalogue_objname, band, proposal_id)
    return 'downloaded'


def ensure_postage_stamp_config_row(objname):
    """Every target should have a postage_stamp_config.csv row so its thumb_size/clims
    are individually tunable later, even though hst_products.run_step3 already falls
    back to config.DEFAULT_STAMP_CLIMS for targets missing from the CSV.
    No-op if the target already has a row."""
    ps_cfg = read_stamp_config()
    if objname in set(ps_cfg['objname']):
        return False

    new_row = {col: '' for col in ps_cfg.columns}
    new_row.update({
        'objname': objname,
        'thumb_size_arcsec': 20,
        'skip': False,
    })
    # explicit colour limits, so the row is fully specified
    new_row.update(DEFAULT_STAMP_CLIMS)
    ps_cfg = pd.concat([ps_cfg, pd.DataFrame([new_row])], ignore_index=True)
    Path(POSTAGE_STAMP_CONFIG_CSV).parent.mkdir(parents=True, exist_ok=True)
    ps_cfg.to_csv(POSTAGE_STAMP_CONFIG_CSV, index=False)
    return True


class NoGoodData(RuntimeError):
    """Every exposure of every filter of the target is excluded: nothing reduced is left."""


def process_target(row):
    objname = row['objname']
    catalogue_objname = row['catalogue_objname']
    proposal_id = row['proposal_id']
    filters = row['filters'].split(',')
    camera = row['camera']

    notes = []

    # Per-target README: create or read+summarise before touching anything.
    tlog.begin(objname, MAIN_DIR, entry_point='batch_runner.py',
               proposal_id=proposal_id, filters=filters, camera=camera,
               catalogue_objname=catalogue_objname, batch_number=row.get('batch_number', ''))

    # 1. Stage raw data per band (cache-first, MAST fallback)
    for band in filters:
        source = stage_raw_data(objname, catalogue_objname, proposal_id, band)
        notes.append(f'{band}:{source}')

    # 2. Drizzle (reduction step 2) — every filter of this proposal is drizzled together
    # with the same filter's exposures from ALL other proposals already staged for this
    # target (hst_reduction.combine_filter). Only element [0] (objname) of the tuple is
    # actually used internally by run_step2.
    target_tuple = (objname, catalogue_objname, None, None, None, None)
    hst_reduction.run_step2([target_tuple], filters, proposal_id, camera, interactive=False)

    # A filter whose exposures are ALL excluded had its reduced products removed in step 2: also drop the
    # colour stamps / RGB intermediates that still show it, and stop if nothing reduced is left.
    dropped = hst_reduction.pop_dropped_bands(objname)
    if dropped:
        gone = hst_products.remove_stamps_with_filters(objname, dropped)
        notes.append('no_good_exposures:' + '+'.join(dropped))
        tlog.add_line(objname, 'Exposure exclusion',
                      f'no usable exposure left in {", ".join(dropped)}: reduced products removed; '
                      f'stamps / RGB intermediates removed: {gone or "none"}')
        if not layout.discover_products(MAIN_DIR / objname):
            hst_products.remove_stamps_with_filters(objname, filters)
            msg = f'no good exposures left in any filter ({", ".join(dropped)}); reduced data removed, raw kept'
            tlog.add_line(objname, 'Exposure exclusion', msg)
            raise NoGoodData(msg)

    # 3. Reproject + 4. Green image (scoped to this target only)
    hst_reduction.run_step3(target_filter=objname)
    hst_reduction.run_step4(target_filter=objname)

    # 5. Cutouts (products step 1) — needs the full original CSV row as a dict
    hst_products.run_step1([row['_csv_row']], proposal_id, filters, camera)

    # 6. Postage stamp (products step 3), offset-fitting (step 2) skipped by design
    hst_products.run_step3(target_filter=objname)

    # Register in postage_stamp_config.csv (default thumb_size/clims) if not already
    # present, so it shows up for later per-target tuning.
    if ensure_postage_stamp_config_row(objname):
        notes.append('added_to_ps_config')
        tlog.add_line(objname, 'Postage stamp (step 3)',
                      'added default row to postage_stamp_config.csv (thumb_size=20, config.DEFAULT_STAMP_CLIMS)')

    # 7. Check every product against the AGEL data guidelines and record it in the README
    agel_compliance.log_to_readme(objname, MAIN_DIR / objname)

    return ','.join(notes)


def seed_tracker(proposal_id):
    """Add any targets from PROPOSAL_CSVS[proposal_id] missing from the tracker
    as new 'pending' rows. Idempotent — safe to run again after the catalogue
    CSV gains targets (e.g. an ongoing GAP program like 17307), since it only
    adds rows for (proposal_id, objname) pairs not already present; it never
    touches an existing row's status. 'B' entries are skipped, same convention
    as hst_reduction.run_step1/run_step2 (they're never independently
    processed — see README's 'Required input files' note on B entries).

    Returns the number of rows added.
    """
    tracker = pd.read_csv(TRACKER_PATH, dtype=str).fillna('') if TRACKER_PATH.exists() \
        else pd.DataFrame(columns=['proposal_id', 'objname', 'catalogue_objname', 'filters',
                                    'camera', 'batch_number', 'status', 'raw_data_source',
                                    'started_at', 'completed_at', 'notes'])
    existing = set(zip(tracker['proposal_id'], tracker['objname'])) if len(tracker) else set()

    meta = PROPOSAL_META[proposal_id]
    csv_df = pd.read_csv(PROPOSAL_CSVS[proposal_id])

    new_rows = []
    for _, r in csv_df.iterrows():
        objname = r['objname']
        if objname.endswith('B'):
            continue
        if (proposal_id, objname) in existing:
            continue
        existing.add((proposal_id, objname))      # a CSV can list one target twice (two MAST names): first row wins
        new_rows.append({
            'proposal_id': proposal_id, 'objname': objname,
            'catalogue_objname': r['catalogue_objname'],
            'filters': ','.join(meta['filters']), 'camera': meta['camera'],
            'batch_number': '', 'status': 'pending', 'raw_data_source': '',
            'started_at': '', 'completed_at': '', 'notes': '',
        })

    if new_rows:
        tracker = pd.concat([tracker, pd.DataFrame(new_rows)], ignore_index=True)
        tracker.to_csv(TRACKER_PATH, index=False)
    return len(new_rows)


def main():
    parser = argparse.ArgumentParser(description='Process next N pending targets for one proposal')
    parser.add_argument('--version', action='version', version=f'agel_hst_pipeline {config.__version__}')
    parser.add_argument('--proposal', required=True, choices=list(PROPOSAL_META) or None)
    parser.add_argument('--batch-size', type=int, default=10)
    parser.add_argument('--settings', default=None, help='path to pipeline_settings.yaml (see config.py for the '
                                                         'other ways it is found)')
    parser.add_argument('--parent-catalogue', required=config.PARENT_CATALOGUE_CSV is None, metavar='CSV',
                        help='REQUIRED: parent catalogue CSV with target coordinates (objname, RAJ2000, DECJ2000) '
                             'and redshifts')
    parser.add_argument('--targets', default=None,
                        help='comma-separated AGEL names: process exactly these tracker rows (of --proposal) instead '
                             'of the next --batch-size pending ones. Rows that are not pending are skipped unless '
                             '--rerun is given.')
    parser.add_argument('--rerun', action='store_true',
                        help='with --targets: also re-process rows already complete/failed/bad_data')
    parser.add_argument('--seed', action='store_true',
                         help="Add new targets from the proposal's CSV to the tracker as "
                              "'pending' rows, then exit without processing anything.")
    args = parser.parse_args()
    config.require_settings()

    if args.seed:
        n = seed_tracker(args.proposal)
        print(f"Added {n} new pending row(s) for proposal {args.proposal}."
              if n else f"No new targets for proposal {args.proposal} — tracker already up to date.")
        return

    tracker = pd.read_csv(TRACKER_PATH, dtype=str).fillna('')

    existing_batches = tracker.loc[tracker['batch_number'] != '', 'batch_number']
    # astype(float) first: tolerates "8" and "8.0" alike, in case the tracker was ever
    # re-saved without dtype=str (pandas then infers batch_number as float64).
    batch_number = (int(existing_batches.astype(float).max()) + 1) if len(existing_batches) else 1

    if args.targets:
        wanted = [t.strip() for t in args.targets.split(',') if t.strip()]
        rows = tracker[(tracker['proposal_id'] == args.proposal) & (tracker['objname'].isin(wanted))]
        absent = [t for t in wanted if t not in set(rows['objname'])]
        if absent:
            print(f"  not in the tracker for proposal {args.proposal} (run --seed first?): {absent}")
        if not args.rerun:
            skipped = rows.loc[rows['status'] != 'pending', 'objname'].tolist()
            if skipped:
                print(f"  skipping non-pending rows (use --rerun to redo them): {skipped}")
            rows = rows[rows['status'] == 'pending']
        pending_idx = rows.index
    else:
        pending_mask = (tracker['proposal_id'] == args.proposal) & (tracker['status'] == 'pending')
        pending_idx = tracker[pending_mask].index[:args.batch_size]

    if len(pending_idx) == 0:
        print(f"No pending targets left for proposal {args.proposal}.")
        return

    print(f"=== Batch {batch_number}: {len(pending_idx)} target(s) from proposal {args.proposal} ===")

    csv_df = pd.read_csv(PROPOSAL_CSVS[args.proposal])
    csv_by_name = {r['objname']: r for _, r in csv_df.iterrows()}

    for idx in pending_idx:
        objname = tracker.loc[idx, 'objname']
        print(f"\n--- {objname} ({args.proposal}) ---")

        tracker.loc[idx, 'batch_number'] = str(batch_number)
        tracker.loc[idx, 'status'] = 'in_progress'
        tracker.loc[idx, 'started_at'] = _now()
        tracker.to_csv(TRACKER_PATH, index=False)
        row = tracker.loc[idx].to_dict()     # after the update, so row['batch_number'] is current

        row['_csv_row'] = csv_by_name[objname].to_dict()

        try:
            notes = process_target(row)
            tracker.loc[idx, 'status'] = 'complete'
            tracker.loc[idx, 'raw_data_source'] = notes
            tracker.loc[idx, 'notes'] = ''
            tlog.finish(objname, 'complete')
            print(f"  {objname}: complete ({notes})")
        except NoGoodData as exc:
            tlog.finish(objname, 'bad_data', exc)
            tracker.loc[idx, 'status'] = 'bad_data'
            tracker.loc[idx, 'notes'] = f'NoGoodData: {exc}'
            print(f"  {objname}: BAD_DATA — {exc}")
        except Exception as exc:
            tlog.finish(objname, 'failed', exc)
            tracker.loc[idx, 'status'] = 'failed'
            tracker.loc[idx, 'notes'] = f'{type(exc).__name__}: {exc}'
            print(f"  {objname}: FAILED — {type(exc).__name__}: {exc}")
            traceback.print_exc()
        finally:
            tracker.loc[idx, 'completed_at'] = _now()
            tracker.to_csv(TRACKER_PATH, index=False)

    print(f"\n=== Batch {batch_number} complete ===")
    summary = tracker[tracker['batch_number'] == str(batch_number)]['status'].value_counts()
    print(summary.to_string())


if __name__ == '__main__':
    main()
