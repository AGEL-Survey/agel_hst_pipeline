# Command-line reference

Every script finds the settings file from `--settings PATH`, else `$AGEL_HST_SETTINGS`, else `./pipeline_settings.yaml`.
Run reductions from an **empty scratch directory**: TweakReg writes ancillary files into the current directory.

## `batch_runner.py` (recommended)

Per target: stage raw data (reuse `HST_DATA_CACHE`, else MAST), `hst_reduction.py` steps 2-4, then `hst_products.py` steps
1 and 3. Progress is written to the tracker after every target, so an interrupted run loses nothing.

| Flag | Default | Description |
|---|---|---|
| `--proposal` | required | Proposal ID; must be in `proposals:` of your settings |
| `--seed` | off | Add the proposal's CSV targets to the tracker as `pending` rows, then exit. Safe to repeat: existing rows are never touched. Rows ending in `B` are skipped |
| `--batch-size` | 10 | Number of `pending` targets to process this run |
| `--targets` | next pending | Comma-separated names: process exactly these rows (non-pending ones only with `--rerun`) |
| `--rerun` | off | With `--targets`: also redo rows that are `complete`, `failed` or `bad_data` |
| `--settings` | see above | Path to `pipeline_settings.yaml` |

```bash
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --seed
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --batch-size 10
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 16773 --targets AGEL105100-055628A,AGEL140839+253104A --rerun
```

A target that raises is marked `failed` with the exception in `notes`, and the batch continues. To retry, use
`--targets ... --rerun` or set the row back to `pending`. Genuinely bad data (lost exposure, wrong pointing) should be set
to `bad_data` with the reason in `notes`; such rows are left alone. Before re-running a target, delete its previous
outputs (its `HST/{filter}/` products, the README and its stamps) so only the new results remain. Never delete the raw
exposures.

## `hst_reduction.py`

| Flag | Default | Description |
|---|---|---|
| `--steps` | `1234` | Steps to run, e.g. `234` to skip the download (see {doc}`workflow`) |
| `--target` | whole CSV | Run only this AGEL target |
| `--interactive`, `-i` | off | Review the AstroDrizzle / TweakReg parameters before step 2 (pixel scale, pixfrac, TweakReg threshold, convolution width, search radius, ylimit, `driz_cr_scale`, `driz_cr_grow`) and confirm each target: `[Y]es / [n]o (skip) / [a]ll / [q]uit`. Overrides apply to that run only |
| `--settings` | see above | Settings file |

```bash
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --steps 234 --target AGEL110725+245943A
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --steps 2 --interactive
```

Step 1 always asks you to confirm the download directory with a blocking prompt, so it hangs with stdin closed (cron, CI):
run it interactively or skip it (`--steps 234`). Step 2 on a filter with exactly two UV / optical exposures takes noticeably
longer (it prints `[Defect 5b]` / `[Defect 5d]` progress lines); that is expected.

## `hst_products.py`

| Flag | Default | Description |
|---|---|---|
| `--steps` | `123` | 1 cutouts, 2 offset fit, 3 postage stamps |
| `--target` | whole CSV | Run only this target |
| `--ra`, `--dec` | none | Position in decimal degrees; required for a target not in any CSV |
| `--z-src`, `--z-def` | none | Redshifts (stored as `-1` if omitted) |
| `--proposal-id` | `active_proposal_id` | Use this proposal (and its `{pid}_targets.csv`); also selects that proposal's filters and camera |
| `--preview` | off | Show a cutout-size contact sheet (needs a display) and ask before continuing |
| `--settings` | see above | Settings file |

```bash
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A --steps 3
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL999999+000000A --ra 12.345 --dec -45.678 --z-src 1.83 --z-def 0.45
```

## `hst_gui.py`

`python hst_gui.py [--settings FILE] [--parent-catalogue CSV]`. Unless both flags are given it opens a start-up window where you choose the settings file, parent catalogue and all data paths. See {doc}`gui`.

## Utilities

| Script | Flags | Purpose |
|---|---|---|
| `selftest.py` | none | Fast synthetic checks with known answers (injected offsets, bad-exposure screening, naming, stamp cleanup, settings merge). Run after changing alignment or config code |
| `preflight_report.py` | `--main-dir` and `--targets-csv` (required); `--proposal` (16773); `--ir-filter` (F140W); `--uv-filter` (F200LP) | Reports the astrometric reference verdict for every target of a proposal without reducing anything; useful to find `AMBIGUOUS` targets |
| `acceptance_test.py` | `--main-dir` and `--target` (required); `--proposal` (16773); `--camera` (unused) | Validates one already-drizzled target: matched-source and cross-correlation filter residuals, cosmic-ray-like detections, pixel noise, flux-floor check |

## Typical full run for a new proposal

1. In `pipeline_settings.yaml` add the proposal's `{proposal_id, filter, camera}` entries and set `active_proposal_id`;
   put `{proposal_id}_targets.csv` in `main_dir`.
2. `batch_runner.py --proposal PID --seed`, then `batch_runner.py --proposal PID --batch-size 20` until it reports no pending targets.
3. Inspect the mosaics and stamps for a sample of targets (alignment, cosmic-ray residue, white spots); tune per target in
   `pipeline_config.yaml` or the stamp config and re-run those targets.
