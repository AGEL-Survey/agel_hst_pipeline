# Configuring the HST pipeline

What every setting does, where it lives, and which code defaults you can change (`config.py`, `target_config.py`).

## 1. The four places a setting can live

Later wins:

| Layer | File | Scope | Edit it for |
|---|---|---|---|
| 1. Code defaults | `config.py` (in the pipeline package) | everything | changing a default for good, for every user |
| 2. Run settings | `pipeline_settings.yaml` in the working data directory | whole dataset | paths, proposals, pixel scale, manual exposure lists, overriding any default for the dataset |
| 3. Per-target config | `{target}/HST/pipeline_config.yaml` | one target | a reduction parameter or a pinned position for one target |
| 4. Stamp config | `postage_stamp_config.csv` in the working data directory | one target's stamp | stamp size, colour / greyscale limits, skip flag |

Plus one state file you do not normally edit: `batch_processing_tracker.csv` (what has been run; see section 6).

The GUI (`hst_gui.py`) edits layers 3 and 4 for you, with a backup first (section 7).

## 2. `pipeline_settings.yaml` (run settings)

Found from `--settings PATH` on any script, else `$AGEL_HST_SETTINGS`, else `./pipeline_settings.yaml`. A copy with every key is `pipeline_settings.example.yaml`. Unknown keys print a warning and are ignored.

| Key | Meaning |
|---|---|
| `settings_version` | file format number (1) |
| (all `paths.*` except `main_dir`) | may start with `{data_directory}` or be relative: both mean "inside `main_dir`" |
| `paths.main_dir` | root folder of the per-target directories. Default: the folder the settings file is in |
| `paths.data_dir` | cutout HDF5/FITS output (default `main_dir`) |
| `paths.lens_proc_dir` | `psf_model_<band>.h5` files (default `main_dir/lens_processing`) |
| `paths.postage_stamp_dir` | where stamp PNGs are written (default `main_dir/postage_stamps`) |
| `paths.hst_data_cache` | folder with earlier-downloaded raw data, checked before MAST. Default `main_dir`: raw frames already fetched by a previous run into the per-target folders |
| `paths.postage_stamp_config_csv`, `paths.batch_tracker_csv` | override the default locations (created if missing) |
| `proposals` | REQUIRED. One `{proposal_id, filter, camera}` per filter. The camera is the expected one; the raw headers win. Within a proposal the first filter is the red/primary band |
| `active_proposal_id` | proposal `hst_reduction.py` / `hst_products.py` use when no `--proposal-id` is given |
| `pixel_scales` | drizzled output scale in arcsec/pixel: `{IR: 0.08, UV: 0.05}` |
| `cutout_size_arcsec` | default cutout size (25) |
| `rgb_channel_filters` | which filter fills red / green / blue of a 3-colour stamp (first one a target has wins). Default red `F140W`, green `F606W` then `F814W`, blue `F200LP` |
| `excluded_exposures` | `{objname, rootname, reason}` frames to leave out by hand |
| `accepted_exposures` | `{objname, rootname, reason}` frames the header screen would reject but you inspected and keep (each use is logged) |
| `tweak_param_overrides` | `{proposal_id, objname, params}` TweakReg overrides for the IR recipe, merged over the IR defaults; seeds each target's `processing.ir_tweak_overrides` |
| `overrides` | change any code default for the whole dataset (next section) |

### `overrides:` keys

Dictionary-valued (nested, omit what you keep): `ir_drizzle`, `uv_drizzle`, `lacosmic`, `n1_cosmic_rays`, `source_protection`, `pairwise_cr`, `core_protection`, `default_stamp_clims`.
List-valued: `expflag_allowed`, `fgslock_reject`, `ir_filters`.
Scalars: `shiftfile_qc_raise`, `offset_num_dup`, `delete_excluded_raw`, `data_quality_check`, `streak_nsigma`, `streak_f5_absolute`, `streak_f5_ratio`, `streak_min_siblings`, `streak_f5_absolute_alone`.

NOT overridable from the settings file (edit `config.py`): `PAIRWISE_CR_BAND_DEFAULTS`, `UV_BAND_DEFAULTS`, the helper lists (`IR_FILTERS` is, via `ir_filters`), `SRC_Z_COLUMNS` / `DEF_Z_COLUMNS`.

## 3. `{target}/HST/pipeline_config.yaml` (per-target)

Created on the first run from the catalogues plus the code defaults, then read on every later run. Edit a value to change it for that one target.

How an existing file is merged on each run:
* `processing`, `exposure_screen`, `products`: the file wins. The file also stores the defaults it was written against (`_code_defaults`). If a code default later changes, every value you did not edit moves to the new default; edited values stay. New parameters appear automatically. Leave `_code_defaults` alone.
* `target`: refreshed from the CSVs and the parent catalogue on EVERY run. A hand edit survives only where stated below.
* `target.postage_stamp` is a read-only mirror of the stamp CSV. Edits there are ignored and overwritten.

### 3.1 `target:` — pinning a position or redshift

```yaml
target:
  coordinates:
    ra_deg: 162.7500850
    dec_deg: -5.9417569
    source: user          # <- REQUIRED, otherwise the block is rewritten from the catalogue
  redshifts:
    z_source: 1.94
    z_deflector: null
    source: user          # same rule
```

Stamp and cutout centre, in priority order: pinned (`source: user`) > parent catalogue > proposal CSV (fallback, warns). Re-run the stamp step (`hst_products.py --steps 3`), or steps 1 and 3 if the cutout itself must move. The GUI's Target tab has Pin buttons that do this edit.

### 3.2 `processing:` — reduction parameters

**`ir_drizzle`** (WFC3/IR, `_flt`): `pixel_size` 0.08; `final_pixfrac` 1.0; `final_wht_type` EXP; TweakReg: `tweak_threshold` 5 (detection threshold), `tweak_conv_width` 2.5 (IR PSF width), `tweak_searchrad` 2.0 (arcsec), `tweak_ylimit` 0.3, `tweak_separation` 0.5 (px, drops near-duplicate detections), `tweak_use2dhist` false with `tweak_xoffset`/`tweak_yoffset` 0, `tolerance` 1.0 (px, match radius), `tweak_minobj` 15 (minimum matched pairs).

**`uv_drizzle`** (ACS and WFC3/UVIS, `_flc`):

| Key | Default | Meaning |
|---|---|---|
| `n2_lacosmic` | true | exactly 2 exposures: true = L.A.Cosmic + source protection + pairwise rejection (`_uv_drizzle_n2`); false = standard driz_cr + TweakReg |
| `pixel_size` | 0.05 | output arcsec/pixel |
| `final_pixfrac_initial` / `_final` | 0.8 / 1.0 | pixfrac of the CR-rejection pass / the final pass |
| `final_wht_type` | EXP | weight type |
| `driz_cr_scale` | `0.9 0.6` | driz_cr scale parameters (two numbers, as a string) |
| `driz_cr_grow` | 3 | driz_cr grow (px). Lower keeps bright-arc peaks from being zero-weighted but leaves more real CRs. |
| `tweak_threshold` `tweak_conv_width` `tweak_refconv_width` `tweak_searchrad` `tweak_ylimit` `tweak_separation` `tweak_minobj` | 20, 3.5, 2.5, 5.0, 0.6, 0.5, 15 | TweakReg (the standard path: 3 or more exposures, or 2 with `n2_lacosmic` false) |
| `tweak_use2dhist`, `tweak_xoffset`, `tweak_yoffset`, `tolerance` | false, 0, 0, 10.0 | direct matching around a (0,0) guess; `tolerance` in px |

**`ir_tweak_overrides`**: per-target TweakReg values merged over `ir_drizzle` (e.g. a sparse field needing `tweak_threshold: 3`).

**`uv_n2_cosmic_rays`** (only on the N=2 path):
* `lacosmic`: `sigclip` 4.0, `objlim` 3.0, `psffwhm` 1.9 (px; the F200LP PSF width, not astroscrappy's 2.5).
* `source_protection`: `match_radius_arcsec` 0.15 (repeat-detection cross-match), `protect_radius_px` 4 (disc un-flagged around confirmed sources), `detect_fwhm_px` 3.0, `detect_nsigma` 8.0.
* `pairwise` (flags what one exposure has and the other lacks): `threshold_k` 5.0 (sigma multiplier), `dilation_px` 1, `robust_sigma` true (MAD-based sigma instead of plain standard deviation), `protect_min_nsigma` 5.0 (a pixel this many sigma above sky in BOTH frames is real signal and never flagged; null = no protection), `band_defaults` true.
* **`pairwise.band_defaults`**: when true, the filter's entry in `config.PAIRWISE_CR_BAND_DEFAULTS` would be applied on top of the values above. That table is empty (since 2026-12-03 F606W no longer has its own September values), so every filter uses the generic values and this key changes nothing unless an entry is added to the table.

**`uv_n1_cosmic_rays`** (exactly one UV exposure; no second frame to compare): `enabled` true, `sigclip` 4.0, `objlim` 5.0, `fsmode` median, `sigfrac` 0.3, `passes` 2, `grow` 1, `track_nsigma` 5.0 / `track_min_area` 4 / `track_min_elong` 3.0 (keeps long thin tracks), `protect_with_reference` true with `ref_nsigma` 2.5 and `ref_grow_px` 2 (sources vouched for by another filter's mosaic of the same target).

**`uv_core_protection`**: the archive sets the DQ "cosmic ray" bit (`bit` 4096) on the cores of bright smooth sources, which would leave holes. A flagged region is cleared when big, round and bright: `min_area_px` 30, `max_elongation` 3.0, `min_peak_sigma` 10.0. The faint-core rule `faint_min_area_px` 10 / `faint_max_elongation` 2.0 clears round regions of any brightness. `faint_core_by_filter` is a per-filter switch (`{F140W: true, F606W: false}`); an unlisted filter is automatic: ON for IR filters, OFF for UV/optical. `enabled` turns the whole thing off. The GUI's Reduction parameters box edits `enabled`, `min_area_px`, `max_elongation`, `min_peak_sigma`, `faint_min_area_px` and `faint_max_elongation` per target (`faint_core_by_filter` stays a yaml-only edit).

**`shiftfile_qc_raise`** (true): an implausible IR TweakReg fit (rms over 1 px, rotation over 0.1 deg, scale off by over 1e-3) raises, so the batch marks the target failed. False = warn only.

### 3.3 `exposure_screen:` — which raw frames are used

Raw frames failing a rule are not drizzled, and the reason is logged. If every frame of a filter is excluded, that filter's reduced products are removed (raw kept) and a target with no filter left is marked `bad_data` by the batch runner. Whether the excluded files are then deleted from `{pid}_{filter}/` is set by `delete_excluded_raw` (section 3.4; default true).
* Header rules: `expflag_allowed` (default NORMAL, INDETERMINATE) and `fgslock_reject` (COARSE, GYROS, UNKNOWN); EXPTIME must be above 0.
* Pixel rule (`data_quality_check` true): f5 = fraction of unmasked pixels more than `streak_nsigma` (5.0) robust sigma above sky. A frame is dropped when f5 exceeds both `streak_f5_absolute` (0.04) and `streak_f5_ratio` (3.0) times its siblings' median; with fewer than `streak_min_siblings` (3) siblings, `streak_f5_absolute_alone` (0.10) alone decides.
* `excluded_exposures` / `accepted_exposures`: `{rootname: reason}` maps, seeded from the settings file, editable per target. An accepted frame still has to pass EXPTIME and the streak test.

### 3.4 `products:`

`cutout_size_arcsec` (25) and `offset_num_dup` (4, repetitions of the 0.6 arcsec fitting stage). The batch also honours `config.DELETE_EXCLUDED_RAW` (true: excluded frames are deleted from `{pid}_{filter}/` after a successful run; set via `overrides.delete_excluded_raw`).

## 4. `postage_stamp_config.csv` (per-target stamps)

One row per target. Columns: `objname`, `thumb_size_arcsec` (stamp width), `skip` (TRUE = no stamp), then limits for linear stretch in e-/s per pixel: `vmin_r vmax_r vmin_g vmax_g vmin_b vmax_b` for colour stamps and `vmin_gray1 vmax_gray1 vmin_gray2 vmax_gray2` for one-filter stamps (left panel = gray1, right panel = gray2, normally a harder stretch). A blank limit makes that target's stamp skip with an error; a target with no row gets `DEFAULT_STAMP_CLIMS`. The cosmetic fill of small zero-weight patches (up to 1500 px) applies to colour stamps only.

## 5. Code defaults you can change but that are not in a yaml

Edit `config.py`:
* `PAIRWISE_CR_BAND_DEFAULTS` and `UV_BAND_DEFAULTS`: per-filter overrides; both are empty, so every filter uses the same defaults.
* `IR_FILTERS`, `RGB_CHANNEL_FILTERS`, `SRC_Z_COLUMNS` / `DEF_Z_COLUMNS` (which catalogue columns give redshifts).
* `DEFAULT_STAMP_CLIMS`: limits written into a new stamp-config row.
* `HST_DATA_CACHE`, `DELETE_EXCLUDED_RAW`, `OFFSET_NUM_DUP`.

The stamp drawing constants (label size, scalebar colour and length) live in `hst_products.py`.

## 6. Run-time controls

* `batch_runner.py --proposal PID [--batch-size N] [--targets A,B --rerun] [--seed] [--settings FILE] --parent-catalogue CSV`: runs the next N pending targets of a proposal; `--targets ... --rerun` redoes named ones; `--seed` adds the proposal's catalogue to the tracker (rows ending in B are skipped).
* `hst_reduction.py --parent-catalogue CSV --steps 1234 --target T [--interactive]`; `hst_products.py --parent-catalogue CSV --steps 123 --target T [--ra --dec --z-src --z-def --proposal-id --preview]`. Steps for products: 1 cutouts, 2 offset fit, 3 stamps.
* `batch_processing_tracker.csv`: `status` is `pending`, `in_progress`, `complete`, `failed` or `bad_data` (never re-run). Edit it to mark a target.

## 7. The GUI (`hst_gui.py`)

Batch tab (tracker, run next N, re-run, remake stamps); Target tab (coordinates and pinning, exposures, products, compliance, latest stamp, and the per-target reduction parameters: grow, driz_cr scale, N=2 switch, pairwise k / robust / protection, bright-core protection (on/off and thresholds), final pixfrac, cutout size, saved to the yaml); Stamp tuner (colour or greyscale limits, size and skip, saved to the stamp CSV); Settings (read-only, including the code defaults above). Every file it edits is backed up first in `MAIN_DIR/.gui_backups/`.
The GUI edits only the parameters it lists. Everything else in section 3 is edited in the yaml.
