# Outputs and file layout

## Directory layout

```
MAIN_DIR/
└── {AGEL_name}/                                   e.g. AGEL020613-011417A
    └── HST/
        ├── pipeline_config.yaml                   INPUTS for this target (see below)
        ├── README.md                              OUTPUTS: processing log (target_log.py)
        ├── {filter}/                              combined products of that filter (all proposals together)
        │   ├── {AGEL}_{filter}_{camera}_{PIDs}_{drz|drc}_sci_L{n}.fits     science mosaic
        │   ├── ..._wht_L{n}.fits / ..._ctx_L{n}.fits                       weight / context
        │   ├── ..._img_L{n}.fits                  single-HDU copy of the mosaic (read by the stamps)
        │   ├── ..._img_scaled_L3.fits             UV / optical reprojected onto the IR grid
        │   ├── ..._green_img_scaled_L3.fits       synthetic green image
        │   ├── ..._cutout_L3.h5 / .fits           lenstronomy-ready cutout
        │   └── {pid}_{filter}/                    raw FLT/FLC exposures of ONE proposal (archive names)
        └── {AGEL}_{filters}_rgb_cube_L3.fits, {AGEL}_{filters}_RGB_image_L3.png     stamp intermediates (the `_rgb_cube_L3_2d.fits` working file is deleted after the stamp)
```

- **Every contributing proposal ID is in the file name** (`16773-18479`), together with the camera.
- **Data level** follows the AGEL data guidelines: `L1` exposures from one visit of one proposal, `L2` a mosaic spanning
  several visits or proposals, `L3` derived products (reprojected / green images, cutouts, figures). The level is derived
  from the exposures' visit IDs, so a filter's mosaic changes from `L1` to `L2` when a second proposal is added.
- Re-running after a new proposal adds exposures rebuilds the mosaic and removes the products of the earlier, different
  PID set. A failed combination removes its own partial outputs and leaves the previous mosaic intact.
- Raw archive files keep their MAST names (renaming would break provenance and drizzlepac's rootname lookups).
- Older per-proposal layouts and their un-tagged names (`..._drz_sci.fits`) are still read, never written.

The postage-stamp PNGs go to `paths.postage_stamp_dir`; filenames are
`{objname}_{filters}_{thumb}arcs_image_L3_v.MM.DD.YYYY.png`.

## Per-target `pipeline_config.yaml` (inputs)

Created on the first run from the catalogues plus the code defaults and read on every later run. Edit a value to change
it for that target only. Blocks: `target` (proposals, filters, cameras, coordinates, redshifts; refreshed every run
unless `source: user`), `processing` (drizzle, TweakReg, cosmic-ray and core-protection parameters),
`exposure_screen` and `products`. The file records the defaults it was written against (`_code_defaults`): if a code
default later changes, values you did not edit follow it, and values you edited are kept. Misspelled keys are ignored
but reported. Every key is in {doc}`configuration`.

## Per-target `README.md` (outputs)

Each run appends a `## Run N` section (earlier runs are kept verbatim), updated as the run proceeds: run inputs, raw files
used per filter, AstroDrizzle / TweakReg parameters and results, the astrometric reference and correction, cosmic-ray
counts, cutout and PSF details, a **Warnings / non-fatal issues** list, the config fingerprint, and the final status
(`complete`, `failed` with the error, or `interrupted`). Stamp summaries live in a dated `## Postage stamps` block near
the top. A README that cannot be written (read-only drive) prints one message and never stops the reduction.

## Tracker: `batch_processing_tracker.csv`

One row per `(proposal, objname)`, written after every target. Columns include `proposal_id`, `objname`,
`catalogue_objname`, `filters`, `camera`, `batch_number`, `status`, `raw_data_source`, `started_at`, `completed_at` and
`notes`. `status` is `pending`, `in_progress`, `complete`, `failed` (exception text in `notes`) or `bad_data` (triaged:
never re-run). `batch_runner.py` only ever picks up `pending`.

## Stamp config: `postage_stamp_config.csv`

One row per target; see {doc}`products`.

## Compliance check

At the end of every target, `agel_compliance.py` checks each product file name with the `agel-data-compliance` package
and that each name agrees with its directory, and records PASS / WARN / FAIL in the target README. You can also run
`agel-check /path/to/{AGEL}/HST` by hand.

## Where the shared files live

| File | Kind | Location |
|---|---|---|
| `config.py` | package defaults and settings loader | the pipeline package; holds no paths or dataset entries; the parent catalogue comes from `--parent-catalogue` |
| `pipeline_settings.yaml` | your run-level settings | your working data directory (not in the repository) |
| `postage_stamp_config.csv`, `batch_processing_tracker.csv` | dataset data (the repository ships `*.example.csv`) | your data directory by default, relocatable with `paths:` |
| `{pid}_targets.csv`, per-target `pipeline_config.yaml` and `README.md` | per-target data | `main_dir` |
