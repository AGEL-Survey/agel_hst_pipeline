# Input files

## Targets CSV: `{proposal_id}_targets.csv`

One row per target, in `main_dir`. Start from `targets_template.csv`.

| Column | Description |
|---|---|
| `objname` | AGEL target name, e.g. `AGEL110725+245943A` |
| `catalogue_objname` | Name as it appears in MAST (used for the download only; may differ from `objname`) |
| `RAJ2000`, `DECJ2000` | Decimal degrees (a fallback pointing; stamps and cutouts centre on the parent catalogue position) |
| `z_spec_SRC_Spectral_Observations_Tally`, `z_source (from DR2 Redshifts)`, `z_spec_SRC` | Source redshift, tried in this order; the first non-null value is used |
| `z_spec_DE_Spectral_Observations_Tally`, `z_deflector (from DR2 Redshifts)`, `z_spec_DE` | Deflector redshift, same rule |

Missing redshifts are stored as `-1.0` in the HDF5 files. Which columns count as redshifts is set by
`SRC_Z_COLUMNS` / `DEF_Z_COLUMNS` in `config.py`. Entries whose name ends in `B` (the second source) are skipped in all
steps and only supply a second source redshift for stamp labels.

## Parent catalogue

The AGEL parent catalogue CSV, chosen on every run with `--parent-catalogue /path/to/Parent_Catalogue.csv` (required by
`batch_runner.py`, `hst_reduction.py` and `hst_products.py`; the GUI asks for it with a file dialog at launch). It is no
longer a `pipeline_settings.yaml` entry (`paths.parent_catalogue_csv` is ignored with a warning). The file must contain
the columns `objname`, `RAJ2000` and `DECJ2000`; redshift columns are optional. It supplies the lens position used to centre cutouts and
stamps, and the redshifts printed on stamps (DR2 columns first, then the Spectral Observations Tally values). The
centre priority is: pinned in `pipeline_config.yaml` (`source: user`), then the parent catalogue, then the proposal CSV
(with a warning).

## Proposals registry

The `proposals:` list in `pipeline_settings.yaml` (loaded as `config.ALL_PROPOSALS`) is the single place that defines
proposal, filter and expected camera. To add a proposal, add one `{proposal_id, filter, camera}` row per filter; the
reprojection, green image, camera lookup, colour-channel assignment and batch runner all derive from it. Related
settings: `ir_filters` (which filters use the IR recipe; anything else is UV / optical) and `rgb_channel_filters`.

## PSF models (optional)

`LENS_PROC_DIR/psf_model_{band}.h5`, each with a dataset `kernel_point_source` (2-D array). Needed only for the offset fit
(`hst_products.py` step 2) and for PSF-aware cutouts. Without one, cutouts are built without a PSF and a
`[WARN] No PSF found` is printed; this is not fatal.

## Raw data

Per target, `HST/{filter}/{pid}_{filter}/*_flt.fits` or `*_flc.fits` (archive names kept). Staged by `batch_runner.py`
from `HST_DATA_CACHE` or MAST. Older layouts (`HST/{pid}_{filter}/raw_data/`) are still read but never written.

`MAIN_DIR` should contain only per-target directories: several steps iterate over every directory in it.
