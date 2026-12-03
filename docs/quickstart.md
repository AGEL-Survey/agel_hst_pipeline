# Quick start

A walkthrough from a fresh clone to a first reduced target.

## What you get from the repository

Code, the package defaults in `config.py`, and `pipeline_settings.example.yaml`. No HST data and none of your own
settings are in the repository (`.gitignore` excludes FITS/HDF5 files, your `pipeline_settings.yaml`, the tracker and
the stamp config). Point your settings at an existing data drive, or let the pipeline download from MAST into a new one.

## 1. Prerequisites

- Anaconda or Miniconda; macOS or Linux (`drizzlepac` is not on conda-forge for native Windows; use WSL).
- Disk: budget roughly 1-2 GB per target per filter if downloading fresh (raw, drizzled and cutout products are kept).
- A MAST account only for proposals still in their proprietary period. The pipeline queries MAST anonymously and does
  not log in (see {doc}`troubleshooting`).

## 2. Environment

```bash
cd hst_pipeline
conda env create -f environment.yml        # drizzlepac installs reliably only from conda-forge
conda activate hst-pipeline
python -c "import astropy, astroquery, drizzlepac, photutils, astroscrappy, reproject, h5py, lenstronomy, aplpy, yaml; print('OK')"
python selftest.py                         # fast synthetic checks with known answers
```

Optional: the AGEL file-name checker, `pip install -e /path/to/AGEL_data_compliance`. Without it the end-of-target
name check is skipped with a note in the target README.

## 3. Settings file

Copy `pipeline_settings.example.yaml` into your **working data directory** (the folder that holds the per-target
folders) as `pipeline_settings.yaml` and edit it. At minimum set `paths.main_dir`, the `proposals:` list
(`{proposal_id, filter, camera}` per filter) and `active_proposal_id`. Every script finds it from `--settings PATH`,
else `$AGEL_HST_SETTINGS`, else `./pipeline_settings.yaml`. All keys are described in {doc}`configuration`.

## 4. Targets CSV

Copy `targets_template.csv` to `{proposal_id}_targets.csv` in `main_dir` and fill it in (columns in {doc}`inputs`).
`catalogue_objname` must match the target name in MAST exactly, or the download returns nothing for that row.

## 5. First run

Whole catalogue, resumable (recommended):

```bash
cd /path/to/an/empty/scratch/dir           # TweakReg drops ancillary files in the current directory
export AGEL_HST_SETTINGS=/path/to/data/pipeline_settings.yaml
python /path/to/hst_pipeline/batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --seed          # once: fill the tracker
python /path/to/hst_pipeline/batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --batch-size 10 # repeat for the next 10
```

One target, one step at a time (no tracker):

```bash
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A      # download, drizzle, align, green image
python hst_products.py --parent-catalogue Parent_Catalogue.csv  --target AGEL110725+245943A      # cutouts, offset fit, postage stamp
```

Run the steps in order and let each finish; the pipeline does not check ordering for you.

## 6. Check it worked

For each target, inside `MAIN_DIR/{objname}/`: `HST/{filter}/` with the combined mosaic, the cutout (`*_cutout_L3.h5`
and `.fits`) and the proposal subfolders of raw exposures; the target's `pipeline_config.yaml` and `README.md`; and a PNG
stamp in the postage-stamp directory. The target README lists every warning. See {doc}`outputs`.

## 7. The GUI (optional)

```bash
cd /path/to/data
python /path/to/hst_pipeline/hst_gui.py [--settings /path/to/pipeline_settings.yaml --parent-catalogue /path/to/Parent_Catalogue.csv]   # a start-up window asks for paths unless both are given
```

Needs Tkinter. See {doc}`gui`.
