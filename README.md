[![Documentation Status](https://readthedocs.org/projects/agel-hst-pipeline/badge/?version=latest)](https://agel-hst-pipeline.readthedocs.io/en/latest/?badge=latest)


> ## ⚠ Directory and file-naming structure changed
>
> Data written by this version of the pipeline is **not** laid out as `/AGEL_name/HST/proposalID_filter/` any more. All proposals' exposures of one filter are now drizzled **together**, so per target:
>
> ```
> {AGEL_name}/HST/{filter}/                                              combined products of that filter
>     {AGEL}_{filter}_{camera}_{PIDs}_{drz|drc}_{sci|wht|ctx}_L{n}.fits     e.g. AGEL020613-011417A_F200LP_WFC3_16773-18479_drc_sci_L2.fits
>     {AGEL}_{filter}_{camera}_{PIDs}_{cutout}_L3.{h5,fits}, ..._img_scaled_L3, ..._green_img_scaled_L3
> {AGEL_name}/HST/{filter}/{pid}_{filter}/*_fl[tc].fits                   raw exposures of ONE proposal (archive names kept)
> {AGEL_name}/HST/{AGEL}_{filters}_rgb_cube_L3.fits, ..._RGB_image_L3.png   colour-image intermediates (the `..._rgb_cube_L3_2d.fits` that aplpy also writes is deleted after the stamp is drawn)
> {AGEL_name}/HST/pipeline_config.yaml  (inputs)   and   {AGEL_name}/HST/README.md  (outputs)
> ```
>
> * **Every proposal ID that contributed is in the file name** (`16773-18479`), plus the camera and a data-level flag: `L1` one visit of one proposal, `L2` mosaic over several visits/proposals, `L3` derived products (reprojected/green images, cutouts, figures).
> * The old `HST/{pid}_{filter}/` layout (with `raw_data/` inside) and its un-tagged names (`..._drz_sci.fits`) are **still read** for targets reduced earlier, but are never written.
> * The file-name conventions are those of the AGEL Data Guidelines, enforced by the separate [`agel-data-compliance`](#agel-data-compliance-package) package (which also checks that names agree with this directory layout).
> * Settings (paths, proposals, pixel scales…) live in a `pipeline_settings.yaml` in your data directory — see [Settings file](#settings-file-pipeline_settingsyaml). Full details: [Data directory structure](#3-data-directory-structure).

# HST Pipeline — Final Scripts

Two Python scripts are used for batch processing of HST imaging. A shared config file and a per-target CSV control all settings without touching the scripts themselves.

---

## Files

| File | Purpose |
|---|---|
| `pipeline_settings.yaml` | **YOUR settings, kept in your working data directory (not in the repo)**: paths, proposals/filters/cameras, pixel scales, manual exposure exclusions, per-target TweakReg overrides, default overrides. Start from `pipeline_settings.example.yaml` — see [Settings file](#settings-file-pipeline_settingsyaml) |
| `config.py` | package defaults (algorithm parameters, thresholds, helpers) + the loader for your settings file. Normally **not edited** |
| `batch_runner.py` | Recommended entry point for a whole catalogue: wraps `hst_reduction.py` + `hst_products.py` per target with resumable progress tracking — see [batch_runner.py](#batch_runnerpy) |
| `hst_gui.py` | Optional graphical front end (Tk): tracker table + run/re-run buttons, per-target coordinate/exposure/compliance view, live stamp tuner (colour and greyscale limits, skip flag), per-target reduction-parameter editor — see [Graphical interface](#10-optional-the-graphical-interface) |
| `gui_backend.py`, `gui_widgets.py` | The GUI's logic (no Tk; unit-tested by `selftest.py`) and its widgets |
| `batch_processing_tracker.csv` (in your data directory; `batch_processing_tracker.example.csv` here shows the format) | One row per `(proposal, objname)`; `status` is `pending` / `in_progress` / `complete` / `failed` (or a custom value like `bad_data` once you've triaged a failure — `batch_runner.py` only ever treats `pending` specially). Generated/updated by `batch_runner.py`; safe and expected to be committed to version control as a running log |
| `postage_stamp_config.csv` (in your data directory; `postage_stamp_config.example.csv` here shows the format) | Per-target thumbnail size, colour limits, skip/alt flags |
| `targets_template.csv` | Empty starting point for a new `{proposal_id}_targets.csv` |
| `hst_reduction.py` | download → drizzle → reproject → green image |
| `hst_products.py` | cutouts → offset fitter → postage stamps |
| `docs/`, `.readthedocs.yaml` | Sphinx documentation for Read the Docs (workflow, CLI and settings reference, API). Build locally: `pip install -r docs/requirements.txt && sphinx-build -b html docs docs/_build` |
| `CONFIG_README.md` | **What every setting does**: the four config layers, every key of `pipeline_settings.yaml`, `pipeline_config.yaml` and `postage_stamp_config.csv` with its code default, and the defaults that live only in `config.py` |
| `target_config.py` | creates/reads the per-target INPUT file `pipeline_config.yaml` (see [Per-target config file](#per-target-config-file)) |
| `target_log.py` | writes the per-target `README.md` of OUTPUTS (see [Per-target README](#per-target-readme)) |
| `layout.py` | per-filter, multi-proposal directory layout and AGEL file naming (see [Data directory structure](#3-data-directory-structure)) |
| `agel_targets.py` | target coordinates from the parent catalogue; the one `resolve_z()` that reads redshifts from a target CSV row (columns in `config.SRC_Z_COLUMNS` / `DEF_Z_COLUMNS`) |
| `camera_detect.py` | confirms the camera (ACS / WFC3) from the raw exposures' `INSTRUME`/`DETECTOR` headers; `config.ALL_PROPOSALS` is only the expected value / fallback |
| `agel_compliance.py` | checks product file names with the separate [`agel-data-compliance`](#agel-data-compliance-package) package (the same checker the AGEL TOM uses); skipped with a note if it is not installed |
| `pipeline_qc.py` | astrometric preflight/correction, DQ/shiftfile QC checks, N=2 cosmic-ray rejection — see [Astrometry & CR-rejection fixes](#astrometry--cr-rejection-fixes) |
| `acceptance_test.py` | standalone validation script (astrometric residual, CR-detection count, pixel noise, flux-floor check) for one already-drizzled target |
| `selftest.py` | fast synthetic checks with known answers (injected offsets, bad-exposure screening, naming, stamp cleanup); run `python selftest.py` after changing the alignment code |
| `preflight_report.py` | standalone report of `pipeline_qc.select_astrometric_reference()`'s verdict for every target in one proposal, without running any reduction — useful to scan a catalogue for `AMBIGUOUS` targets before a full batch run |

---

## Getting Started

A strict, numbered walkthrough from a fresh clone to a completed first target. Each step says what breaks if you skip it. For a deeper dive into any one piece, follow the link to its full section further down; for a list of things that will trip you up even after setup is correct, see [Known limitations & gotchas](#known-limitations--gotchas) at the end of this walkthrough.

**What this repo is, and isn't:** cloning it gets you code, the package defaults in `config.py`, and `pipeline_settings.example.yaml` — `.gitignore` deliberately excludes every FITS/H5 file and your own `pipeline_settings.yaml`, so **no actual HST data and none of your local settings come with the repo.** You either point your settings file at an existing data drive (e.g. a shared drive another team member already populated) or let the pipeline download fresh from MAST into a new one. Decide which before step 4.

### 1. Prerequisites

- [Anaconda](https://www.anaconda.com/download) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html).
- **macOS or Linux.** `drizzlepac` (the core dependency — see step 2) is not published for native Windows on conda-forge; on Windows, use [WSL](https://learn.microsoft.com/en-us/windows/wsl/install) instead.
- **Disk space**, if downloading fresh rather than pointing at existing data: a single ACS or WFC3 exposure pair is commonly 150–350 MB, and the pipeline keeps raw, drizzled, and cutout products per target per filter — budget on the order of 1–2 GB per target per filter for a rough estimate, so a ~50–80 target catalogue in 2 filters can be a few hundred GB.
- A free [MAST account](https://auth.mast.stsci.edu) **only if** the proposal you're downloading is still inside its exclusive-access period (new HST GO data is normally proprietary for ~1 year). Already-public data (this includes both SNAP programs this pipeline was built for, 15867 and 16773) downloads anonymously — nothing to set up. If a download step returns zero results for a target you know was observed, this is the first thing to check (see [Known limitations](#known-limitations--gotchas) for how to tell, and what `download()` would need in order to authenticate — it doesn't do so automatically today).

### 2. Clone and create the environment

```bash
git clone https://github.com/<your-username>/my-astro-tools.git
cd my-astro-tools/hst-pipeline

conda env create -f environment.yml
conda activate hst-pipeline
```

> **Note on drizzlepac:** it's an STScI package with compiled C extensions. Installing via conda (`conda-forge`) is strongly recommended over the `requirements.txt` pip fallback, which may fail to build on some platforms. If the environment solve is slow, try [mamba](https://mamba.readthedocs.io) as a drop-in replacement: `mamba env create -f environment.yml`.

### 3. Verify the install

Before touching any real data, confirm every dependency actually imports — this catches a bad environment solve immediately instead of mid-batch-run on whichever package happens to be needed by the first target that reaches that code path:

```bash
python -c "import astropy, astroquery, drizzlepac, photutils, astroscrappy, reproject, h5py, lenstronomy, aplpy, yaml; print('OK')"
```

If this prints `OK`, the environment is sound. If drizzlepac fails to import, it very likely wasn't installed from conda-forge (see the note in step 2).

### 3b. (Optional) install the AGEL compliance checker

```bash
pip install -e /path/to/AGEL_data_compliance        # or pip install git+https://github.com/<org>/AGEL_data_compliance.git
```

Without it the pipeline still runs; the end-of-target file-name check is skipped with a note in the target README. See [agel-data-compliance package](#agel-data-compliance-package).

### 4. Create your settings file

Copy `pipeline_settings.example.yaml` into your **working data directory** (the folder that holds the per-target folders), rename it `pipeline_settings.yaml`, and edit it — see [Settings file](#settings-file-pipeline_settingsyaml). Nothing in the pipeline package needs editing. Scripts find the file from `--settings PATH`, else `$AGEL_HST_SETTINGS`, else `./pipeline_settings.yaml` in the directory you launch from; if none is found they stop and say how to create one.

### 5. Adding a new proposal? Add it under `proposals:` in your settings file

Add one `{proposal_id, filter, camera}` entry per filter to `proposals:` in `pipeline_settings.yaml`; `batch_runner.py`, reprojection, the green image and the postage-stamp step all derive from it (see [Adding a new proposal or filter](#adding-a-new-proposal-or-filter)). Without it, `batch_runner.py --proposal <id>` rejects the ID with "invalid choice".

### Parent catalogue

The lens coordinates (cutout and stamp centre) and the redshifts printed on stamps come from a **parent catalogue CSV** that you choose on every run; no path is built into the code or the settings file.

* Command line: `--parent-catalogue /path/to/Parent_Catalogue.csv` is **required** by `batch_runner.py`, `hst_reduction.py` and `hst_products.py`. Without it they stop with an explanation. (`$AGEL_HST_PARENT_CATALOGUE` is the same thing for the GUI's subprocesses; use the flag.)
* GUI: chosen in the start-up window (see [the graphical interface](#10-optional-the-graphical-interface)) unless both `--settings` and `--parent-catalogue` are given.
* The file must exist and have the columns `objname`, `RAJ2000`, `DECJ2000`; the stamp redshifts use `z_source (from DR2 Redshifts)`, `z_deflector (from DR2 Redshifts)` and the `z_spec_SRC/DE_Spectral_Observations_Tally` columns when present (a `B` row supplies the second source redshift).
* `paths.parent_catalogue_csv` in `pipeline_settings.yaml` is no longer read; a leftover entry only produces a warning pointing here.

### 6. Prepare your targets CSV

Copy `targets_template.csv` to `{proposal_id}_targets.csv` (matching your `active_proposal_id` from step 4) and place it inside `MAIN_DIR`. Fill in your target list — see [Required input files](#required-input-files) below for the exact column spec. `catalogue_objname` must match the target name as it appears in the MAST archive exactly, or the download step (`hst_reduction.py` step 1) silently returns zero results for that row.

### 7. (Optional) PSF models

Only needed for `hst_products.py` step 2 (offset-fitting) and for sharper cutouts in step 1 — the pipeline runs without them (step 1 just skips PSF deconvolution with a `[WARN] No PSF found`). See [Required input files](#required-input-files) for the exact path and HDF5 key expected.

### 8. First run

**Parent catalogue (required):** every command-line tool (`batch_runner.py`, `hst_reduction.py`, `hst_products.py`) needs `--parent-catalogue CSV`; it is not stored in `pipeline_settings.yaml`. See [Parent catalogue](#parent-catalogue).

**Recommended, for a whole catalogue** — `batch_runner.py` wraps both scripts below per target with resumable progress tracking, which matters once you're past a handful of targets:

```bash
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --seed          # once, to populate the tracker
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --batch-size 10 # re-run to process the next 10
```

See [batch_runner.py](#batch_runnerpy) below for the full usage and how to handle a `failed` row.

**For a single target, or to debug one step at a time** — call the two scripts directly (no tracker, no resumability):

```bash
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A   # download, drizzle, reproject, green image
python hst_products.py --parent-catalogue Parent_Catalogue.csv  --target AGEL110725+245943A   # cutouts, offset fit, postage stamp
```

Drop `--target ...` from either command to run the full CSV instead of one target. Both scripts also accept `--steps` for partial runs (e.g. `--steps 234` to skip the download step) — see their own sections below for every flag.

Either path, **run them in order and let each step finish before the next**: drizzle before reproject, reproject before the green image, and both reduction scripts entirely before `hst_products.py`. The pipeline does not check this for you — skipping ahead produces a deep, unhelpful crash inside `reproject`/`aplpy` (a missing-file error several stack frames down) rather than a clear "run step X first" message.

### 9. Check it worked

For one target, you should now have (inside `MAIN_DIR/{objname}/HST/{filter}/`): a `{proposal_id}_{filter}/` folder with the downloaded `*_flt.fits`/`*_flc.fits`, the combined `*_drz_sci_L{n}.fits`/`*_drc_sci_L{n}.fits` mosaic, `*_cutout_L3.fits` and `*_cutout_L3.h5` (the lenstronomy-ready cutout), plus the target's `README.md` and a PNG thumbnail under `POSTAGE_STAMP_DIR`. If any of those are missing, work backwards through step 8's console output — every step prints a line per target, and a skip/failure says why.

From here, the detailed reference sections below cover each script's full flag set and the specific defects `pipeline_qc.py` works around.

---

### 10. (Optional) the graphical interface

```bash
cd /path/to/your/data/directory         # where pipeline_settings.yaml lives
python /path/to/hst_pipeline/hst_gui.py  # the script is in the pipeline folder, not the data folder
# or from anywhere:
python /path/to/hst_pipeline/hst_gui.py --settings /path/to/pipeline_settings.yaml --parent-catalogue /path/to/Parent_Catalogue.csv
```

On launch the GUI opens a **start-up window** where you choose every location the pipeline needs: the settings file (Browse, or New to create one from the shipped example), the parent catalogue CSV, the data directory (per-target folders and `{pid}_targets.csv`), and optionally the cutout, postage-stamp, PSF-model and raw-data-cache folders plus the stamp-config and tracker CSVs (a blank optional field uses the default shown, e.g. `{data_directory}/postage_stamps`; paths inside the data directory are shown and saved as `{data_directory}/...`, so the settings file stays valid if the data move). Nothing is assumed about where your data live. On **Start** the choices are written into the `paths:` block of the settings file (comments kept; the previous file is copied to `pipeline_settings.yaml.bak_<time>`; keys you did not change are left untouched) and the GUI restarts with `--settings` and `--parent-catalogue`, so the command line and every command the GUI runs see the same paths. The window is pre-filled from the settings file and from your last session (`~/.hst_pipeline_gui.json`). Passing **both** `--settings` and `--parent-catalogue` skips the window.

A shell alias keeps it short, e.g. `alias hstgui='cd /path/to/data && python /path/to/hst_pipeline/hst_gui.py'`.

Needs Tkinter (bundled with python.org and conda Python; `sudo apt install python3-tk` on Debian/Ubuntu). It is a thin
layer over the files and command-line tools above, so the GUI and the command line always agree and nothing here is
required to run the pipeline.

| tab | what it does |
|---|---|
| 1 Batch | the tracker as a filterable table; **Run next N pending**, **Run selected**, **Re-run selected**, **Remake stamps**, **Seed tracker**. Runs `batch_runner.py` / `hst_products.py` as subprocesses (each in a fresh empty working directory) and streams their status lines into the log pane; **Cancel** terminates the command |
| 2 Target | (left column: sub-tab **Exposures** holds the exposure table with the **Exclude selected from mosaic** / **Include selected again** / **Re-reduce target** buttons; sub-tab **Stamp centre + reduction parameters** the rest) for one target: the coordinates the pipeline *could* use (pinned in `pipeline_config.yaml`, parent catalogue, each proposal CSV) and which it *does* use, drawn on the reduced image together with the brightest peak nearby so a wrong position is obvious; buttons to **pin** one of them (edits only the three `coordinates` lines of that target's `pipeline_config.yaml`); the raw exposures on disk marked used / EXCLUDED / rejected by the header screen / accepted; products; compliance; the latest stamp; buttons to remake the stamp, rebuild cutouts + stamp, or reprocess the target | The **Reduction parameters** box shows, and saves back to that target's `pipeline_config.yaml`, driz_cr grow and scale, the N=2 L.A.Cosmic switch, pairwise k / robust sigma / protection, the bright-core protection (on/off and its thresholds), final pixfrac and cutout size (**Save parameters**, or **Save + re-reduce**). A pin sets `source: user`, the only value under which the pipeline keeps a hand-edited position.
| 3 Stamp tuner | colour limits (colour stamps) or the two greyscale panels' limits `gray1` / `gray2` (one-filter targets, previewed as the stamp's two inverted-greyscale panels), the `skip` flag and the stamp size, with an instant preview (the same linear stretch the stamp uses, applied to the stamp's own input images); **Save to config** changes only that target's row of `postage_stamp_config.csv`; **Save + remake stamp** also reruns the stamp step |
| 4 Settings | read-only view of the settings in force, including the code defaults of the reduction (grow, pairwise, per-filter defaults, faint-core rule, cutout size) |

Safety: every file the GUI edits is copied to `{main_dir}/.gui_backups/` first (newest 30 per file are kept), runs ask for
confirmation before rewriting a target's outputs, and the complete (unfiltered) output of each run is saved in
`{main_dir}/gui_logs/`. The GUI does not move raw data or query MAST: do that preparation (see [Data directory
structure](#3-data-directory-structure)) before running a target. Edit `pipeline_settings.yaml` in your editor and restart the GUI.

## Known limitations & gotchas

Things that won't stop a correct setup from running, but will produce a confusing result or an unhelpful crash if you don't know about them going in.

### Adding a new proposal or filter

Proposal/filter/camera combinations live in **one place**: the `proposals:` list in your `pipeline_settings.yaml` (loaded as `config.ALL_PROPOSALS`). Reprojection and the green image (`hst_reduction.py`), camera lookup and the 3-colour channel assignment (`hst_products.py`), and `PROPOSAL_META` / `PROPOSAL_CSVS` (`batch_runner.py`, `config.py`) are all derived from it, so for a new proposal you add one `(proposal_id, filter, camera)` row per filter there and nothing else. Related settings, also in `config.py`:

- `IR_FILTERS` — which filters use the IR recipe (`*_flt.fits`, `*_drz_*` names, IR drizzle defaults). Anything else is treated as UV/optical (`*_flc.fits`, `*_drc_*`).
- `RGB_CHANNEL_FILTERS` — which filter fills the red/green/blue channel of a 3-colour stamp (first listed filter the target actually has wins).
- The camera itself is read from the raw exposures' `INSTRUME`/`DETECTOR` headers (`camera_detect.py`); `ALL_PROPOSALS` holds the *expected* camera and is used only if no header can be read. A disagreement warns (README + console) and the headers win; a (proposal, filter) with neither a readable header nor an `ALL_PROPOSALS` row stops with an error — the camera is never guessed from the filter name. `config.IR_FILTERS` is cross-checked against the detector too (warning if they contradict).

Still true: the 2-filter stamp assumes the first filter found is the IR one, and the reprojection reference is the newest proposal's IR mosaic.

### MAST downloads and proprietary data

`hst_reduction.py`'s `download()` queries MAST anonymously — correct and sufficient for already-public data (this covers both SNAP programs, 15867 and 16773). New HST GO/GAP observations are normally proprietary for about a year after they're taken; for those, an anonymous query returns zero results with no error explaining why (you'll just see an empty `obs_table` printed, then nothing downloaded). This codebase does not call `astroquery.mast.Observations.login()` anywhere. If you need proprietary data, you'd add that call yourself near the top of `download()` in `hst_reduction.py`, e.g.:

```python
from astroquery.mast import Observations
Observations.login(token='<your MAST API token>')  # from https://auth.mast.stsci.edu
```

### The download step always prompts, with or without `--interactive`

`run_step1` (download) calls `_prompt_download_dir()` unconditionally — it asks you to confirm or override the download directory every time, regardless of whether you passed `--interactive`. This is a blocking `input()` call: if you ever run `hst_reduction.py` with its stdin redirected or closed (cron, CI, a background process), step 1 will hang waiting for input that will never arrive. Run interactively, or skip step 1 (`--steps 234`) and stage raw data another way (see next point).

### `hst_reduction.py` never uses `HST_DATA_CACHE`

Only `batch_runner.py`'s `stage_raw_data()` checks `HST_DATA_CACHE` (nested or older `raw_data/` layout) before falling back to MAST. Calling `hst_reduction.py` directly always re-downloads from MAST regardless of what's already cached — another reason `batch_runner.py` is the recommended entry point for anything beyond single-target debugging.

### `--preview` needs a display

`hst_products.py --preview` calls `matplotlib`'s `plt.show()` to pop up an interactive contact sheet. On a remote/headless machine with no GUI backend available, this will do nothing useful (or hang, depending on the backend matplotlib resolves to) rather than show you anything. It's a debugging convenience, not required for any pipeline step — just omit `--preview` on a headless machine.

### Step ordering is not enforced

Nothing checks that step 2 (drizzle) finished before step 3 (reproject) runs, that step 3 finished before step 4 (green image), or that `hst_reduction.py` finished before `hst_products.py` starts. Running out of order produces a deep, unhelpful crash several stack frames inside `reproject` or `aplpy` (a missing-file error, not a clear "run step X first") rather than failing cleanly at the point you actually made the mistake.

---

## Per-target config file

Inputs and outputs are kept apart. For every target the pipeline creates (first run) or reads (every later run) `MAIN_DIR/{objname}/HST/pipeline_config.yaml`, next to the per-target `README.md`. The config holds everything that goes **in**; the README (below) holds what comes **out**.

| Block | Contents | Who wins |
|---|---|---|
| `target` | proposals/filters/cameras, `catalogue_objname`, HST-CSV pointing, lens coordinates, redshifts, a mirror of the target's `postage_stamp_config.csv` row | refreshed from the CSVs/parent catalogue every run. Set a block's `source: user` to pin coordinates or redshifts by hand. The stamp block is a read-only mirror: keep editing `postage_stamp_config.csv` |
| `processing` | `ir_drizzle`, `uv_drizzle` (pixel scale, pixfrac, TweakReg…), `ir_tweak_overrides` (seeded from `TWEAK_PARAM_OVERRIDES`), `uv_n2_cosmic_rays`, `shiftfile_qc_raise` | the file |
| `exposure_screen` | EXPFLAG/FGSLOCK/streak thresholds, `excluded_exposures` (`rootname: reason`) | the file |
| `products` | `cutout_size_arcsec`, `offset_num_dup` | the file |

Edit a value in the file to change it for that one target; leave it alone and it follows the package defaults and your settings file. The file records the defaults it was written against (`_code_defaults`): if a default in `config.py` later changes, every value you did *not* edit moves to the new default and edited values are kept; new parameters appear automatically. A run-wide `--interactive` override still applies to any value you did not edit in the file. Misspelled keys are ignored but reported (console and README). Each README run lists the config fingerprint, what was changed because defaults moved, and every value that differs from the code defaults.

The `--preview` contact sheet and step 1 both use each target's own `products.cutout_size_arcsec`. **Cutout pixel size is read from the mosaic's own WCS**, never from a config, so a cutout always matches the image it is cut from. The one place the drizzled output pixel scale is set is `PIXEL_SCALES` in `config.py` (copied into each target's `processing.*_drizzle.pixel_size`, which can be overridden per target). `target.postage_stamp` in the file is a read-only mirror: edit stamp settings and colour limits in `postage_stamp_config.csv`.

## Per-target README

At the start of every target run (`batch_runner.py`, `hst_reduction.py`, `hst_products.py`) the pipeline creates or reads `MAIN_DIR/{objname}/HST/README.md` (files left in the target directory by earlier versions are moved there):

- **Already exists:** it is read and a summary of the previous runs (status, warnings, proposal/filters, astrometric correction) is printed.
- **Doesn't exist:** it is created, and a `[README] ... created ... (confirmed on disk)` line is printed.

The README records **outputs** only; the inputs behind a run (drizzle/TweakReg parameters, cutout size, screen thresholds, catalogue values) are in [`pipeline_config.yaml`](#per-target-config-file), and each run notes its fingerprint. Each run adds a `## Run N` section, introduced by a `---` rule (earlier runs are kept verbatim) that is updated throughout: run inputs (proposal, filters, steps), raw files used per filter, AstroDrizzle/TweakReg parameters (including per-target overrides), TweakReg results (shifts/rotation/scale/rms, sources detected and matched), the astrometric reference and correction, N=2 cosmic-ray counts, cutout/PSF details, the postage-stamp filters and colour limits, and a **Warnings / non-fatal issues** list (e.g. a failed alignment that was recovered from, a skipped step). Final status is `complete`, `failed` (with the error) or `interrupted`. **Postage stamps** are the exception: their summary lives in a dated `## Postage stamps` block near the top, not in the run sections. Remaking a stamp on the same day (e.g. just changing colour limits) overwrites that day's entry; a stamp made on a new day adds a new dated entry.

`hst_reduction.clean_mac_junk_recursive` only removes macOS junk plus ancillary files (TweakReg `.coo`/`.match`/`.log`/`.png`, `*_crclean.fits`, …) that *this drizzle call* created in the current directory (modified after the call began); older or unrelated files there are never touched.

A README that cannot be written (read-only drive) prints one message and never stops the reduction.

## Settings file (`pipeline_settings.yaml`)

Everything specific to you, your machine or your dataset lives in `pipeline_settings.yaml` in your working data directory — never in the pipeline package, so updating the code cannot overwrite it and it travels with your data. Three layers, later wins:

```
package defaults (config.py)  <  pipeline_settings.yaml (run-level)  <  {target}/HST/pipeline_config.yaml (per target)
```

`pipeline_settings.example.yaml` documents every key. Summary:

| Key | What it sets |
|---|---|
| `paths:` | (every entry except `main_dir` may start with `{data_directory}` or be a relative path; both mean "inside `main_dir`") `main_dir` (default: the folder holding the settings file), `data_dir`, `lens_proc_dir` (PSF models), `postage_stamp_dir`, `hst_data_cache` (default: `main_dir` itself, i.e. raw frames already fetched by an earlier run), `postage_stamp_config_csv`, `batch_tracker_csv` (both default to `main_dir`, created on first use). The parent catalogue is **not** a setting any more: it is chosen on every run with `--parent-catalogue` (see [Parent catalogue](#parent-catalogue)) |
| `proposals:` | one `{proposal_id, filter, camera}` per filter — the registry (`config.ALL_PROPOSALS`) |
| `active_proposal_id` | proposal `hst_reduction.py` / `hst_products.py` work on by default (`{pid}_targets.csv` in `main_dir`) |
| `pixel_scales` | drizzled output scale, `IR` and `UV`, arcsec/pixel (the one place it is set) |
| `cutout_size_arcsec`, `rgb_channel_filters` | cutout size; filter → colour channel |
| `excluded_exposures:` | manual `{objname, rootname, reason}` exclusions on top of the automatic screen |
| `accepted_exposures:` | `{objname, rootname, reason}` frames the header screen (EXPFLAG/FGSLOCK) would reject but you inspected and want kept; each use is a README warning; EXPTIME and the streak test still apply |
| `tweak_param_overrides:` | per-target IR TweakReg overrides `{proposal_id, objname, params}` |
| `overrides:` | change any package default for the whole dataset: dicts `ir_drizzle`, `uv_drizzle`, `lacosmic`, `source_protection`, `pairwise_cr`, `default_stamp_clims`; lists `expflag_allowed`, `fgslock_reject`, `ir_filters`; scalars such as `shiftfile_qc_raise`, `offset_num_dup`, `streak_*`, `data_quality_check` |

Unrecognised keys are reported and ignored. Without a settings file, `import config` still works (placeholder paths) so tests run, and the command-line scripts stop with instructions.

### Drizzle / CR-rejection defaults (package defaults in `config.py`)

```python
IR_DRIZZLE_DEFAULTS         # AstroDrizzle + TweakReg params for WFC3/IR filters (step 2)
UV_DRIZZLE_DEFAULTS         # AstroDrizzle + TweakReg params for UV/optical filters (step 2)
LACOSMIC_DEFAULTS           # astroscrappy params, used only when a UV filter has exactly 2 exposures
SOURCE_PROTECTION_DEFAULTS  # repeat-detection params for the N=2 CR path
PAIRWISE_CR_DEFAULTS        # output-frame pairwise-rejection params for the N=2 CR path
```

Change them for your dataset under `overrides:` in your settings file, or for one target in its `pipeline_config.yaml`. See [Astrometry & CR-rejection fixes](#astrometry--cr-rejection-fixes) for what the last three do and why they exist.

---

## Required input files

### 1. Targets CSV  (`{proposal_id}_targets.csv`)

One row per target. Required columns:

| Column | Description |
|---|---|
| `objname` | AGEL target name (e.g. `AGEL110725+245943A`) |
| `catalogue_objname` | Name as it appears in the MAST archive (used for download only) |
| `RAJ2000` | Right ascension in decimal degrees |
| `DECJ2000` | Declination in decimal degrees |
| `z_spec_SRC_Spectral_Observations_Tally` | Source redshift (first priority) |
| `z_source (from DR2 Redshifts)` | Source redshift (second priority) |
| `z_spec_SRC` | Source redshift (fallback) |
| `z_spec_DE_Spectral_Observations_Tally` | Deflector redshift (first priority) |
| `z_deflector (from DR2 Redshifts)` | Deflector redshift (second priority) |
| `z_spec_DE` | Deflector redshift (fallback) |

The redshift columns are tried in order; the first non-null value is used. Missing redshifts are stored as `-1.0` in the HDF5 files.

> **Note:** `catalogue_objname` only needs to match the MAST observation header exactly. It can differ from `objname`. Check the MAST portal if a download returns no results.

> **Note:** B entries (e.g. `AGEL110725+245943B`) are automatically skipped in all steps. They are used only to look up a second-source redshift for postage stamp labels.

### 2. PSF model files

Place HDF5 PSF models directly inside `LENS_PROC_DIR` (not in a subfolder — note that `LENS_PROC_DIR` itself is typically already named `.../lens_processing` in `config.py`'s example path):

```
LENS_PROC_DIR/psf_model_{band}.h5
```

Each file must contain a dataset named `kernel_point_source` (2D array) for `hst_products.py` step 2 (offset-fitting) — step 1's cutout builder is more lenient and will also accept a dataset named `kernel`, `psf`, `psf_kernel`, `data`, or `image`, but `kernel_point_source` is the only name both steps agree on, so use it. If a PSF file is not found, the cutout is still built without one and a `[WARN] No PSF found` is printed — this is not fatal.

### 3. Data directory structure

The scripts expect (and create) this layout (`layout.py` defines it):

```
MAIN_DIR/
└── {AGEL_name}/                          e.g. AGEL020613-011417A
    └── HST/
        ├── README.md                     per-target processing log (target_log.py)
        ├── pipeline_config.yaml          per-target input settings (target_config.py)
        ├── {filter}/                     COMBINED products of that filter (all proposals together)
        │   ├── {AGEL}_{filter}_{camera}_16773-18479_drc_sci_L2.fits     drizzled science mosaic
        │   ├── ..._drc_wht_L2.fits / ..._drc_ctx_L2.fits                weight / context
        │   ├── ..._drc_img_L2.fits                   single-HDU copy of the mosaic (written by reduction step 3; the stamps read it)
        │   ├── ..._drc_img_scaled_L3.fits            UV/optical reprojected onto the IR grid
        │   ├── ..._16773-18479_green_img_scaled_L3.fits   synthetic green image
        │   ├── ..._16773-18479_cutout_L3.h5 / .fits       lenstronomy-ready cutout
        │   └── {pid}_{filter}/               raw FLT/FLC exposures of ONE proposal, directly
        │       ├── ienh44tnq_flc.fits        inside (no raw_data/ level) -- only the exposures
        │       └── ...                       actually used in the processing
        └── {AGEL}_{filters}_rgb_cube_L3.fits, {AGEL}_{filters}_RGB_image_L3.png   stamp intermediates (the `_rgb_cube_L3_2d.fits` working file is deleted after the stamp)
```

- **Filters are always combined across proposals.** Step 2 gathers every raw exposure of a filter from every `HST/{filter}/{pid}_{filter}/` (same camera only), drizzles them together, and writes the mosaic to `HST/{filter}/`. Every contributing PID is in each file name (`16773-18479`). Re-running after a new proposal adds exposures rebuilds the mosaic and deletes the products of the earlier, different PID set. Exposures are aligned within each proposal and the proposals are then tied to each other (see *Combining proposals* below).
- **Data level in the name** follows the AGEL data guidelines (the `agel-data-compliance` package's `rules.py`): `L1` = exposures from a single visit of one proposal, `L2` = a mosaic spanning several visits/proposals, `L3` = derived products (reprojected/green images, cutouts, figures). It is worked out from the exposures' visit IDs, so the same filter's mosaic can change from `L1` to `L2` when a second proposal is added.
- **Relation to the guidelines' `proposalid_filter` pattern:** the raw-data directories `{pid}_{filter}` keep that name but are nested inside the filter directory, so a combined mosaic (which has no single proposal ID) sits next to the proposals that contributed to it, with all PIDs in its file names. Raw archive files keep their MAST names (renaming would break provenance and drizzlepac's rootname lookups).
- **Other instruments:** the compliance checker also understands the AGEL `instrument/proposalid_filter` pattern for hand-made folders such as `{AGEL}/JWST/5594_F150W2/` (raw archive files, not name-checked) next to products in `{AGEL}/JWST/`; the pipeline itself only writes `HST/`.
- **Older layouts:** raw exposures in `HST/{pid}_{filter}/raw_data/` and per-proposal products `HST/{pid}_{filter}/{AGEL}_{filter}_{camera}_{drz|drc}_sci.fits` (targets reduced earlier) are still read; raw files of an older layout are still found when reading but are not moved or deleted by the pipeline (restructuring old data directories is a one-off manual job). Reproject, green, cutout and stamp steps still find and use them (writing new outputs with their old names); only step 2 produces the new layout.
- **Compliance check:** `agel_compliance.py` checks every product file name with the `agel-data-compliance` package at the end of each target, plus that each name agrees with its directory (a product in the wrong `HST/{filter}/`, a proposal ID with no `{pid}_{filter}/` raw directory, a raw directory named for another filter — all advisories), and records the result in the target README.
- **Coordinates:** cutouts and stamps are centred on the lens position from the parent catalogue you pass with `--parent-catalogue` (`config.PARENT_CATALOGUE_CSV`), not the HST CSV's RA/Dec, which can be the field-of-view centre when the target was placed off-centre. The HST CSV is only a fallback (with a warning). To override the position for one target, edit `target.coordinates` in that target's `pipeline_config.yaml` (`ra_deg`, `dec_deg`) **and set `source: user`**: only then are the numbers kept and used (stamp and cutout centre, via `agel_targets.target_coords`). With any other `source` the block is refreshed from the catalogue on every run and your edit is overwritten. Priority: pinned yaml > parent catalogue > proposal CSV. Re-run the stamp step (and the cutout step if the cutout must move) after changing it.

Each step in the pipeline creates the files needed by the next step, so running them in order produces a complete directory tree automatically.

**`MAIN_DIR` should contain only per-target directories** (each with its own `HST/` subfolder as above) — several steps do `for target_dir in MAIN_DIR.iterdir(): ...` with no filtering beyond "is a directory", so a stray folder dropped into `MAIN_DIR` (a `.git/` if you mistakenly version-control it directly, a half-renamed target, etc.) is picked up and treated as a target. `hst_products.py`'s postage-stamp step now skips anything without an `HST/` subdirectory rather than crashing, but the reduction steps in `hst_reduction.py` don't have that guard.

---

## hst_reduction.py

Covers data fetch, drizzle and align, reprojection, creation of median channel for RGBs

### Steps

| Step | Flag | What it does |
|---|---|---|
| 1 | `1` | Queries MAST and downloads FLC/FLT files |
| 2 | `2` | Aligns and drizzles each filter's exposures from **all proposals together** (IR at 0.08″/pix, UV at 0.05″/pix) into `HST/{filter}/` |
| 3 | `3` | Reprojects UV frames onto the IR pixel grid; renames outputs to `*_img_L1.fits` |
| 4 | `4` | Creates synthetic green channel: `green = sqrt(IR² + UV²)` |

### Usage

```bash
# Run all four steps
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv

# Run only drizzle + reproject (e.g. data already downloaded)
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --steps 23

# Test on one target before running the full catalogue
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --steps 234 --target AGEL110725+245943A

# Interactively review/override drizzle parameters and confirm each target
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv --steps 2 --interactive
```

### CLI flags

| Flag | Default | Description |
|---|---|---|
| `--steps` | `1234` | Steps to run, e.g. `"234"` to skip download |
| `--target` | *(full CSV)* | Run only this AGEL target name |
| `--interactive`, `-i` | `False` | Prompt to review AstroDrizzle/TweakReg parameters before step 2, and confirm/skip each target as it runs |

### Notes

- Steps 3 and 4 scan **all** subdirectories of `MAIN_DIR`, not just the active proposal, so they update the full dataset each time they run.
- Step 2 picks `pixel_size = 0.08` for F140W and `0.05` for all other filters automatically.
- AstroDrizzle and TweakReg parameters are set to sensible defaults (`IR_DRIZZLE_DEFAULTS` / `UV_DRIZZLE_DEFAULTS` in `config.py`, changeable under `overrides:` in your settings file) but may need per-target adjustment for challenging data. Check the outputs of at least a handful of targets before running the full catalogue.
- After both filters for a target finish drizzling, step 2 automatically runs the astrometric preflight/correction described below (`reconcile_target_astrometry`). This is silent when it succeeds (look for `[Defect 1 fix]` in the console output) and loud when it can't run automatically — see [Astrometry & CR-rejection fixes](#astrometry--cr-rejection-fixes).
- When a UV filter has exactly 2 exposures (as F200LP typically does for GO-16773), step 2 runs a heavier cosmic-ray-rejection path (`_uv_drizzle_n2` in `hst_reduction.py`) instead of the standard `driz_cr` pass — this takes noticeably longer than a 3+ exposure filter and prints `[Defect 5b]` / `[Defect 5d]` progress lines. This is expected, not a hang.

---

## Exposure quality screen

Before any filter is combined (`layout.screen_exposures`, called from `hst_reduction.combine_filter`) every raw exposure is checked and compromised ones are **excluded from processing**; each exclusion and its reason is printed, recorded in the target README (and counted as a warning). Rules, all configurable in `config.py`:

| Rule | Catches |
|---|---|
| `EXCLUDED_EXPOSURES[(objname, rootname)]` | manual list; the AGEL020613 guide-star-failure frame `ifyz01h4q` is entered here |
| `EXPTIME` ≤ 0 | lost integrations (zero exposure time) |
| `EXPFLAG` not in `EXPFLAG_ALLOWED` (default `NORMAL`, `INDETERMINATE`) | `TDF-DOWN AT EXPSTART`/`DURING EXPOSURE` (guide-star problems), `EXCESSIVE DOWNTIME`, … (`INDETERMINATE` means the archive could not determine the flag, seen on ~1.7% of cached exposures that reduce normally, so it is allowed) |
| `FGSLOCK` in `FGSLOCK_REJECT` (`COARSE`, `GYROS`, `UNKNOWN`) | guide-star lock lost |
| streak test (`DATA_QUALITY_CHECK`, `STREAK_*`) | compromised frames whose headers look normal: the fraction of pixels more than 5σ above the sky must not exceed `STREAK_F5_ABSOLUTE` *and* `STREAK_F5_RATIO`× the median of the same filter's other exposures (absolute-only limit when there are fewer than 3 siblings). Not DQ-masked, because the archive flags much of a streak itself. |

Excluded exposures are **deleted from their `{pid}_{filter}/` directory at the end of a successful combination** (unless the settings file sets `overrides: {delete_excluded_raw: false}`, which keeps a complete raw record -- excluded files stay on disk and are simply not used) (so those directories hold exactly what was used; re-download from MAST if ever needed). A failed combination deletes nothing.

On the reference frame the streak test alone finds it (7.2 % vs a 1.1 % sibling median) and flags none of the other 17 exposures of that target. If *every* exposure of a filter is excluded (by you in the GUI or `pipeline_config.yaml`, or by the rules above) there is no valid data for that filter: `combine_filter` **removes the filter's reduced products** (everything directly in `HST/{filter}/`: mosaics, weights, context, scaled and green images, cutouts; the raw exposures in `{pid}_{filter}/` are kept), logs it in the target README, and `batch_runner.py` also deletes this target's colour stamps and RGB intermediates that include that filter. The target carries on with its other filters (their mosaics, stamp and compliance check are rebuilt without it). If **no** filter is left, no stamp is made and the tracker row is set to `bad_data` (note `NoGoodData: ...`); a later re-run with `--rerun` after including an exposure again processes it normally. A filter with only *some* exposures excluded is simply re-drizzled from the remaining ones.

## Combining proposals: alignment and TweakReg fallbacks

- **Alignment is per proposal, then proposal-to-proposal, then filter-to-filter.**
  - *Within a proposal* TweakReg ties the exposures together exactly as for a single-proposal run (sky sigma measured on that proposal's own frames).
  - *Between proposals of one filter* there are too few shared sources for a TweakReg fit, and the archive WCS is not uniformly good (e.g. one proposal's frames carry an *a posteriori* GSC242 fit while another's only an *a priori* GSC240 solution). `_align_proposals` drizzles each proposal on its own, measures the same-filter offset with **forced centroids** (sources selected on both proposals' mosaics, centroided in each; far fewer cosmic-ray pseudo-sources than independent detection in a shallow mosaic) with its standard error, and, if the offset is significant (>3σ and >5 mas) and well measured (≥12 sources), shifts the other proposals' exposures onto the reference proposal (the one with the highest *fraction* of exposures carrying an a posteriori archive WCS, ties broken by most exposures; if none has any, the one with most exposures). The shift is applied iteratively (≤3 passes), re-measured, and reverted if it did not help. Weak or insignificant measurements change nothing. On AGEL020613 the 16773 and 18479 F200LP frames differ by ≈43 mas in RA (≈0.85 output px, ~15σ).
  - *Ordering matters:* `_align_proposals` runs **twice** per filter: once on the raw archive-WCS mosaics *before* the first cosmic-ray pass, and again as a polish after TweakReg. The first cosmic-ray pass (`driz_cr`) builds its median over every proposal's exposures, so proposals about a pixel apart would otherwise have real stellar cores clipped and starve TweakReg of sources (an injected-offset test failed with NaN TweakReg fits exactly this way before the pre-alignment existed).
  - *Validated with known truth* (inject WCS offsets into real frames split into pseudo-proposals, run the real `combine_filter`, compare with the un-injected run): UV (3 pseudo-proposals, +70/−45 and −55/+30 mas injected) recovered each offset to ~3 mas and the final mosaic agrees with the clean one to 2.7/0.9 mas (711 matched sources); IR (single 200 s exposure shifted by +80/−50 mas) to ~9–18 mas. The fast synthetic version of these checks is `selftest.py`.
  - *Between filters* (`reconcile_target_astrometry`, general for any mix of filters: IR and/or UV/optical, any number of each, any camera). The reference is the filter whose raw exposures carry an a posteriori archive WCS (deepest such filter, except that a filter whose archive fit is much less certain than the best filter's — standard error `hypot(RMS_RA, RMS_DEC)/sqrt(NMATCHES)` from the raw headers more than 2× *and* more than 10 mas worse (`REF_FIT_ERR_FACTOR`, `REF_FIT_ERR_MIN_GAIN_MAS`) — is passed over: e.g. AGEL144149+144121A, where F140W's GSC242 fit (128 mas rms / 42 stars ≈ 20 mas, 3 exposures) loses to F606W's Gaia eDR3 fit (12 mas / 15 stars ≈ 3 mas, 2 exposures); checked against Gaia DR3 the raw frames are ~30 and ~5 mas off. This mostly makes F200LP rather than F140W the reference on GO-15867/16773 targets with a weak IR fit. A filter recording no fit statistics is never passed over; if none has an a posteriori WCS, the deepest filter overall and the README warns that absolute astrometry is untrusted). Every other filter, including F814W-style second UV filters and extra IR filters, is shifted onto it, using independent compact-source detection (deepened 8 → 6 → 5σ until ≥ 30 sources match) and an iterated correction (≤3 passes, reverted if no better). Forced centroiding was tried for this and rejected: across filters it moved by ~30 mas with its tuning parameters, because extended galaxies and arcs have a filter-dependent centre of light. Cross-filter agreement is good to roughly 10 mas (0.2 UV pixel), the systematic floor between the two estimators.
- **`combine_filter` is transactional:** a failed combination removes its own partial outputs and leaves the previous mosaic of that filter intact; the earlier mosaic is only replaced after the new one succeeds.
- **Two known drizzlepac failures are retried automatically** (and logged): a degenerate source-hull footprint (`MalformedPolygonError`, retried with chip footprints) and the xyxymatch output-buffer overflow on sparse fields (retried with `tolerance` 5 → 2 → 1 px). Any other error is raised unchanged.

## Astrometry & CR-rejection fixes

A 2026 audit of a diagnostic reduction of DESJ0206-0114 (GO-16773) found the first five defects below, producing a ~65-170 mas F140W↔F200LP misalignment and a cosmic-ray-ridden F200LP mosaic (F200LP has only 2 exposures, where AstroDrizzle's own median-based CR rejection is unreliable). Defects 6, 4b, 10 and 11 were found later, triaging real batch-processing failures. All are fixed in `pipeline_qc.py` and wired into `hst_reduction.py` / `config.py`. This section is the reference for what changed and why — all of these were silent failures (nothing errored, they just produced a slightly-wrong, CR-contaminated, or misaligned mosaic) except 4b, which produces the same silent-corruption risk as 4 but on a fit that *converges* onto garbage rather than failing outright.

| # | Defect | Fix |
|---|---|---|
| 1 | Reprojecting/aligning onto whichever filter's mosaic happens to be used as the display reference discards the only trustworthy absolute astrometry, if the two filters' independent WCS solutions disagree (one has a genuine *a posteriori* Gaia/GSC fit, the other doesn't) | `pipeline_qc.select_astrometric_reference()` reads the `WCSTYPE` keyword on the raw exposures (not a hardcoded "UV is always better" assumption) to pick a reference automatically, or raises `AmbiguousAstrometricReference` and refuses to proceed if it can't. `reconcile_target_astrometry()` then corrects the non-reference filter's native drizzled header in place via matched-source centroids, self-verifying that the correction actually reduced the residual before keeping it. |
| 2 | AstroDrizzle's `resetbits` defaults to `"4096"`, silently erasing cosmic-ray flags (archive's own + any written by a prior pass) if a later call uses that default | Already correct throughout this codebase (`resetbits=8192` used everywhere that must preserve bit 4096) — `pipeline_qc.assert_dq_flag_fraction()` adds a loud assertion after each drizzle call as a regression guard. |
| 3 | TweakReg's `imagefindpars` ignores the DQ array (`dqbits=""`) and source shape (`use_sharp_round=False`) by default, so cosmic rays get treated as candidate alignment sources | `dqbits` and `use_sharp_round=True` now set on every TweakReg call (the UV path previously excluded the wrong bit — `~8192`, which nothing sets — instead of `~4096`, where the real flags are); IR's `conv_width` fixed from 3.5 (tuned for well-sampled UVIS/ACS) to 2.5 (matches WFC3/IR's undersampled PSF). |
| 4 | `updatehdr=True` stamps the "aligned" WCSNAME onto an exposure even when its fit failed (too few matches) — drizzlepac sets `NaN` shifts internally but writes the header anyway | `pipeline_qc.check_shiftfile_for_nan()` parses the shiftfile after every TweakReg call and raises before that header ships. |
| 4b | A fit that *doesn't* fail can still be garbage: with the shared `tolerance=10.0` (loose, to tolerate real sub-pixel dithers) and a sparse source field, `xyxymatch` can pair noise peaks and "converge" with no NaNs — e.g. a real 2026-09-17 batch run matching two exposures of one visit at rot=359.96°, scale=1.0015, rms≈4.4 px, which should never have been accepted | `pipeline_qc.check_shiftfile_fit_quality()` runs after `check_shiftfile_for_nan()` on every IR TweakReg call and warns (does not yet raise — see its docstring) when rms/rotation/scale deviate from the sub-pixel, rot≈0, scale≈1 solution two exposures of one visit should produce. For a target this catches, lower `tweak_threshold` (and usually `tweak_minobj`) for that target specifically via `TWEAK_PARAM_OVERRIDES` in `config.py`. As of 2026-10-12 the IR default `tolerance` is 1.0 (was 10.0) and `SHIFTFILE_QC_RAISE = True` makes this check raise (target marked `failed`) instead of warning; set it to `False` to re-reduce an older target and merely inspect the fit — see the comment above that dict for two worked examples. |
| 5 | N=2 median-based `driz_cr` rejection degenerates to an average and can't reliably separate a cosmic ray from an undersampled point source | New `_uv_drizzle_n2()` path in `hst_reduction.py`, used automatically whenever a UV filter has exactly 2 exposures: (a) L.A.Cosmic in PSF-convolution mode (`astroscrappy`), (b) source protection via repeat detection between the two exposures, (c) `combine_type='minmed'` pinned explicitly, (d) pairwise rejection comparing the two exposures directly in the output frame, mapped back to detector coordinates via `drizzlepac.pixtopix`. |
| 6 | TweakReg's `computesig=True` default estimates sky sigma assuming raw counts; these images are count-rate (electrons/s), so the auto-estimate is inflated by ~√exptime, which can suppress real source detections | `pipeline_qc.compute_skysigma()` computes an empirical, DQ-masked sigma from the actual `*crclean.fits` frames and every TweakReg call passes it explicitly with `computesig=False` (`imagefindcfg` and `refimagefindcfg` alike — the reference image needs the same fix, not just the inputs). |
| 7 | `tweakback` replaced the exposures' archive WCS with a wrong starting solution: after TweakReg's tiny shift (<1 mas) the FLC/FLT frames were left displaced by 100+ mas from their archive WCS and relabelled `OPUS`, discarding an a posteriori Gaia/GSC fit where the archive had one (measured on AGEL020613's 16773 F200LP frames: +107/−49 and +133/−37 mas) | `hst_reduction._tweakback()` passes `origwcs` (the exposure's primary `WCSNAME` recorded before TweakReg) and `newname` explicitly; verified <1 mas from the archive WCS. **Targets reduced before this fix carry that displacement in their absolute astrometry (relative alignment between filters is unaffected because every filter was tied to the same mosaic).** |
| 8 | The N=2 path's pairwise output-frame rejection (Defect 5d) flagged nothing: `drizzlepac.pixtopix.tran` was called without the extension-qualified names it needs, returned coordinates in the billions, and no DQ bit was written, while the step still printed large "flagged" counts | Mapping now uses astropy WCS (output pixel → sky → chip pixel) and reports detector pixels actually flagged. Parameters re-tuned on real data (see `PAIRWISE_CR_DEFAULTS` in `config.py`): robust sigma, k=5, plus a shape-agnostic "bright in both exposures" protection. Cuts leftover cosmic-ray/hot-pixel artifacts by ~60% on F814W and F200LP with real-source flux preserved to ~0.2% and noise unchanged. Affects every 2-exposure UV filter. |
| 9 | Bright single-pixel "hot pixel / cosmic ray" specks in the drizzled science image sat in output pixels whose weight is EXACTLY zero (every contributing input pixel flagged) -- the drizzle product carries flux there. Measured on AGEL020613 F814W: ~1,000-1,700 such pixels with spikes of several e/s, and the more cosmic-ray flagging the more of them (they were the green dots in the colour stamp); they were invisible to a metric that excluded zero-weight pixels | `hst_reduction._finalize_mosaic` sets science to 0 wherever weight == 0 (weight map untouched, count logged in the target README). Bright spikes in the F814W mosaic: 1,815 (flagging inactive) / 2,087 (new flagging, unmasked) -> 429. Applies to every filter. |
| 10 | A filter whose raw WCS is only an *a priori* solution (e.g. a single UV exposure at GSC240) can sit **arcseconds** from an *a posteriori* infrared mosaic, far outside the matched-source search: nearest neighbours are the wrong sources, so the offset came back as `COULD NOT BE VERIFIED` (10 junk matches, 253 ± 207 mas on AGEL105100-055628A, whose real offset is 1.77") and the filters were left misaligned (this is why such targets needed the manual notebook reprojection) | `pipeline_qc.measure_coarse_offset()`: whole-field normalised cross-correlation (cosmic rays median-filtered out, background removed, ±4" window), accepted only if all-but-one of four independent quadrants agree. `reconcile_filter_astrometry()` tries it **only when the matched-source measurement is weak** (< 12 sources or error > 25 mas), applies it, and keeps it only if forced-centroid matching then finds ≥ 12 sources with error ≤ 25 mas and a residual under half the shift (otherwise it is reverted). AGEL105100-055628A: shift (−871, −1543) mas → 41 matched sources, residual 3 mas. On the four well-aligned targets of the same batch the coarse method returns ≤ 13 mas. Recorded as a README warning |
| 11 | Holes (value 0) at the centres of bright galaxies and stars in UV/optical mosaics, worst with a single exposure (AGEL105100-055628A F200LP: 431-, 340- and 329-pixel holes). The archive's reprocessed FLC files (calwf3 3.7.3; identical in a fresh MAST download) set DQ bit 4096 ("cosmic ray") on the *cores* of bright, smooth sources; a flagged pixel has zero weight and, with no other exposure to fill it, `_finalize_mosaic` writes 0 | `pipeline_qc.unflag_source_cores()`, called from `uv_drizzler` on the working copies (raw files never touched): a connected region of bit-4096 pixels is un-flagged when it is large (≥ 30 px), round (second-moment axis ratio ≤ 3) and bright (peak ≥ 10 sky sigmas); thin tracks and small hits stay flagged, and saturated / bad pixels keep their own flags (saturated star cores remain masked on purpose). Parameters: `config.CORE_PROTECTION_DEFAULTS` (settings `overrides: core_protection`, or `processing.uv_core_protection` per target). 45 regions / 5,623 px cleared on that exposure; the six largest holes are now filled (9-300 e/s). Counts are logged in the target README. **2026-11-12 addendum (faint cores / lone IR exposure):** the 30 px / 10 sigma rule left the cores of FAINT galaxies flagged, which showed as black holes inside faint sources on a single-exposure IR mosaic (AGEL001030-431515A F140W). Two additions: (a) `unflag_source_cores` also clears any round (axis ratio ≤ `faint_max_elongation`, 2.0) region of ≥ `faint_min_area_px` (10) px whatever its peak (`CORE_PROTECTION_DEFAULTS`; applies to every target that runs core protection); (b) `pipeline_qc.fill_flagged_pixels()`, used only for a LONE IR exposure, replaces the remaining only-bit-4096 pixels by the normalised-Gaussian mean of clean neighbours and clears the flag (logged as `lone exposure: N remaining ... replaced`). Pixels that also carry another DQ bit (e.g. 512 IR blobs, 32 unstable) stay masked, so a lone IR exposure keeps round ~15 px zero-weight patches where blobs fall |

New `config.py` blocks: `LACOSMIC_DEFAULTS`, `SOURCE_PROTECTION_DEFAULTS`, `PAIRWISE_CR_DEFAULTS` (all only used by the N=2 CR path); `TWEAK_PARAM_OVERRIDES` (Defect 4b, per-target IR TweakReg overrides keyed by `(proposal_id, objname)`).

Separately (not one of the audit's silent-corruption defects, just disk hygiene): every `AstroDrizzle()` call now passes `preserve=False`. Its default (`True`) backs up pristine copies of its inputs into `OrIg_files/` in the process's current working directory before modifying them — not under the target's own folder, under wherever you happened to launch the script from. Since every call here only ever touches `temp/` (a disposable copy of `raw_data/`, deleted at the end of a successful run), that backup is always redundant with the untouched original in `raw_data/`, and left unset it silently accumulates gigabytes of duplicate raw frames in your working directory, one `OrIg_files/` per target processed.

### Validating a target end-to-end

`acceptance_test.py` measures the numbers this audit cares about against an already-drizzled target:

```bash
python acceptance_test.py --main-dir /path/to/MAIN_DIR --target DESJ0206-0114 --proposal 16773 --camera WFC3
```

It reports, independently:
1. **Matched-source centroid** F140W↔F200LP residual (the primary, trusted measurement).
2. **Whole-frame cross-correlation** residual, as an independent cross-check — expect these two to disagree on sparse/CR-heavy fields; report the disagreement rather than picking whichever number looks better. An earlier version of the astrometric fix used *only* the cross-correlation method and it measured a ~19 arcsec "correction" on this exact target — three orders of magnitude too large — because a sparse, cosmic-ray-heavy field's whole-frame FFT correlation is dominated by CR/noise/edge structure rather than the handful of real sources. Matched-source centroids don't have that failure mode; keep the cross-correlation number as a sanity check, not the source of truth.
3. **F200LP CR-like detections** (DAOStarFinder, 5σ, sharpness > 0.8) in the full-depth mosaic.
4. **F200LP pixel σ** in the full-depth region.
5. **Aperture photometry vs. the per-pixel minimum of the two raw, unprocessed single-exposure drizzles** — a biased-low, CR-free flux floor. A real source should never fall below it.

Known limitation of check 5: it builds the flux floor from the *raw, untweaked* archive exposures, while the actual mosaic is built from *tweaked* (TweakReg-corrected) exposures. On DESJ0206-0114 this introduced its own ~100+ mas registration offset between the floor images and the real mosaic — enough to bias compact-source aperture photometry on its own, independent of any real CR-masking flux loss. Treat a "below floor" result from this check as inconclusive until the floor is rebuilt from the same tweaked exposures the real mosaic uses (not yet implemented — would need `_uv_drizzle_n2` to keep its post-tweakback FLC copies instead of deleting them with the rest of `temp/`).

### Interactive mode (`--interactive`)

Run step 2 with `--interactive` (or `-i`) to review drizzle settings without editing any file:

1. At the start of step 2 you're asked whether to review the IR (F140W) and/or UV drizzle parameters. Answering yes walks through each value (pixel scale, `final_pixfrac`, TweakReg `threshold`/`conv_width`/`searchrad`/`ylimit`, `driz_cr_scale`, `driz_cr_grow`) with the current default shown — press Enter to keep it, or type a new value. These overrides apply to every target for the rest of the run.
2. Before each target's drizzle runs, you're prompted `[Y]es / [n]o (skip) / [a]ll (stop asking) / [q]uit` — useful for skipping a known-bad target or bailing out early without killing the process.

Overrides made this way are for that run only. To change the defaults permanently, use `overrides: {ir_drizzle: ..., uv_drizzle: ...}` in your settings file.

---

## hst_products.py

Covers cutout creation, offset alignment, and postage stamp creation.

### Steps

| Step | Flag | What it does |
|---|---|---|
| 1 | `1` | Builds lenstronomy-ready HDF5 + FITS cutouts centred on target RA/Dec |
| 2 | `2` | Fits Sersic centroids in each band; writes `ra_shift`/`dec_shift` into cutout files |
| 3 | `3` | Makes grayscale, 2-colour, or 3-colour PNG postage stamps; respects `--target` for single-target output |

### Usage

```bash
# ── Full CSV (default) ─────────────────────────────────────────────────
# Run all three steps across every target in ACTIVE_TARGETS_CSV
python hst_products.py --parent-catalogue Parent_Catalogue.csv

# ── Single target already in the CSV ──────────────────────────────────
# All three steps
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A

# Postage stamps only
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A --steps 3

# ── Single target NOT yet in the CSV ──────────────────────────────────
# --ra and --dec are required; the script will prompt whether to append
# the target to the CSV for future full-CSV runs
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL999999+000000A --ra 12.345 --dec -45.678

# With optional redshifts
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL999999+000000A \
    --ra 12.345 --dec -45.678 --z-src 1.83 --z-def 0.45

# ── Override proposal ID without editing the settings file ────────────────────
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A --proposal-id 16773

# ── Preview cutout sizes before committing to a run ───────────────────
python hst_products.py --parent-catalogue Parent_Catalogue.csv --preview
python hst_products.py --parent-catalogue Parent_Catalogue.csv --target AGEL110725+245943A --preview
```

### CLI flags

| Flag | Default | Description |
|---|---|---|
| `--steps` | `123` | Steps to run, e.g. `"3"` for postage stamps only |
| `--target` | *(full CSV)* | Run only this AGEL target name |
| `--ra` | — | Target RA in decimal degrees — required if target is not in the CSV |
| `--dec` | — | Target Dec in decimal degrees — required if target is not in the CSV |
| `--z-src` | `None` | Source redshift (stored as `-1` if omitted) |
| `--z-def` | `None` | Deflector redshift (stored as `-1` if omitted) |
| `--proposal-id` | `active_proposal_id` from your settings | Use this proposal (and its `{pid}_targets.csv`) for this run |
| `--settings` | see [Settings file](#settings-file-pipeline_settingsyaml) | Path to `pipeline_settings.yaml` |
| `--preview` | `False` | Show cutout-size contact sheet; prompts before continuing |

### Postage stamp config CSV

`postage_stamp_config.csv` controls per-target appearance. Edit this file rather than the script.

| Column | Type | Description |
|---|---|---|
| `objname` | string | AGEL target name |
| `thumb_size_arcsec` | int | Thumbnail diameter in arcseconds (default 20) |
| `vmin_r … vmax_gray2` | float | The ten colour / grayscale limits used for the stamp (red, green, blue, and the two grayscale panels). **Edit them here** — the per-target `pipeline_config.yaml` only mirrors them. There are no built-in presets any more: a blank limit skips that target's stamp with an error, and a new row (or a target with no row) gets `config.DEFAULT_STAMP_CLIMS` |
| `skip` | bool | Set `True` to exclude a target from all postage-stamp output |

To add a new target not in the CSV, the script falls back to `thumb_size = 20` and `config.DEFAULT_STAMP_CLIMS`. Add a row to the CSV only when you need non-default values.

### Postage stamp layout

- **Upper left** (scalebar colour on a translucent opposing-colour box, `TARGET_BOX_ALPHA`): the AGEL name as `AGEL######+-######` (trailing `A`/`B` removed; a non-AGEL directory name such as `DESJ0206-0114` is rebuilt from the target's RA/Dec), then the redshifts beneath it. On grayscale stamps this appears on the left panel only.
- **Redshifts** come from the parent catalogue chosen with `--parent-catalogue`: the DR2 columns are used first, a value that exists only in the Spectral Observations Tally columns is used as a fallback (no marker is shown any more), and a redshift with no value is not printed at all. (`z_spec_SRC`/`z_spec_DE` are no longer used for stamps.)
- **Upper right:** filter names on opaque white boxes (`FILTER_BOX_ALPHA`).
- **Cosmetic fill (colour stamps only):** `_cosmetic_fill_copy` paints enclosed zero-weight patches (≤ 1,500 mosaic px; e.g. WFC3/IR blobs on a lone exposure) in the red and blue inputs with the smoothed surrounding light plus sky-matched noise, on temporary copies. Mosaics, weights, cutouts and the saved `_rgb_cube_L3` are never changed. Filled areas are not data: do not measure from the PNG. Grayscale stamps are not filled.
- **Filename:** `{objname}_{filters}_{thumb}arcs_image_L3_v.MM.DD.YYYY.png`, stamped with the creation date; remaking a stamp the same day overwrites it, a new day makes a new file.

### How the postage stamp type is chosen

- **1 filter found** → grayscale (two panels at different stretch)
- **2 filters found** → 2-colour RGB (IR = red, UV = blue, green = synthetic blend)
- **3+ filters found** → 3-colour RGB, channels from `RGB_CHANNEL_FILTERS` in `config.py` (default F140W = red, F606W/F814W = green, F200LP = blue)

---

## batch_runner.py

Drives a whole catalogue end to end — per target: stage raw data (reuse `HST_DATA_CACHE` if present, else download from MAST), `hst_reduction.py` steps 2-4 (drizzle/reproject/green), then `hst_products.py` steps 1+3 (cutouts + postage stamps; step 2, offset-fitting, is skipped by design for batch runs). Progress is tracked in `batch_processing_tracker.csv`, written after *every* target — not just at the end — so a crash, a `Ctrl-C`, or killing the process after target 40 of 80 loses nothing: the tracker already reflects targets 1-40, and the next invocation picks up at 41.

Proposal metadata (filters, camera) is derived from the `proposals:` list in your `pipeline_settings.yaml` — add a new proposal there.

### Usage

```bash
# 1. First time for a proposal (and again whenever the proposal's CSV gains
#    targets, e.g. an ongoing GAP program): add any new targets to the
#    tracker as 'pending' rows. Safe to re-run — only adds rows that don't
#    already exist; never touches an existing row's status.
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --seed

# 2. Process the next N pending targets (default 10). Re-run with the same
#    command to keep working through the queue.
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --batch-size 10
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 17307 --batch-size 10   # again, for the next 10
```

### CLI flags

| Flag | Default | Description |
|---|---|---|
| `--proposal` | *(required)* | Proposal ID — must appear in `ALL_PROPOSALS` |
| `--seed` | `False` | Add new targets from the proposal's CSV to the tracker as `pending` rows, then exit without processing anything |
| `--batch-size` | `10` | Number of `pending` targets to process this run |
| `--targets` | *(next pending)* | Comma-separated AGEL names: process exactly these tracker rows of `--proposal` (instead of the next `--batch-size` pending ones); non-pending rows are skipped unless `--rerun` |
| `--rerun` | `False` | With `--targets`: also redo rows that are already `complete` / `failed` / `bad_data` |
| `--settings` | see [Settings file](#settings-file-pipeline_settingsyaml) | Path to `pipeline_settings.yaml` |

### Re-running specific targets

```bash
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal 16773 --targets AGEL105100-055628A,AGEL140839+253104A --rerun
```

Before re-running a target, delete its previous outputs (its `HST/{filter}/` products, old `HST/{pid}_{filter}/` product files, RGB intermediates, `README.md`, and its stamps in `postage_stamp_dir`) so only the new results remain; never delete the raw exposures. Run it from an empty directory (TweakReg drops ancillary files in the current directory; `clean_mac_junk_recursive` removes only those created during the run).

### Handling a failure

A target that raises anywhere in the pipeline is caught, marked `status=failed` with the exception's type and message in `notes`, and the run continues to the next target rather than aborting the whole batch. To retry it: either re-run `batch_runner.py` after manually setting that row's `status` back to `pending`, or simply run `python batch_runner.py --proposal <id> --targets NAME1,NAME2 --rerun`.

Before retrying, read `notes` — it's the full exception message, and per [Astrometry & CR-rejection fixes](#astrometry--cr-rejection-fixes) and the diagnoses already recorded in `batch_processing_tracker.csv`, most recurring failures have a known cause and fix (sparse-field TweakReg matching → `TWEAK_PARAM_OVERRIDES`; a `NoOverlapError` → check the target's catalogue coordinates against your parent catalogue CSV and the raw exposure headers' `RA_TARG`/`DEC_TARG` before assuming the data itself is bad). If a failure turns out to be genuinely bad data (lost exposure, wrong-pointing visit) rather than something fixable, set `status` to a distinct value like `bad_data` instead of `pending`/`failed` and record why in `notes` — `batch_runner.py` only ever looks for exactly `pending`, so anything else is simply left alone and visible in the tracker as triaged.

---

## Typical full-pipeline run (new proposal)

```bash
# 1. In pipeline_settings.yaml: add the proposal's {proposal_id, filter, camera} entries under
#    `proposals:` and set `active_proposal_id`
#    Place {proposal_id}_targets.csv in MAIN_DIR

# 2. Seed the tracker, then download and reduce every target
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal {proposal_id} --seed
python batch_runner.py --parent-catalogue Parent_Catalogue.csv --proposal {proposal_id} --batch-size 20   # repeat until "No pending targets left"

# 3. Inspect drizzled outputs — check alignment and CR rejection for a sample of targets

```

Or, to run the two scripts directly instead (no tracker, no resumability — mainly useful for a single target or for debugging one step):

```bash
# 1. In pipeline_settings.yaml: add the proposal under `proposals:` and set `active_proposal_id`
#    Place {proposal_id}_targets.csv in MAIN_DIR

# 2. Download and reduce
python hst_reduction.py --parent-catalogue Parent_Catalogue.csv

# 3. Inspect drizzled outputs — check alignment and CR rejection for a sample of targets

# 5. Build cutouts, fit offsets, make stamps
python hst_products.py --parent-catalogue Parent_Catalogue.csv
```


---

## agel-data-compliance package

The AGEL file-naming rules (AGEL Data Guidelines) live in their own package, `agel-data-compliance` (checkout: `AGEL_data_compliance/`), separate from both the AGEL TOM and this pipeline, so all three use the identical checker. It reads only file *names*, never a TOM or database. Besides the pipeline's automatic check at the end of every target, you can run it by hand on anything:

```bash
agel-check /path/to/AGEL020613-011417A/HST        # or any files / directories; --help for options
```

The pipeline calls `agel_data_compliance.check_filename()` from `agel_compliance.py` (`.fits` → imaging, `.h5` → model, `.png` → figure/table) and writes PASS/WARN/FAIL plus any findings into the target README. The previous `paths.ageltom_dir` setting no longer exists; remove it from your settings file if present (it is reported as an unrecognised key and ignored).

## Where the shared files live

| File | Kind | Location |
|---|---|---|
| `config.py` | package defaults + settings loader | the pipeline package; holds no paths or dataset-specific entries |
| `pipeline_settings.yaml` | your run-level settings | **your working data directory** (not in the repo; git-ignored here) |
| `postage_stamp_config.csv`, `batch_processing_tracker.csv` | data about the dataset (this repo ships only stripped `*.example.csv` copies) | **your working data directory** by default (`main_dir`); created on first use; relocatable via `paths:` |
| `{pid}_targets.csv`, per-target `pipeline_config.yaml` and `README.md` | data / per-target | `main_dir` |

If you want the tracker kept in version control as a running log, point `paths.batch_tracker_csv` at a file inside a repository of your own.

- **Faint-core rule switch:** `uv_core_protection.faint_core_by_filter` in each target's `pipeline_config.yaml`, e.g. `{F140W: true, F606W: false}`. A filter that is not listed is automatic: ON for IR filters, OFF for UV/optical. Default `{}`. Only `faint_min_area_px` is affected; the original rule (>= 30 px, >= 10 sigma) is always on. `uv_drizzle.n2_lacosmic` (the two-exposure L.A.Cosmic path) is True by default for every filter; `config.UV_BAND_DEFAULTS` (per-filter drizzle overrides) is empty.
- **N=2 pairwise rejection:** every filter (F606W included) uses `PAIRWISE_CR_DEFAULTS`: `threshold_k` 5.0, robust MAD sigma, and protection of pixels more than 5 sigma in both exposures. `config.PAIRWISE_CR_BAND_DEFAULTS` can override this per filter but is empty; F606W used to be forced to k 4.0, plain sigma and no protection (the September values) until 2026-12-03. The step is "step 4" of the N=2 path in `hst_reduction._uv_drizzle_n2`; `target_config.n2_cr_params(objname, band)` resolves it.
- **Per-target changes:** a per-target yaml value overrides a default only if it differs from the default. `uv_drizzle.driz_cr_grow` (default 3) can likewise be lowered per target when grow 3 zero-weights the peak of a bright arc.
- **Pinning a position:** a hand-edited `target.coordinates` (or `target.redshifts`) block in a target's `pipeline_config.yaml` is kept only if its `source` is set to `user`; otherwise it is rewritten from the catalogue on every run. Priority for the stamp and cutout centre: pinned, then parent catalogue, then proposal CSV.
- **Postage-stamp cosmetic fill:** `hst_products._cosmetic_fill_copy` (interior zero-weight patches up to 1500 px painted from the surroundings; mosaics never changed) runs for colour stamps only. Single-filter greyscale stamps do not get it.
- **Raw layout:** raw exposures live only in `HST/{filter}/{pid}_{filter}/`.
- **Every setting:** see [`CONFIG_README.md`](CONFIG_README.md) for what each configuration key does and its code default.
