# The graphical interface

```bash
cd /path/to/data                                  # where pipeline_settings.yaml lives
python /path/to/hst_pipeline/hst_gui.py
python /path/to/hst_pipeline/hst_gui.py --settings /path/to/pipeline_settings.yaml --parent-catalogue /path/to/Parent_Catalogue.csv
```

Needs Tkinter (bundled with python.org and conda Python; `sudo apt install python3-tk` on Debian / Ubuntu).

On launch the GUI opens a **start-up window** where you choose every location the pipeline needs: the settings file (Browse, or New to create one from the shipped example), the parent catalogue CSV, the data directory (per-target folders and `{pid}_targets.csv`), and optionally the cutout, postage-stamp, PSF-model and raw-data-cache folders plus the stamp-config and tracker CSVs (a blank optional field uses the default shown, e.g. `{data_directory}/postage_stamps`; paths inside the data directory are shown and saved as `{data_directory}/...`, so the settings file stays valid if the data move). Nothing is assumed about where your data live. On **Start** the choices are written into the `paths:` block of the settings file (comments kept; the previous file is copied to `pipeline_settings.yaml.bak_<time>`; keys you did not change are left untouched) and the GUI restarts with `--settings` and `--parent-catalogue`, so the command line and every command the GUI runs see the same paths. The window is pre-filled from the settings file and from your last session (`~/.hst_pipeline_gui.json`). Passing **both** `--settings` and `--parent-catalogue` skips the window.

The GUI is a thin layer over the files and command-line tools, so the GUI and the command line always agree. Nothing in
it is required to run the pipeline.

| Tab | What it does |
|---|---|
| **Batch** | The tracker as a filterable table; **Run next N pending**, **Run selected**, **Re-run selected**, **Remake stamps**, **Seed tracker**. Runs `batch_runner.py` / `hst_products.py` as subprocesses, each in a fresh empty working directory, and streams their status lines into a log pane; **Cancel** terminates the command |
| **Target** | (The left column has two sub-tabs: **Exposures** with the exposure table and its Exclude / Include / Re-reduce buttons, and **Stamp centre + reduction parameters**.) For one target: the coordinates the pipeline could use (pinned, parent catalogue, each proposal CSV) and which it does use, drawn on the reduced image with the brightest nearby peak; **Pin** buttons (edit only the three `coordinates` lines of `pipeline_config.yaml`); raw exposures marked used / EXCLUDED / header-rejected / accepted, with **Exclude selected from mosaic** / **Include selected again** buttons (write `exposure_screen.excluded_exposures` in `pipeline_config.yaml`; applied on the next re-reduction; the GUI warns first if this leaves a filter with no usable exposure, because that filter's reduced products are then removed and the row becomes `bad_data` if no filter is left); products; compliance; the latest stamp; buttons to remake the stamp, rebuild cutouts and stamp, or reprocess. The **Reduction parameters** box shows and saves back the driz_cr grow and scale, the N=2 L.A.Cosmic switch, pairwise k / robust sigma / protection / `band_defaults`, the bright-core protection (on/off and its thresholds), final pixfrac and cutout size (**Save parameters** or **Save + re-reduce**) |
| **Stamp tuner** | Colour limits, or the two greyscale panels' `gray1` / `gray2` limits, the `skip` flag and the stamp size, with an instant preview using the stamp's own linear stretch. **Save to config** changes only that target's row of `postage_stamp_config.csv`; **Save + remake stamp** also reruns the stamp step |
| **Settings** | Read-only view of the settings in force, including the code defaults |

**Safety.** Every file the GUI edits is copied to `{main_dir}/.gui_backups/` first (the newest 30 per file are kept); runs ask
for confirmation before rewriting a target's outputs; the complete output of each run is saved in `{main_dir}/gui_logs/`.
The GUI does not move raw data or query MAST. It edits only the parameters it lists; everything else in the per-target
config is edited in the yaml. Edit `pipeline_settings.yaml` in an editor and restart the GUI.
