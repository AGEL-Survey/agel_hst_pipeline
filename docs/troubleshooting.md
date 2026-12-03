# Troubleshooting and known limitations

## MAST downloads and proprietary data

`download()` queries MAST anonymously. That is enough for public data. New GO / GAP data is typically proprietary for
about a year; for it an anonymous query returns zero results without an error. The pipeline never calls
`astroquery.mast.Observations.login()`. If you need proprietary data, add that call yourself near the top of `download()`
in `hst_reduction.py`. Also check that `catalogue_objname` matches the MAST target name exactly.

## Behaviours that surprise people

- **The download step always prompts** (even without `--interactive`) with a blocking `input()`. With stdin closed it hangs:
  run interactively or use `--steps 234` and stage the raw data another way.
- **`hst_reduction.py` never uses `HST_DATA_CACHE`**; only `batch_runner.py` does.
- **`--preview` needs a display.**
- **Step ordering is not enforced.** Running a later step before an earlier one fails deep inside `reproject` or `aplpy` with
  a missing-file error.
- **Excluded raw frames are deleted by default** after a successful combination (`delete_excluded_raw`; see {doc}`reduction`).
- **A filter with every exposure excluded loses its reduced products** (raw kept), and a target with no filter left becomes `bad_data`; include an exposure again and re-run with `--rerun` (restore the raw file first if `delete_excluded_raw` removed it).
- **Pinned coordinates must say `source: user`**, otherwise the `target` block is rewritten from the catalogues on every run.
- **A per-target pairwise value equal to the generic default does not beat a per-filter default** unless
  `pairwise.band_defaults: false`.
- **The parent catalogue is required**: the command-line scripts stop with "No parent catalogue given" unless `--parent-catalogue CSV` is passed (the CSV needs `objname`, `RAJ2000`, `DECJ2000`). The GUI asks for it at launch.
- **The settings file is required** for the command-line scripts. Without one, `import config` still works (placeholder paths)
  so tests can run.
- **Stray directories in `MAIN_DIR`** are treated as targets by the reduction steps.
- Single-exposure UV / optical filters rely on the IR mosaic to vouch for sources: reduce the IR filter first.

## Triaging a failed target

Read `notes` in the tracker (the full exception) and the target `README.md` warnings first. Common causes:

| Symptom | Likely cause and fix |
|---|---|
| TweakReg fails or fits garbage on a sparse IR field | Lower `tweak_threshold` (and usually `tweak_minobj`) for that target in `processing.ir_tweak_overrides`; set `shiftfile_qc_raise: false` to re-reduce and merely inspect |
| `NoOverlapError` | Check the target's coordinates against the parent catalogue and the exposure headers' `RA_TARG` / `DEC_TARG` before assuming the data is bad |
| Every exposure of a filter excluded | Inspect the frames; if one is wrongly rejected add it to `accepted_exposures` with a reason |
| Filters visibly misaligned | Read the cross-filter section of the README; consider the coarse offset warning; verify with `acceptance_test.py` |
| Holes or black patches in a mosaic | Core protection settings (`uv_core_protection`, `faint_core_by_filter`) |
| White spots beside bright arcs in a two-exposure UV filter | Pairwise rejection too aggressive: `band_defaults`, `threshold_k`, `protect_min_nsigma`; or lower `driz_cr_grow` |
| Black holes at arc peaks | `driz_cr_grow` too high (zero-weights real peaks); lower it for that target |
| Genuinely bad data (lost exposure, wrong pointing) | Set the tracker row to `bad_data` with the reason in `notes` |

## Before re-running a target

Delete its previous outputs (the `HST/{filter}/` products, any old `{pid}_{filter}` product files, RGB intermediates, its
`README.md` and its stamps) so only new results remain. Never delete the raw exposures. Run from an empty directory.
