# Reduction details

The algorithms behind `hst_reduction.py` and `pipeline_qc.py`. Parameters are in {doc}`configuration`; the history of
why each safeguard exists is in {doc}`defects`.

## Exposure screen

Before a filter is combined (`layout.screen_exposures`), each raw exposure is checked. Excluded exposures are not
drizzled; each exclusion and its reason is printed, written to the target README and counted as a warning.

| Rule | Catches |
|---|---|
| `excluded_exposures` | Manual `{objname, rootname, reason}` list in the settings file or the target yaml |
| `EXPTIME` ≤ 0 | Lost integrations |
| `EXPFLAG` not in `expflag_allowed` (default `NORMAL`, `INDETERMINATE`) | Guide-star problems (`TDF-DOWN ...`), `EXCESSIVE DOWNTIME`, etc. `INDETERMINATE` means the archive could not determine the flag and is allowed |
| `FGSLOCK` in `fgslock_reject` (`COARSE`, `GYROS`, `UNKNOWN`) | Lost guide-star lock |
| Streak test (`data_quality_check`, `streak_*`) | Compromised frames with normal headers. f5 is the fraction of unmasked pixels more than `streak_nsigma` (5.0) robust sigma above sky. A frame is dropped when f5 exceeds both `streak_f5_absolute` (0.04) and `streak_f5_ratio` (3.0) times the median of the filter's other exposures; with fewer than `streak_min_siblings` (3) siblings, `streak_f5_absolute_alone` (0.10) alone decides |
| `accepted_exposures` | Frames the header rules would reject but you inspected and keep; each use is a README warning. EXPTIME and the streak test still apply |

If every exposure of a filter is excluded (by you or the rules), that filter has no valid data: its reduced products
(everything directly in `HST/{filter}/`) are **removed**, the raw exposures are kept, and the README records it. The batch
runner also deletes the colour stamps and RGB intermediates that include the filter and carries on with the target's other
filters. If no filter is left the target gets no stamp and its tracker row becomes `bad_data` (note `NoGoodData`). A filter
with only some exposures excluded is re-drizzled from the rest. By default (`delete_excluded_raw: true`) excluded frames
are **deleted** from `{pid}_{filter}/` after a successful combination, so those directories hold exactly what was used;
set `overrides: {delete_excluded_raw: false}` to keep a complete raw record. A combination that fails with an error deletes nothing.

## Combining proposals and filters

Alignment happens in three tiers: within a proposal, between proposals of one filter, then between filters.

- **Within a proposal:** TweakReg ties the exposures together (sky sigma measured empirically on that proposal's frames and
  passed with `computesig=False`; DQ and source shape are used so cosmic rays are not candidate sources). The IR default match
  `tolerance` is 1.0 px. Results are written back to the exposures with `tweakback`, preserving the original `WCSNAME`.
- **Between proposals of one filter (`_align_proposals`):** each proposal is drizzled alone and the same-filter offset is
  measured with forced centroids on sources selected in both mosaics. If significant (> 3σ and > 5 mas) and well measured
  (≥ 12 sources), the other proposals' exposures are shifted onto the reference proposal (the one with the highest fraction
  of exposures carrying an *a posteriori* archive WCS, else the most exposures), up to 3 passes, reverting if no better. It
  runs twice per filter: before the first cosmic-ray pass, so real stellar cores are not clipped by a median over
  mis-registered frames, and again as a polish after TweakReg.
- **Between filters (`reconcile_target_astrometry`):** works for any mix of IR and UV / optical filters, any number of each.
  The reference is the filter whose exposures carry an *a posteriori* archive WCS (Gaia / GSC), deepest first. A filter whose
  archive-fit standard error (`hypot(RMS_RA, RMS_DEC)/sqrt(NMATCHES)`) is more than 2x **and** more than 10 mas worse than the
  best (`REF_FIT_ERR_FACTOR`, `REF_FIT_ERR_MIN_GAIN_MAS`) is passed over. If no filter has an *a posteriori* WCS, the deepest
  is used and the README warns that absolute astrometry is untrusted. Every other filter is shifted onto it using
  independent compact-source detection (deepened 8 → 6 → 5σ until at least 30 sources match) and an iterated correction
  (up to 3 passes, reverted if no better). When the matched-source measurement is weak (fewer than 12 sources or an error
  above 25 mas), a coarse whole-field cross-correlation (±4 arcsec, cosmic rays median-filtered, all but one of four
  quadrants must agree) is tried first and kept only if matched-source verification then succeeds. Cross-filter agreement
  is good to roughly 10 mas.
- `combine_filter` is transactional (see {doc}`outputs`). Two known drizzlepac failures are retried automatically and logged:
  a degenerate source-hull footprint (`MalformedPolygonError`, retried with chip footprints) and the xyxymatch buffer
  overflow on sparse fields (retried with `tolerance` 5, 2, then 1 px). Any other error is raised unchanged.

## Cosmic-ray handling

### Archive flags and core protection

The archive sets DQ bit 4096 ("cosmic ray") on the cores of bright, smooth sources, which would leave holes. On the working
copies only (raw files are never touched), a connected flagged region is cleared when it is large, round and bright
(`core_protection`: at least 30 px, axis ratio at most 3.0, peak at least 10 sigma). The **faint-core rule** also clears any
round region (axis ratio at most 2.0) of at least 10 px regardless of brightness; it is on for IR filters and off for UV /
optical (`faint_core_by_filter`). Saturated and bad pixels keep their own flags.

### IR

- N = 1: remaining pixels flagged only with bit 4096 are replaced by a normalised-Gaussian mean of clean neighbours and the
  flag cleared; pixels that also carry another DQ bit stay masked. No TweakReg.
- N ≥ 2: `driz_cr` pass, TweakReg with the IR recipe, final drizzle.
- A TweakReg fit that does not fail can still be garbage; after every IR fit the shift file is checked (rms over 1 px,
  rotation over 0.1 deg, or scale off by over 1e-3). With `shiftfile_qc_raise: true` (default) this fails the target.

### UV / optical

- **N = 1** (`_uv_single_exposure_cr`): L.A.Cosmic in median mode (`uv_n1_cosmic_rays`), a pass for long thin tracks, and
  protection of sources that appear in another filter's mosaic of the same target (`protect_with_reference`). Reduce the
  IR filter first so that reference exists.
- **N = 2** (`_uv_drizzle_n2`, when `n2_lacosmic` is true): (1) L.A.Cosmic per exposure; (2) protection of sources detected
  in both exposures; (3) `driz_cr` with `combine_type='minmed'` and the configured `driz_cr_scale` / `driz_cr_grow`;
  (4) pairwise output-frame rejection: flag what one exposure has and the other lacks, at `threshold_k` sigma, mapped back
  to detector coordinates, with an optional both-bright protection. Per-filter pairwise values come from
  `PAIRWISE_CR_BAND_DEFAULTS` (F606W: k 4.0, plain sigma, no protection; other filters: k 5.0, robust MAD sigma, protect above
  5 sigma in both).
- **N ≥ 3:** standard `driz_cr`, TweakReg and final drizzle.

## Mosaic finalisation

`_finalize_mosaic` sets the science image to 0 wherever the weight is exactly 0 (the weight map is untouched; the count is
logged), because such pixels can carry spurious flux spikes. Every `AstroDrizzle` call passes `preserve=False`, so no
`OrIg_files/` backups accumulate in the working directory. Ancillary TweakReg files created by a drizzle call are cleaned from
the current directory afterwards (only files that call created).

## Interactive mode

`hst_reduction.py --steps 2 --interactive` walks through the drizzle parameters with the current values shown (Enter keeps
it) and asks before each target. It affects only that run; use `overrides:` in the settings file for permanent changes.

## Validating a target

`acceptance_test.py` reports, independently: the matched-source cross-filter residual (the trusted number), a whole-frame
cross-correlation residual (a sanity check that disagrees on sparse or cosmic-ray-heavy fields), cosmic-ray-like detections,
pixel sigma in the full-depth region, and aperture photometry against a per-pixel-minimum flux floor. Its flux-floor check is
built from untweaked exposures and is inconclusive when it falls below the floor. `selftest.py` covers the same logic with
synthetic data.
