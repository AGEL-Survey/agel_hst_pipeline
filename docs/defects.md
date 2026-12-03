# Astrometry and cosmic-ray fixes (defect log)

A 2026 audit of a diagnostic reduction found a series of silent failures (nothing errored; the mosaic was merely misaligned,
cosmic-ray contaminated or slightly wrong). Later batch triage added more. The fixes live in `pipeline_qc.py` and are wired
into `hst_reduction.py` and `config.py`. Log lines and README entries use the "Defect N" labels below. Targets reduced before
a fix may still carry its effect (noted where known).

| # | Problem | Fix |
|---|---|---|
| 1 | Aligning onto whichever filter happened to be the display reference discarded the only trustworthy absolute astrometry when the filters' WCS solutions disagreed | `select_astrometric_reference()` reads `WCSTYPE` on the raw exposures to choose the reference (or raises `AmbiguousAstrometricReference`); `reconcile_target_astrometry()` corrects the other filters via matched-source centroids and checks that the residual actually fell |
| 2 | AstroDrizzle's default `resetbits="4096"` silently erases cosmic-ray flags | Already avoided everywhere (`resetbits=8192` where bit 4096 must survive); `assert_dq_flag_fraction()` guards each drizzle call |
| 3 | TweakReg ignored the DQ array and source shape, so cosmic rays became alignment sources; IR convolution width was tuned for UVIS / ACS | `dqbits` and `use_sharp_round=True` on every call; IR `conv_width` 2.5 |
| 4 | `updatehdr=True` stamped an "aligned" `WCSNAME` onto an exposure whose fit had failed (NaN shifts) | `check_shiftfile_for_nan()` parses the shift file after every TweakReg call and raises |
| 4b | A fit that does not fail can still converge on garbage (loose `tolerance`, sparse field) | `check_shiftfile_fit_quality()` after each IR fit; IR default `tolerance` 1.0; `shiftfile_qc_raise` makes it fatal. Per-target fixes via `tweak_param_overrides` |
| 5 | With N = 2 the median in `driz_cr` degenerates to an average and cannot separate a cosmic ray from an undersampled point source | `_uv_drizzle_n2()`: L.A.Cosmic, repeat-detection source protection, `minmed`, pairwise output-frame rejection |
| 6 | TweakReg's `computesig=True` assumes raw counts; these images are in e-/s, inflating sigma by about the square root of the exposure time | `compute_skysigma()` measures an empirical, DQ-masked sigma and every call passes it with `computesig=False` (for the reference image as well) |
| 7 | `tweakback` replaced the archive WCS with a displaced solution (100+ mas) relabelled `OPUS` | `_tweakback()` passes `origwcs` and `newname`; verified within 1 mas. **Targets reduced before this fix carry the displacement in absolute (not relative) astrometry** |
| 8 | The pairwise rejection mapped pixels with `pixtopix` incorrectly and flagged nothing while reporting large counts | Mapping via astropy WCS; reports detector pixels actually flagged; parameters re-tuned (robust sigma, k 5, both-bright protection) |
| 9 | Spikes sat in output pixels of exactly zero weight, where the drizzle product still carried flux | `_finalize_mosaic` zeroes the science image wherever weight is 0 |
| 10 | A filter with only an *a priori* WCS could sit arcseconds from the IR mosaic, outside the matched-source search | `measure_coarse_offset()` whole-field correlation (±4 arcsec), tried only when the matched-source result is weak and kept only if verification succeeds; recorded as a README warning |
| 11 | The archive sets the cosmic-ray bit on the cores of bright (and faint) smooth sources, leaving holes in single-exposure mosaics | `unflag_source_cores()` (bright round regions; plus the faint-core rule, IR only) and, for a lone IR exposure, `fill_flagged_pixels()`; see {doc}`reduction` |

The pairwise parameters were for a time split per filter (`PAIRWISE_CR_BAND_DEFAULTS`, F606W k 4 plain sigma) because k = 5
with robust sigma and protection looked over-aggressive on F606W; that table is now empty and every filter uses the generic values.
