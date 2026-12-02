# How the pipeline works

Per target and per filter. All proposals of one filter are drizzled **together**; exposures from different cameras are
never combined. The camera is confirmed from the FITS headers (`INSTRUME` / `DETECTOR`), never guessed from the filter name.

## Stages

1. **Staging.** Raw exposures go into `HST/{filter}/{pid}_{filter}/`, copied from `HST_DATA_CACHE` if present, else
   downloaded from MAST (`batch_runner.py`). Calling `hst_reduction.py` directly always downloads.
2. **Exposure screen.** Zero exposure time, bad `EXPFLAG`, lost guide-star lock, streak / scattered-light frames and
   the manual exclude list are dropped and logged. If nothing survives, the target fails. See {doc}`reduction`.
3. **Drizzle.** The recipe depends on the detector type and on the number of exposures N in the filter:

| Filter type | N | What happens |
|---|---|---|
| IR (WFC3/IR, `_flt`) | 1 | Remaining archive-flagged (cosmic-ray bit) pixels are filled from clean neighbours; no TweakReg; AstroDrizzle only |
| IR | ≥ 2 | AstroDrizzle with a `driz_cr` pass, TweakReg alignment and tweakback, final drizzle; proposals tied to each other |
| UV / optical (ACS, WFC3-UVIS, `_flc`) | 1 | L.A.Cosmic plus a thin-track pass; sources vouched for by the IR mosaic are protected, so reduce the IR filter first; AstroDrizzle, no TweakReg |
| UV / optical | 2 | L.A.Cosmic, repeat-detection source protection, `driz_cr` with `minmed`, pairwise output-frame rejection, TweakReg, final drizzle (`n2_lacosmic` on) |
| UV / optical | ≥ 3 (or 2 with `n2_lacosmic` off) | Standard `driz_cr` + TweakReg + final drizzle |

   Output scale: 0.08 arcsec/pixel for IR, 0.05 for UV / optical. Bright round cores that the archive flags as cosmic
   rays are un-flagged first (the faint-core rule is on for IR only); see {doc}`reduction`.
4. **Cross-filter astrometry** (targets with two or more filters). A reference filter is chosen (best *a posteriori*
   Gaia / GSC archive fit, else the deepest); every other filter is shifted onto it by a coarse whole-field correlation
   (for offsets above about 0.1 arcsec, up to 4 arcsec) followed by a fine matched-source correction. Too few matches:
   no shift, with a README warning.
5. **Mosaic finalisation and data levels.** Zero-weight pixels are set to 0 in the science image. Products are named
   with all contributing proposal IDs, the camera and a level: `L1` one visit of one proposal, `L2` multi-visit or
   multi-proposal mosaic, `L3` derived products.
6. **Products.** UV mosaics reprojected onto the IR grid (`_scaled`), the synthetic green image and RGB cube, cutouts
   (HDF5 + FITS), the optional offset fit, and the postage stamp. See {doc}`products`.
7. **Bookkeeping.** The tracker row ends `complete`, `failed` (error in `notes`) or `bad_data`; the file names are checked
   with `agel-data-compliance`; the per-target `README.md` records everything that happened.

## Scripts and steps

`hst_reduction.py` steps (`--steps`, default `1234`):

| Step | What it does |
|---|---|
| 1 | Query MAST and download FLC / FLT files |
| 2 | Screen, align and drizzle each filter's exposures (all proposals together) into `HST/{filter}/`, then run the cross-filter astrometric reconciliation |
| 3 | Reproject UV / optical mosaics onto the IR pixel grid; write single-HDU `*_img_*` copies |
| 4 | Build the synthetic green channel, `green = sqrt(IR² + UV²)` |

`hst_products.py` steps (`--steps`, default `123`): 1 cutouts, 2 Sérsic centroid / offset fit (skipped in batch runs),
3 postage stamps. `batch_runner.py` runs reduction steps 2-4 then product steps 1 and 3 per target and records progress
in `batch_processing_tracker.csv` after every target.

Steps 3 and 4 of `hst_reduction.py` scan every directory under `MAIN_DIR`, not just the active proposal.
