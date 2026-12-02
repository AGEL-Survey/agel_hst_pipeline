# Products: cutouts and postage stamps

## Cutouts (`hst_products.py` step 1)

Lenstronomy-ready HDF5 and FITS cutouts per filter, centred on the lens position and sized by
`products.cutout_size_arcsec` (default 25). The pixel size is read from the mosaic's own WCS, never from a config, so a
cutout always matches the image it is cut from. Missing redshifts are stored as `-1`. A PSF from
`LENS_PROC_DIR/psf_model_{band}.h5` is used when present.

Step 2 (not run in batch mode) fits Sérsic centroids in each band and writes `ra_shift` / `dec_shift` into the cutout
files; `products.offset_num_dup` sets the number of repetitions of the 0.6 arcsec fitting stage.

## Postage stamps (step 3)

### Which type is made

| Filters found | Stamp |
|---|---|
| 1 | Greyscale, two panels at different stretch (left `gray1`, right `gray2`, normally harder) |
| 2 | Two-colour RGB (IR red, UV blue, green a synthetic blend) |
| 3 or more | Three-colour RGB; channels from `rgb_channel_filters` (default red F140W, green F606W then F814W, blue F200LP; the first filter a target has wins) |

### Layout

- Upper left: the AGEL name (`AGEL######+-######`, trailing `A` / `B` removed), then the source and deflector redshifts
  beneath it; on greyscale stamps this appears on the left panel only.
- Upper right: filter names on opaque white boxes.
- Redshifts come from the parent catalogue: DR2 columns first, Spectral Observations Tally values as a fallback; a
  redshift with no value is not printed.
- **Cosmetic fill (colour stamps only):** enclosed zero-weight patches of up to 1,500 mosaic pixels (for example WFC3/IR
  blobs on a lone exposure) are painted from the surrounding light plus sky-matched noise, on temporary copies. Mosaics,
  weights, cutouts and the saved RGB cube are never changed. Filled areas are not data: do not measure from the PNG.
  Greyscale stamps are not filled.
- The scalebar, label size and alpha constants live in `hst_products.py`.

### `postage_stamp_config.csv`

One row per target; edit it (or use the GUI's Stamp tuner) rather than the script.

| Column | Meaning |
|---|---|
| `objname` | Target name |
| `thumb_size_arcsec` | Stamp width in arcsec (default 20) |
| `skip` | `TRUE` excludes the target from stamp output |
| `vmin_r vmax_r vmin_g vmax_g vmin_b vmax_b` | Linear-stretch limits (e-/s per pixel) for colour stamps |
| `vmin_gray1 vmax_gray1 vmin_gray2 vmax_gray2` | Limits for the two greyscale panels of one-filter stamps |

A blank limit makes that target's stamp skip with an error. A target with no row gets `config.DEFAULT_STAMP_CLIMS` and a
20 arcsec width. The `target.postage_stamp` block in a target's `pipeline_config.yaml` is a read-only mirror of its row.

### File name and dating

`{objname}_{filters}_{thumb}arcs_image_L3_v.MM.DD.YYYY.png`. Remaking a stamp on the same day overwrites it; a new day makes
a new file. The target README keeps a dated `## Postage stamps` entry (a same-day remake overwrites that day's entry).
