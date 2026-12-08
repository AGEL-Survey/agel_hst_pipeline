# Changelog

## Unreleased
* `pipeline_config.yaml` and the per-target `README.md` now live in `{target}/HST/`. Files in the old place are moved there on the next run.
* Fix: cutouts stored the whole mosaic's weight map; it is now cropped to the same pixels as the image. Rebuild cutouts (`hst_products.py --steps 1`) to correct existing files.

## 0.1.0 — 2026-12-03
* First versioned release; this records the state of the pipeline at the time versioning began (see the git history for earlier changes).
* Per-filter, multi-proposal drizzled mosaics with proposal IDs, camera and data level in the file names.
* Exposure screening, astrometric preflight and alignment, resumable batch runner, Tk GUI, lenstronomy-ready cutouts and postage stamps.
* `__version__` in `config.py` and `batch_runner.py --version`.
