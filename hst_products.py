"""
hst_products.py — HST science-products pipeline

Runs three steps in sequence using the drizzled data produced by hst_reduction.py:
  1. Cutouts      : build lenstronomy-ready HDF5 + FITS cutout files (nb 3)
  2. Offset fitter: fit Sersic centroids to measure inter-filter astrometric offsets,
                    write ra_shift / dec_shift back into the cutout files (nb 7)
  3. Postage stamps: make grayscale / 2-colour / 3-colour PNG thumbnails (nb 6)

Usage:
    python hst_products.py [--steps 123] [--target AGEL...] [--preview]
                           [--ra DEG] [--dec DEG] [--z-src Z] [--z-def Z]
                           [--proposal-id ID]

    --steps       string of step numbers to run (default: all, e.g. '23' skips cutouts)
    --target      run only this target (AGEL name); uses the full CSV if omitted
    --ra / --dec  coordinates in decimal degrees — required when --target is given and
                  the target is not already in the CSV
    --z-src       source redshift (optional, stored as -1 if omitted)
    --z-def       deflector redshift (optional, stored as -1 if omitted)
    --proposal-id override ACTIVE_PROPOSAL_ID from config.py for this run
    --preview     show a contact-sheet grid of proposed cutout sizes before running;
                  prompts for confirmation before proceeding

Single-target examples:
    # Target already in CSV
    python hst_products.py --target AGEL110725+245943A

    # Target not yet in CSV — provide coordinates directly
    python hst_products.py --target AGEL110725+245943A --ra 166.855 --dec 24.995

    # Same, and append the new target to the CSV for future runs
    # (the script will prompt interactively)
"""

import argparse
import collections
import datetime as _dt
import glob
import json
import math
import os
import re
from pathlib import Path
from typing import Optional, Tuple

import h5py
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.stats import sigma_clipped_stats
from astropy.visualization import simple_norm
from astropy.wcs import WCS

import config
from config import (
    ACTIVE_CAMERA,
    ACTIVE_FILTERS,
    ACTIVE_PROPOSAL_ID,
    ACTIVE_TARGETS_CSV,
    DATA_DIR,
    DEFAULT_CUTOUT_SIZE_ARCSEC,
    LENS_PROC_DIR,
    MAIN_DIR,
    OFFSET_NUM_DUP,
    PARENT_CATALOGUE_CSV,
    DEFAULT_STAMP_CLIMS,
    POSTAGE_STAMP_CONFIG_CSV,
    STAMP_CLIM_COLUMNS,
    POSTAGE_STAMP_DIR,
    PROPOSAL_CSVS,
    RGB_CHANNEL_FILTERS,
    drizzle_suffix,
    is_ir_filter,
    uv_entries,
)
import agel_compliance
import layout
import target_config as tcfg
import target_log as tlog
from agel_targets import read_stamp_config, float_or_none as _float_or_none, resolve_z as _resolve_z, target_coords

# ── Shared helpers ─────────────────────────────────────────────────────────────

def _load_hdf5_2d(path, dataset=None):
    with h5py.File(path, "r") as f:
        if dataset:
            arr = f[dataset][...]
            if arr.ndim != 2:
                raise ValueError(f"Dataset '{dataset}' is {arr.ndim}D, expected 2D")
            return np.asarray(arr, dtype="float64")
        for k in ("kernel", "psf", "psf_kernel", "data", "image"):
            if k in f and isinstance(f[k], h5py.Dataset) and f[k].ndim == 2:
                return np.asarray(f[k][...], dtype="float64")
        best = None; best_n = -1
        def walk(g):
            nonlocal best, best_n
            for name, obj in g.items():
                if isinstance(obj, h5py.Dataset) and obj.ndim == 2:
                    n = int(np.prod(obj.shape))
                    if n > best_n:
                        best, best_n = obj, n
                elif isinstance(obj, h5py.Group):
                    walk(obj)
        walk(f)
        if best is None:
            raise ValueError(f"No 2D dataset found in {path}")
        return np.asarray(best[...], dtype="float64")


def _load_fits_2d(path):
    with fits.open(path, memmap=False) as hdul:
        for h in hdul:
            if h.data is None:
                continue
            arr = np.asarray(h.data)
            if arr.ndim == 2:
                return arr.astype("float64")
    raise ValueError(f"{path} had no 2D image HDU")


def _load_psf_any(psf_path, dataset=None, normalize=False, ensure_odd=False, center_peak=False):
    if psf_path is None:
        return None
    p = str(psf_path).lower()
    if p.endswith((".fits", ".fit", ".fz")):
        psf = _load_fits_2d(psf_path)
    elif p.endswith((".h5", ".hdf5")):
        psf = _load_hdf5_2d(psf_path, dataset=dataset)
    else:
        raise ValueError(f"Unsupported PSF format: {psf_path}")
    if ensure_odd:
        ny, nx = psf.shape
        if ny % 2 == 0 or nx % 2 == 0:
            psf = np.pad(psf, ((0, ny % 2 == 0), (0, nx % 2 == 0)), mode="constant")
    if center_peak:
        try:
            from scipy.ndimage import fourier_shift
            yy, xx = np.unravel_index(np.nanargmax(psf), psf.shape)
            cy, cx = (np.array(psf.shape) - 1) / 2.0
            shift = (cy - yy, cx - xx)
            psf = np.fft.ifftn(fourier_shift(np.fft.fftn(psf), shift)).real
        except Exception:
            pass
    if normalize:
        s = np.nansum(psf)
        if not np.isfinite(s) or s == 0:
            raise ValueError("PSF sum is zero/NaN; cannot normalize.")
        psf = psf / s
    return psf


def _load_weight_any(weight_path, dataset=None):
    if weight_path is None:
        return None
    p = str(weight_path).lower()
    if p.endswith((".fits", ".fit", ".fz")):
        return _load_fits_2d(weight_path)
    elif p.endswith((".h5", ".hdf5")):
        return _load_hdf5_2d(weight_path, dataset=dataset)
    else:
        raise ValueError(f"Unsupported weight format: {weight_path}")


def _read_cd_or_pc(header, force_pc=False):
    def has_cd(h): return all(k in h for k in ("CD1_1","CD1_2","CD2_1","CD2_2"))
    def has_pc(h): return all(k in h for k in ("PC1_1","PC1_2","PC2_1","PC2_2")) and ("CDELT1" in h and "CDELT2" in h)
    if (not force_pc) and has_cd(header):
        return float(header["CD1_1"]), float(header["CD1_2"]), float(header["CD2_1"]), float(header["CD2_2"])
    elif has_pc(header):
        c1, c2 = float(header["CDELT1"]), float(header["CDELT2"])
        return (c1*float(header["PC1_1"]), c1*float(header["PC1_2"]),
                c2*float(header["PC2_1"]), c2*float(header["PC2_2"]))
    else:
        raise ValueError("No CD or PC*CDELT found in header.")


def _build_transform(CD1_1, CD1_2, CD2_1, CD2_2):
    return np.array([[CD1_1, CD1_2],[CD2_1, CD2_2]], float) * 3600.0


def _centered_frame_ra_dec(nx, ny, A):
    dra, ddec = A.dot(np.array([int(nx/2), int(ny/2)], float))
    return -float(dra), -float(ddec)


def _estimate_background_rms(data, sigma=3.0, maxiters=5):
    _, _, std = sigma_clipped_stats(data, sigma=sigma, maxiters=maxiters, grow=False)
    return float(std)


def _resolve_center(header, wcs, center_ra=None, center_dec=None, center_x=None, center_y=None):
    if center_x is not None and center_y is not None:
        return float(center_x), float(center_y)
    if center_ra is not None and center_dec is not None:
        x, y = wcs.world_to_pixel_values(center_ra, center_dec)
        return float(x), float(y)
    nx, ny = int(header.get("NAXIS1")), int(header.get("NAXIS2"))
    return float(nx/2.0), float(ny/2.0)


def _size_from_arcsec(size_arcsec, A):
    eff = float(np.sqrt(np.linalg.det(A.T @ A)) / np.sqrt(2.0))
    if not np.isfinite(eff) or eff <= 0:
        eff = float(np.median(np.abs(A)))
    return max(8, int(np.round(size_arcsec / eff)))

# ── Cutout preview ────────────────────────────────────────────────────────────

def _mosaic_pixel_scale(fits_path):
    """Pixel scale (arcsec/pixel) of a mosaic, read from its own WCS -- so a cutout is always
    sized for the image it is cut from, whatever settings produced that mosaic."""
    from astropy.wcs.utils import proj_plane_pixel_scales
    with fits.open(fits_path) as hdul:
        hdu = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
        return float(np.mean(proj_plane_pixel_scales(WCS(hdu.header)))) * 3600.0


def preview_cutouts(targets_df, proposal_id, filters, camera, cutout_size_arcsec=None):
    """
    Display a contact-sheet grid showing the proposed cutout box (red) overlaid
    on a thumbnail of the drizzled science image for every target.

    Use this to verify that DEFAULT_CUTOUT_SIZE_ARCSEC is appropriate before
    committing to a full batch run. Adjust the value in config.py if any targets
    look too tight or too generous, then re-run the preview to confirm.
    """
    # cutout_size_arcsec=None -> each target's own size from its pipeline_config.yaml
    # (products.cutout_size_arcsec; the config.py default if it has no file yet)

    # Collect targets that have a science file on disk
    entries = []
    for _, row in targets_df.iterrows():
        object_name = row['objname']
        if object_name.endswith('B'):
            continue
        tcfg.ensure(object_name, MAIN_DIR)           # per-target config (cutout size, pinned coordinates)
        ra_t, dec_t, _src = target_coords(object_name, row)
        for band in filters:
            prod = layout.find_product(MAIN_DIR / object_name, band, object_name)
            if prod is not None and prod.sci.exists():
                entries.append((object_name, band, float(ra_t or 0), float(dec_t or 0), str(prod.sci),
                                cutout_size_arcsec if cutout_size_arcsec is not None
                                else tcfg.cutout_size_arcsec(object_name)))
                break  # one band per target is enough for the preview
        else:
            print(f"  [preview] No science FITS found for {object_name} — skipped")

    if not entries:
        print("No science FITS files found. Run the drizzle step first.")
        return

    n = len(entries)
    ncols = min(4, n)
    nrows = math.ceil(n / ncols)

    fig, axes = plt.subplots(nrows, ncols, figsize=(4.5 * ncols, 4.5 * nrows),
                             squeeze=False)

    for idx, (object_name, band, ra_deg, dec_deg, fits_path, cutout_size_arcsec) in enumerate(entries):
        ax = axes[idx // ncols][idx % ncols]

        try:
            pix_scale = _mosaic_pixel_scale(fits_path)       # from the mosaic's own WCS
            box_pix   = cutout_size_arcsec / pix_scale
            with fits.open(fits_path) as hdul:
                hdu = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
                w   = WCS(hdu.header)
                cx, cy = w.world_to_pixel(SkyCoord(ra_deg * u.deg, dec_deg * u.deg))
                cx, cy = float(cx), float(cy)

                # Extract a region 1.6× the cutout size to give context around the box
                pad    = int(box_pix / 2 * 1.6)
                ny, nx = hdu.data.shape
                x0, x1 = max(0, int(cx) - pad), min(nx, int(cx) + pad)
                y0, y1 = max(0, int(cy) - pad), min(ny, int(cy) + pad)
                region = np.array(hdu.data[y0:y1, x0:x1], dtype=float)

            norm = simple_norm(region, stretch='sqrt', percent=99.5)
            ax.imshow(region, norm=norm, cmap='gray', origin='lower')

            # Draw the proposed cutout box in the thumbnail's coordinate space
            half  = box_pix / 2
            rect_x = (cx - x0) - half
            rect_y = (cy - y0) - half
            ax.add_patch(patches.Rectangle(
                (rect_x, rect_y), box_pix, box_pix,
                linewidth=1.5, edgecolor='red', facecolor='none'))
            ax.plot(cx - x0, cy - y0, 'r+', markersize=10, markeredgewidth=1.5)
            ax.set_title(f'{object_name}\n{band}  |  {cutout_size_arcsec:.0f}"',
                         fontsize=7, pad=3)

        except Exception as exc:
            ax.text(0.5, 0.5, f'{object_name}\nError loading:\n{exc}',
                    transform=ax.transAxes, ha='center', va='center',
                    fontsize=6, color='red')

        ax.axis('off')

    # Hide any unused grid cells
    for idx in range(n, nrows * ncols):
        axes[idx // ncols][idx % ncols].set_visible(False)

    fig.suptitle(
        'Cutout preview  —  proposed size per target (red box; products.cutout_size_arcsec)\n'
        "Edit a target's pipeline_config.yaml (or DEFAULT_CUTOUT_SIZE_ARCSEC in config.py), then re-run --preview.",
        fontsize=10)
    plt.tight_layout()
    plt.show()


# ── Step 1: Build cutouts ──────────────────────────────────────────────────────

def build_cutout_h5(
    fits_path, output_h5,
    size_pixels=None, size_arcsec=None,
    center_ra=None, center_dec=None, center_x=None, center_y=None,
    psf_path=None, weight_path=None,
    psf_normalize=False, psf_ensure_odd=False, psf_center_peak=False,
    background_rms=None, exposure_time=None,
    force_pc=False, overwrite=False,
    save_fits_with_header=False,
    z_src=None, z_def=None,
):
    if size_pixels is None and size_arcsec is None:
        raise ValueError("Specify either size_pixels or size_arcsec.")

    with fits.open(fits_path, memmap=False) as hdul:
        hdu = next(h for h in hdul if (h.data is not None and h.data.ndim == 2))
        header = hdu.header
        img = np.asarray(hdu.data).astype("float64")
        w = WCS(header)
        CD1_1, CD1_2, CD2_1, CD2_2 = _read_cd_or_pc(header, force_pc=force_pc)
        A = _build_transform(CD1_1, CD1_2, CD2_1, CD2_2)
        cx, cy = _resolve_center(header, w, center_ra, center_dec, center_x, center_y)
        if size_pixels is None:
            size_pixels = _size_from_arcsec(size_arcsec, A)
        cut = Cutout2D(img, (cx, cy), size=(int(size_pixels), int(size_pixels)), wcs=w, mode="trim", copy=True)
        data = cut.data.astype("float64")
        ny, nx = data.shape
        ra0, dec0 = _centered_frame_ra_dec(nx, ny, A)
        bkg = float(background_rms) if background_rms is not None else _estimate_background_rms(data)
        exptime = float(exposure_time) if exposure_time is not None else float(header.get("EXPTIME", 1.0))
        kernel_psf = _load_psf_any(psf_path, normalize=psf_normalize, ensure_odd=psf_ensure_odd, center_peak=psf_center_peak)
        weight_map = _load_weight_any(weight_path)
        if weight_map is not None:                       # same pixels as the image cutout
            if weight_map.shape != img.shape:
                raise ValueError(f"weight map {weight_map.shape} does not match the image {img.shape}: {weight_path}")
            weight_map = Cutout2D(weight_map, (cx, cy), size=(int(size_pixels), int(size_pixels)),
                                  mode="trim", copy=True).data

    out_path = Path(output_h5)
    if (not overwrite) and out_path.exists():
        raise FileExistsError(f"{output_h5} exists. Set overwrite=True.")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with h5py.File(out_path, "w") as f:
        f.create_dataset("image_data",        data=data,                             dtype="float64")
        f.create_dataset("background_rms",    data=np.array(bkg,     dtype="float64"))
        f.create_dataset("exposure_time",     data=np.array(exptime,  dtype="float64"))
        f.create_dataset("ra_at_xy_0",        data=np.array(ra0,      dtype="float64"))
        f.create_dataset("dec_at_xy_0",       data=np.array(dec0,     dtype="float64"))
        f.create_dataset("transform_pix2angle", data=A,               dtype="float64")
        f.create_dataset("z_spec_SRC",        data=np.array(z_src if z_src is not None else -1.0, dtype="float64"))
        f.create_dataset("z_spec_DE",         data=np.array(z_def if z_def is not None else -1.0, dtype="float64"))
        if kernel_psf is not None:
            f.create_dataset("kernel_psf",    data=kernel_psf,        dtype="float64")
        if weight_map is not None:
            f.create_dataset("weight_map",    data=weight_map,        dtype="float64")
        meta = {
            "source_fits": os.path.abspath(fits_path),
            "size_pixels": int(size_pixels),
            "CD_matrix_deg_per_pix": [CD1_1, CD1_2, CD2_1, CD2_2],
            "transform_pix2angle_arcsec": A.tolist(),
            "background_rms_method": "sigma_clipped_stats" if background_rms is None else "user_provided",
            "exptime_source": "FITS[EXPTIME]" if exposure_time is None else "user_provided",
            "psf_attached": kernel_psf is not None,
            "weight_attached": weight_map is not None,
            "z_spec_SRC": float(z_src) if z_src is not None else None,
            "z_spec_DE":  float(z_def) if z_def is not None else None,
        }
        f.create_dataset("meta", data=json.dumps(meta))

    if save_fits_with_header:
        with fits.open(fits_path, memmap=False) as hduL1:
            h2 = next(h for h in hduL1 if (h.data is not None and h.data.ndim == 2))
            w2 = WCS(h2.header)
            cut2 = Cutout2D(h2.data, (cx, cy), size=(int(size_pixels), int(size_pixels)), wcs=w2, mode="trim", copy=True)
        hdr = cut2.wcs.to_header()
        hdr["SIZE_PIX"] = (int(size_pixels), "cutout size in pixels")
        hdr["CEN_RA"]   = (center_ra,  "cutout center RA (deg)")
        hdr["CEN_DEC"]  = (center_dec, "cutout center Dec (deg)")
        hdr["CD1_1"]    = (CD1_1, "CD matrix [0,0] (deg/pix)")
        hdr["CD1_2"]    = (CD1_2, "CD matrix [0,1] (deg/pix)")
        hdr["CD2_1"]    = (CD2_1, "CD matrix [1,0] (deg/pix)")
        hdr["CD2_2"]    = (CD2_2, "CD matrix [1,1] (deg/pix)")
        hdr["LNS_RA0"]  = (ra0,  "lenstronomy ra_at_xy_0 (arcsec)")
        hdr["LNS_DE0"]  = (dec0, "lenstronomy dec_at_xy_0 (arcsec)")
        hdr["EXPTIME"]  = (exptime, "exposure time (s)")
        hdr["BKG_RMS"]  = (float(bkg), "background RMS (image units)")
        if z_src is not None:
            hdr["Z_SRC"] = (float(z_src), "source z_spec")
        if z_def is not None:
            hdr["Z_DEF"] = (float(z_def), "deflector z_spec")
        fits_name = str(out_path.with_suffix(".fits"))
        hdu_list = [fits.PrimaryHDU(data=data, header=hdr),
                    fits.ImageHDU(data=A.astype("float64"), name="PIX2ANG")]
        if kernel_psf is not None:
            hdu_list.append(fits.ImageHDU(data=kernel_psf.astype("float64"), name="PSF"))
        if weight_map is not None:
            hdu_list.append(fits.ImageHDU(data=weight_map.astype("float64"), name="WHT"))
        fits.HDUList(hdu_list).writeto(fits_name, overwrite=True)

    return str(out_path)


def run_step1(targets, proposal_id, filters, camera):
    """Build lenstronomy-ready cutouts of each filter's COMBINED mosaic (all
    proposals), centred on the lens position from the parent catalogue (the HST
    CSV position is only a fallback: it can be the field-of-view centre)."""
    print("\n=== STEP 1: Build cutouts ===")
    for row in targets:
        object_name = row['objname']
        if object_name.endswith('B'):
            continue

        tlog.begin(object_name, MAIN_DIR, entry_point='hst_products.py (step 1)',
                   proposal_id=proposal_id, filters=filters, camera=camera)
        ra_deg, dec_deg, coord_src = target_coords(object_name, row)
        z_def, z_src = _resolve_z(row)
        pinned_z = tcfg.user_redshifts(object_name)          # redshifts pinned in pipeline_config.yaml
        if pinned_z is not None:
            z_def, z_src = pinned_z
        cutout_arcsec = tcfg.cutout_size_arcsec(object_name)
        if ra_deg is None:
            print(f"  {object_name}: no coordinates available — skipping")
            tlog.warn(object_name, 'cutouts skipped: no coordinates in the parent catalogue or HST CSV')
            continue

        for band in filters:
            prod = layout.find_product(MAIN_DIR / object_name, band, object_name)
            if prod is None or not prod.sci.exists():
                print(f"  {object_name} {band}: science FITS not found — skipping")
                tlog.warn(object_name, f'{band}: science mosaic not found -- cutout skipped')
                continue
            fits_path   = str(prod.sci)
            # pixel scale from the mosaic's own WCS: the cutout always matches the image it is cut from
            pix_scale = _mosaic_pixel_scale(fits_path)
            output_h5   = str(prod.path('cutout_h5'))
            weight_path = str(prod.wht)
            psf_path    = LENS_PROC_DIR / f"psf_model_{band}.h5"

            sc = SkyCoord(ra_deg * u.deg, dec_deg * u.deg)
            size_pixels = cutout_arcsec / pix_scale

            print(f"  {object_name} {band}: building cutout ({cutout_arcsec}\") centred on "
                  f"{sc.ra.deg:.5f}, {sc.dec.deg:+.5f} ({coord_src})")
            build_cutout_h5(
                fits_path, output_h5,
                size_pixels=size_pixels, size_arcsec=cutout_arcsec,
                center_ra=sc.ra.deg, center_dec=sc.dec.deg,
                psf_path=str(psf_path) if psf_path.exists() else None,
                weight_path=weight_path if Path(weight_path).exists() else None,
                overwrite=True, save_fits_with_header=True,
                z_src=z_src, z_def=z_def,
            )
            sec = f'{band} (PIDs {"+".join(prod.pids)}) — cutout (step 1)'
            tlog.set_items(object_name, sec, camera=prod.camera, cutout_size_arcsec=cutout_arcsec,
                           cutout_size_pixels=int(size_pixels), pixel_scale_arcsec=pix_scale,
                           center_ra_dec_deg=f'{sc.ra.deg:.6f}, {sc.dec.deg:+.6f}',
                           center_source=coord_src,
                           z_source=z_src if z_src is not None else 'n/a (stored as -1)',
                           z_deflector=z_def if z_def is not None else 'n/a (stored as -1)')
            tlog.set_item(object_name, sec, 'Science image', f'{prod.dir.name}/{prod.sci.name}')
            tlog.set_item(object_name, sec, 'Weight map',
                          Path(weight_path).name if Path(weight_path).exists() else 'none found')
            tlog.set_item(object_name, sec, 'PSF model',
                          psf_path.name if psf_path.exists() else f'none found at {psf_path}')
            tlog.set_item(object_name, sec, 'Output cutout', f'{prod.dir.name}/{Path(output_h5).name} (+ .fits)')
            if not psf_path.exists():
                tlog.warn(object_name, f'{band}: no PSF model {psf_path.name} in LENS_PROC_DIR '
                                       '-- cutout built without a PSF')
            if not Path(weight_path).exists():
                tlog.warn(object_name, f'{band}: no weight map found -- cutout built without one')

# ── Step 2: Offset fitter ──────────────────────────────────────────────────────

def _cutout_paths(object_name, band):
    """(h5 path, fits path) of a band's cutout, or (None, None) if no mosaic exists."""
    prod = layout.find_product(DATA_DIR / object_name, band, object_name)
    if prod is None:
        return None, None
    return prod.path('cutout_h5'), prod.path('cutout_fits')


def _import_data(object_name, band):
    data_file, _ = _cutout_paths(object_name, band)
    if data_file is None or not data_file.exists():
        return None, None, None

    with h5py.File(data_file, 'r') as f:
        kwargs_data = {
            'image_data':        f['image_data'][()],
            'background_rms':    f['background_rms'][()],
            'noise_map':         None,
            'exposure_time':     f['exposure_time'][()],
            'ra_at_xy_0':        f['ra_at_xy_0'][()],
            'dec_at_xy_0':       f['dec_at_xy_0'][()],
            'transform_pix2angle': f['transform_pix2angle'][()],
        }

    psf_path = LENS_PROC_DIR / f"psf_model_{band}.h5"
    if psf_path.exists():
        with h5py.File(psf_path, 'r') as f:
            kernel = f['kernel_point_source'][()]
        kwargs_psf = {
            'psf_type': "PIXEL",
            'kernel_point_source': kernel,
            'kernel_point_source_init': kernel,
        }
    else:
        print(f"  [WARN] No PSF found for {band}")
        kwargs_psf = None

    return kwargs_data, kwargs_psf, None


def _process_lens(kwargs_data, kwargs_psf, kwargs_mask, radius, x_offset, y_offset):
    from lenstronomy.Data.coord_transforms import Coordinates
    from lenstronomy.Util import mask_util
    import lenstronomy.Util.util as util
    from lenstronomy.Util.util import array2image

    ra_at_xy_0      = kwargs_data['ra_at_xy_0']
    dec_at_xy_0     = kwargs_data['dec_at_xy_0']
    transform_pix2angle = kwargs_data['transform_pix2angle']
    coords = Coordinates(transform_pix2angle, ra_at_xy_0, dec_at_xy_0)
    data_cutout = kwargs_data['image_data']
    numPix = len(data_cutout)
    lens_center_ra, lens_center_dec = coords.map_pix2coord(numPix/2, numPix/2)

    x_coords, y_coords = coords.coordinate_grid(numPix, numPix)
    mask_outer = mask_util.mask_center_2d(
        lens_center_ra + x_offset, lens_center_dec + y_offset, radius,
        util.image2array(x_coords), util.image2array(y_coords))
    mask = 1 - mask_outer

    if kwargs_mask is not None:
        provided = np.abs(np.asarray(kwargs_mask) - 1)
        mask *= provided.flatten()
    mask = np.clip(mask, 0, 1)
    return array2image(mask)


def _fit_perturber(object_name, band, camera, kwargs_data, kwargs_psf, mask,
                   x_offset, y_offset, bound=0.5):
    import seaborn as sns
    from lenstronomy.Workflow.fitting_sequence import FittingSequence
    from lenstronomy.Plots.model_plot import ModelPlot

    kwargs_numerics = {'supersampling_factor': 1}
    kwargs_likelihood = {'check_bounds': True, 'image_likelihood_mask_list': [mask]}
    multi_band_list = [[kwargs_data, kwargs_psf, kwargs_numerics]]
    kwargs_data_joint = {'multi_band_list': multi_band_list, 'multi_band_type': 'multi-linear'}
    kwargs_model = {'lens_light_model_list': ['SERSIC_ELLIPSE']}

    fixed_ll = [{'n_sersic': 4.}]
    init_ll  = [{'R_sersic': .1, 'n_sersic': 4, 'e1': 0, 'e2': 0,
                 'center_x': x_offset, 'center_y': y_offset}]
    sigma_ll = [{'n_sersic': 0.5, 'R_sersic': 0.2, 'e1': 0.1, 'e2': 0.1,
                 'center_x': 0.5, 'center_y': 0.5}]
    lower_ll = [{'e1': -0.5, 'e2': -0.5, 'R_sersic': 0.01, 'n_sersic': 0.5,
                 'center_x': x_offset - bound, 'center_y': y_offset - bound}]
    upper_ll = [{'e1': 0.5, 'e2': 0.5, 'R_sersic': 10, 'n_sersic': 8,
                 'center_x': x_offset + bound, 'center_y': y_offset + bound}]

    kwargs_params = {'lens_light_model': [init_ll, sigma_ll, fixed_ll, lower_ll, upper_ll]}
    fitting_seq = FittingSequence(kwargs_data_joint, kwargs_model, {}, kwargs_likelihood, kwargs_params)
    fitting_seq.fit_sequence([['PSO', {'sigma_scale': 1., 'n_particles': 100, 'n_iterations': 50}]])
    result = fitting_seq.best_fit()

    ll = result['kwargs_lens_light'][0]
    return ll['n_sersic'], ll['R_sersic'], ll['center_x'], ll['center_y']


def _offset_fitter(object_name, filter_list, num_dup=4):
    print(f"  Fitting offsets: {object_name}")
    data_by_band = {}
    for i, band in enumerate(filter_list):
        cam = band
        kwargs_data, kwargs_psf, kwargs_mask = _import_data(object_name, band)
        if kwargs_data is None:
            print(f"    Skipping {band} — no cutout file.")
            tlog.warn(object_name, f'{band}: offset fit skipped -- no cutout file')
            return None

        mask = _process_lens(kwargs_data, kwargs_psf, kwargs_mask, 1.0, 0, 0)
        _, _, cx, cy = _fit_perturber(object_name, band, cam, kwargs_data, kwargs_psf, mask, 0, 0, bound=1.)

        mask = _process_lens(kwargs_data, kwargs_psf, kwargs_mask, 0.6, cx, cy)
        xs, ys = [], []
        for _ in range(num_dup):
            _, _, cx, cy = _fit_perturber(object_name, band, cam, kwargs_data, kwargs_psf, mask, cx, cy, bound=1.)
            xs.append(cx); ys.append(cy)
        data_by_band[i] = (np.mean(xs), np.mean(ys))

    for i, band in enumerate(filter_list):
        avg_x, avg_y = data_by_band[i]
        print(f"    {band} offset: ra={-avg_x:.4f}  dec={-avg_y:.4f} arcsec")
        tlog.set_items(object_name, f'{band} — offset fit (step 2)',
                       ra_shift_arcsec=round(float(-avg_x), 5), dec_shift_arcsec=round(float(-avg_y), 5),
                       pso_repetitions=num_dup)

        h5_path, fits_path = _cutout_paths(object_name, band)
        with h5py.File(h5_path, 'a') as f:
            for key in ('ra_shift', 'dec_shift'):
                if key in f:
                    del f[key]
            f.create_dataset('ra_shift',  data=-avg_x)
            f.create_dataset('dec_shift', data=-avg_y)

        if fits_path.exists():
            with fits.open(fits_path, mode="update") as hdul:
                hdul[0].header['RA_SHFT'] = (-avg_x, 'ra shift applied')
                hdul[0].header['DE_SHFT'] = (-avg_y, 'dec shift applied')
                hdul.flush()


def run_step2(targets, proposal_id, filters, camera):
    print("\n=== STEP 2: Offset fitter ===")
    for _, row in targets.iterrows():
        target = row['objname']
        if target.endswith('B'):
            continue
        tlog.begin(target, MAIN_DIR, entry_point='hst_products.py (step 2)',
                   proposal_id=proposal_id, filters=filters, camera=camera)
        _offset_fitter(target, filters, num_dup=tcfg.offset_num_dup(target))

# ── Step 3: Postage stamps ─────────────────────────────────────────────────────

label_size    = 20
tick_size     = 16
cbar_tick_size = 12
plt.rc('font', family='serif')


# Colours shared by the scalebar and the in-axis target/redshift label (the
# label text is drawn in the scalebar's colour, on a box of the opposing colour).
SCALEBAR_COLOR_GRAY = 'k'
SCALEBAR_COLOR_RGB  = 'white'
# Background-box opacity: the target/redshift label is semi-transparent; the
# filter-name labels are opaque white (their original look).
TARGET_BOX_ALPHA = 0.35
FILTER_BOX_ALPHA = 1.0


def _opposing_color(color):
    """'white' for dark text colours and 'black' for light ones."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(color)
    return 'white' if (0.2126 * r + 0.7152 * g + 0.0722 * b) < 0.5 else 'black'


def _display_name(object_name, ra=None, dec=None):
    """The AGEL name in the form AGEL######+-######. A name already starting
    with AGEL just loses its trailing source letter (A/B). Anything else (e.g. a
    MAST/survey name such as DESJ0206-0114) is rebuilt from the target
    coordinates with the AGEL convention: HHMMSS and +-DDMMSS, truncated."""
    name = str(object_name)
    if name.upper().startswith('AGEL'):
        return name[:-1] if len(name) > 1 and name[-1] in ('A', 'B') else name
    try:
        ra_h = float(ra) / 15.0 + 1e-9
        dec_f = float(dec)
    except (TypeError, ValueError):
        return name
    hh = int(ra_h); mm = int((ra_h - hh) * 60); ss = int(((ra_h - hh) * 60 - mm) * 60)
    sign = '-' if dec_f < 0 else '+'
    d = abs(dec_f) + 1e-9
    dd = int(d); dm = int((d - dd) * 60); ds = int(((d - dd) * 60 - dm) * 60)
    return f'AGEL{hh:02d}{mm:02d}{ss:02d}{sign}{dd:02d}{dm:02d}{ds:02d}'


# Stamp redshifts come from the parent catalogue: DR2 (confirmed/published) is
# shown; a value that only exists in the Spectral Observations Tally
# (unconfirmed/unpublished) is shown too, without any marker. No value -> not shown.
_Z_COLS = {
    'src': ('z_source (from DR2 Redshifts)',     'z_spec_SRC_Spectral_Observations_Tally'),
    'def': ('z_deflector (from DR2 Redshifts)',  'z_spec_DE_Spectral_Observations_Tally'),
}


def _stamp_z(row, kind):
    """Redshift label for a stamp ('0.714', or None) from one catalogue row."""
    if row is None:
        return None
    dr2_col, tally_col = _Z_COLS[kind]
    z = _float_or_none(row[dr2_col]) if dr2_col in row else None
    if z is not None and z > 0:
        return f'{z:.3f}'
    z = _float_or_none(row[tally_col]) if tally_col in row else None
    if z is not None and z > 0:
        return f'{z:.3f}'
    return None


def _stamp_version():
    """Creation-date tag appended to stamp filenames, e.g. v.10.12.2026."""
    return _dt.date.today().strftime('v.%m.%d.%Y')


def _add_target_label(ax, display_name, zdef, zsrc1, zsrc2, text_color, size):
    """Upper-left, one column: AGEL name, then whichever redshifts exist beneath
    it (zdef/zsrc1/zsrc2 are ready-made strings or None -- None lines are
    omitted), on a semi-transparent box in the colour opposing the text."""
    lines = [display_name]
    if zdef:
        lines.append(f'z_def = {zdef}')
    if zsrc2:
        if zsrc1:
            lines.append(f'z_src1 = {zsrc1}')
        lines.append(f'z_src2 = {zsrc2}')
    elif zsrc1:
        lines.append(f'z_src = {zsrc1}')
    ax.text(0.02, 0.98, '\n'.join(lines), color=text_color, size=size,
            ha='left', va='top', linespacing=1.3, transform=ax.transAxes,
            bbox=dict(facecolor=_opposing_color(text_color), alpha=TARGET_BOX_ALPHA, edgecolor='none'))


def _add_filter_labels(ax, labels, colours, size):
    """Upper-right, stacked downward, on opaque white boxes."""
    for i, (label, colour) in enumerate(zip(labels, colours)):
        ax.text(0.98, 0.98 - i * 0.07, label, color=colour,
                bbox=dict(facecolor='w', alpha=FILTER_BOX_ALPHA), size=size,
                ha='right', va='top', transform=ax.transAxes)


_FILTER_TOKEN = re.compile(layout.FILTER_RE)


def _filters_in_name(name, target):
    """Filter set encoded in a stamp/RGB file name '{target}_{F1}_{F2}_..._...'."""
    rest = name[len(target):] if name.startswith(target) else name
    out = []
    for tok in rest.split('_'):
        if _FILTER_TOKEN.fullmatch(tok):
            out.append(tok)
        elif out:
            break
    return frozenset(out)


def remove_stamps_with_filters(target, bands, output_dir=None, input_dir=None):
    """Delete this target's stamps (output_dir) and RGB intermediates (input_dir) built from any of
    `bands` -- used when a filter has no good exposures left, so no colour image may still show it.
    Returns the removed file names."""
    bands = set(bands)
    output_dir = Path(output_dir or POSTAGE_STAMP_DIR)
    input_dir = Path(input_dir or MAIN_DIR / target / 'HST')
    removed = []
    for directory, patterns in ((output_dir, (f'{target}_*arcs_image_L3*.png',)),
                                (input_dir, (f'{target}_*_rgb_cube_L3*.fits', f'{target}_*_RGB_image_L3.png'))):
        for pat in patterns:
            for p in sorted(directory.glob(pat)):
                if _filters_in_name(p.name, target) & bands:
                    p.unlink()
                    removed.append(p.name)
    return removed


def _remove_rgb_2d(rgb_cube):
    """Delete the `{rgb_cube stem}_2d.fits` that aplpy.make_rgb_cube writes next to the cube: it is only the
    WCS-carrying 2-D image the stamp figure is drawn on, and is not a product. Returns its name if it existed."""
    p = Path(str(rgb_cube).replace('.fits', '_2d.fits'))
    if p.exists():
        p.unlink()
        return p.name
    return None


def _remove_superseded_stamps(output_dir, input_dir, target, filters):
    """Keep ONE colour stamp per target: when a stamp is made from `filters`, delete
    this target's earlier stamps (output_dir) and RGB intermediates (input_dir)
    built from a strict SUBSET of those filters -- e.g. the F140W+F200LP stamp the
    first proposal's batch run makes before a later proposal adds F814W. Different
    dated versions of the SAME filter set are kept as version history. Returns the
    removed file names."""
    new = frozenset(filters)
    removed = []
    for directory, patterns in ((Path(output_dir), (f'{target}_*arcs_image_L3*.png',)),
                                (Path(input_dir), (f'{target}_*_rgb_cube_L3*.fits', f'{target}_*_RGB_image_L3.png'))):
        for pat in patterns:
            for p in sorted(directory.glob(pat)):
                old = _filters_in_name(p.name, target)
                if old and old < new:                       # strict subset -> superseded
                    p.unlink()
                    removed.append(p.name)
    return removed


def _make_grayscale_postage(img1, output_dir, object_name, ra, dec,
                             zsrc1, zdef, band, zsrc2=None,
                             thumb_size_arcsec=20, scalebar_size_arcsec=1,
                             vmin1=None, vmax1=None, vmin2=None, vmax2=None):
    import aplpy
    fig = plt.figure(figsize=(12, 6))
    f  = aplpy.FITSFigure(img1, figure=fig, subplot=(1, 2, 1), north=True)
    f2 = aplpy.FITSFigure(img1, figure=fig, subplot=(1, 2, 2), north=True)

    if None in (vmin1, vmax1, vmin2, vmax2):
        raise ValueError(f"{object_name}: grayscale limits vmin_gray1/vmax_gray1/vmin_gray2/vmax_gray2 must all be "
                         "set in postage_stamp_config.csv")
    lims1, lims2 = (vmin1, vmax1), (vmin2, vmax2)
    f.show_grayscale(invert=True, vmin=lims1[0], vmax=lims1[1])
    f2.show_grayscale(invert=True, vmin=lims2[0], vmax=lims2[1])

    img_size = (thumb_size_arcsec * u.arcsec).to(u.deg).value
    for panel in (f, f2):
        panel.recenter(ra, dec, width=img_size, height=img_size)
        panel.axis_labels.hide(); panel.tick_labels.hide(); panel.ticks.hide()
        panel.add_scalebar(scalebar_size_arcsec * u.arcsec, label=f'{scalebar_size_arcsec}"', corner='bottom right')
        panel.scalebar.set_font(size=tick_size, weight='medium')
        panel.scalebar.set(color=SCALEBAR_COLOR_GRAY, linewidth=2)
        _add_filter_labels(panel.ax, [band], ['k'], cbar_tick_size)

    # Target name + redshifts: once, on the left panel (same size the old figure title used)
    _add_target_label(f.ax, _display_name(object_name, ra, dec), zdef, zsrc1, zsrc2,
                      SCALEBAR_COLOR_GRAY, label_size - (3 if zsrc2 else 0))

    plt.subplots_adjust(wspace=0.05)
    out_name = f'{output_dir}/{object_name}_{band}_{thumb_size_arcsec}arcs_image_L3_{_stamp_version()}.png'
    plt.savefig(out_name, bbox_inches='tight')
    plt.close(fig)
    superseded = _remove_superseded_stamps(output_dir, output_dir, object_name, [band])

    sec = 'Postage stamp (step 3)'
    tlog.set_items(object_name, sec, stamp_type='grayscale (two stretches of one image)', filter=band,
                   image=Path(img1).name, thumbnail_size_arcsec=thumb_size_arcsec,
                   scalebar_arcsec=scalebar_size_arcsec)
    tlog.set_items(object_name, sec, target_label=_display_name(object_name, ra, dec),
                   z_deflector_label=zdef or 'not shown (no value)',
                   z_source_label=zsrc1 or 'not shown (no value)')
    tlog.set_item(object_name, sec, 'Grayscale limits (left panel vmin, vmax)', lims1)
    tlog.set_item(object_name, sec, 'Grayscale limits (right panel vmin, vmax)', lims2)
    tlog.set_item(object_name, sec, 'Output PNG', Path(out_name).name)
    if superseded:
        tlog.set_item(object_name, sec, 'Superseded stamps removed (built from fewer filters)', superseded)


def _stamp_image(prod):
    """Single-HDU image of a product for the colour stamps: the `..._img_L{n}.fits` copy that
    reduction step 3 writes next to every science mosaic. (The native `..._sci_L{n}.fits` carries an
    extra HDRTAB table HDU, which makes aplpy/reproject refuse it: "More than one HDU is present".)
    Falls back to the science mosaic if the copy is missing; _make_color_postage then explains."""
    img = prod.path('img')
    return img if img.exists() else prod.sci


def _require_single_hdu(path):
    with fits.open(path) as hdul:
        if len(hdul) != 1:
            raise RuntimeError(f"{Path(path).name} has {len(hdul)} HDUs; aplpy needs a single-HDU image. Run "
                               "hst_reduction.py step 3, which writes the single-HDU `..._img_L*.fits` copy.")


def _cosmetic_fill_copy(img_path, tmpdir, max_hole_px=1500):
    """COSMETIC, STAMP-ONLY: write a copy of a single-HDU mosaic into `tmpdir` in which the interior
    zero-weight patches (e.g. WFC3/IR "blobs", DQ 512, masked on a lone exposure) are painted with the
    smoothed surrounding light plus noise matched to the sky, so the colour stamp has no dark discs.
    The science mosaics, weights and cutouts are NEVER changed -- the zero weight stays. Returns the
    path to use (the original when there is nothing to fill or no weight map)."""
    from scipy import ndimage
    img_path = Path(img_path)
    wht_path = img_path.with_name(img_path.name.replace('_img_', '_wht_'))
    if wht_path == img_path or not wht_path.exists():
        return str(img_path)
    with fits.open(img_path) as h:
        data = np.array(h[0].data, dtype=float); hdr = h[0].header.copy()
    wht = fits.getdata(wht_path)
    if wht.shape != data.shape:
        return str(img_path)
    good = (wht > 0) & np.isfinite(data)
    closed = ndimage.binary_closing(good, structure=np.ones((3, 3)), iterations=20)
    hole = closed & ~good
    lab, n = ndimage.label(hole)
    if n == 0:
        return str(img_path)
    size = ndimage.sum(hole, lab, np.arange(1, n + 1))
    keep = np.concatenate([[False], size <= max_hole_px])
    hole = keep[lab]
    if not hole.any():
        return str(img_path)
    _, _, sig = sigma_clipped_stats(data[good], sigma=3.0, maxiters=5)
    use = good.astype(float); sm = float(2.0); filled = np.zeros_like(hole)
    base = np.zeros_like(data)
    for _ in range(6):
        num = ndimage.gaussian_filter(np.where(good, data, 0.0), sm)
        den = ndimage.gaussian_filter(use, sm)
        ok = hole & ~filled & (den > 0.05)
        base[ok] = num[ok] / den[ok]; filled |= ok
        if not (hole & ~filled).any():
            break
        sm *= 1.6
    rng = np.random.default_rng(0)
    out = data.copy()
    out[filled] = base[filled] + rng.normal(0.0, sig, int(filled.sum()))
    dst = Path(tmpdir) / img_path.name
    fits.writeto(dst, out.astype(np.float32), hdr, overwrite=True)
    return str(dst)


def _make_color_postage(red, green, blue, input_dir, output_dir,
                        target, ra, dec, filt_labels,
                        zsrc1, zdef, zsrc2=None,
                        thumb_size_arcsec=20, scalebar_size_arcsec=1, clims=None):
    import aplpy
    need = ['vmin_r', 'vmax_r', 'vmin_g', 'vmax_g', 'vmin_b', 'vmax_b']
    if not clims or any(clims.get(k) is None for k in need):
        raise ValueError(f"{target}: colour limits {need} must all be set in postage_stamp_config.csv")
    clims = {k: float(clims[k]) for k in need}
    # AGEL-compliant names: aplpy writes {rgb_cube} and {rgb_cube stem}_2d.fits (the latter is deleted after the stamp)
    rgb_cube = f'{input_dir}/{target}_{"_".join(filt_labels)}_rgb_cube_L3.fits'
    rgb_img  = f'{input_dir}/{target}_{"_".join(filt_labels)}_RGB_image_L3.png'

    for p in (red, green, blue):
        _require_single_hdu(p)
    import tempfile
    with tempfile.TemporaryDirectory(prefix='stamp_fill_') as _tmp:
        # stamp-only cosmetic fill of interior zero-weight patches (the saved mosaics are untouched)
        red_in, green_in, blue_in = (_cosmetic_fill_copy(p, _tmp) for p in (red, green, blue))
        aplpy.make_rgb_cube([red_in, green_in, blue_in], rgb_cube, north=True)
    aplpy.make_rgb_image(rgb_cube, rgb_img, **clims)

    f = aplpy.FITSFigure(rgb_cube.replace('.fits', '_2d.fits'))
    f.show_rgb(rgb_img)
    f.axis_labels.hide(); f.tick_labels.hide(); f.ticks.hide()

    img_size = (thumb_size_arcsec * u.arcsec).to(u.deg).value
    f.recenter(ra, dec, width=img_size, height=img_size)
    f.add_scalebar(scalebar_size_arcsec * u.arcsec, label=f'{scalebar_size_arcsec}"', corner='bottom right')
    f.scalebar.set_font(size=tick_size, weight='medium')
    f.scalebar.set(color=SCALEBAR_COLOR_RGB, linewidth=2)

    # Target name + redshifts upper-left (scalebar colour on an opposing translucent
    # box); filter names upper-right on the same translucent box.
    _add_target_label(f.ax, _display_name(target, ra, dec), zdef, zsrc1, zsrc2,
                      SCALEBAR_COLOR_RGB, tick_size)
    colours = ['r', 'g', 'b'] if len(filt_labels) == 3 else ['r', 'b']
    _add_filter_labels(f.ax, filt_labels, colours, cbar_tick_size)

    out_name = f'{output_dir}/{target}_{"_".join(filt_labels)}_{thumb_size_arcsec}arcs_image_L3_{_stamp_version()}.png'
    f.save(out_name, dpi=1200)
    plt.close('all')
    dropped_2d = _remove_rgb_2d(rgb_cube)          # working file of the figure only, not kept
    superseded = _remove_superseded_stamps(output_dir, input_dir, target, filt_labels)

    sec = 'Postage stamp (step 3)'
    tlog.set_items(target, sec, stamp_type=f'{len(filt_labels)}-colour RGB', filters_r_g_b=filt_labels,
                   thumbnail_size_arcsec=thumb_size_arcsec, scalebar_arcsec=scalebar_size_arcsec)
    tlog.set_items(target, sec, target_label=_display_name(target, ra, dec),
                   z_deflector_label=zdef or 'not shown (no value)',
                   z_source_label=zsrc1 or 'not shown (no value)',
                   z_source_2_label=zsrc2 or 'not shown (no value)')
    tlog.set_item(target, sec, 'Red / green / blue input files',
                  [Path(red).name, Path(green).name, Path(blue).name])
    tlog.set_item(target, sec, 'Color limits used (aplpy.make_rgb_image; from postage_stamp_config.csv)', clims)
    tlog.set_item(target, sec, 'Output PNG', Path(out_name).name)
    if dropped_2d:
        tlog.set_item(target, sec, 'Working file removed after the stamp was drawn', dropped_2d)
    if superseded:
        tlog.set_item(target, sec, 'Superseded stamps/intermediates removed (built from fewer filters)', superseded)


def _cfg_override(cfg_row, col):
    """Read an optional numeric color-limit override from a postage_stamp_config.csv row."""
    if cfg_row is None or col not in cfg_row.index:
        return None
    v = cfg_row[col]
    return None if pd.isna(v) else float(v)


def _uv_order():
    """UV/optical filter display order: ALL_PROPOSALS order (F200LP, F606W, F814W, ...)."""
    return list(dict.fromkeys(b for _, b, _ in uv_entries()))


def run_step3(target_filter=None, extra_target_info=None):
    """Postage stamps (step 3). Any README run section this call opens itself (i.e. when it is
    called directly, not from batch_runner/main) is closed as complete/failed on the way out;
    sections opened by the caller are left to the caller.
    """
    already_logged = set(tlog.active_targets())
    try:
        _run_step3(target_filter, extra_target_info)
    except BaseException as exc:
        for t in set(tlog.active_targets()) - already_logged:
            tlog.finish(t, 'failed', exc)
        raise
    for t in set(tlog.active_targets()) - already_logged:
        tlog.finish(t, 'complete')


def _run_step3(target_filter=None, extra_target_info=None):
    """
    target_filter     : if set, only this target is processed (respects --target flag)
    extra_target_info : dict with keys ra/dec/z_src/z_def — used when a target was
                        supplied via CLI and may not be in any proposal CSV
    """
    print("\n=== STEP 3: Postage stamps ===")
    if target_filter:
        print(f"    (single-target mode: {target_filter})")

    # Load per-target config CSV
    ps_cfg = read_stamp_config().set_index('objname')

    # Parent catalogue: source of the redshifts printed on the stamps (DR2 first,
    # Spectral-Observations-Tally fallback, no marker), plus the B entry's source z.
    parent_cat = pd.read_csv(PARENT_CATALOGUE_CSV, low_memory=False) \
        if PARENT_CATALOGUE_CSV is not None and Path(PARENT_CATALOGUE_CSV).exists() else pd.DataFrame()
    if parent_cat.empty:
        print(f"  [WARN] parent catalogue not found at {PARENT_CATALOGUE_CSV} -- redshifts will come "
              "from the proposal CSV only")

    # Load all proposal CSVs and build a lookup: objname → (ra, dec, z_def, z_src)
    target_info = {}
    for propid, csv_path in PROPOSAL_CSVS.items():
        if not csv_path.exists():
            continue
        df = pd.read_csv(csv_path)
        for _, row in df.iterrows():
            name = row['objname']
            if name not in target_info:
                z_def, z_src = _resolve_z(row)
                target_info[name] = {
                    'ra': row.get('RAJ2000'), 'dec': row.get('DECJ2000'),
                    'z_def': z_def, 'z_src': z_src, 'row': row,
                }

    # Inject CLI-supplied info for targets not covered by any proposal CSV
    if target_filter and extra_target_info and target_filter not in target_info:
        target_info[target_filter] = extra_target_info

    POSTAGE_STAMP_DIR.mkdir(parents=True, exist_ok=True)

    for target_dir in sorted(p for p in MAIN_DIR.iterdir() if p.is_dir()):
        target = target_dir.name

        # Single-target filter
        if target_filter and target != target_filter:
            continue

        # Check skip flag in config CSV
        if target in ps_cfg.index and ps_cfg.loc[target, 'skip']:
            continue
        if target.endswith('B'):
            continue
        if not (target_dir / 'HST').is_dir():
            # Not a target folder (e.g. a stray non-pipeline directory dropped
            # into MAIN_DIR) -- skip rather than crash the whole run on the
            # unguarded .iterdir() below.
            continue

        tcfg.ensure(target, MAIN_DIR)        # so coordinates pinned in pipeline_config.yaml are honoured
        info = target_info.get(target, {})
        if info and 'row' not in info:
            # supplied on the command line (--ra/--dec) for a target in no CSV
            ra, dec, coord_src = info.get('ra'), info.get('dec'), 'command line'
        else:
            # Lens position from the parent catalogue; the HST CSV position (a
            # possible field-of-view centre) is only a fallback.
            ra, dec, coord_src = target_coords(target, info.get('row'))
        if ra is None or dec is None:
            print(f"  {target}: no coordinates found — skipping")
            continue

        z_def = info.get('z_def')
        z_src = info.get('z_src')

        # Stamp redshift labels: parent-catalogue row for this target (first match
        # if the catalogue has duplicates), else the proposal-CSV row, else
        # numbers supplied on the command line (shown as given, unstarred).
        cat_row = None
        if not parent_cat.empty:
            m_a = parent_cat[parent_cat['objname'] == target]
            if len(m_a):
                cat_row = m_a.iloc[0]
        z_row = cat_row if cat_row is not None else info.get('row')
        z_def_txt = _stamp_z(z_row, 'def')
        z_src_txt = _stamp_z(z_row, 'src')
        if z_row is None:
            z_def_txt = f'{info["z_def"]:.3f}' if info.get('z_def') is not None else None
            z_src_txt = f'{info["z_src"]:.3f}' if info.get('z_src') is not None else None

        # Second-source z (from the B entry in the parent catalogue)
        z_src_2 = None
        if not parent_cat.empty:
            match = parent_cat[parent_cat['objname'] == f'{target[:-1]}B']
            if len(match):
                z_src_2 = _stamp_z(match.iloc[0], 'src')

        # Per-target postage stamp settings
        cfg_row = ps_cfg.loc[target] if target in ps_cfg.index else None
        thumb_size      = int(cfg_row['thumb_size_arcsec']) if cfg_row is not None else 20
        scalebar_size   = 2

        # Colour limits come from the CSV row only (no built-in presets). A target with no row
        # at all uses config.DEFAULT_STAMP_CLIMS; a row with a blank limit is an error for
        # that target (its stamp is skipped, the others continue).
        if cfg_row is None:
            lims = dict(DEFAULT_STAMP_CLIMS)
            print(f"    {target}: no row in postage_stamp_config.csv -- using config.DEFAULT_STAMP_CLIMS")
        else:
            lims = {k: _cfg_override(cfg_row, k) for k in STAMP_CLIM_COLUMNS}
            blank = [k for k, v in lims.items() if v is None]
            if blank:
                print(f"    {target}: ERROR -- blank colour limit(s) {blank} in postage_stamp_config.csv; "
                      "fill them in. Postage stamp skipped.")
                continue
        clims = {k: lims[k] for k in ('vmin_r', 'vmax_r', 'vmin_g', 'vmax_g', 'vmin_b', 'vmax_b')}
        gray_vmin1, gray_vmax1 = lims['vmin_gray1'], lims['vmax_gray1']
        gray_vmin2, gray_vmax2 = lims['vmin_gray2'], lims['vmax_gray2']

        # Discover which filters are reduced for this target: combined HST/{filter}/
        # mosaics (all proposals together), or legacy HST/{pid}_{filter}/ ones for
        # targets reduced before the combined layout. IR first, then the others.
        prods = layout.discover_products(target_dir)
        uv_order = _uv_order()
        filts_list = sorted(prods, key=lambda b: (not is_ir_filter(b),
                                                   uv_order.index(b) if b in uv_order else len(uv_order), b))

        if not filts_list:
            continue

        print(f"  {target}: {filts_list}")

        # Camera per filter is read from the product itself (it was registered in
        # config.ALL_PROPOSALS when the mosaic was made). The 3-colour channel
        # assignment comes from config.RGB_CHANNEL_FILTERS. Neither is hardcoded
        # here; see README.md "Adding a new proposal or filter".
        hst_dir = target_dir / 'HST'

        sec = 'Postage stamp (step 3)'
        tlog.begin(target, MAIN_DIR, entry_point='hst_products.py (step 3)')
        tlog.begin_postage(target)
        tlog.set_items(target, sec, filters_found=[prods[f].label for f in filts_list],
                       field_of_view_arcsec=thumb_size, coordinate_source=coord_src,
                       center_ra_dec_deg=f'{float(ra):.6f}, {float(dec):+.6f}')
        tlog.set_items(target, sec, redshift_source=(
            "parent catalogue (DR2 plain; Spectral-Observations-Tally-only values marked *)"
            if cat_row is not None else "proposal CSV / command line (no parent-catalogue row)"))

        def _skip(reason):
            print(f"    {target}: {reason} -- postage stamp skipped")
            tlog.warn(target, f'Postage stamp skipped: {reason}')

        if len(filts_list) == 1:
            band = filts_list[0]
            prod = prods[band]
            img = prod.path('img') if prod.path('img').exists() else prod.sci
            if not img.exists():
                _skip(f'no image file found for {band}')
                continue
            _make_grayscale_postage(
                str(img), str(POSTAGE_STAMP_DIR),
                target, ra, dec, zsrc1=z_src_txt, zdef=z_def_txt, band=band, zsrc2=z_src_2,
                thumb_size_arcsec=thumb_size, scalebar_size_arcsec=scalebar_size,
                vmin1=gray_vmin1, vmax1=gray_vmax1, vmin2=gray_vmin2, vmax2=gray_vmax2)

        elif len(filts_list) == 2:
            filt1, filt2 = filts_list[0], filts_list[1]
            p1, p2 = prods[filt1], prods[filt2]

            # red/blue are plain native-grid bands -- _make_color_postage's
            # aplpy.make_rgb_cube already reprojects every input onto a
            # fresh common (north-up) WCS from scratch, so handing it an
            # already-once-reprojected scaled mosaic here would just
            # resample it a second, redundant time (extra blur, no
            # benefit). The native image is correct and sufficient (its single-HDU
            # `_img_` copy from reduction step 3, via _stamp_image).
            # green is the one exception: it's the synthetic
            # sqrt(IR^2+UV^2) blend (run_step4), which only exists
            # because its two inputs were already pixel-aligned via
            # run_step3's reprojection -- there's no "native" version of
            # it, so it keeps that one unavoidable extra resample.
            red, green, blue = _stamp_image(p1), p2.path('green'), _stamp_image(p2)

            missing = [f.name for f in (red, green, blue) if not Path(f).exists()]
            if missing:
                _skip(f'input file(s) missing: {missing}')
                continue
            _make_color_postage(
                str(red), str(green), str(blue), str(hst_dir), str(POSTAGE_STAMP_DIR),
                target, ra, dec, filt_labels=[filt1, filt2],
                zsrc1=z_src_txt, zdef=z_def_txt, zsrc2=z_src_2,
                thumb_size_arcsec=thumb_size, scalebar_size_arcsec=scalebar_size,
                clims=clims)

        elif len(filts_list) >= 3:
            # 3-colour mapping: each channel takes the first filter from
            # config.RGB_CHANNEL_FILTERS[channel] that this target actually has
            # (default: F140W=red, F606W-else-F814W=green, F200LP=blue). All
            # proposals' exposures of a filter are already combined in one mosaic.
            chosen = {chan: next((f for f in cands if f in filts_list), None)
                      for chan, cands in RGB_CHANNEL_FILTERS.items()}
            if None in chosen.values():
                _skip(f'filters {filts_list} do not cover every RGB channel in '
                      f'config.RGB_CHANNEL_FILTERS ({RGB_CHANNEL_FILTERS})')
                continue
            filt1, filt2, filt3 = chosen['red'], chosen['green'], chosen['blue']

            # All three channels here are real native bands (no synthetic
            # blend involved), so aplpy.make_rgb_cube's own from-scratch
            # reprojection (it always builds a fresh common north-up WCS) is
            # the only resampling each one needs -- native science mosaics avoid
            # feeding it an already-once-reprojected scaled file and resampling
            # a second, redundant time.
            red, green, blue = (_stamp_image(prods[f]) for f in (filt1, filt2, filt3))
            missing = [f.name for f in (red, green, blue) if not Path(f).exists()]
            if missing:
                _skip(f'input file(s) missing: {missing}')
                continue
            _make_color_postage(
                str(red), str(green), str(blue), str(hst_dir), str(POSTAGE_STAMP_DIR),
                target, ra, dec, filt_labels=[filt1, filt2, filt3],
                zsrc1=z_src_txt, zdef=z_def_txt, zsrc2=z_src_2,
                thumb_size_arcsec=thumb_size, scalebar_size_arcsec=scalebar_size,
                clims=clims)

# ── Entry point ────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='HST science-products pipeline')
    parser.add_argument('--settings', default=None,
                        help='path to pipeline_settings.yaml (otherwise $AGEL_HST_SETTINGS or ./pipeline_settings.yaml)')
    parser.add_argument('--parent-catalogue', required=config.PARENT_CATALOGUE_CSV is None, metavar='CSV',
                        help='REQUIRED: parent catalogue CSV with target coordinates (objname, RAJ2000, DECJ2000) '
                             'and redshifts')
    parser.add_argument('--steps', default='123',
                        help='Steps to run, e.g. "23" to skip cutout building (default: 123)')
    parser.add_argument('--target', default=None,
                        help='AGEL target name; uses the full CSV if omitted')
    parser.add_argument('--ra', type=float, default=None,
                        help='Target RA in decimal degrees (required if target not in CSV)')
    parser.add_argument('--dec', type=float, default=None,
                        help='Target Dec in decimal degrees (required if target not in CSV)')
    parser.add_argument('--z-src', type=float, default=None,
                        help='Source redshift (optional; stored as -1 if omitted)')
    parser.add_argument('--z-def', type=float, default=None,
                        help='Deflector redshift (optional; stored as -1 if omitted)')
    parser.add_argument('--proposal-id', default=None,
                        help='Override active_proposal_id from pipeline_settings.yaml for this run')
    parser.add_argument('--preview', action='store_true',
                        help='Show cutout-size preview grid before running; prompts to confirm')
    args = parser.parse_args()
    config.require_settings()
    steps = set(args.steps)

    proposal_id = args.proposal_id or ACTIVE_PROPOSAL_ID
    # the targets CSV follows --proposal-id (it used to stay the active proposal's, so a target of another
    # proposal was reported as 'not found')
    ACTIVE_TARGETS_CSV = config.PROPOSAL_CSVS.get(str(proposal_id), config.ACTIVE_TARGETS_CSV)
    # ...and so do the filters/camera (they used to stay the active proposal's, so e.g. --proposal-id 15867
    # with active_proposal_id 17307 built F606W cutouts again and never the F140W ones)
    if args.proposal_id and str(args.proposal_id) != str(ACTIVE_PROPOSAL_ID):
        ACTIVE_FILTERS = config.proposal_filters(proposal_id)
        ACTIVE_CAMERA = config.proposal_camera(proposal_id)
    else:
        ACTIVE_FILTERS, ACTIVE_CAMERA = config.ACTIVE_FILTERS, config.ACTIVE_CAMERA

    # ── Build working dataframe and extra_target_info for step 3 ──────────────
    extra_target_info = None   # metadata for run_step3 if target is not in any proposal CSV

    if args.target:
        # Try to find the target in the active CSV first
        df_full = pd.read_csv(ACTIVE_TARGETS_CSV) if ACTIVE_TARGETS_CSV.exists() else pd.DataFrame()
        df = df_full[df_full['objname'] == args.target] if not df_full.empty else pd.DataFrame()

        if not df.empty:
            # Found in CSV — use that row; also pre-build extra_target_info as a
            # fallback for step 3 in case this proposal isn't in PROPOSAL_CSVS yet
            row = df.iloc[0]
            z_def, z_src = _resolve_z(row)
            extra_target_info = {
                'ra':    float(row.get('RAJ2000', 0)),
                'dec':   float(row.get('DECJ2000', 0)),
                'z_src': z_src,
                'z_def': z_def,
            }
            print(f"Found '{args.target}' in {ACTIVE_TARGETS_CSV}")

        else:
            # Not in CSV — coordinates must be supplied on the command line
            if args.ra is None or args.dec is None:
                print(f"Error: '{args.target}' was not found in {ACTIVE_TARGETS_CSV}.")
                print("Supply --ra and --dec to run without a CSV entry, or add the")
                print("target to the CSV manually and re-run.")
                return

            print(f"'{args.target}' not found in CSV — using coordinates from command line.")
            extra_target_info = {
                'ra':    args.ra,
                'dec':   args.dec,
                'z_src': args.z_src,
                'z_def': args.z_def,
            }

            # Build a minimal single-row dataframe for steps 1 and 2
            df = pd.DataFrame([{
                'objname':                              args.target,
                'catalogue_objname':                   args.target,
                'RAJ2000':                             args.ra,
                'DECJ2000':                            args.dec,
                'z_spec_SRC':                          args.z_src,
                'z_spec_DE':                           args.z_def,
                'z_spec_SRC_Spectral_Observations_Tally': float('nan'),
                'z_source (from DR2 Redshifts)':       float('nan'),
                'z_spec_DE_Spectral_Observations_Tally':  float('nan'),
                'z_deflector (from DR2 Redshifts)':    float('nan'),
            }])

            # Offer to append this target to the CSV for future runs
            if ACTIVE_TARGETS_CSV.exists():
                print(f"\nWould you like to append '{args.target}' to {ACTIVE_TARGETS_CSV}")
                print("so it is included in future full-CSV runs?")
                ans = input("Append? [y/N]: ").strip().lower()
                if ans == 'y':
                    updated = pd.concat([df_full, df], ignore_index=True)
                    updated.to_csv(ACTIVE_TARGETS_CSV, index=False)
                    print(f"  Appended to {ACTIVE_TARGETS_CSV}")
                    print("  Note: update 'catalogue_objname' in the CSV if you need")
                    print("  this target's MAST name for the download step.")

    else:
        # No --target: run the full CSV
        if not ACTIVE_TARGETS_CSV.exists():
            print(f"Error: CSV not found at {ACTIVE_TARGETS_CSV}.")
            print("Set ACTIVE_TARGETS_CSV in config.py, or use --target with --ra/--dec")
            print("for a single-target run without a CSV.")
            return
        df = pd.read_csv(ACTIVE_TARGETS_CSV)

    print(f"\nProcessing {len(df)} target(s)  |  proposal: {proposal_id}")
    print(f"Running steps: {', '.join(sorted(steps))}")

    # ── Optional cutout preview ───────────────────────────────────────────────
    if args.preview:
        print("\nShowing cutout preview (each target's own cutout size from its pipeline_config.yaml)...")
        preview_cutouts(df, proposal_id, ACTIVE_FILTERS, ACTIVE_CAMERA)
        ans = input("\nProceed with selected steps? [y/N]: ").strip().lower()
        if ans != 'y':
            print("Aborted.")
            return

    # Per-target README (MAIN_DIR/{objname}/README.md): create or read+summarise
    # before any step touches the target.
    for name in df['objname']:
        if not str(name).endswith('B'):
            tlog.begin(str(name), MAIN_DIR, entry_point=f'hst_products.py --steps {args.steps}',
                       proposal_id=proposal_id, filters=ACTIVE_FILTERS, camera=ACTIVE_CAMERA,
                       steps=args.steps)

    # ── Run selected steps ────────────────────────────────────────────────────
    try:
        if '1' in steps:
            run_step1(df.to_dict('records'), proposal_id, ACTIVE_FILTERS, ACTIVE_CAMERA)
        if '2' in steps:
            run_step2(df, proposal_id, ACTIVE_FILTERS, ACTIVE_CAMERA)
        if '3' in steps:
            run_step3(target_filter=args.target, extra_target_info=extra_target_info)
    except KeyboardInterrupt as exc:
        tlog.finish_all('interrupted', exc)
        raise
    except BaseException as exc:
        tlog.finish_all('failed', exc)
        raise
    for name in df['objname']:
        if not str(name).endswith('B'):
            agel_compliance.log_to_readme(str(name), MAIN_DIR / str(name))
    tlog.finish_all('complete')

    print("\nProducts pipeline complete.")


if __name__ == '__main__':
    main()
