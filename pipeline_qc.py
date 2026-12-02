"""
pipeline_qc.py — quality-control and correction steps used by hst_reduction.py: astrometric reference
and offset correction, DQ and TweakReg checks, N=2 cosmic-ray rejection, sky-sigma measurement.

Each section below is self-contained and maps to one defect. Imported by
hst_reduction.py; nothing here runs on import. See README.md's "Astrometry &
CR-rejection fixes" section for the full writeup of each one.

Defect 1  — astrometric reference preflight + correction
Defect 2  — DQ CR-flag survival assertion
Defect 4  — tweakreg shiftfile NaN check
Defect 4b — tweakreg shiftfile fit-quality check (a fit that converges onto
            noise in a sparse field, rather than failing outright)
Defect 5  — N=2 cosmic-ray rejection (L.A.Cosmic + source protection +
            pairwise output-frame rejection)
Defect 6  — tweakreg skysigma/count-rate mismatch

(Defect 3 — tweakreg dqbits/use_sharp_round/conv_width — is fixed in place
at the TweakReg call sites in hst_reduction.py / config.py; there was no
reusable logic to factor out here.)
"""

from pathlib import Path
import shutil

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales


# ── Defect 1: astrometric reference preflight + correction ─────────────────
#
# WCSNAME alone is not a reliable signal: a "-GSC240"/"-GSC242" suffix can
# mean either "genuinely fit to that catalog" or "distortion-only solution,
# catalog name inherited from the default reference file" -- WCSNAME cannot
# tell the two apart. drizzlepac/stwcs *does* write an unambiguous keyword
# for exactly this purpose: WCSTYPE, e.g.
#   'undistorted a posteriori solution relatively aligned to GSC242'  (real fit)
#   'undistorted a priori solution based on GSC240'                   (no fit)
# Verified against this target's own files: F200LP flc SCI headers carry
# WCSTYPE="...a posteriori solution..." with RMS_RA/RMS_DEC/NMATCHES
# populated; F140W flt SCI headers carry WCSTYPE="...a priori solution..."
# with no HDRLET carrying a FIT_* WCS at all. That's the actual signal to
# key off, not a hardcoded "UV is always better" assumption -- a different
# visit could go the other way if the archive pipeline achieved a real fit
# for IR but not UV.

class AmbiguousAstrometricReference(RuntimeError):
    """Raised when the preflight check cannot safely pick a reference filter."""


def classify_wcs(fits_path, ext=('SCI', 1)):
    """Read the active WCS quality metadata from one exposure's SCI header."""
    with fits.open(fits_path) as hdul:
        hdr = hdul[ext].header
        wcsname = hdr.get('WCSNAME', '')
        wcstype = hdr.get('WCSTYPE', '')
        rms_ra = hdr.get('RMS_RA')
        rms_dec = hdr.get('RMS_DEC')
        nmatch = hdr.get('NMATCHES')
    return {
        'file': str(fits_path),
        'wcsname': wcsname,
        'wcstype': wcstype,
        'is_a_posteriori': 'a posteriori' in str(wcstype).lower(),
        'rms_ra_mas': rms_ra,
        'rms_dec_mas': rms_dec,
        'nmatches': nmatch,
    }


def select_astrometric_reference(ir_exposures, uv_exposures):
    """
    Decide which filter (IR or UV) carries the trustworthy absolute
    astrometry for one target, from the raw exposures' own WCSTYPE.

    Returns ('IR'|'UV', report_dict). Raises AmbiguousAstrometricReference
    if both filters (or neither) show an a posteriori fit -- refusing and
    telling the user beats silently guessing wrong, per the defect this is
    fixing (a wrong guess here is exactly what caused the 65 mas offset).
    """
    ir_checks = [classify_wcs(p) for p in ir_exposures]
    uv_checks = [classify_wcs(p) for p in uv_exposures]
    ir_fit = any(c['is_a_posteriori'] for c in ir_checks)
    uv_fit = any(c['is_a_posteriori'] for c in uv_checks)
    report = {'ir': ir_checks, 'uv': uv_checks}

    if ir_fit and not uv_fit:
        return 'IR', report
    if uv_fit and not ir_fit:
        return 'UV', report
    if ir_fit and uv_fit:
        raise AmbiguousAstrometricReference(
            "Both IR and UV exposures carry an a posteriori WCS fit -- "
            "pick a reference manually by comparing RMS_RA/RMS_DEC/NMATCHES.\n"
            f"IR: {ir_checks}\nUV: {uv_checks}")
    raise AmbiguousAstrometricReference(
        "Neither IR nor UV exposures carry an a posteriori WCS fit -- "
        "absolute astrometry for BOTH filters is untrustworthy here; "
        "cross-filter alignment cannot be resolved automatically.\n"
        f"IR: {ir_checks}\nUV: {uv_checks}")


def measure_filter_offset(reference_sci_path, moving_sci_path,
                          search_radii_arcsec=(0.2, 0.5, 1.0, 2.0, 5.0),
                          min_matches=8, detect_nsigma=8.0, return_stats=False):
    """
    Measure the sky-plane offset of `moving`'s astrometry relative to
    `reference`'s via matched-source centroids: detect compact sources
    independently in each filter's *native* mosaic (own pixel scale, own
    PSF, no reprojection involved), cross-match by sky position, and take
    the sigma-clipped median of the matched pairs' (ref - moving) vector.

    Returns (dra_arcsec, ddec_arcsec) -- the vector to ADD to `moving`'s
    CRVAL to bring it into agreement with `reference`. With return_stats=True
    returns (dra, ddec, n_used, std_ra, std_dec) in arcsec instead: the number
    of matched sources that survived clipping and their per-axis scatter, so a
    caller can form the standard error (std / sqrt(n)) and judge significance.

    Why not whole-frame cross-correlation: an earlier version of this
    function reprojected `moving` onto `reference`'s grid and ran
    skimage.registration.phase_cross_correlation on the full frames. On
    this dataset that measured a ~19 ARCSEC shift -- three orders of
    magnitude too large for what this defect actually is (~65 mas) -- and
    applying it moved F140W's field center *away* from the true target
    position, not toward it. The self-verification check in
    reconcile_filter_astrometry() didn't catch it because both the "before"
    and "after" correlation measurements were locking onto the same
    spurious signal (CR spikes, sky-background mismatch, and/or the sharp
    edge of the reprojected footprint dominate a sparse, CR-heavy field's
    FFT correlation far more than the ~30-60 real matchable sources do --
    exactly the per-exposure whole-frame matching failure mode the audit
    warned about). Matched-source centroids don't have that failure mode:
    with a tight (0.2") initial search radius, ~55 of ~250 F140W-detected
    sources already matched F200LP sources on this target, which is only
    possible if the true offset is already well under an arcsec -- the
    search radius grows only if that tight radius doesn't find enough
    matches to be statistically robust.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from astropy.stats import sigma_clip

    sky_ref, _ = _detect_sources_sky(reference_sci_path, nsigma=detect_nsigma)
    sky_mov, _ = _detect_sources_sky(moving_sci_path, nsigma=detect_nsigma)
    if len(sky_ref) == 0 or len(sky_mov) == 0:
        raise RuntimeError(
            f"No sources detected in {reference_sci_path} and/or "
            f"{moving_sci_path} -- cannot measure an astrometric offset.")

    idx, sep2d, _ = sky_mov.match_to_catalog_sky(sky_ref)
    for radius in search_radii_arcsec:
        matched = sep2d < (radius * u.arcsec)
        if matched.sum() >= min_matches:
            break
    else:
        raise RuntimeError(
            f"Fewer than {min_matches} matched sources between "
            f"{reference_sci_path} and {moving_sci_path} even at "
            f"{search_radii_arcsec[-1]}\" search radius "
            f"(best: {matched.sum()}) -- cannot measure a robust offset.")

    m_mov, m_ref = sky_mov[matched], sky_ref[idx[matched]]
    dra = (m_ref.ra - m_mov.ra).to(u.arcsec) * np.cos(m_mov.dec.to(u.rad).value)
    ddec = (m_ref.dec - m_mov.dec).to(u.arcsec)
    dra_clipped = sigma_clip(dra.value, sigma=3, maxiters=5)
    ddec_clipped = sigma_clip(ddec.value, sigma=3, maxiters=5)

    n_used = int(dra_clipped.count())
    if n_used < min_matches:
        raise RuntimeError(
            f"Only {n_used} matches survived sigma-clipping between "
            f"{reference_sci_path} and {moving_sci_path} -- too few to "
            "trust a robust median offset.")

    dra_arcsec = float(np.ma.median(dra_clipped))
    ddec_arcsec = float(np.ma.median(ddec_clipped))
    print(f"    measure_filter_offset: {n_used} matched sources "
          f"(radius={radius}\"), scatter=({np.ma.std(dra_clipped)*1000:.1f}, "
          f"{np.ma.std(ddec_clipped)*1000:.1f}) mas")
    if return_stats:
        return (dra_arcsec, ddec_arcsec, n_used,
                float(np.ma.std(dra_clipped)), float(np.ma.std(ddec_clipped)))
    return dra_arcsec, ddec_arcsec


def measure_offset_forced(reference_sci_path, moving_sci_path, source_sci_paths, min_matches=8,
                          detect_nsigma=6.0, box_arcsec=0.40, min_snr=8.0, dedupe_arcsec=0.15, n_iter=4,
                          compact_frac=0.0):
    """Matched-source offset using sources chosen on OTHER, deeper images.

    measure_filter_offset detects sources independently in each mosaic; in a shallow
    mosaic that picks up cosmic-ray remnants and noise peaks, which pair up by chance
    and bias the offset. Here the sources are instead selected once, on deep, clean
    images (`source_sci_paths`: e.g. the deepest mosaic of the filter plus the
    F200LP/F140W mosaics of the same target; their detections are merged), and their
    centroids are then MEASURED at those fixed sky positions in both the reference
    and the moving mosaic (centre-of-mass inside a `box_arcsec` (0.4") box -- the same angular size in every image, whatever its pixel scale -- on the local
    background-subtracted data, re-centred `n_iter` times on each image's own
    centroid so the result does not depend on the starting positions). Sources
    that are not significantly detected in both images (peak < min_snr sigma), or whose
    centroid wanders, are dropped; the rest are 3-sigma clipped.

    Returns (dra_arcsec, ddec_arcsec, n_used, std_ra, std_dec): the vector to ADD to
    `moving`'s CRVAL to agree with `reference` (same convention as
    measure_filter_offset), the number of sources used and their per-axis scatter.
    Raises RuntimeError if fewer than `min_matches` sources survive.
    """
    from astropy.coordinates import SkyCoord, match_coordinates_sky
    from astropy import units as u
    from astropy.stats import sigma_clip
    from photutils.centroids import centroid_com, centroid_sources

    # 1. merged source list from the deep images
    cats = []
    for p in source_sci_paths:
        sky, _ = _detect_sources_sky(p, nsigma=detect_nsigma)
        if len(sky):
            cats.append(sky)
    if not cats:
        raise RuntimeError("no sources detected in the source-selection image(s)")
    ra = np.concatenate([c.ra.deg for c in cats])
    dec = np.concatenate([c.dec.deg for c in cats])
    keep = np.ones(len(ra), bool)
    allsky = SkyCoord(ra * u.deg, dec * u.deg)
    for i in range(len(ra)):                      # de-duplicate across images
        if not keep[i]:
            continue
        sep = allsky[i].separation(allsky[i + 1:]).arcsec
        keep[i + 1:][sep < dedupe_arcsec] = False
    sky = allsky[keep]

    def centroids(path):
        with fits.open(path) as hdul:
            hdu = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
            wcs = WCS(hdu.header)
            data = np.asarray(hdu.data, dtype=float)
        good = np.isfinite(data) & (data != 0)
        if good.sum() < 1000:
            raise RuntimeError(f"{path}: almost no valid pixels")
        _m, med, sd = sigma_clipped_stats(data[good], sigma=3.0, maxiters=5)
        d = np.where(good, data - med, 0.0)
        x0, y0 = wcs.world_to_pixel(sky)
        ny, nx = d.shape
        from astropy.wcs.utils import proj_plane_pixel_scales
        pix_arcsec = float(np.mean(proj_plane_pixel_scales(wcs))) * 3600.0
        box_px = max(5, int(round(box_arcsec / pix_arcsec)) | 1)      # odd number of pixels
        half = box_px // 2 + 1
        ok = np.isfinite(x0) & np.isfinite(y0) & (x0 > half) & (y0 > half) & (x0 < nx - half) & (y0 < ny - half)
        xc = np.full(len(sky), np.nan); yc = np.full(len(sky), np.nan); snr = np.zeros(len(sky))
        conc = np.zeros(len(sky))
        if ok.any():
            # iterate: re-centre each image's box on ITS OWN centroid until it settles,
            # so the result does not depend on where the starting positions came from
            cx, cy = x0[ok].copy(), y0[ok].copy()
            alive = np.ones(cx.shape, bool)
            for _ in range(n_iter):
                inside = alive & (cx > half) & (cy > half) & (cx < nx - half) & (cy < ny - half)
                alive = inside                       # a box that would leave the image is dropped
                if not alive.any():
                    break
                nx_, ny_ = centroid_sources(d, cx[alive], cy[alive], box_size=box_px, centroid_func=centroid_com)
                good_c = np.isfinite(nx_) & np.isfinite(ny_)
                idx = np.nonzero(alive)[0]
                cx[idx[good_c]], cy[idx[good_c]] = nx_[good_c], ny_[good_c]
                alive[idx[~good_c]] = False
            cx = np.where(alive, cx, np.nan); cy = np.where(alive, cy, np.nan)
            xc[ok], yc[ok] = cx, cy
            for k in np.nonzero(ok)[0]:
                xi, yi = int(round(x0[k])), int(round(y0[k]))
                snr[k] = d[yi - 1:yi + 2, xi - 1:xi + 2].max() / sd
                if np.isfinite(xc[k]) and np.isfinite(yc[k]):
                    xj, yj = int(round(xc[k])), int(round(yc[k]))
                    patch = d[max(yj - box_px // 2, 0):yj + box_px // 2 + 1, max(xj - box_px // 2, 0):xj + box_px // 2 + 1]
                    tot = patch[patch > 0].sum()
                    conc[k] = (d[max(yj - 1, 0):yj + 2, max(xj - 1, 0):xj + 2].max() / tot) if tot > 0 else 0.0
        wander = np.hypot(xc - x0, yc - y0) > box_px / 2.0
        xc[wander] = np.nan
        radec = wcs.pixel_to_world(xc, yc)
        return radec, snr, conc

    ref_sky, ref_snr, ref_conc = centroids(reference_sci_path)
    mov_sky, mov_snr, mov_conc = centroids(moving_sci_path)
    good = (np.isfinite(ref_sky.ra.deg) & np.isfinite(mov_sky.ra.deg) &
            (ref_snr >= min_snr) & (mov_snr >= min_snr))
    if compact_frac and good.sum() >= min_matches:
        # keep compact sources only: extended galaxies and arcs have a centre of light that
        # genuinely differs between filters and would bias a cross-filter offset. The
        # threshold adapts to each image (a fraction of its median peak/flux concentration).
        for conc in (ref_conc, mov_conc):
            good &= conc >= compact_frac * np.median(conc[good])
    if good.sum() < min_matches:
        raise RuntimeError(f"only {int(good.sum())} sources detected (>= {min_snr:g} sigma) in both "
                           f"{reference_sci_path} and {moving_sci_path}")
    dra = ((ref_sky.ra - mov_sky.ra).to(u.arcsec) * np.cos(mov_sky.dec.to(u.rad).value)).value[good]
    ddec = (ref_sky.dec - mov_sky.dec).to(u.arcsec).value[good]
    cr = sigma_clip(dra, sigma=3, maxiters=5)
    cd = sigma_clip(ddec, sigma=3, maxiters=5)
    use = ~(cr.mask | cd.mask)
    n_used = int(use.sum())
    if n_used < min_matches:
        raise RuntimeError(f"only {n_used} sources survived clipping")
    return (float(np.median(dra[use])), float(np.median(ddec[use])), n_used,
            float(np.std(dra[use])), float(np.std(ddec[use])))


def _detect_sources_sky(sci_path, fwhm=2.0, nsigma=8.0):
    """DAOStarFinder source list for one mosaic, in sky coordinates, with
    basic shape filtering to reject cosmic-ray-like detections (the same
    concern as Defect 3's use_sharp_round, applied here to source
    detection rather than TweakReg)."""
    from astropy.stats import sigma_clipped_stats
    from photutils.detection import DAOStarFinder
    from astropy.coordinates import SkyCoord

    with fits.open(sci_path) as hdul:
        hdu = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
        wcs = WCS(hdu.header)
        data = np.asarray(hdu.data, dtype=float)

    _mean, median, std = sigma_clipped_stats(data, sigma=3.0, maxiters=5)
    finder = DAOStarFinder(fwhm=fwhm, threshold=nsigma * std,
                           sharplo=0.3, sharphi=0.9, roundlo=-0.5, roundhi=0.5)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        return SkyCoord([], [], unit='deg'), np.empty(0)
    xy = np.column_stack([sources['xcentroid'], sources['ycentroid']])
    sky = wcs.pixel_to_world(xy[:, 0], xy[:, 1])
    return sky, np.asarray(sources['flux'])


def measure_filter_offset_xcorr(reference_sci_path, moving_sci_path):
    """
    Independent cross-check for measure_filter_offset: whole-frame phase
    cross-correlation, but with background subtraction and outlier
    clipping before correlating (the earlier, unguarded version of this
    measurement produced a wildly wrong ~19 arcsec answer on this dataset
    -- see measure_filter_offset's docstring). This is NOT used to drive
    any header correction; it exists only so the acceptance test can
    report agreement between two independent methods, per the audit's
    explicit request. Do not trust it in isolation on a sparse/CR-heavy
    field -- treat disagreement with measure_filter_offset as a real
    warning, not noise to average away.

    Sign convention, verified by simulation (see git history / audit
    notes): skimage.registration.phase_cross_correlation(ref, moving)
    returns the pixel shift that, applied to `moving`, registers it onto
    `ref`. That shift, converted to a sky vector via `reference`'s own WCS
    Jacobian at the field center, is the correction to add to `moving`'s
    CRVAL -- *not* its negative.
    """
    from reproject import reproject_interp
    from skimage.registration import phase_cross_correlation
    from astropy.stats import sigma_clipped_stats

    with fits.open(reference_sci_path) as href, fits.open(moving_sci_path) as hmov:
        ref_hdu = next(h for h in href if h.data is not None and h.data.ndim == 2)
        ref_wcs = WCS(ref_hdu.header)
        ref_data = np.asarray(ref_hdu.data, dtype=float)
        mov_hdu = next(h for h in hmov if h.data is not None and h.data.ndim == 2)
        mov_reproj, footprint = reproject_interp(mov_hdu, ref_hdu.header)

    good = np.isfinite(ref_data) & np.isfinite(mov_reproj) & (footprint > 0)
    if good.sum() < 1000:
        raise RuntimeError(
            f"Not enough overlap between {reference_sci_path} and "
            f"{moving_sci_path} to measure an astrometric offset "
            f"({good.sum()} finite overlapping pixels).")

    _mean_r, med_r, std_r = sigma_clipped_stats(ref_data[good], sigma=3.0, maxiters=5)
    _mean_m, med_m, std_m = sigma_clipped_stats(mov_reproj[good], sigma=3.0, maxiters=5)
    a = np.where(good, np.clip(ref_data - med_r, -8 * std_r, 8 * std_r), 0.0)
    b = np.where(good, np.clip(mov_reproj - med_m, -8 * std_m, 8 * std_m), 0.0)

    shift_px, _error, _diffphase = phase_cross_correlation(a, b, upsample_factor=20)
    dy_px, dx_px = shift_px

    ny, nx = ref_data.shape
    x0, y0 = nx / 2.0, ny / 2.0
    p0 = ref_wcs.pixel_to_world(x0, y0)
    p1 = ref_wcs.pixel_to_world(x0 + dx_px, y0 + dy_px)
    dra_arcsec = (p1.ra - p0.ra).wrap_at('180d').arcsec * np.cos(np.radians(p0.dec.deg))
    ddec_arcsec = (p1.dec - p0.dec).arcsec
    return float(dra_arcsec), float(ddec_arcsec)


def measure_coarse_offset(reference_sci_path, moving_sci_path, max_shift_arcsec=4.0, region_arcsec=45.0,
                          smooth_px=1.5, grid_arcsec=None):
    """Coarse, robust offset of `moving` relative to `reference` for pairs whose WCS disagree by
    up to several arcsec (e.g. a single UV exposure carrying only an a priori GSC240 solution next
    to an a posteriori infrared mosaic), where matching compact sources fails because the nearest
    neighbour is the wrong source.

    Method: both mosaics are put on one grid (the reference's native grid, or `grid_arcsec` per pixel
    if given); the moving image is median-filtered first (kills cosmic rays, which a single
    exposure has no second frame to reject) and both are background-subtracted, clipped and lightly
    smoothed; a normalised cross-correlation is computed with an FFT over a +/-`max_shift_arcsec`
    window using the central `region_arcsec` square. The peak is refined to sub-pixel with a
    parabola. Reliability is judged two ways: the peak's height in robust sigmas over the rest of
    the correlation map, and the agreement of four independent quadrants (each must peak within
    ~1.5 px of the full-field peak or the measurement is reported as inconsistent).

    Returns a dict: dra_arcsec, ddec_arcsec (the vector to ADD to `moving`'s CRVAL, like
    measure_filter_offset), snr (peak height in robust sigmas), n_quadrants_agree (0-4),
    scatter_arcsec (quadrant scatter). The accuracy is limited to roughly a tenth of a pixel; it is
    meant to bring the pair close enough for the matched-source estimator, not to replace it."""
    from reproject import reproject_interp
    from scipy import ndimage, signal
    from astropy.stats import sigma_clipped_stats

    with fits.open(reference_sci_path) as href, fits.open(moving_sci_path) as hmov:
        ref_hdu = next(h for h in href if h.data is not None and h.data.ndim == 2)
        mov_hdu = next(h for h in hmov if h.data is not None and h.data.ndim == 2)
        ref_hdr = ref_hdu.header.copy()
        ref_data = np.asarray(ref_hdu.data, dtype=float)
        mov_data = np.asarray(mov_hdu.data, dtype=float)
        mov_hdr = mov_hdu.header.copy()

    ref_wcs = WCS(ref_hdr)
    scale = float(np.mean(np.abs(proj_plane_pixel_scales(ref_wcs)))) * 3600.0     # arcsec / ref pixel
    # median filter in the moving image's own pixels, so a one-pixel cosmic ray cannot survive
    mov_clean = ndimage.median_filter(np.nan_to_num(mov_data, nan=0.0), size=3)
    mov_clean[~np.isfinite(mov_data)] = np.nan
    mov_clean[mov_data == 0] = np.nan
    mov_reproj, foot = reproject_interp((mov_clean, WCS(mov_hdr)), ref_wcs, shape_out=ref_data.shape)
    ref_use = np.where((ref_data != 0) & np.isfinite(ref_data), ref_data, np.nan)
    good = np.isfinite(ref_use) & np.isfinite(mov_reproj)
    if good.sum() < 10000:
        raise RuntimeError("not enough overlap between the mosaics for a coarse offset")

    # central region around the centre of the overlap
    yy, xx = np.nonzero(good)
    cy, cx = int(np.median(yy)), int(np.median(xx))
    half = int(region_arcsec / scale / 2)
    sl = (slice(max(0, cy - half), cy + half), slice(max(0, cx - half), cx + half))

    def prep(img):
        m = np.isfinite(img)
        _, med, sd = sigma_clipped_stats(img[m], sigma=3.0, maxiters=5)
        out = np.where(m, np.clip(img - med, -4 * sd, 12 * sd), 0.0)
        out = ndimage.gaussian_filter(out, smooth_px)
        # remove the large-scale background so galaxies/stars, not gradients, drive the correlation
        return out - ndimage.gaussian_filter(out, 12.0 / scale * 1.0 + 8)

    a_full, b_full = prep(ref_use[sl]), prep(mov_reproj[sl])
    mask_full = (np.isfinite(ref_use[sl]) & np.isfinite(mov_reproj[sl])).astype(float)
    a_full *= mask_full; b_full *= mask_full
    maxpix = int(max_shift_arcsec / scale)

    def ncc(a, b, m):
        """normalised cross-correlation map for shifts in [-maxpix, maxpix]^2; peak at shift (dy,dx) means
        b shifted by (+dy,+dx) pixels matches a."""
        n = 2 * maxpix + 1
        num = signal.fftconvolve(a, b[::-1, ::-1], mode='full')
        cy0, cx0 = b.shape[0] - 1, b.shape[1] - 1
        num = num[cy0 - maxpix:cy0 + maxpix + 1, cx0 - maxpix:cx0 + maxpix + 1]
        den = np.sqrt(np.sum(a * a) * np.sum(b * b)) + 1e-30
        return num / den

    def peak(c):
        iy, ix = np.unravel_index(np.nanargmax(c), c.shape)
        def par(v0, v1, v2):
            d = v0 - 2 * v1 + v2
            return 0.0 if d == 0 else 0.5 * (v0 - v2) / d
        dy = par(c[iy - 1, ix], c[iy, ix], c[iy + 1, ix]) if 0 < iy < c.shape[0] - 1 else 0.0
        dx = par(c[iy, ix - 1], c[iy, ix], c[iy, ix + 1]) if 0 < ix < c.shape[1] - 1 else 0.0
        return iy - maxpix + dy, ix - maxpix + dx

    cmap = ncc(a_full, b_full, mask_full)
    dy, dx = peak(cmap)
    flat = cmap[np.isfinite(cmap)]
    med = np.median(flat); sig = 1.4826 * np.median(np.abs(flat - med)) + 1e-30
    snr = float((cmap.max() - med) / sig)

    # four quadrants must agree with the full-field peak
    agree, offs = 0, []
    h2, w2 = a_full.shape[0] // 2, a_full.shape[1] // 2
    for qs in ((slice(0, h2), slice(0, w2)), (slice(0, h2), slice(w2, None)),
               (slice(h2, None), slice(0, w2)), (slice(h2, None), slice(w2, None))):
        try:
            qy, qx = peak(ncc(a_full[qs], b_full[qs], mask_full[qs]))
        except Exception:                                              # noqa: BLE001
            continue
        offs.append((qy, qx))
        if np.hypot(qy - dy, qx - dx) <= 1.5:
            agree += 1
    scatter = float(np.std([np.hypot(o[0] - dy, o[1] - dx) for o in offs]) * scale) if offs else float('nan')

    # a shift of (dy, dx) reference pixels -> sky vector via the reference WCS (as measure_filter_offset_xcorr)
    ny, nx = ref_data.shape
    p0 = ref_wcs.pixel_to_world(nx / 2.0, ny / 2.0)
    p1 = ref_wcs.pixel_to_world(nx / 2.0 + dx, ny / 2.0 + dy)
    dra = (p1.ra - p0.ra).wrap_at('180d').arcsec * np.cos(np.radians(p0.dec.deg))
    ddec = (p1.dec - p0.dec).arcsec
    return {'dra_arcsec': float(dra), 'ddec_arcsec': float(ddec), 'snr': snr, 'n_quadrants_agree': agree,
            'scatter_arcsec': scatter, 'pixel_arcsec': scale}


def _apply_crval_shift(sci_path, dra_arcsec, ddec_arcsec):
    with fits.open(sci_path, mode='update') as hdul:
        for hdu in hdul:
            if hdu.data is None or 'CRVAL1' not in hdu.header:
                continue
            dec0 = hdu.header['CRVAL2']
            hdu.header['CRVAL1'] += dra_arcsec / 3600.0 / np.cos(np.radians(dec0))
            hdu.header['CRVAL2'] += ddec_arcsec / 3600.0
            hdu.header['HISTORY'] = (
                f'pipeline_qc: astrometry corrected to reference filter, '
                f'dRA={dra_arcsec * 1000:.1f}mas dDec={ddec_arcsec * 1000:.1f}mas')
        hdul.flush()


# A pair already agreeing to better than this is left untouched: re-measuring an
# aligned pair just returns noise (~1 mas), and the self-verification would then
# 'fail' (after >= before) and revert a perfectly good mosaic.
ALREADY_ALIGNED_MAS = 3.0
MAX_RECONCILE_ITER = 3        # measure/apply passes in reconcile_filter_astrometry
MIN_SIGNIF_SIGMA = 2.0        # offsets below this many standard errors are treated as noise


def measure_offset(reference_sci_path, moving_sci_path, source_sci_paths=None):
    """Offset of `moving` relative to `reference`, as (dra_arcsec, ddec_arcsec, n_sources,
    stderr_arcsec, method).

    * Without `source_sci_paths` (the CROSS-FILTER case, e.g. F140W/F814W onto F200LP):
      independent compact-source detection in each mosaic (measure_filter_offset),
      with the detection depth deepened (8 -> 6 -> 5 sigma) until >= 30 sources match.
      Tested against forced centroiding: across filters the latter moved by ~30 mas with
      its tuning parameters (extended galaxies have a filter-dependent centre of light),
      while compact-source detection is stable.
    * With `source_sci_paths` (the SAME-FILTER case, e.g. two proposals' F200LP mosaics):
      measure_offset_forced, sources selected on those images, falling back to the above.
    """
    if source_sci_paths:
        try:
            dra, ddec, n, sra, sdec = measure_offset_forced(
                reference_sci_path, moving_sci_path, list(source_sci_paths), min_matches=8)
            return dra, ddec, n, float(np.hypot(sra, sdec) / np.sqrt(n)), 'forced centroids'
        except RuntimeError:
            pass
    best = None
    for ns in (8.0, 6.0, 5.0):
        try:
            dra, ddec, n, sra, sdec = measure_filter_offset(
                reference_sci_path, moving_sci_path, detect_nsigma=ns, return_stats=True)
        except RuntimeError:
            continue
        # a deeper pass can match FEWER sources (noise/cosmic-ray peaks crowd the catalogue):
        # keep the best-populated measurement, not simply the last one
        if best is None or n > best[2]:
            best = (dra, ddec, n, float(np.hypot(sra, sdec) / np.sqrt(n)), f'independent detection ({ns:g} sigma)')
        if n >= 30:
            break
    if best is None:
        raise RuntimeError(f"offset between {reference_sci_path} and {moving_sci_path} could not be measured")
    return best


# A matched-source offset measured from fewer sources than this, or with a larger standard error, is
# "weak": typically a pair whose WCS disagree by more than the match radius, so nearest neighbours are
# the wrong sources. reconcile_filter_astrometry then tries measure_coarse_offset first.
WEAK_MIN_SOURCES = 12
WEAK_MAX_ERR_MAS = 25.0
COARSE_MIN_ARCSEC = 0.10          # smaller coarse offsets are left to the matched-source estimator
COARSE_MIN_QUADRANTS = 3          # of 4 independent quadrants that must agree with the full-field peak


def reconcile_filter_astrometry(reference_sci_path, moving_sci_path, source_sci_paths=None, allow_coarse=True):
    """
    Correct `moving`'s absolute WCS in place to agree with `reference`.

    This is the actual Defect-1 fix, and it has to touch the *native*
    drizzled science file -- not a display-only reprojected copy -- because
    hst_products.py's cutout builder reads each filter's own _sci.fits
    header directly (build_cutout_h5 -> WCS(header)) and never looks at the
    run_step3 *_scaled_L3 outputs. Correcting the header here means the
    correction is inherited automatically by (a) the lenstronomy cutouts,
    (b) run_step3's reprojection (which uses this same file as hdu_ref),
    and (c) everything downstream of those.

    Self-verifying: re-measures the residual offset after writing the
    correction and raises (reverting from a backup) if it did not shrink.
    This exists specifically to catch a sign error in measure_filter_offset
    -- shipping a WCS header that *claims* to be corrected but actually
    doubled the error would be worse than doing nothing, so this refuses
    to trust an unverified numerical correction.

    `source_sci_paths`: only for a same-filter pair -- images used to SELECT the sources
    measured (see measure_offset); the reference and moving mosaics are added.

    Returns (before, after, applied, info): `applied` is False when the pair was
    already aligned to < ALREADY_ALIGNED_MAS and nothing was changed; `info` has the
    measurement quality (n_before, err_before_mas, method, n_after, err_after_mas). The
    pre-correction backup is refreshed on every call and deleted once the
    correction has been verified (it is not a releasable product).
    """
    reference_sci_path = Path(reference_sci_path)
    moving_sci_path = Path(moving_sci_path)

    # cross-filter pairs use independent compact-source detection (see measure_offset);
    # pass source_sci_paths only for a same-filter pair, where forced centroids are better
    sources = ([str(reference_sci_path), str(moving_sci_path)] + [str(p) for p in source_sci_paths]
               if source_sci_paths else None)
    try:
        b = measure_offset(reference_sci_path, moving_sci_path, sources)
    except RuntimeError as exc:
        b = None                      # nothing matched at all: handled as a weak measurement below
        first_error = exc
    weak = b is None or b[2] < WEAK_MIN_SOURCES or b[3] * 1000.0 > WEAK_MAX_ERR_MAS

    # Coarse pre-alignment for pairs whose WCS disagree by more than the match radius (e.g. a single
    # UV exposure with only an a priori WCS next to an a posteriori infrared mosaic). The coarse
    # shift is kept ONLY if the matched-source estimator then finds a well-measured, small residual.
    coarse_applied, coarse_backup, coarse_info = (0.0, 0.0), None, None
    if weak and allow_coarse and not source_sci_paths:
        try:
            c = measure_coarse_offset(reference_sci_path, moving_sci_path)
        except Exception as exc:                                       # noqa: BLE001
            c = None
            print(f"  [Defect 1] coarse offset could not be measured ({type(exc).__name__}: {str(exc)[:80]})")
        if c and c['n_quadrants_agree'] >= COARSE_MIN_QUADRANTS and np.hypot(c['dra_arcsec'], c['ddec_arcsec']) >= COARSE_MIN_ARCSEC:
            coarse_backup = moving_sci_path.with_suffix(moving_sci_path.suffix + '.pre_coarse.bak')
            shutil.copy2(moving_sci_path, coarse_backup)
            _apply_crval_shift(moving_sci_path, c['dra_arcsec'], c['ddec_arcsec'])
            # Verify with forced centroids (sources selected on BOTH mosaics): unlike independent
            # detection it is not thrown off by the cosmic-ray pseudo-sources of a single-exposure mosaic.
            forced_sources = [str(reference_sci_path), str(moving_sci_path)]
            try:
                b2 = measure_offset(reference_sci_path, moving_sci_path, forced_sources)
            except RuntimeError:
                b2 = None
            ok = (b2 is not None and b2[2] >= WEAK_MIN_SOURCES and b2[3] * 1000.0 <= WEAK_MAX_ERR_MAS
                  and np.hypot(b2[0], b2[1]) < 0.5 * np.hypot(c['dra_arcsec'], c['ddec_arcsec']))
            coarse_info = dict(c, verified=bool(ok),
                               n_sources_after=(b2[2] if b2 else 0), err_after_mas=(b2[3] * 1000.0 if b2 else None))
            if ok:
                b = b2
                sources = forced_sources                    # keep refining with the estimator that just worked
                coarse_applied = (c['dra_arcsec'], c['ddec_arcsec'])
                print(f"  [Defect 1] coarse pre-alignment of {moving_sci_path.name}: dRA={c['dra_arcsec'] * 1000:+.0f} mas, "
                      f"dDec={c['ddec_arcsec'] * 1000:+.0f} mas (4-quadrant agreement {c['n_quadrants_agree']}/4); "
                      f"matched-source check now finds {b2[2]} sources")
            else:
                shutil.copy2(coarse_backup, moving_sci_path)           # not confirmed: undo
                coarse_backup.unlink()
                coarse_backup = None
                print(f"  [Defect 1] coarse offset ({c['dra_arcsec'] * 1000:+.0f}, {c['ddec_arcsec'] * 1000:+.0f} mas) was "
                      "NOT confirmed by matched sources afterwards -- reverted")
    if b is None:
        raise first_error
    before = (b[0], b[1])
    before_mag = float(np.hypot(*before))
    info = {'n_before': b[2], 'err_before_mas': b[3] * 1000, 'method': b[4], 'coarse': coarse_info}
    # leave the pair alone if the offset is tiny OR indistinguishable from noise: applying a
    # shift that is not significant would just add measurement noise to a good header
    floor_mas = max(ALREADY_ALIGNED_MAS, MIN_SIGNIF_SIGMA * info['err_before_mas'])
    if before_mag * 1000.0 < floor_mas:
        print(f"  [Defect 1] {moving_sci_path.name}: offset {before_mag * 1000:.2f} mas is below "
              f"max({ALREADY_ALIGNED_MAS} mas, {MIN_SIGNIF_SIGMA:g} x standard error) -- no correction applied")
        if coarse_backup is not None:                      # the (verified) coarse shift stays
            coarse_backup.unlink()
            return coarse_applied, before, True, dict(info, n_after=info['n_before'], err_after_mas=info['err_before_mas'])
        return before, before, False, info

    # Always take a fresh backup: the mosaic may have been rebuilt since an
    # earlier run, and reverting to a stale copy would restore the wrong data.
    backup = moving_sci_path.with_suffix(moving_sci_path.suffix + '.pre_astrometry_fix.bak')
    shutil.copy2(moving_sci_path, backup)

    # Iterate to convergence: a centroid-based offset can carry a small bias that grows
    # with the offset being measured, so apply the measured shift, re-measure, and apply
    # the (much smaller) residual again -- up to MAX_RECONCILE_ITER passes, stopping once
    # the pair agrees to < ALREADY_ALIGNED_MAS. The bias shrinks geometrically, so the
    # final residual no longer depends on the estimator.
    total = [before[0], before[1]]
    cur = before
    n_pass = 0
    for n_pass in range(1, MAX_RECONCILE_ITER + 1):
        _apply_crval_shift(moving_sci_path, *cur)
        a = measure_offset(reference_sci_path, moving_sci_path, sources)
        cur = (a[0], a[1])
        if float(np.hypot(*cur)) * 1000.0 < ALREADY_ALIGNED_MAS or n_pass == MAX_RECONCILE_ITER:
            break
        total[0] += cur[0]; total[1] += cur[1]
    after = cur
    before_shift = tuple(total)
    after_mag = float(np.hypot(*after))
    info.update({'n_after': a[2], 'err_after_mas': a[3] * 1000, 'n_passes': n_pass})

    if after_mag >= before_mag:
        shutil.copy2(coarse_backup if coarse_backup is not None else backup, moving_sci_path)
        if coarse_backup is not None:
            coarse_backup.unlink()
            backup.unlink()
        raise RuntimeError(
            f"Astrometric correction for {moving_sci_path} did not improve "
            f"agreement with {reference_sci_path} "
            f"(before={before_mag * 1000:.1f} mas, after={after_mag * 1000:.1f} mas) "
            "-- reverted from backup. The measured offset or its sign is "
            "probably wrong for this pair; do not trust either header.")

    backup.unlink()
    if coarse_backup is not None:
        coarse_backup.unlink()
        before_shift = (before_shift[0] + coarse_applied[0], before_shift[1] + coarse_applied[1])
    print(f"  [Defect 1 fix] {moving_sci_path.name}: corrected by "
          f"dRA={before_shift[0] * 1000:+.1f} mas, dDec={before_shift[1] * 1000:+.1f} mas in {n_pass} pass(es) "
          f"(residual vs {reference_sci_path.name}: {after_mag * 1000:.2f} mas)")
    return before_shift, after, True, info


# ── Defect 2: DQ CR-flag survival assertion ─────────────────────────────────
#
# resetbits in this codebase is already explicit everywhere (never left at
# drizzlepac's "4096" default in a spot where that would erase real CR
# flags) -- see the audit. This assertion is the safety net the audit asked
# for regardless: a cheap, loud check that bit-4096 flags actually survived
# a drizzle call, so a future edit that reintroduces the erasure bug fails
# a run instead of silently producing an unmasked mosaic.

def assert_dq_flag_fraction(fits_paths, bit=4096, min_frac=0.0, label=""):
    """Raise if none of `fits_paths` still carries `bit` in its DQ arrays."""
    total = 0
    flagged = 0
    for p in fits_paths:
        with fits.open(p) as hdul:
            for hdu in hdul:
                if hdu.name == 'DQ' and hdu.data is not None:
                    dq = hdu.data
                    total += dq.size
                    flagged += int(np.sum((dq & bit) != 0))
    frac = (flagged / total) if total else 0.0
    if frac <= min_frac:
        raise AssertionError(
            f"[Defect 2 check{' — ' + label if label else ''}] "
            f"DQ bit {bit} fraction is {frac * 100:.4f}% (<= {min_frac * 100:.4f}%) "
            f"across {list(fits_paths)} -- CR flags appear to have been erased "
            "by this drizzle call (resetbits cleared the wrong bit, or a prior "
            "step never wrote them). Refusing to continue with an unmasked stack."
        )
    return frac


# ── Defect 4: tweakreg shiftfile NaN check ──────────────────────────────────
#
# Confirmed against the installed drizzlepac (imgclasses.py:performFit): when
# an exposure has too few matches (self.goodmatch=False, i.e. below minobj),
# drizzlepac sets fit['offset']=[nan,nan], fit['rot']=nan, fit['scale']=[nan]
# but still writes that image's row to the shiftfile, and with
# updatehdr=True it *still* stamps the new WCSNAME into that exposure's
# header regardless. So the shiftfile is the only place the failure is
# visible after the fact -- parse it and refuse to continue rather than
# ship a header that lies about the data.

def check_shiftfile_for_nan(shiftfile_path):
    path = Path(shiftfile_path)
    if not path.exists():
        raise FileNotFoundError(f"Expected TweakReg shiftfile not found: {path}")

    bad_rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            # columns per drizzlepac.imgclasses.Image.get_shiftfile_row:
            # name, xshift, yshift, rot, scale, xrms, yrms
            if any(p.lower() == 'nan' for p in parts[1:]):
                bad_rows.append(line)

    if bad_rows:
        raise RuntimeError(
            "[Defect 4 check] TweakReg produced NaN shift/rotation/scale for "
            f"the following exposure(s) in {path} (fit failed, most likely "
            "below minobj):\n  " + "\n  ".join(bad_rows) +
            "\nWith updatehdr=True, drizzlepac stamps the 'aligned' WCSNAME "
            "onto these files regardless of the failed fit -- refusing to "
            "continue rather than ship headers that misrepresent the data. "
            "Re-run with a lower threshold/minobj or inspect the exposure."
        )


# ── Defect 4b: tweakreg shiftfile fit-quality check ─────────────────────────
#
# check_shiftfile_for_nan above only catches the case where drizzlepac gives
# up entirely (NaN row). It does NOT catch a fit that converged onto junk,
# which is the more dangerous outcome because nothing downstream complains.
#
# Example of such a fit (three exposures of one IR visit, from a surviving shiftfile):
#
#   ie5060bcq_crclean.fits  -0.664 1.384  rot=359.960595  scale=1.001509
#                                         xrms=4.365  yrms=4.724
#
# Those are three exposures of a single visit, dithered by POSTARG alone, so
# the true relative solution is a sub-pixel shift with rot=0 and scale=1 to
# ~1e-5. A 4.4 px residual with a 0.04 deg rotation and a 1.5e-3 scale change
# means xyxymatch paired noise peaks, not sources -- a direct consequence of
# a large match tolerance in a sparse field.
#
# Warn-only by default at the function level: the call site in hst_reduction.ir_drizzler passes
# config.SHIFTFILE_QC_RAISE (True by default). Set that to False to merely warn and inspect the result.

# Two exposures of the same visit should align to well under a pixel; 1.0 px
# is a deliberately generous line between "real fit" and "matched noise".
SHIFTFILE_MAX_RMS_PX = 1.0
SHIFTFILE_MAX_ROT_DEG = 0.1
SHIFTFILE_MAX_SCALE_DEV = 1e-3


def check_shiftfile_fit_quality(shiftfile_path, raise_on_fail=False):
    """Flag TweakReg rows that converged but onto an implausible solution.

    Returns the list of suspect rows (empty if all rows look sane).
    """
    path = Path(shiftfile_path)
    if not path.exists():
        raise FileNotFoundError(f"Expected TweakReg shiftfile not found: {path}")

    suspect = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            try:
                xsh, ysh, rot, scale, xrms, yrms = (float(v) for v in parts[1:7])
            except (ValueError, IndexError):
                continue
            # The reference image's own row is an exact identity by construction.
            if (xsh, ysh, rot, scale) == (0.0, 0.0, 0.0, 1.0):
                continue
            # rot is reported in [0, 360); fold it to a signed deviation from 0.
            rot_dev = min(abs(rot), abs(rot - 360.0))
            reasons = []
            if max(xrms, yrms) > SHIFTFILE_MAX_RMS_PX:
                reasons.append(f'rms={max(xrms, yrms):.3f}px > {SHIFTFILE_MAX_RMS_PX}')
            if rot_dev > SHIFTFILE_MAX_ROT_DEG:
                reasons.append(f'rot={rot_dev:.4f}deg > {SHIFTFILE_MAX_ROT_DEG}')
            if abs(scale - 1.0) > SHIFTFILE_MAX_SCALE_DEV:
                reasons.append(f'|scale-1|={abs(scale - 1.0):.2e} > {SHIFTFILE_MAX_SCALE_DEV:.0e}')
            if reasons:
                suspect.append((Path(parts[0]).name, '; '.join(reasons), line))

    if suspect:
        msg = (
            "[Defect 4b check] TweakReg converged onto an implausible fit for "
            f"the following exposure(s) in {path}:\n  "
            + "\n  ".join(f'{name}: {why}' for name, why, _ in suspect)
            + "\nFor same-visit exposures expect sub-pixel rms, rot~0 and "
              "scale~1. A large residual usually means 'tolerance' is too "
              "loose for how sparse this field is -- lower 'tolerance' (and "
              "'tweak_threshold' to find more real sources) for this target "
              "via TWEAK_PARAM_OVERRIDES in config.py."
        )
        if raise_on_fail:
            raise RuntimeError(msg)
        print(f'[WARN] {msg}')
    return suspect


# ── Defect 5: N=2 cosmic-ray rejection ──────────────────────────────────────
#
# driz_cr's own median-based rejection degenerates to an average at N=2 and
# cannot reliably separate a CR from an undersampled source core. This
# section implements the four-part fix from the audit:
#   (a) L.A.Cosmic in PSF-convolution mode (astroscrappy)
#   (b) explicit source protection via repeat detection between the two
#       exposures
#   (c) combine_type='minmed' (already drizzlepac's default here, pinned
#       explicitly at the call site in hst_reduction.py)
#   (d) pairwise rejection in the output frame, mapped back to detector
#       coordinates through the full distortion model

def unflag_source_cores(flc_path, bit=4096, min_area_px=30, max_elongation=3.0, min_peak_sigma=10.0,
                        faint_min_area_px=0, faint_max_elongation=2.0):
    """Clear DQ `bit` in every SCI/DQ extension of an exposure (a WORKING COPY -- the file is modified
    in place) for connected flagged regions that are the cores of real sources rather than cosmic rays:
    area >= min_area_px, round (axis ratio from second moments <= max_elongation) and bright (peak
    >= min_peak_sigma robust sky sigmas above the sky). See config.CORE_PROTECTION_DEFAULTS for why.

    Second rule (faint_min_area_px > 0): a flagged region of >= faint_min_area_px px that is round
    (axis ratio <= faint_max_elongation) is also cleared whatever its peak -- the archive flags the
    cores of FAINT galaxies too (a ring of light with a black hole in the middle), and no cosmic-ray hit
    is a round blob that big (hits are a few px or thin tracks).

    Returns {'regions_cleared', 'pixels_cleared', 'regions_flagged', 'pixels_flagged'} summed over
    the extensions."""
    from scipy import ndimage
    out = dict(regions_cleared=0, pixels_cleared=0, regions_flagged=0, pixels_flagged=0)
    with fits.open(flc_path, mode='update') as hdul:
        n_sci = sum(1 for h in hdul if h.name == 'SCI')
        for ext in range(1, n_sci + 1):
            sci = np.asarray(hdul['SCI', ext].data, dtype=float)
            dq = hdul['DQ', ext].data
            flagged = (dq & bit) > 0
            if not flagged.any():
                continue
            ok = (dq == 0) & np.isfinite(sci)
            _, sky, sigma = sigma_clipped_stats(sci[ok], sigma=3.0, maxiters=5)
            if not np.isfinite(sigma) or sigma <= 0:
                continue
            lab, n = ndimage.label(flagged, structure=np.ones((3, 3)))
            area = ndimage.sum(flagged, lab, range(1, n + 1)).astype(int)
            peak = ndimage.maximum(np.where(np.isfinite(sci), sci, -np.inf), lab, range(1, n + 1))
            out['regions_flagged'] += int(n); out['pixels_flagged'] += int(area.sum())
            clear = np.zeros(n + 1, dtype=bool)
            objs = ndimage.find_objects(lab)
            bright = (area >= min_area_px) & ((np.asarray(peak) - sky) / sigma >= min_peak_sigma)
            faint = (area >= faint_min_area_px) if faint_min_area_px > 0 else np.zeros(n, dtype=bool)
            for i in np.nonzero(bright | faint)[0]:
                sl = objs[i]
                ys, xs = np.nonzero(lab[sl] == i + 1)
                cov = np.cov(np.vstack([xs, ys]))
                ev = np.sort(np.linalg.eigvalsh(cov))
                elong = float(np.sqrt(ev[1] / max(ev[0], 1e-6)))
                if (bright[i] and elong <= max_elongation) or (faint[i] and elong <= faint_max_elongation):
                    clear[i + 1] = True
            if clear.any():
                m = clear[lab]
                dq[m] &= ~np.int16(bit) if dq.dtype.kind == 'i' else ~dq.dtype.type(bit)
                hdul['DQ', ext].data = dq
                out['regions_cleared'] += int(clear.sum()); out['pixels_cleared'] += int(m.sum())
        hdul.flush()
    return out


def fill_flagged_pixels(flc_path, bit=4096, sigma=1.5, max_iter=6):
    """LONE-EXPOSURE helper (WORKING COPY, modified in place): replace every SCI pixel flagged `bit` by the
    normalised-Gaussian average of the unflagged pixels around it (clean ones only; grown iteratively for
    wide regions) and clear the flag. Where no other exposure covers a flagged pixel, a zero-weight pixel
    is a hole at 0 in the mosaic -- visible as a black dot inside a faint galaxy -- while the interpolated
    value is a far smaller error than that hole (and than the archive's own value for a cosmic-ray hit).
    Returns {'pixels_filled'}. Saturated / bad / hot pixels (other DQ bits) are neither used nor touched."""
    from scipy import ndimage
    tot = 0
    with fits.open(flc_path, mode='update') as hdul:
        n_sci = sum(1 for h in hdul if h.name == 'SCI')
        for ext in range(1, n_sci + 1):
            sci = np.asarray(hdul['SCI', ext].data, dtype=float)
            dq = hdul['DQ', ext].data
            todo = ((dq & bit) > 0) & ((dq & ~np.asarray(bit, dtype=dq.dtype)) == 0)   # only-this-bit pixels
            if not todo.any():
                continue
            use = ((dq & bit) == 0) & (dq == 0) & np.isfinite(sci)
            filled = np.zeros(sci.shape, dtype=bool)
            out = sci.copy()
            s = float(sigma)
            for _ in range(max_iter):
                num = ndimage.gaussian_filter(np.where(use, sci, 0.0), s)
                den = ndimage.gaussian_filter(use.astype(float), s)
                ok = todo & ~filled & (den > 0.05)
                out[ok] = num[ok] / den[ok]
                filled |= ok
                if not (todo & ~filled).any():
                    break
                s *= 1.6
            hdul['SCI', ext].data = out.astype(hdul['SCI', ext].data.dtype)
            dq[filled] &= ~np.int16(bit) if dq.dtype.kind == 'i' else ~dq.dtype.type(bit)
            hdul['DQ', ext].data = dq
            tot += int(filled.sum())
        hdul.flush()
    return {'pixels_filled': tot}


def lacosmic_flag(data, gain=1.0, readnoise=3.1, sigclip=4.0, objlim=3.0,
                   psffwhm=1.9, inmask=None, sigfrac=0.3, niter=4):
    """
    L.A.Cosmic CR mask for one exposure, in PSF-convolution mode.

    fsmode='median' (astroscrappy's default) compares each pixel to a
    median-filtered version of itself and cannot tell a sharp CR from an
    undersampled stellar core at F200LP's ~1.9 px FWHM -- fsmode='convolve'
    with an explicit Gaussian PSF model avoids that failure mode (see the
    audit: median mode destroyed 14-29% of real source cores in testing on
    this dataset).
    """
    import astroscrappy
    mask, _clean = astroscrappy.detect_cosmics(
        np.asarray(data, dtype=float), inmask=inmask,
        gain=gain, readnoise=readnoise,
        sigclip=sigclip, objlim=objlim, sigfrac=sigfrac, niter=niter,
        fsmode='convolve', psfmodel='gauss', psffwhm=psffwhm,
        cleantype='meanmask', verbose=False,
    )
    return mask


def reference_protection_mask(flc_path, ext_ver, ref_sci_path, nsigma=2.5, smooth_sigma=1.5,
                              min_pixels=6, grow=2, step=2):
    """
    Boolean mask on one chip of `flc_path` (SCI,`ext_ver` grid): True where an independent,
    cosmic-ray-rejected mosaic of the same field (`ref_sci_path`, e.g. the F140W drizzle of a target
    whose F200LP is a single exposure) shows real signal. A cosmic ray never repeats in another
    filter, so anything bright in the reference is a real source (stars, galaxies, lensed arcs)
    and must not be flagged. Returns (protected, covered): `covered` is True where the reference
    has data at all (outside it, nothing can be vouched for).

    Detection is on the reference: Gaussian-smoothed, `nsigma` above its robust sky scatter,
    at least `min_pixels` connected, then grown by `grow` reference pixels.
    """
    from scipy import ndimage
    from photutils.segmentation import detect_sources

    with fits.open(ref_sci_path) as href:
        hdu = next(h for h in href if h.data is not None and h.data.ndim == 2)
        ref = np.nan_to_num(np.asarray(hdu.data, dtype=float))
        rwcs = WCS(hdu.header)
    valid = ref != 0
    _, med, std = sigma_clipped_stats(ref[valid], sigma=3.0, maxiters=5)
    sm = ndimage.gaussian_filter(ref - med, smooth_sigma)
    _, _, sstd = sigma_clipped_stats(sm[valid], sigma=3.0, maxiters=5)
    seg = detect_sources(sm, nsigma * sstd, npixels=min_pixels)
    segm = np.zeros(ref.shape, dtype=bool) if seg is None else (seg.data > 0)
    if grow > 0:
        segm = ndimage.binary_dilation(segm, iterations=int(grow))

    with fits.open(flc_path) as hdul:
        cwcs = WCS(hdul['SCI', ext_ver].header, hdul)
        ny, nx = hdul['SCI', ext_ver].data.shape
    yy, xx = np.mgrid[0:ny:step, 0:nx:step]
    ra, dec = cwcs.all_pix2world(xx.ravel(), yy.ravel(), 0)
    fx, fy = rwcs.all_world2pix(ra, dec, 0)
    fx, fy = np.round(fx).astype(int), np.round(fy).astype(int)
    ok = (fx >= 0) & (fx < ref.shape[1]) & (fy >= 0) & (fy < ref.shape[0])
    prot = np.zeros(xx.size, dtype=bool)
    cov = np.zeros(xx.size, dtype=bool)
    prot[ok] = segm[fy[ok], fx[ok]]
    cov[ok] = valid[fy[ok], fx[ok]]
    up = np.ones((step, step), dtype=bool)
    prot = np.kron(prot.reshape(xx.shape), up)[:ny, :nx]
    cov = np.kron(cov.reshape(xx.shape), up)[:ny, :nx]
    return prot, cov


def lacosmic_single_exposure(data, bad, gain=1.0, readnoise=3.1, sigclip=4.0, objlim=5.0,
                             sigfrac=0.3, niter=4, fsmode='median', psffwhm=1.9, passes=2, grow=1,
                             protect=None, track_nsigma=5.0, track_min_area=4, track_min_elong=3.0):
    """
    Cosmic-ray mask for a SINGLE exposure (no second frame to compare against).

    1. L.A.Cosmic, `passes` times (each pass sees the previous passes' pixels as bad, so CRs that
       sit next to / on top of one another get peeled off). Default fsmode='median': it flags
       3x the pixels convolve mode does on UVIS 300 s frames (convolve left most fat CR blobs
       alone); the damage to real sources that made the N=2 path prefer 'convolve' is
       avoided here by `protect`, not by the detector.
    2. Track pass: connected groups of >`track_nsigma` pixels that are long and thin
       (elongation >= `track_min_elong`, >= `track_min_area` px) -- grazing-incidence CR tracks, which
       L.A.Cosmic's fine-structure test reads as a source and keeps.
    3. Everything in `protect` (True = vouched-for real source) is un-flagged, then the mask is
       grown by `grow` px so the CR wings go too.

    Returns (mask, stats dict). `bad` = pixels to ignore (non-CR DQ flags).
    """
    import astroscrappy
    from scipy import ndimage

    data = np.asarray(data, dtype=float)
    bad = np.asarray(bad, dtype=bool)
    mask = np.zeros(data.shape, dtype=bool)
    kw = dict(psfmodel='gauss', psffwhm=psffwhm) if fsmode == 'convolve' else {}
    for _ in range(max(1, int(passes))):
        m, _clean = astroscrappy.detect_cosmics(
            data, inmask=(bad | mask), gain=gain, readnoise=readnoise, sigclip=sigclip, objlim=objlim,
            sigfrac=sigfrac, niter=niter, fsmode=fsmode, cleantype='meanmask', verbose=False, **kw)
        new = m & ~mask
        mask |= m
        if not new.any():
            break
    n_lac = int(mask.sum())

    n_track = 0
    if track_nsigma and track_nsigma > 0:
        _, sky, sd = sigma_clipped_stats(data[~bad & ~mask], sigma=3.0, maxiters=5)
        cand = (data - sky) > track_nsigma * sd
        if protect is not None:
            cand &= ~protect
        cand &= ~bad
        lab, n = ndimage.label(cand, structure=np.ones((3, 3)))
        if n:
            area = ndimage.sum(cand, lab, range(1, n + 1)).astype(int)
            objs = ndimage.find_objects(lab)
            for i in np.nonzero(area >= track_min_area)[0]:
                sl = objs[i]
                ys, xs = np.nonzero(lab[sl] == i + 1)
                ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([xs, ys]))))
                if np.sqrt(ev[1] / max(ev[0], 1e-6)) >= track_min_elong:
                    sub = mask[sl]
                    sub[lab[sl] == i + 1] = True
                    n_track += int(len(xs))
    if grow and grow > 0:
        mask = ndimage.binary_dilation(mask, structure=np.ones((3, 3)), iterations=int(grow))
    n_prot = 0
    if protect is not None:
        n_prot = int((mask & protect).sum())
        mask &= ~protect
    mask &= ~bad
    return mask, {'lacosmic_px': n_lac, 'track_px': n_track, 'unflagged_protected_px': n_prot,
                  'final_px': int(mask.sum())}


def detect_source_positions(data, fwhm=1.9, nsigma=5.0):
    """
    DAOStarFinder source list (x, y, flux) for repeat detection.

    sharplo/sharphi/roundlo/roundhi added after a real run on this target
    showed why they matter: without shape filtering, this found 636
    "confirmed" repeat-detected sources between the two F200LP exposures --
    far more than the ~47-54 real sources expected for this field. The
    excess is chance coincidences between cosmic-ray-driven spurious
    DAOStarFinder detections in each exposure (there are thousands of CR
    pixels pre-masking; even a small per-pixel coincidence probability
    across a multi-megapixel frame adds up), i.e. the same "DQ/shape-blind
    detection picks up CRs as sources" failure mode as Defect 3, just in
    this module's own source finder rather than TweakReg's. These cuts
    match what worked for the Defect 1 offset measurement's source finder.
    """
    from astropy.stats import sigma_clipped_stats
    from photutils.detection import DAOStarFinder

    mean, median, std = sigma_clipped_stats(data, sigma=3.0, maxiters=5)
    finder = DAOStarFinder(fwhm=fwhm, threshold=nsigma * std,
                           sharplo=0.3, sharphi=0.9, roundlo=-0.5, roundhi=0.5)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        return np.empty((0, 2)), np.empty((0,))
    xy = np.column_stack([sources['xcentroid'], sources['ycentroid']])
    return xy, np.asarray(sources['flux'])


def build_source_protection_mask(shape, xy_pixels, radius_px=4):
    """Boolean mask, True within `radius_px` of any (x, y) in `xy_pixels`."""
    mask = np.zeros(shape, dtype=bool)
    ny, nx = shape
    r2 = radius_px ** 2
    for x, y in xy_pixels:
        x0, x1 = max(0, int(x - radius_px)), min(nx, int(x + radius_px) + 1)
        y0, y1 = max(0, int(y - radius_px)), min(ny, int(y + radius_px) + 1)
        if x1 <= x0 or y1 <= y0:
            continue
        yy, xx = np.mgrid[y0:y1, x0:x1]
        mask[y0:y1, x0:x1] |= ((xx - x) ** 2 + (yy - y) ** 2) <= r2
    return mask


def repeat_detected_protection_mask(exp1_drz_path, exp2_drz_path, match_radius_arcsec=0.15,
                                     fwhm=3.0, nsigma=5.0):
    """
    Cross-match sources independently detected in two single-exposure
    drizzles (same output grid) and return their matched sky positions.

    Anything detected at the same sky position in both single-exposure
    drizzles cannot be a cosmic ray (a CR in one exposure has ~zero chance
    of landing on the same sky pixel in the other, independently-dithered
    exposure) -- this is a hard guarantee independent of L.A.Cosmic tuning,
    which is what lets step (a) run aggressively without risking real flux.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u

    with fits.open(exp1_drz_path) as h1, fits.open(exp2_drz_path) as h2:
        d1 = next(h for h in h1 if h.data is not None and h.data.ndim == 2)
        d2 = next(h for h in h2 if h.data is not None and h.data.ndim == 2)
        wcs1, wcs2 = WCS(d1.header), WCS(d2.header)
        xy1, _ = detect_source_positions(np.asarray(d1.data, dtype=float), fwhm=fwhm, nsigma=nsigma)
        xy2, _ = detect_source_positions(np.asarray(d2.data, dtype=float), fwhm=fwhm, nsigma=nsigma)

    if len(xy1) == 0 or len(xy2) == 0:
        return SkyCoord([], [], unit='deg')

    sky1 = wcs1.pixel_to_world(xy1[:, 0], xy1[:, 1])
    sky2 = wcs2.pixel_to_world(xy2[:, 0], xy2[:, 1])
    idx, sep2d, _ = sky1.match_to_catalog_sky(sky2)
    matched = sep2d < (match_radius_arcsec * u.arcsec)
    return sky1[matched]


def sky_to_detector_pixels(sky_coords, exposure_sci_path):
    """
    Map sky positions to detector (x, y) pixel coordinates of one raw
    exposure's SCI extension, through its full distortion model (SIP +
    D2IM), via astropy WCS all_world2pix on the exposure's own header WCS
    (which for a calibrated flt/flc already includes the SIP + D2IM/NPOL
    corrections drizzlepac wrote into it).
    """
    with fits.open(exposure_sci_path) as hdul:
        wcs = WCS(hdul['SCI', 1].header, hdul)
    x, y = wcs.world_to_pixel(sky_coords)
    return np.column_stack([x, y])


def apply_custom_cr_dq(fits_path, ext_ver, cr_mask, protect_mask=None, bit=8192):
    """
    Write `cr_mask` (True = cosmic ray) into DQ bit `bit` of one SCI/DQ
    extension pair, clearing any protected pixels first. Uses bit 8192
    (not 4096) deliberately -- see Defect 2 -- so this never collides with
    archive or driz_cr flags, and downstream AstroDrizzle calls only need
    resetbits=0 to keep these flags alive to the final drizzle.
    """
    mask = cr_mask.copy()
    if protect_mask is not None:
        mask &= ~protect_mask
    with fits.open(fits_path, mode='update') as hdul:
        dq = hdul['DQ', ext_ver].data
        dq[mask] = dq[mask] | bit
        hdul.flush()
    return int(mask.sum())


def pairwise_reject_output_frame(single_drz_paths, exposure_sci_paths, threshold_k=4.0,
                                 dilation_px=1, protect_sky=None, protect_radius_px=4,
                                 robust_sigma=False, protect_min_nsigma=None):
    """
    Compare the two single-exposure drizzles (same output grid) directly
    and flag pixels where one is a large positive excursion relative to the
    other -- cosmic rays are always positive excursions, so a simple
    two-sided z-score-style comparison catches residual CRs that survive
    (a)-(c). Threshold k=4.0 with single-pixel dilation is what the audit's
    reference implementation found worked (k=2.5 flagged ~25% of all pixels
    -- far too aggressive).

    `protect_sky` (SkyCoord, optional): confirmed real sources from the same
    repeat-detection catalog step (b) uses. A real run
    without this showed why it's needed: 15 of 20 confirmed sources lost
    flux below the CR-free floor even though steps (a)-(c) protected them,
    because this step -- comparing the two exposures directly in the output
    frame -- has no way to know which pixels are protected unless told.
    Bright, dithered sources naturally show larger per-pixel differences
    between two exposures near their PSF core/wings (sub-pixel registration
    residuals, not cosmic rays), and this step was flagging exactly that.

    Flagged output-frame pixels are mapped back to each exposure's detector
    coordinates through each chip's full astropy WCS (SIP + D2IM lookup tables;
    output pixel -> sky -> chip pixel), grown by one detector pixel, and the
    corresponding DQ bit 8192 pixels are set so a final re-drizzle picks them up.

    Returns the number of detector pixels actually newly flagged in each exposure.
    """
    from scipy.ndimage import binary_dilation

    assert len(single_drz_paths) == 2 and len(exposure_sci_paths) == 2

    with fits.open(single_drz_paths[0]) as h0, fits.open(single_drz_paths[1]) as h1:
        d0 = next(h for h in h0 if h.data is not None and h.data.ndim == 2)
        d1 = next(h for h in h1 if h.data is not None and h.data.ndim == 2)
        a = np.asarray(d0.data, dtype=float)
        b = np.asarray(d1.data, dtype=float)
        out_wcs = WCS(d0.header)

    diff = a - b
    vals = diff[np.isfinite(diff) & (diff != 0)]
    if robust_sigma:
        # 1.4826 x MAD: not inflated by the very outliers (cosmic rays, undersampled source
        # residuals) this step is trying to find, unlike a plain standard deviation
        sigma = 1.4826 * np.nanmedian(np.abs(vals - np.nanmedian(vals)))
    else:
        sigma = np.nanstd(vals)
    if not np.isfinite(sigma) or sigma == 0:
        return [0, 0]

    flag_a = diff > threshold_k * sigma   # a is a positive excursion vs b -> CR in exposure a
    flag_b = diff < -threshold_k * sigma  # b is a positive excursion vs a -> CR in exposure b
    if dilation_px:
        flag_a = binary_dilation(flag_a, iterations=dilation_px)
        flag_b = binary_dilation(flag_b, iterations=dilation_px)

    if protect_min_nsigma:
        # Shape-agnostic protection: a cosmic ray cannot be in BOTH exposures, so a pixel that
        # is significantly bright in both single-exposure drizzles is real signal (an arc, a
        # blend, a PSF wing) whatever its shape, and a large a-b difference there is just
        # sub-pixel registration/PSF mismatch. Only pixels where the DIMMER exposure is near
        # sky level can be flagged. Grown by 2 px so a source's whole footprint is covered.
        def rsig(v):
            v = v[np.isfinite(v) & (v != 0)]
            return 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))
        both_bright = np.minimum(a, b) > protect_min_nsigma * max(rsig(a), rsig(b))
        both_bright = binary_dilation(both_bright, iterations=2)
        flag_a &= ~both_bright
        flag_b &= ~both_bright

    if protect_sky is not None and len(protect_sky):
        out_xy = np.column_stack(out_wcs.world_to_pixel(protect_sky))
        protect_mask = build_source_protection_mask(a.shape, out_xy, radius_px=protect_radius_px)
        flag_a &= ~protect_mask
        flag_b &= ~protect_mask

    n_flagged = []
    for flag_mask, exp_path in ((flag_a, exposure_sci_paths[0]), (flag_b, exposure_sci_paths[1])):
        ys, xs = np.nonzero(flag_mask)
        if len(xs) == 0:
            n_flagged.append(0)
            continue
        # output-frame pixel -> sky (the drizzled single-exposure image has a plain WCS) ->
        # each chip's detector pixel through that chip's full WCS (SIP + D2IM lookup tables,
        # astropy WCS built with the file so the lookup tables are found).
        # drizzlepac.pixtopix.tran was used here before; with the installed drizzlepac it
        # needs extension-qualified file names ('x.fits[sci,1]'), was called without them,
        # returned coordinates in the billions, and so flagged NOTHING while still
        # reporting large counts -- this step silently did nothing.
        ra, dec = out_wcs.pixel_to_world_values(xs.astype(float), ys.astype(float))
        written = 0
        with fits.open(exp_path, mode='update') as hdul:
            n_sci = sum(1 for h in hdul if h.name == 'SCI')
            for ext_ver in range(1, n_sci + 1):
                chip_wcs = WCS(hdul['SCI', ext_ver].header, hdul)
                det_x, det_y = chip_wcs.all_world2pix(ra, dec, 0)
                naxis1, naxis2 = hdul['SCI', ext_ver].header['NAXIS1'], hdul['SCI', ext_ver].header['NAXIS2']
                in_chip = (np.isfinite(det_x) & np.isfinite(det_y) &
                           (det_x >= 0) & (det_x < naxis1) & (det_y >= 0) & (det_y < naxis2))
                if not np.any(in_chip):
                    continue
                dq = hdul['DQ', ext_ver].data
                ix = np.clip(np.round(det_x[in_chip]).astype(int), 0, naxis1 - 1)
                iy = np.clip(np.round(det_y[in_chip]).astype(int), 0, naxis2 - 1)
                hit = np.zeros(dq.shape, dtype=bool)
                hit[iy, ix] = True
                # one output pixel (0.05") covers ~1.6 detector pixels (0.04"): grow by one
                # detector pixel so the whole footprint of a flagged event is covered
                hit = binary_dilation(hit, iterations=1)
                newly = hit & ((dq & 8192) == 0)
                dq[hit] = dq[hit] | 8192
                written += int(newly.sum())
            hdul.flush()
        n_flagged.append(written)        # detector pixels actually flagged (not output pixels selected)

    return n_flagged


# ── Defect 6: tweakreg skysigma/count-rate mismatch ─────────────────────────
#
# drizzlepac's automatic source-detection sigma (computesig=True, the
# default whenever imagefindcfg doesn't set skysigma) estimates background
# noise as sigma = sqrt(2 * mode) -- a Poisson-noise formula that assumes
# the image is in raw COUNTS. Every image this pipeline hands to TweakReg
# is BUNIT='ELECTRONS/S' (count RATE, post-calibration), so that estimate
# is inflated by roughly sqrt(exposure time) -- e.g. for a 399s exposure,
# sqrt(399) ~= 20x. Confirmed directly against a real batch failure
# (an IR frame): drizzlepac's auto-sigma was 1.265
# against an empirical (sigma-clipped, DQ-masked) pixel sigma of 0.073 --
# a 17x inflation, matching the sqrt(exptime) prediction. The effect is a
# real detection threshold roughly (inflation)x stricter than the
# 'threshold' parameter asks for, silently discarding genuine sources on
# every target -- it only shows up as an outright failure (zero sources
# found, "Fewer than two images available for alignment") in fields with no
# companion bright enough to survive the inflated cut anyway, but degrades
# alignment quality (fewer real matches to fit against) everywhere else.
#
# Fix: measure sigma ourselves from the actual pixel data (sigma-clipped,
# DQ-masked, same convention TweakReg itself would want) and pass it via
# skysigma with computesig=False, bypassing the flawed auto-estimate.

def compute_skysigma(fits_paths, dq_mask_bits=4096, sigma=3.0):
    """Empirical, DQ-masked, sigma-clipped background sigma for a set of
    crclean.fits files, to pass as TweakReg's imagefindcfg['skysigma'] with
    computesig=False. One representative value (median across every SCI
    extension of every input file) is returned since TweakReg's skysigma
    is a single shared value across all images in one call; the per-image
    values are typically within ~15% of each other for exposures of the
    same target/filter, so this is a reasonable shared estimate.
    """
    sigmas = []
    for path in fits_paths:
        with fits.open(path) as hdul:
            n_sci = sum(1 for h in hdul if h.name == 'SCI')
            for ext_ver in range(1, n_sci + 1):
                data = hdul['SCI', ext_ver].data
                dq = hdul['DQ', ext_ver].data if ('DQ', ext_ver) in hdul else None
                mask = (dq & dq_mask_bits) != 0 if dq is not None else None
                _, _, std = sigma_clipped_stats(data, mask=mask, sigma=sigma)
                sigmas.append(std)
    return float(np.median(sigmas))
