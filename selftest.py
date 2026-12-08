"""
selftest.py — fast synthetic checks of the pipeline's alignment, screening and naming logic.

No MAST access and no real data needed (a few seconds):

    python selftest.py

Each check builds synthetic inputs with a KNOWN answer (e.g. a star field shifted by a known
number of milliarcseconds) and asserts the pipeline recovers it. Run it after changing
pipeline_qc.py, hst_reduction.py or layout.py. Exit status is non-zero if any check fails.

Covered:
  * offset estimators recover an injected shift (independent detection and forced centroids)
  * reconcile_filter_astrometry converges on, and applies, an injected shift
  * a not-significant offset is left alone
  * exposure screening: zero EXPTIME, bad EXPFLAG, lost guide-star lock, streaked frame
  * layout naming round trip (combined product names carry every PID, no 'PID' text)
  * stale-product cleanup and superseded-stamp cleanup
  * the GUI backend's file edits (stamp config row, coordinate pin) change only what they should
"""

import shutil
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

import layout
import pipeline_qc as q

_RESULTS = []


def check(name):
    def deco(fn):
        def run():
            try:
                fn()
                _RESULTS.append((name, True, ''))
            except Exception as exc:                                   # noqa: BLE001
                _RESULTS.append((name, False, f'{type(exc).__name__}: {exc}\n{traceback.format_exc(limit=3)}'))
        run._name = name
        return run
    return deco


# ── synthetic data ───────────────────────────────────────────────────────────

def star_field(path, shift_mas=(0.0, 0.0), size=1500, scale=0.05, n_stars=140, seed=1,
               fwhm_px=2.2, noise=0.02, cosmic_rays=0):
    """Write a synthetic drizzled mosaic: the SAME stars (fixed seed) on a TAN WCS whose CRVAL
    is displaced by `shift_mas` (dRA*cos(dec), dDec), i.e. the image content is displaced on
    the sky by -shift relative to the unshifted version. Returns the path."""
    rng = np.random.default_rng(seed)
    xs = rng.uniform(40, size - 40, n_stars)
    ys = rng.uniform(40, size - 40, n_stars)
    amp = rng.uniform(0.6, 6.0, n_stars)
    yy, xx = np.mgrid[:size, :size]
    sig = fwhm_px / 2.3548
    img = np.zeros((size, size))
    for x, y, a in zip(xs, ys, amp):
        x0, x1, y0, y1 = int(x) - 8, int(x) + 9, int(y) - 8, int(y) + 9
        img[y0:y1, x0:x1] += a * np.exp(-(((xx[y0:y1, x0:x1] - x) ** 2 + (yy[y0:y1, x0:x1] - y) ** 2) / (2 * sig ** 2)))
    nrng = np.random.default_rng(seed + 100 + int(abs(shift_mas[0]) * 7 + abs(shift_mas[1]) * 3))
    img += nrng.normal(0, noise, img.shape)
    for _ in range(cosmic_rays):
        img[nrng.integers(5, size - 5), nrng.integers(5, size - 5)] += nrng.uniform(3, 10)
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    dec0 = -1.238
    w.wcs.crval = [31.556 + shift_mas[0] / 3.6e6 / np.cos(np.radians(dec0)), dec0 + shift_mas[1] / 3.6e6]
    w.wcs.crpix = [size / 2, size / 2]
    w.wcs.cdelt = [-scale / 3600.0, scale / 3600.0]
    fits.PrimaryHDU(img.astype('f4'), header=w.to_header()).writeto(path, overwrite=True)
    return path


def small_flc(path, exptime=300.0, expflag='NORMAL', fgslock='FINE/GYRO', streaks=False, seed=0, size=300):
    """A tiny FLC-like file: primary header keywords + two SCI/DQ chips."""
    rng = np.random.default_rng(seed)
    hdus = [fits.PrimaryHDU()]
    hdus[0].header['EXPTIME'] = exptime
    hdus[0].header['EXPFLAG'] = expflag
    hdus[0].header['FGSLOCK'] = fgslock
    for ver in (1, 2):
        d = rng.normal(40, 5, (size, size))
        for _ in range(60):                                   # ordinary cosmic rays / sources
            d[rng.integers(0, size), rng.integers(0, size)] += 200
        if streaks:                                           # guide-star-failure style trails
            for k in range(0, size, 18):
                rr = np.arange(size)
                d[(rr + k) % size, rr] += 120
                d[(rr + k + 1) % size, rr] += 120
        hdus.append(fits.ImageHDU(d.astype('f4'), name='SCI', ver=ver))
        hdus.append(fits.ImageHDU(np.zeros((size, size), 'i2'), name='DQ', ver=ver))
    fits.HDUList(hdus).writeto(path, overwrite=True)
    return path


# ── checks ───────────────────────────────────────────────────────────────────

@check('independent-detection estimator recovers an injected 120/-70 mas shift')
def _t_indep():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ref = star_field(d / 'ref.fits', seed=1)
        mov = star_field(d / 'mov.fits', shift_mas=(-120.0, 70.0), seed=1)   # content shifted +120,-70
        dra, ddec, n, sra, sdec = q.measure_filter_offset(ref, mov, return_stats=True)
        assert n >= 30, n
        assert abs(dra * 1000 - 120) < 4 and abs(ddec * 1000 + 70) < 4, (dra * 1000, ddec * 1000)


@check('forced-centroid estimator recovers an injected 45/0 mas shift')
def _t_forced():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ref = star_field(d / 'ref.fits', seed=2)
        mov = star_field(d / 'mov.fits', shift_mas=(-45.0, 0.0), seed=2)
        dra, ddec, n, sra, sdec = q.measure_offset_forced(ref, mov, [str(ref), str(mov)], min_matches=8)
        assert n >= 30, n
        assert abs(dra * 1000 - 45) < 5 and abs(ddec * 1000) < 5, (dra * 1000, ddec * 1000)


@check('reconcile_filter_astrometry converges on and applies an injected 140/-95 mas shift')
def _t_reconcile():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ref = star_field(d / 'ref.fits', seed=3)
        mov = star_field(d / 'mov.fits', shift_mas=(-140.0, 95.0), seed=3)
        crval0 = fits.getheader(mov)['CRVAL1'], fits.getheader(mov)['CRVAL2']
        before, after, applied, info = q.reconcile_filter_astrometry(ref, mov)
        assert applied
        assert abs(before[0] * 1000 - 140) < 5 and abs(before[1] * 1000 + 95) < 5, before
        assert np.hypot(*after) * 1000 < 5, after
        # and the header really moved by the right amount
        h = fits.getheader(mov)
        dra = (h['CRVAL1'] - crval0[0]) * 3.6e6 * np.cos(np.radians(crval0[1]))
        ddec = (h['CRVAL2'] - crval0[1]) * 3.6e6
        assert abs(dra - 140) < 5 and abs(ddec + 95) < 5, (dra, ddec)
        assert not list(d.glob('*.bak')), 'pre-correction backup should be removed after a verified success'


@check('an aligned pair is left untouched (offset not significant)')
def _t_noop():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        ref = star_field(d / 'ref.fits', seed=4)
        mov = star_field(d / 'mov.fits', shift_mas=(0.0, 0.0), seed=4, noise=0.03)
        h0 = dict(fits.getheader(mov))
        _b, _a, applied, _i = q.reconcile_filter_astrometry(ref, mov)
        assert not applied
        assert dict(fits.getheader(mov)) == h0


@check('astrometric reference: a much better archive fit wins over depth; similar fits, no fit stats or no a posteriori WCS fall back to the deepest filter')
def _t_reference_choice():
    import hst_reduction as hr

    def f(n_exp, n_post, err):
        return {'n_exp': n_exp, 'n_post': n_post, 'fit_err': err}
    # AGEL144149+144121A-like: F140W GSC242 fit ~20 mas, F606W Gaia fit ~3 mas -> F606W despite fewer exposures
    assert hr._choose_reference({'F140W': f(3, 3, 19.7), 'F606W': f(2, 2, 3.2)})[0] == 'F606W'
    # 2x worse but within the 10 mas floor: the choice makes no difference -> deepest
    assert hr._choose_reference({'F140W': f(3, 3, 3.5), 'F200LP': f(2, 2, 1.3)})[0] == 'F140W'
    # a filter with no fit statistics is never passed over
    assert hr._choose_reference({'F140W': f(3, 3, None), 'F200LP': f(2, 2, 1.0)})[0] == 'F140W'
    # only one filter is anchored: it wins whatever its fit quality
    assert hr._choose_reference({'F140W': f(3, 0, None), 'F814W': f(2, 2, 40.0)})[0] == 'F814W'
    # nothing anchored -> deepest overall
    assert hr._choose_reference({'F140W': f(3, 0, None), 'F200LP': f(2, 0, None)})[0] == 'F140W'
    # three filters: the poor IR fit is dropped, deepest of the two good ones wins
    ref, _, pool, worse = hr._choose_reference({'F140W': f(4, 4, 25.0), 'F200LP': f(2, 2, 3.0), 'F814W': f(3, 3, 4.0)})
    assert (ref, set(pool), worse) == ('F814W', {'F200LP', 'F814W'}, {'F140W'})

@check('exposure screen: EXPTIME=0, bad EXPFLAG, FGSLOCK and manual list are rejected; good and INDETERMINATE frames pass')
def _t_header_rules():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        assert layout.exposure_problem(small_flc(d / 'ok_flc.fits'), 'T') is None
        assert layout.exposure_problem(small_flc(d / 'ind_flc.fits', expflag='INDETERMINATE'), 'T') is None
        assert 'EXPTIME' in layout.exposure_problem(small_flc(d / 'a_flc.fits', exptime=0.0), 'T')
        assert 'EXPFLAG' in layout.exposure_problem(small_flc(d / 'b_flc.fits', expflag='TDF-DOWN AT EXPSTART'), 'T')
        assert 'FGSLOCK' in layout.exposure_problem(small_flc(d / 'c_flc.fits', fgslock='GYROS'), 'T')
        layout.EXCLUDED_EXPOSURES[('TESTTARGET', 'zzzz99xxx')] = 'test'
        try:
            assert 'manually' in layout.exposure_problem(small_flc(d / 'zzzz99xxx_flc.fits'), 'TESTTARGET')
        finally:
            layout.EXCLUDED_EXPOSURES.pop(('TESTTARGET', 'zzzz99xxx'))


@check('exposure screen: a streaked frame with a NORMAL header is caught by the pixel rule')
def _t_streak():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        inv = [('1', small_flc(d / f'{i}_flc.fits', seed=i)) for i in range(5)]
        inv.append(('1', small_flc(d / '9_flc.fits', seed=9, streaks=True)))
        kept, excluded = layout.screen_exposures(inv, 'T')
        names = {f.name for _, f, _ in excluded}
        assert names == {'9_flc.fits'}, names
        assert len(kept) == 5


@check('layout: combined names carry every PID (no "PID" text), round-trip through find_product')
def _t_layout():
    with tempfile.TemporaryDirectory() as d:
        t = Path(d) / 'AGEL000001+000001A'
        prod = layout.combined_product('AGEL000001+000001A', 'F200LP', 'WFC3', ['18479', '16773'], 2, t)
        prod.dir.mkdir(parents=True)
        assert prod.sci.name == 'AGEL000001+000001A_F200LP_WFC3_16773-18479_drc_sci_L2.fits', prod.sci.name
        assert 'PID' not in prod.sci.name
        prod.sci.write_bytes(b'')
        found = layout.find_product(t, 'F200LP')
        assert found.pids == ['16773', '18479'] and found.level == 2 and found.camera == 'WFC3'
        assert layout.data_level([('16773', Path('ienh44aaa_flt.fits')), ('16773', Path('ienh44bbb_flt.fits'))]) == 1
        assert layout.data_level([('16773', Path('ienh44aaa_flt.fits')), ('18479', Path('ifyz01bbb_flt.fits'))]) == 2


@check('layout: stale products of a different PID set are removed, current ones kept')
def _t_stale():
    with tempfile.TemporaryDirectory() as d:
        t = Path(d) / 'AGEL000001+000001A'
        old = layout.combined_product('AGEL000001+000001A', 'F200LP', 'WFC3', ['16773'], 1, t)
        new = layout.combined_product('AGEL000001+000001A', 'F200LP', 'WFC3', ['16773', '18479'], 2, t)
        new.dir.mkdir(parents=True)
        for p in (old.sci, old.path('cutout_h5'), new.sci):
            p.write_bytes(b'')
        removed = layout.remove_stale(new.dir, 'AGEL000001+000001A', 'F200LP', 'WFC3', new.prefix)
        assert len(removed) == 2 and new.sci.exists() and not old.sci.exists()


@check('finalize_mosaic: zero-weight pixels carrying flux are set to 0; weighted pixels and the weight map are untouched')
def _t_zero_weight():
    import hst_reduction as hr
    with tempfile.TemporaryDirectory() as d:
        t = Path(d) / 'AGEL000001+000001A'
        prod = layout.combined_product('AGEL000001+000001A', 'F814W', 'WFC3', ['18479'], 1, t)
        prod.dir.mkdir(parents=True)
        sci = np.full((50, 50), 0.01, dtype='f4')
        wht = np.full((50, 50), 1000.0, dtype='f4')
        wht[10:13, 10:13] = 0.0          # a flagged patch (zero weight) ...
        sci[11, 11] = 5.0                # ... with a bright spike left in it
        sci[30, 30] = 4.0                # a REAL bright pixel with normal weight
        fits.PrimaryHDU(sci).writeto(prod.dir / f'{prod.prefix}_drc_sci.fits')
        fits.PrimaryHDU(wht).writeto(prod.dir / f'{prod.prefix}_drc_wht.fits')
        hr._finalize_mosaic(prod)
        s2, w2 = fits.getdata(prod.sci), fits.getdata(prod.wht)
        assert s2[11, 11] == 0.0, 'spike in a zero-weight pixel must be cleared'
        assert s2[30, 30] == 4.0, 'a weighted pixel must be untouched'
        assert np.array_equal(w2, wht), 'the weight map must be untouched'


@check('stamps: a stamp built from fewer filters is superseded; same-set dated versions are kept')
def _t_stamps():
    import hst_products as hp
    with tempfile.TemporaryDirectory() as d:
        out, hst = Path(d) / 'out', Path(d) / 'hst'
        out.mkdir(); hst.mkdir()
        t = 'AGEL000001+000001A'
        for f in (out / f'{t}_F140W_F200LP_30arcs_image_L3_v.10.12.2026.png',
                  out / f'{t}_F140W_F814W_F200LP_30arcs_image_L3_v.10.11.2026.png',
                  hst / f'{t}_F140W_F200LP_rgb_cube_L3.fits',
                  out / 'AGEL999999+999999A_F140W_F200LP_30arcs_image_L3_v.10.12.2026.png'):
            f.write_bytes(b'')
        removed = hp._remove_superseded_stamps(out, hst, t, ['F140W', 'F814W', 'F200LP'])
        assert len(removed) == 2, removed
        assert (out / f'{t}_F140W_F814W_F200LP_30arcs_image_L3_v.10.11.2026.png').exists()
        assert (out / 'AGEL999999+999999A_F140W_F200LP_30arcs_image_L3_v.10.12.2026.png').exists()
        assert hp._remove_superseded_stamps(out, hst, t, ['F140W', 'F814W', 'F200LP']) == []


@check('stamps: the *_rgb_cube_L3_2d.fits working file is deleted after the stamp, the cube itself is kept')
def _t_rgb_2d():
    import hst_products as hp
    with tempfile.TemporaryDirectory() as d:
        cube = Path(d) / 'AGEL000001+000001A_F140W_F200LP_rgb_cube_L3.fits'
        cube.write_bytes(b'c'); twod = Path(d) / 'AGEL000001+000001A_F140W_F200LP_rgb_cube_L3_2d.fits'; twod.write_bytes(b'2')
        assert hp._remove_rgb_2d(cube) == twod.name and cube.exists() and not twod.exists()
        assert hp._remove_rgb_2d(cube) is None


@check('target config: created from defaults, user edit honoured, unedited value follows a changed code default, README split')
def _t_target_config():
    import yaml
    import config
    import target_config as tc
    import target_log as tlog
    with tempfile.TemporaryDirectory() as d:
        t = 'AGEL000001+000001A'
        tc.reset(); tlog.reset()
        cfg = tc.ensure(t, d, proposal_id='16773')
        path = Path(d) / t / 'HST' / tc.CONFIG_NAME
        assert cfg is not None and path.exists() and cfg.created
        data = yaml.safe_load(path.read_text())
        assert data['processing']['ir_drizzle']['pixel_size'] == config.IR_DRIZZLE_DEFAULTS['pixel_size']
        assert '16773' in data['target']['proposals']
        # user edits one value for this target only
        data['processing']['ir_drizzle']['tweak_threshold'] = 3
        data['exposure_screen']['excluded_exposures']['iabc01xyz'] = 'manual test'
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        tc.reset()
        tc.ensure(t, d)
        base = dict(config.IR_DRIZZLE_DEFAULTS, final_pixfrac=0.7)          # a run-wide (interactive) override
        eff = tc.drizzle_params(t, 'F140W', base)
        assert eff['tweak_threshold'] == 3, eff                              # file edit wins
        assert eff['final_pixfrac'] == 0.7, eff                              # untouched value keeps the run-wide override
        st = tc.screen_settings(t)
        assert 'iabc01xyz' in st['excluded_exposures'] and isinstance(st['expflag_allowed'], set)
        kept, excl = layout.screen_exposures([], t, st)
        assert layout.exposure_problem('/x/iabc01xyz_flc.fits', t, st).startswith('manually excluded')
        # a code default changes: the unedited value follows it, the edited one stays
        old = config.IR_DRIZZLE_DEFAULTS['final_pixfrac']
        config.IR_DRIZZLE_DEFAULTS['final_pixfrac'] = 0.9
        try:
            tc.reset(); tc.ensure(t, d)
            on_disk = yaml.safe_load(path.read_text())
            assert on_disk['processing']['ir_drizzle']['final_pixfrac'] == 0.9
            assert on_disk['processing']['ir_drizzle']['tweak_threshold'] == 3
        finally:
            config.IR_DRIZZLE_DEFAULTS['final_pixfrac'] = old
        # typo in a key is reported, not silently used
        on_disk['processing']['ir_drizzle']['tweak_treshold'] = 1
        path.write_text(yaml.safe_dump(on_disk, sort_keys=False))
        tc.reset(); c2 = tc.ensure(t, d)
        assert any('UNRECOGNISED' in n for n in c2.notes), c2.notes
        # pinned coordinates are honoured
        on_disk['target']['coordinates'] = {'ra_deg': 10.5, 'dec_deg': -3.25, 'source': 'user'}
        path.write_text(yaml.safe_dump(on_disk, sort_keys=False))
        tc.reset(); tc.ensure(t, d)
        assert tc.user_coords(t)[:2] == (10.5, -3.25)
        # README records the config but not the input parameters
        tc.reset(); tlog.reset()
        tlog.begin(t, d, entry_point='selftest', proposal_id='16773', filters=['F140W'], camera='WFC3',
                   output_pixel_scales_arcsec={'F140W': 0.08})
        txt = (Path(d) / t / 'HST' / 'README.md').read_text()
        assert 'Input config file' in txt and 'output pixel scales' not in txt.lower(), txt
        tc.reset(); tlog.reset()


@check('camera detection: header decides (ACS vs WFC3), registry only a fallback; mixed groups reported')
def _t_camera():
    import camera_detect as cd
    with tempfile.TemporaryDirectory() as d:
        def mk(name, inst, det):
            h = fits.PrimaryHDU(); h.header['INSTRUME'] = inst; h.header['DETECTOR'] = det
            h.writeto(Path(d) / name, overwrite=True); return Path(d) / name
        acs, uvis = mk('a_flc.fits', 'ACS', 'WFC'), mk('b_flc.fits', 'WFC3', 'UVIS')
        assert cd.camera_of_files([acs])[0] == 'ACS'
        cam, msg = cd.confirm_camera([acs], 'WFC3', 'x: ')                 # registry wrong -> header wins
        assert cam == 'ACS' and 'registry says' in msg
        assert cd.confirm_camera([uvis], 'WFC3')[1] is None
        assert 'MIXED' in cd.camera_of_files([acs, uvis, uvis])[1]
        cam, msg = cd.confirm_camera([Path(d) / 'missing.fits'], 'ACS')    # unreadable -> registry
        assert cam == 'ACS' and 'could not be confirmed' in msg
        try:                                                                # unreadable AND unregistered -> error, no guess
            cd.confirm_camera([Path(d) / 'missing.fits'], None)
            raise AssertionError('expected an error')
        except RuntimeError as exc:
            assert 'cannot determine the camera' in str(exc)
        assert cd.ir_mismatch([uvis], True) and cd.ir_mismatch([uvis], False) is None
        import config
        assert config.camera_for('99999', 'F814W') is None


@check('cwd clean-up deletes only ancillary files created during the call, never older or non-ancillary files')
def _t_cleanup():
    import os, time
    import hst_reduction as hr
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as w:
        old = Path(w) / 'keep_me_old.png'; old.write_bytes(b'x')
        mosaic = Path(w) / 'AGEL_F140W_drz_sci_L1.fits'; mosaic.write_bytes(b'x')
        t0 = time.time() + 0.01
        time.sleep(0.05)
        new_anc = Path(w) / 'ie5_flt_sci1_xy_catalog.coo'; new_anc.write_bytes(b'x')
        new_png = Path(w) / 'residuals.png'; new_png.write_bytes(b'x')
        keep_mosaic = Path(w) / 'AGEL_F140W_drz_wht_L1.fits'; keep_mosaic.write_bytes(b'x')
        cwd = os.getcwd()
        os.chdir(w)
        try:
            hr.clean_mac_junk_recursive(Path(d), since_epoch=None)          # no timestamp -> nothing in cwd
            assert new_anc.exists() and new_png.exists()
            hr.clean_mac_junk_recursive(Path(d), since_epoch=t0)
        finally:
            os.chdir(cwd)
        assert not new_anc.exists() and not new_png.exists()
        assert old.exists() and mosaic.exists() and keep_mosaic.exists()


@check('redshift columns resolved in one place; cutout pixel scale comes from the mosaic header')
def _t_z_and_pixscale():
    import agel_targets as at
    import hst_products as hp
    import config
    z_def, z_src = at.resolve_z({'z_spec_SRC': 1.8, 'z_deflector (from DR2 Redshifts)': 0.4, 'z_spec_DE': 0.5})
    assert (z_def, z_src) == (0.4, 1.8)
    assert at.resolve_z({'z_spec_SRC': 'nan'}) == (None, None)
    assert config.IR_DRIZZLE_DEFAULTS['pixel_size'] == config.PIXEL_SCALES['IR']
    with tempfile.TemporaryDirectory() as d:
        f = star_field(str(Path(d) / 'm.fits'), size=200, scale=0.06, n_stars=3)
        assert abs(hp._mosaic_pixel_scale(f) - 0.06) < 1e-6


@check('settings file: found via env var, paths/proposals/overrides applied in a fresh interpreter; package carries no dataset entries')
def _t_settings():
    import os, subprocess, textwrap
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / 'pipeline_settings.yaml').write_text(textwrap.dedent("""
            paths: {postage_stamp_dir: /somewhere/stamps}
            proposals:
              - {proposal_id: '111', filter: F140W, camera: WFC3}
              - {proposal_id: '111', filter: F606W, camera: ACS}
            active_proposal_id: '111'
            pixel_scales: {IR: 0.06, UV: 0.04}
            excluded_exposures: [{objname: T, rootname: iabc, reason: test}]
            tweak_param_overrides: [{proposal_id: '111', objname: T, params: {tweak_threshold: 2}}]
            overrides: {ir_drizzle: {final_pixfrac: 0.5}, shiftfile_qc_raise: false, bogus_key: 1}
            bogus_top: 1
        """))
        code = ("import config as c; print(c.MAIN_DIR, c.POSTAGE_STAMP_DIR, c.ACTIVE_FILTERS, c.ACTIVE_CAMERA, "
                "c.IR_DRIZZLE_DEFAULTS['pixel_size'], c.UV_DRIZZLE_DEFAULTS['pixel_size'], c.IR_DRIZZLE_DEFAULTS['final_pixfrac'], "
                "c.SHIFTFILE_QC_RAISE, c.TWEAK_PARAM_OVERRIDES, c.EXCLUDED_EXPOSURES, c.BATCH_TRACKER_CSV)")
        env = dict(os.environ, AGEL_HST_SETTINGS=str(Path(d) / 'pipeline_settings.yaml'), PYTHONPATH=str(here))
        out = subprocess.run([sys.executable, '-c', code], cwd=d, env=env, capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        txt = out.stdout
        assert 'unrecognised' in txt.lower() and 'bogus_top' in txt and 'bogus_key' in txt, txt
        last = txt.strip().splitlines()[-1]
        assert str(Path(d).resolve()) in last and '/somewhere/stamps' in last, last          # main_dir = settings folder
        assert "['F140W', 'F606W'] WFC3" in last, last                                    # all of pid 111's filters, first camera
        assert '0.06 0.04 0.5 False' in last, last
        assert "('111', 'T'): {'tweak_threshold': 2}" in last and "('T', 'iabc')" in last, last
        # the shipped package itself defines no dataset-specific entries
        env2 = dict(os.environ, PYTHONPATH=str(here)); env2.pop('AGEL_HST_SETTINGS', None)
        out2 = subprocess.run([sys.executable, '-c', "import config as c; print(c.ALL_PROPOSALS, c.TWEAK_PARAM_OVERRIDES, "
                               "c.EXCLUDED_EXPOSURES, c.SETTINGS_PATH)"], cwd=tempfile.gettempdir(), env=env2,
                              capture_output=True, text=True)
        assert out2.stdout.strip() == '[] {} {} None' or out2.stdout.strip().endswith('[] {} {} None'), out2.stdout + out2.stderr


@check('parent catalogue: --parent-catalogue read by config; require_settings stops without it, with a missing file, or with missing columns')
def _t_parent_catalogue():
    import os, subprocess, textwrap
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as d:
        sf = Path(d) / 'pipeline_settings.yaml'
        sf.write_text("proposals:\n  - {proposal_id: '111', filter: F140W, camera: WFC3}\n")
        good = Path(d) / 'cat.csv'; good.write_text('objname,RAJ2000,DECJ2000\nT,1.0,2.0\n')
        bad = Path(d) / 'bad.csv'; bad.write_text('objname,RA\nT,1.0\n')
        env = dict(os.environ, AGEL_HST_SETTINGS=str(sf), PYTHONPATH=str(here)); env.pop('AGEL_HST_PARENT_CATALOGUE', None)
        def run(*extra):
            code = "import sys, config as c; c.require_settings(); print('OK', c.PARENT_CATALOGUE_CSV)"
            return subprocess.run([sys.executable, '-c', code, *extra], cwd=d, env=env, capture_output=True, text=True)
        r = run(); assert r.returncode != 0 and 'No parent catalogue given' in (r.stderr + r.stdout), r.stderr
        r = run('--parent-catalogue', str(Path(d) / 'nope.csv')); assert 'not found' in r.stderr, r.stderr
        r = run('--parent-catalogue', str(bad)); assert 'DECJ2000' in r.stderr, r.stderr
        r = run('--parent-catalogue', str(good)); assert r.returncode == 0 and str(good) in r.stdout, r.stderr
        r = run(f'--parent-catalogue={good}'); assert r.returncode == 0, r.stderr


@check('all exposures of a filter excluded: its reduced products and the colour stamps/RGB files using it are removed, raw kept; GUI warns')
def _t_no_good_exposures():
    import hst_products, gui_backend as gb
    T = 'AGEL000001+000001A'
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        for band in ('F140W', 'F606W'):
            raw = d / T / 'HST' / band / f'111_{band}'; raw.mkdir(parents=True)
            (raw / 'iabcdefgq_flt.fits').write_text('raw')
            for n in (f'{T}_{band}_WFC3_111_drz_sci_L1.fits', f'{T}_{band}_WFC3_111_cutout_L3.h5'):
                (d / T / 'HST' / band / n).write_text('x')
        hst = d / T / 'HST'
        (hst / f'{T}_F140W_F606W_rgb_cube_L3.fits').write_text('x')
        (hst / f'{T}_F606W_RGB_image_L3.png').write_text('x')
        stamps = d / 'stamps'; stamps.mkdir()
        (stamps / f'{T}_F140W_F606W_20arcs_image_L3_v.01.01.2026.png').write_text('x')
        (stamps / f'{T}_F606W_20arcs_image_L3_v.01.01.2026.png').write_text('x')
        gone = layout.remove_filter_products(d / T, 'F140W')
        assert sorted(gone) == [f'{T}_F140W_WFC3_111_cutout_L3.h5', f'{T}_F140W_WFC3_111_drz_sci_L1.fits'], gone
        assert (hst / 'F140W' / '111_F140W' / 'iabcdefgq_flt.fits').exists()                 # raw untouched
        assert (hst / 'F606W' / f'{T}_F606W_WFC3_111_drz_sci_L1.fits').exists()              # other filter untouched
        rem = hst_products.remove_stamps_with_filters(T, ['F140W'], stamps, hst)
        assert sorted(rem) == [f'{T}_F140W_F606W_20arcs_image_L3_v.01.01.2026.png', f'{T}_F140W_F606W_rgb_cube_L3.fits'], rem
        assert (stamps / f'{T}_F606W_20arcs_image_L3_v.01.01.2026.png').exists() and (hst / f'{T}_F606W_RGB_image_L3.png').exists()
    # combine_filter itself: all exposures excluded -> products removed, band recorded, None returned (no raise)
    import hst_reduction, target_config as tcfg_, target_log as tlog_
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        fdir = d / T / 'HST' / 'F140W'; (fdir / '111_F140W').mkdir(parents=True)
        raw = fdir / '111_F140W' / 'iabcdefgq_flt.fits'; raw.write_text('raw')
        (fdir / f'{T}_F140W_WFC3_111_drz_sci_L1.fits').write_text('x')
        saved = (hst_reduction.MAIN_DIR, layout.raw_inventory, layout.screen_exposures, tcfg_.screen_settings,
                 tlog_.warn, tlog_.add_line)
        try:
            hst_reduction.MAIN_DIR = d
            layout.raw_inventory = lambda *a, **k: [('111', raw)]
            layout.screen_exposures = lambda inv, *a, **k: ([], [('111', raw, 'manually excluded: test')])
            tcfg_.screen_settings = lambda *a, **k: {}
            tlog_.warn = lambda *a, **k: None
            tlog_.add_line = lambda *a, **k: None
            assert hst_reduction.combine_filter(T, 'F140W', 'WFC3') is None
            assert hst_reduction.pop_dropped_bands(T) == ['F140W'] and hst_reduction.pop_dropped_bands(T) == []
            assert raw.exists() and not list(fdir.glob('*.fits'))
        finally:
            (hst_reduction.MAIN_DIR, layout.raw_inventory, layout.screen_exposures, tcfg_.screen_settings,
             tlog_.warn, tlog_.add_line) = saved
    rows = [('F140W', '111', 'iaaa_flt.fits', 'used', ''), ('F140W', '111', 'ibbb_flt.fits', 'EXCLUDED', 'x'),
            ('F606W', '222', 'icc1_flc.fits', 'used', ''), ('F606W', '222', 'icc2_flc.fits', 'used', '')]
    assert gb.bands_left_empty(rows, ['iaaa']) == {'F140W': 1}
    assert gb.bands_left_empty(rows, ['icc1']) == {} and gb.bands_left_empty(rows, ['icc1', 'icc2']) == {'F606W': 2}


@check('raw-data cache defaults to the data directory itself')
def _t_cache_default():
    import os, subprocess
    with tempfile.TemporaryDirectory() as d:
        sf = Path(d) / 'pipeline_settings.yaml'; sf.write_text('paths:\n  main_dir: /m\n')
        env = dict(os.environ, AGEL_HST_SETTINGS=str(sf), PYTHONPATH=str(Path(__file__).resolve().parent))
        out = subprocess.run([sys.executable, '-c', 'import config as c; print(c.MAIN_DIR, c.HST_DATA_CACHE)'], cwd=d, env=env, capture_output=True, text=True)
        assert out.stdout.split() == ['/m', '/m'], out.stdout + out.stderr


@check('GUI runner: every command it launches carries --parent-catalogue; the scripts also accept $AGEL_HST_PARENT_CATALOGUE')
def _t_gui_runner_catalogue():
    import os, subprocess
    import config as cfg, gui_backend as gb
    seen = {}

    class FakeProc:
        stdout = iter(())
        def wait(self): return 0
        def poll(self): return 0
        returncode = 0

    def fake_popen(cmd, **kw):
        seen['cmd'], seen['env'] = cmd, kw.get('env', {})
        return FakeProc()
    real_popen, real_main_dir, saved = subprocess.Popen, gb.main_dir, cfg.PARENT_CATALOGUE_CSV
    with tempfile.TemporaryDirectory() as d:
        try:
            subprocess.Popen, gb.main_dir, cfg.PARENT_CATALOGUE_CSV = fake_popen, (lambda: Path(d)), Path(d) / 'cat.csv'
            gb.Runner(lambda *_: None).run([Path(d) / 'batch_runner.py', '--proposal', '1'])
        finally:
            subprocess.Popen, gb.main_dir, cfg.PARENT_CATALOGUE_CSV = real_popen, real_main_dir, saved
    cmd = seen['cmd']
    assert cmd[2].endswith('batch_runner.py') and cmd[3:5] == ['--parent-catalogue', str(Path(d) / 'cat.csv')], cmd
    assert seen['env']['AGEL_HST_PARENT_CATALOGUE'] == str(Path(d) / 'cat.csv')
    here = Path(__file__).resolve().parent
    env = dict(os.environ, AGEL_HST_PARENT_CATALOGUE='/x/cat.csv', PYTHONPATH=str(here))
    out = subprocess.run([sys.executable, str(here / 'batch_runner.py'), '--proposal', '1'], env=env,
                         capture_output=True, text=True)
    assert 'arguments are required: --parent-catalogue' not in out.stderr, out.stderr


@check('compliance: product names are checked through the external agel-data-compliance package; raw/temp dirs skipped')
def _t_compliance():
    import agel_compliance as ac
    if ac.adc is None:
        print('        (agel-data-compliance not installed: compliance integration not exercised)')
        return
    with tempfile.TemporaryDirectory() as d:
        t = 'AGEL000645-442950A'
        hst = Path(d) / t / 'HST'
        (hst / 'F200LP' / '16773_F200LP').mkdir(parents=True)
        (hst / 'F200LP' / 'temp').mkdir()
        good = hst / 'F200LP' / f'{t}_F200LP_WFC3_16773_drc_sci_L1.fits'
        bad = hst / 'F200LP' / 'mosaic.fits'
        for f in (good, bad, hst / 'F200LP' / '16773_F200LP' / 'ie5_flc.fits', hst / 'F200LP' / 'temp' / 'x_crclean.fits'):
            f.write_bytes(b'')
        res = ac.check_target(t, Path(d) / t)
        assert res['n_checked'] == 2 and res['n_pass'] == 1 and res['status'] == 'fail', res
        assert any(code == 'missing-agel-name' for _, _, code, _ in res['issues'])
        # a file belonging to a different target is a BLOCK
        wrong = hst / 'F200LP' / 'AGEL111111+111111A_F200LP_WFC3_16773_drc_sci_L1.fits'
        wrong.write_bytes(b'')
        assert any(code == 'target-mismatch' for _, _, code, _ in ac.check_target(t, Path(d) / t)['issues'])


@check('compliance: layout consistency is checked (product in the wrong filter directory is warned about)')
def _t_compliance_layout():
    import agel_compliance as ac
    if ac.adc is None or not hasattr(ac.adc, 'check_hst_tree'):
        print('        (agel-data-compliance >= 0.2 not installed: layout check not exercised)')
        return
    with tempfile.TemporaryDirectory() as d:
        t = 'AGEL000645-442950A'
        f = Path(d) / t / 'HST' / 'F200LP'
        (f / '16773_F200LP').mkdir(parents=True)
        (f / '16773_F200LP' / 'ie5_flc.fits').write_bytes(b'')
        (f / f'{t}_F140W_WFC3_16773_drz_sci_L1.fits').write_bytes(b'')                   # F140W product in F200LP/
        res = ac.check_target(t, Path(d) / t)
        assert res['status'] == 'warn' and any(c == 'filter-dir-mismatch' for _, _, c, _ in res['issues']), res


@check('colour stamps use the existing single-HDU _img_ copy; no _1hdu duplicate is made')
def _t_stamp_image():
    import hst_products as hp
    assert not hasattr(hp, '_single_hdu_image')
    with tempfile.TemporaryDirectory() as d:
        t = 'AGEL000645-442950A'
        prod = layout.combined_product(t, 'F200LP', 'WFC3', ['16773'], 1, Path(d) / t)
        prod.dir.mkdir(parents=True)
        two = fits.HDUList([fits.PrimaryHDU(np.ones((4, 4))), fits.BinTableHDU.from_columns([fits.Column('a', 'D', array=[1.0])], name='HDRTAB')])
        two.writeto(prod.sci)
        assert hp._stamp_image(prod) == prod.sci                      # no _img_ copy yet -> falls back to sci...
        try:
            hp._require_single_hdu(prod.sci)                          # ...which is refused with a helpful message
            raise AssertionError('expected RuntimeError')
        except RuntimeError as exc:
            assert 'step 3' in str(exc)
        fits.PrimaryHDU(np.ones((4, 4))).writeto(prod.path('img'))
        assert hp._stamp_image(prod) == prod.path('img')
        hp._require_single_hdu(prod.path('img'))
        assert not list(prod.dir.glob('*1hdu*'))


@check('accepted_exposures: an explicit user override keeps a header-flagged frame; everything else still screened')
def _t_accepted():
    import config, target_config as tc
    with tempfile.TemporaryDirectory() as d:
        def mk(name, **kw):
            h = fits.PrimaryHDU(); h.header['EXPTIME'] = kw.get('exptime', 300.0); h.header['EXPFLAG'] = kw.get('flag', 'NORMAL')
            h.header['FGSLOCK'] = 'FINE'; h.writeto(Path(d) / name, overwrite=True); return str(Path(d) / name)
        flagged = mk('ie1_flc.fits', flag='TDF-DOWN AT EXPSTART')
        assert layout.exposure_problem(flagged, 'T')                                   # rejected by default
        config.ACCEPTED_EXPOSURES[('T', 'ie1')] = 'inspected, fine'
        try:
            assert layout.exposure_problem(flagged, 'T') is None
            assert layout.accepted_reason(flagged, 'T') == 'inspected, fine'
            assert layout.exposure_problem(flagged, 'OTHER')                           # other targets unaffected
            assert layout.exposure_problem(mk('ie1b_flc.fits', flag='TDF-DOWN AT EXPSTART'), 'T')   # other frames unaffected
            zero = mk('ie1_flc.fits', flag='TDF-DOWN AT EXPSTART', exptime=0.0)
            assert layout.exposure_problem(zero, 'T') == 'EXPTIME=0.0'                 # EXPTIME rule still applies
            tc.reset(); cfg = tc.ensure('T', d)
            assert tc.screen_settings('T')['accepted_exposures'] == {'ie1': 'inspected, fine'}
        finally:
            del config.ACCEPTED_EXPOSURES[('T', 'ie1')]; tc.reset()


@check('coarse offset: a ~2 arcsec WCS error is recovered by whole-field correlation, and the matched-source estimator then confirms it')
def _t_coarse():
    with tempfile.TemporaryDirectory() as d:
        ref = star_field(str(Path(d) / 'ref.fits'), seed=3)
        mov = star_field(str(Path(d) / 'mov.fits'), shift_mas=(1800.0, -1200.0), seed=3)
        c = q.measure_coarse_offset(ref, mov)
        assert c['n_quadrants_agree'] >= 3, c
        q._apply_crval_shift(mov, c['dra_arcsec'], c['ddec_arcsec'])       # apply the coarse vector (sign checked below)
        dra, ddec, n, sra, sdec = q.measure_filter_offset(ref, mov, return_stats=True)
        assert np.hypot(dra, ddec) < 0.015 and n >= 30, (dra, ddec, n, c)   # residual < 15 mas with many matches
        # an already aligned pair gives ~zero
        mov2 = star_field(str(Path(d) / 'mov2.fits'), shift_mas=(0.0, 0.0), seed=3)
        c2 = q.measure_coarse_offset(ref, mov2)
        assert np.hypot(c2['dra_arcsec'], c2['ddec_arcsec']) < 0.06, c2


@check('core protection: a big round bright flagged blob is un-flagged; a thin cosmic-ray track and a small hit stay flagged; SCI untouched')
def _t_core_protection():
    with tempfile.TemporaryDirectory() as d:
        rng = np.random.default_rng(5)
        sci = rng.normal(30, 5, (300, 300)).astype('f4'); dq = np.zeros((300, 300), dtype='i2')
        yy, xx = np.mgrid[:300, :300]
        core = (xx - 100) ** 2 + (yy - 100) ** 2 < 8 ** 2          # round source core, ~200 px
        sci[core] += 4000; dq[core] |= 4096
        track = (np.abs(yy - 200) <= 0) & (xx > 150) & (xx < 190)   # 1 x 39 px track
        sci[track] += 3000; dq[track] |= 4096
        sci[50, 50] += 3000; dq[50, 50] |= 4096                      # single-pixel hit
        sat = (xx - 100) ** 2 + (yy - 100) ** 2 < 2 ** 2; dq[sat] |= 256   # saturated centre keeps its own flag
        h = fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(sci, name='SCI', ver=1), fits.ImageHDU(dq, name='DQ', ver=1)])
        path = str(Path(d) / 'x_flc.fits'); h.writeto(path)
        r = q.unflag_source_cores(path)
        with fits.open(path) as o:
            dq2, sci2 = o['DQ', 1].data, o['SCI', 1].data
        assert r['regions_cleared'] == 1 and r['pixels_cleared'] == int(core.sum()), r
        assert not (dq2[core] & 4096).any() and (dq2[sat] & 256).all()          # core cleared, saturation kept
        assert (dq2[track] & 4096).all() and dq2[50, 50] & 4096                 # CR track and single hit kept
        assert np.array_equal(sci2, sci)


@check('staging copies only the raw files missing from HST/{filter}/{pid}_{filter}/ and never downloads when some exist')
def _t_stage_raw():
    import batch_runner as br
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as cache:
        t = 'AGEL000001+000001A'
        new = Path(d) / t / 'HST' / 'F140W' / '16773_F140W'; new.mkdir(parents=True)
        (new / 'x_flt.fits').write_bytes(b'XXX')
        c = Path(cache) / t / 'HST' / 'F140W' / '16773_F140W'; c.mkdir(parents=True)
        (c / 'x_flt.fits').write_bytes(b'XXX'); (c / 'y_flt.fits').write_bytes(b'YYY')
        saved = (br.MAIN_DIR, br.HST_DATA_CACHE, br.hst_reduction.download)
        br.MAIN_DIR, br.HST_DATA_CACHE = Path(d), Path(cache)
        br.hst_reduction.download = lambda *a, **k: (_ for _ in ()).throw(AssertionError('must not download'))
        try:
            src = br.stage_raw_data(t, 'MAST_NAME', '16773', 'F140W')
            assert src == 'cached' and br.stage_raw_data(t, 'MAST_NAME', '16773', 'F140W') == 'existing'
        finally:
            br.MAIN_DIR, br.HST_DATA_CACHE, br.hst_reduction.download = saved
        assert sorted(p.name for p in new.glob('*_flt.fits')) == ['x_flt.fits', 'y_flt.fits']


@check('GUI backend: saving a stamp row edits one row only, a pin edits two lines only, duplicates are refused, backups are made')
def _t_gui_backend():
    import config
    import gui_backend as gb
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        csv_text = ('objname,thumb_size_arcsec,skip,vmin_r,vmax_r,vmin_g,vmax_g,vmin_b,vmax_b,vmin_gray1,'
                    'vmax_gray1,vmin_gray2,vmax_gray2\n'
                    'AGEL000001+000001A,20,FALSE,-0.1,0.8,-0.1,1,-0.01,0.1,-0.05,0.2,-0.05,0.1\n'
                    'AGEL000002+000002A,30,FALSE,-0.2,2,-0.2,2.5,-0.01,0.2,-0.05,0.2,-0.05,0.1\n')
        (d / 'postage_stamp_config.csv').write_text(csv_text)
        t = d / 'AGEL000001+000001A'
        t.mkdir()
        yml = ('# comment that must survive\ntarget:\n  objname: AGEL000001+000001A\n  coordinates:\n'
               '    ra_deg: 1.0\n    dec_deg: 2.0\n    source: parent catalogue\n  redshifts: {}\n')
        (t / 'pipeline_config.yaml').write_text(yml)
        saved = (config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV)
        config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV = d, d / 'postage_stamp_config.csv'
        try:
            cl = {'vmin_r': -0.3, 'vmax_r': 3, 'vmin_g': -0.2, 'vmax_g': 4, 'vmin_b': -0.004, 'vmax_b': 0.3}
            gb.save_stamp_row('AGEL000001+000001A', 25, cl)
            a, b = csv_text.splitlines(), (d / 'postage_stamp_config.csv').read_text().splitlines()
            assert len(a) == len(b) and [i for i, (x, y) in enumerate(zip(a, b)) if x != y] == [1], b
            assert b[1] == 'AGEL000001+000001A,25,FALSE,-0.3,3,-0.2,4,-0.004,0.3,-0.05,0.2,-0.05,0.1', b[1]
            gb.save_stamp_row('AGEL000009+000009A', 20, cl)                         # unknown target -> new row
            assert (d / 'postage_stamp_config.csv').read_text().splitlines()[-1].startswith('AGEL000009+000009A,20,FALSE,')
            gb.pin_coordinates('AGEL000001+000001A', 3.5, -4.25)
            new = (t / 'pipeline_config.yaml').read_text()
            diff = [(x.strip(), y.strip()) for x, y in zip(yml.splitlines(), new.splitlines()) if x != y]
            assert diff == [('ra_deg: 1.0', 'ra_deg: 3.5000000'), ('dec_deg: 2.0', 'dec_deg: -4.2500000'),
                            ('source: parent catalogue', 'source: user')], diff
            assert new.startswith('# comment that must survive')
            assert len(list((d / '.gui_backups').iterdir())) >= 3
            p = d / 'postage_stamp_config.csv'
            p.write_text(p.read_text() + 'AGEL000002+000002A,30,FALSE,0,1,0,1,0,1,0,1,0,1\n')
            try:
                gb.save_stamp_row('AGEL000002+000002A', 20, cl)
                raise AssertionError('duplicate row was not refused')
            except RuntimeError:
                pass
        finally:
            config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV = saved
        # preview stretch = aplpy's linear stretch; chatter filter keeps status lines, drops astropy noise
        cut = {c: np.array([[0.0, 1.0], [2.0, 4.0]]) for c in 'rgb'}
        rgb = gb.render_rgb(cut, {'vmin_r': 0, 'vmax_r': 2, 'vmin_g': 0, 'vmax_g': 4, 'vmin_b': 1, 'vmax_b': 2})
        assert np.allclose(rgb[..., 0], [[0, .5], [1, 1]]) and np.allclose(rgb[..., 1], [[0, .25], [.5, 1]]) \
            and np.allclose(rgb[..., 2], [[0, 0], [1, 1]])
        assert gb.want_line('  [compliance] X: PASS -- 17/17') and gb.want_line('Traceback (most recent call last):')
        assert not gb.want_line('WARNING: AstropyDeprecationWarning: x') and not gb.want_line('INFO: vmin = -1 [aplpy.rgb]')


@check('GUI backend: greyscale limits + skip saved to the stamp config; per-target reduction parameters edited in the yaml')
def _t_gui_params():
    import yaml
    import config
    import gui_backend as gb
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        hdr = ('objname,thumb_size_arcsec,skip,vmin_r,vmax_r,vmin_g,vmax_g,vmin_b,vmax_b,vmin_gray1,'
               'vmax_gray1,vmin_gray2,vmax_gray2\n')
        (d / 'postage_stamp_config.csv').write_text(hdr + 'AGEL000001+000001A,20,FALSE,-0.1,0.8,-0.1,1,-0.01,0.1,-0.05,0.2,-0.05,0.1\n')
        t = d / 'AGEL000001+000001A'
        t.mkdir()
        yml = ('# keep me\nprocessing:\n  uv_drizzle:\n    n2_lacosmic: true\n    driz_cr_grow: 3\n'
               '  uv_n2_cosmic_rays:\n    pairwise:\n      threshold_k: 5.0\n      robust_sigma: true\n'
               '      protect_min_nsigma: 5.0\n      band_defaults: true\n'
               '  uv_core_protection:\n    enabled: true\n    min_area_px: 30\n'
               'products:\n  cutout_size_arcsec: 25.0\n'
               '_code_defaults:\n  processing:\n    uv_drizzle:\n      driz_cr_grow: 3\n')
        (t / 'pipeline_config.yaml').write_text(yml)
        saved = (config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV)
        config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV = d, d / 'postage_stamp_config.csv'
        try:
            cl = {k: v for k, v in zip(gb.CLIM_KEYS + gb.GRAY_KEYS, (-.1, .8, -.1, 1, -.01, .1, -.07, .7, -.07, .4))}
            gb.save_stamp_row('AGEL000001+000001A', 20, cl, skip=True)
            row = gb.read_stamp_row('AGEL000001+000001A')
            assert row['skip'] is True and row['vmax_gray2'] == 0.4 and row['vmin_gray1'] == -0.07, row
            P = lambda *k: ('processing',) + k                                              # noqa: E731
            gb.save_reduction_params('AGEL000001+000001A', {
                P('uv_drizzle', 'driz_cr_grow'): 1, P('uv_n2_cosmic_rays', 'pairwise', 'band_defaults'): False,
                P('uv_n2_cosmic_rays', 'pairwise', 'protect_min_nsigma'): None, ('products', 'cutout_size_arcsec'): 30.0,
                P('uv_core_protection', 'enabled'): False, P('uv_core_protection', 'min_area_px'): 20})
            new = yaml.safe_load((t / 'pipeline_config.yaml').read_text())
            assert new['processing']['uv_drizzle']['driz_cr_grow'] == 1
            assert new['processing']['uv_n2_cosmic_rays']['pairwise']['band_defaults'] is False
            assert new['processing']['uv_n2_cosmic_rays']['pairwise']['protect_min_nsigma'] is None
            assert new['processing']['uv_n2_cosmic_rays']['pairwise']['threshold_k'] == 5.0
            assert new['products']['cutout_size_arcsec'] == 30.0
            assert new['processing']['uv_core_protection'] == {'enabled': False, 'min_area_px': 20}
            assert new['_code_defaults']['processing']['uv_drizzle']['driz_cr_grow'] == 3     # bookkeeping untouched
            assert (t / 'pipeline_config.yaml').read_text().startswith('# keep me')
            vals = gb.read_reduction_params('AGEL000001+000001A') if False else None
        finally:
            config.MAIN_DIR, config.POSTAGE_STAMP_CONFIG_CSV = saved


@check('GUI start-up paths: written into the settings file\'s paths block (comments kept, backup made, untouched keys left alone), new file from the example')
def _t_startup_paths():
    import yaml
    import gui_backend as gb
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        f = d / 'pipeline_settings.yaml'
        f.write_text('# keep\nsettings_version: 1\n\npaths:\n  main_dir: /a\n  # hst_data_cache: /x/cache\n  postage_stamp_dir: /old\n\nproposals: []\n')
        assert gb.write_path_settings(f, {'main_dir': '/a', 'postage_stamp_dir': '/old'}).endswith('paths unchanged')
        assert not list(d.glob('*.bak_*'))
        gb.write_path_settings(f, {'main_dir': '/a', 'postage_stamp_dir': '/new dir (1)', 'hst_data_cache': '/b/cache',
                                   'batch_tracker_csv': '/b/t.csv', 'lens_proc_dir': ''})
        txt = f.read_text()
        got = yaml.safe_load(txt)
        assert got['paths'] == {'main_dir': '/a', 'postage_stamp_dir': '/new dir (1)', 'hst_data_cache': '/b/cache',
                                'batch_tracker_csv': '/b/t.csv'}, got
        assert txt.startswith('# keep\n') and '# hst_data_cache: /x/cache' in txt and got['proposals'] == []
        assert len(list(d.glob('pipeline_settings.yaml.bak_*'))) == 1
        gb.write_path_settings(f, {'postage_stamp_dir': ''})                       # clearing comments the line out
        assert 'postage_stamp_dir' not in yaml.safe_load(f.read_text())['paths']
        g = d / 'sub' / 'pipeline_settings.yaml'                                   # new file from the shipped example
        assert gb.write_path_settings(g, {'main_dir': '/data', 'postage_stamp_dir': '/data/s'}).startswith('created')
        assert yaml.safe_load(g.read_text())['paths'] == {'main_dir': '/data', 'postage_stamp_dir': '/data/s'}
        h = d / 'nopaths.yaml'; h.write_text('settings_version: 1\nproposals: []\n')
        gb.write_path_settings(h, {'main_dir': '/z'})
        assert yaml.safe_load(h.read_text())['paths'] == {'main_dir': '/z'}
        assert gb.read_path_settings(h) == {'main_dir': '/z'}
    assert gb.condense_path('/data/w/stamps', '/data/w') == '{data_directory}/stamps'
    assert gb.condense_path('/data/w', '/data/w') == '{data_directory}' and gb.condense_path('/other/x', '/data/w') == '/other/x'
    assert gb.resolve_path('{data_directory}/s', '/data/w') == Path('/data/w/s') and gb.resolve_path('s', '/data/w') == Path('/data/w/s')
    assert gb.resolve_path('/abs/s', '/data/w') == Path('/abs/s')
    import subprocess, os                                   # config resolves the token / relative entries against main_dir
    with tempfile.TemporaryDirectory() as d:
        sf = Path(d) / 'pipeline_settings.yaml'
        sf.write_text("paths:\n  main_dir: /m\n  postage_stamp_dir: '{data_directory}/st'\n  hst_data_cache: cache\n  lens_proc_dir: /abs/psf\n")
        env = dict(os.environ, AGEL_HST_SETTINGS=str(sf), PYTHONPATH=str(Path(__file__).resolve().parent))
        out = subprocess.run([sys.executable, '-c', 'import config as c; print(c.POSTAGE_STAMP_DIR, c.HST_DATA_CACHE, c.LENS_PROC_DIR, c.BATCH_TRACKER_CSV)'],
                             cwd=d, env=env, capture_output=True, text=True)
        assert out.stdout.split() == ['/m/st', '/m/cache', '/abs/psf', '/m/batch_processing_tracker.csv'], out.stdout + out.stderr
    import config as cfg
    with tempfile.TemporaryDirectory() as d:
        good = Path(d) / 'c.csv'; good.write_text('objname,RAJ2000,DECJ2000\n')
        bad = Path(d) / 'b.csv'; bad.write_text('objname\n')
        assert cfg.check_parent_catalogue(good) is None
        assert 'lacks' in cfg.check_parent_catalogue(bad) and 'not found' in cfg.check_parent_catalogue(Path(d) / 'no.csv')


@check('GUI start-up: the last settings file is remembered, and forgotten if it no longer exists')
def _t_gui_remember():
    import hst_gui
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        saved = hst_gui._REMEMBER_FILE
        hst_gui._REMEMBER_FILE = d / 'remember.json'
        try:
            assert hst_gui.remembered_settings() is None
            f = d / 'pipeline_settings.yaml'
            f.write_text('proposals: []\n')
            hst_gui.remember_settings(f)
            assert hst_gui.remembered_settings() == f.resolve()
            f.unlink()
            assert hst_gui.remembered_settings() is None
        finally:
            hst_gui._REMEMBER_FILE = saved


@check('stamp step called directly closes the README run section it opened; one opened by the caller is left alone')
def _t_step3_log():
    import target_config as tc
    import target_log as tlog
    import hst_products
    t = 'AGEL000001+000001A'
    with tempfile.TemporaryDirectory() as d:
        saved = hst_products._run_step3
        try:
            tc.reset(); tlog.reset()
            hst_products._run_step3 = lambda *a, **k: tlog.begin(t, d, entry_point='step 3')
            hst_products.run_step3()
            assert '**Status:** complete' in (Path(d) / t / 'HST' / 'README.md').read_text()
            tc.reset(); tlog.reset()
            tlog.begin(t, d, entry_point='caller')
            hst_products.run_step3()
            assert '**Status:** in_progress' in (Path(d) / t / 'HST' / 'README.md').read_text()
        finally:
            hst_products._run_step3 = saved
            tc.reset(); tlog.reset()


@check('per-target files live in HST/: one left in the target directory is read in place, then moved by a writer')
def _t_info_path():
    import layout
    with tempfile.TemporaryDirectory() as d:
        t = Path(d) / 'AGEL000001+000001A'
        t.mkdir()
        (t / 'README.md').write_text('old log')
        assert layout.info_path(t, 'README.md') == t / 'README.md'
        moved = layout.info_path(t, 'README.md', migrate=True)
        assert moved == t / 'HST' / 'README.md' and moved.read_text() == 'old log'
        assert not (t / 'README.md').exists() and layout.info_path(t, 'README.md') == moved


@check('cutout: the weight map is cropped to the same pixels as the image, in both the h5 and the FITS file')
def _t_cutout_weight():
    import h5py
    from astropy.io import fits
    import hst_products as hp
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        img = np.arange(200 * 300, dtype=float).reshape(200, 300)
        hdr = fits.Header({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN', 'CRVAL1': 10.0, 'CRVAL2': 1.0,
                           'CRPIX1': 150.0, 'CRPIX2': 100.0, 'CD1_1': -2e-5, 'CD1_2': 0.0, 'CD2_1': 0.0,
                           'CD2_2': 2e-5, 'EXPTIME': 100.0})
        fits.writeto(d / 'sci.fits', img, hdr)
        fits.writeto(d / 'wht.fits', img + 0.5, hdr)
        hp.build_cutout_h5(str(d / 'sci.fits'), str(d / 'c.h5'), size_pixels=40, center_x=120, center_y=80,
                           weight_path=str(d / 'wht.fits'), background_rms=1.0, save_fits_with_header=True)
        with h5py.File(d / 'c.h5') as f:
            assert f['weight_map'].shape == f['image_data'].shape == (40, 40)
            assert np.allclose(f['weight_map'][()], f['image_data'][()] + 0.5)
        assert fits.getdata(d / 'c.fits', 'WHT').shape == (40, 40)


def main():
    checks = [v for v in globals().values() if callable(v) and getattr(v, '_name', None)]
    for fn in checks:
        fn()
    width = max(len(n) for n, _, _ in _RESULTS)
    failed = 0
    for name, ok, msg in _RESULTS:
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
        if not ok:
            failed += 1
            print('        ' + msg.replace('\n', '\n        '))
    print(f"\n{len(_RESULTS) - failed}/{len(_RESULTS)} checks passed")
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
