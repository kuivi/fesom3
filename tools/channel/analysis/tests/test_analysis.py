"""Tests of the channel analysis (tools/channel/analysis). Run from the repository root:

    module load python3; PYTHONNOUSERSITE=1 python3 -m pytest -q tools/channel/analysis/tests

Each test checks a closed-form answer; tests/mutants.py shows that each one fails when the function
it guards is broken."""
import os

import numpy as np
import pytest

import chan_analysis as ca
import synth

PROJECT = '/work/ab0995/a270126/projects/fesom3'


# ------------------------------------------------------------------------- moments
def _records(x, lengths):
    """record means of x and x^2 over consecutive chunks of the given lengths (daily samples)"""
    m1, m2, i = [], [], 0
    for n in lengths:
        m1.append(x[i:i + n].mean(axis=0))
        m2.append((x[i:i + n] ** 2).mean(axis=0))
        i += n
    return np.array(m1), np.array(m2)


def test_variance_from_unequal_records():
    rng = np.random.default_rng(0)
    lengths = [365, 365, 100]
    x = 20.0 + rng.standard_normal((sum(lengths), 7)) * np.linspace(0.1, 2.0, 7) + np.linspace(0, 3, sum(lengths))[:, None]
    m1, m2 = _records(x, lengths)
    var, nneg, _ = ca.variance(ca.weighted_mean(m1, lengths), ca.weighted_mean(m2, lengths))
    np.testing.assert_allclose(var, x.var(axis=0), rtol=1e-10)
    assert nneg == 0


def test_variance_clips_and_counts_negatives():
    var, nneg, worst = ca.variance(np.array([2.0, 1.0]), np.array([4.0 - 4e-15, 1.5]))
    assert var[0] == 0.0 and nneg == 1 and 0 < worst < 1e-14
    assert var[1] == pytest.approx(0.5)


def test_eke_from_series():
    rng = np.random.default_rng(1)
    u = 0.3 + 0.2 * rng.standard_normal((1000, 5))
    v = -0.1 + 0.1 * rng.standard_normal((1000, 5))
    vu, _, _ = ca.variance(u.mean(0), (u * u).mean(0))
    vv, _, _ = ca.variance(v.mean(0), (v * v).mean(0))
    np.testing.assert_allclose(ca.eke(vu, vv), 0.5 * (u.var(0) + v.var(0)), rtol=1e-10)


def test_conversion_rates_from_series():
    rng = np.random.default_rng(2)
    T = 15.0 + rng.standard_normal((2000, 4))
    w = 1e-4 * (0.3 * (T - 15.0) + rng.standard_normal((2000, 4))) + 2e-6
    tw, tm, wm = (T * w).mean(0), T.mean(0), w.mean(0)
    g, rho0, alpha, tref = 9.81, 1030.0, 2.5e-4, 20.0
    re, rr, rd = ca.conversion_rates(tw, tm, wm, g, rho0, alpha, tref)
    c = g * rho0 * alpha
    np.testing.assert_allclose(re, c * ((T - tm) * (w - wm)).mean(0), rtol=1e-9)
    np.testing.assert_allclose(rr, c * ((T - tref) * w).mean(0), rtol=1e-9)
    np.testing.assert_allclose(rd, c * (tm - tref) * wm, rtol=1e-9)


# ------------------------------------------------------------------------- window
Y = ca.YEAR


def test_window_years_2_to_5():
    t0 = np.arange(5) * Y
    idx, days, cov = ca.select_window(t0, t0 + Y, 2, 5)
    assert list(idx) == [1, 2, 3, 4] and np.all(days == 365) and cov == 4 * 365


def test_window_missing_year_refused():
    t0 = np.array([0, 1, 3, 4]) * Y
    with pytest.raises(ca.AnalysisError, match='covered'):
        ca.select_window(t0, t0 + Y, 2, 5)


def test_window_straddling_record_refused():
    with pytest.raises(ca.AnalysisError, match='straddles'):
        ca.select_window(np.array([0.5 * Y]), np.array([1.5 * Y]), 2, 2)


def test_window_partial_first_year_weights():
    t0 = np.array([299 * ca.DAY, Y])
    t1 = np.array([Y, 2 * Y])
    with pytest.raises(ca.AnalysisError):
        ca.select_window(t0, t1, 1, 2)
    idx, days, cov = ca.select_window(t0, t1, 1, 2, allow_partial=True)
    assert list(days) == [66, 365] and cov == 431


def test_parse_years():
    assert ca.parse_years('2-5') == (2, 5) and ca.parse_years('1') == (1, 1)
    with pytest.raises(ValueError):
        ca.parse_years('5-2')


# ------------------------------------------------------------------------- geometry and bins
def test_wrap_lon_and_bins():
    b = ca.Bins(0.0, 40.0, 0.25, period=40.0)
    lon = np.array([-1e-17, 0.0, 39.999999, 40.0, -0.0416667, 45.1, 20.0])
    assert ca.wrap_lon(lon, 40.0).min() >= 0.0 and ca.wrap_lon(lon, 40.0).max() < 40.0
    assert list(b.index(lon)) == [0, 0, 159, 0, 159, 20, 80]
    band = ca.Bins(0.0, 360.0, 0.25, period=360.0)
    assert list(band.index(np.array([-180.0, -0.1, 179.9]))) == [720, 1439, 719]
    assert ca.Bins(0.0, 38.5, 0.25, period=38.5).n == 154


def test_lat_bins_partial_last_bin():
    b = ca.Bins(29.9151593474, 44.9122610802, 0.25)
    assert b.n == 60 and b.edges[-1] == pytest.approx(44.9122610802)
    assert list(b.index(np.array([29.9151593474, 44.9122610802, 29.0]))) == [0, -1, -1]


def test_bin_mean_area_weights():
    v = np.array([0.0, 4.0, np.nan, 7.0, 1.0])
    w = np.array([1.0, 3.0, 5.0, 2.0, 1.0])
    idx = np.array([0, 0, 0, -1, 2])
    out = ca.bin_mean(v, w, idx, 4)
    assert out[0] == pytest.approx(3.0) and np.isnan(out[1]) and out[2] == 1.0 and np.isnan(out[3])
    out2 = ca.bin_mean(np.stack([v, 2 * v]), w, idx, 4)
    assert out2[1, 0] == pytest.approx(6.0)


def test_band_mask_excludes_relaxation_zones():
    lat = np.array([30.0, 31.4999, 31.5, 37.0, 43.5, 43.5001, 45.0])
    m = ca.band_mask(lat, 30.0, 45.0, 1.5)
    assert list(m) == [False, False, True, True, True, False, False]


def test_profile_ignores_relaxation_zone_values():
    m = synth.mesh_object()
    f = np.cos(2 * np.pi * m.lon / synth.L) + 1e6 * synth.zone(m.lat)
    band = ca.band_mask(m.lat, synth.LAT_S, synth.LAT_N, synth.RELAX)
    b = ca.Bins(0, synth.L, 0.25, period=synth.L)
    p = ca.bin_mean(f, m.nod_area, np.where(band, b.index(m.lon), -1), b.n)
    np.testing.assert_allclose(p, np.cos(2 * np.pi * b.edges[:-1] / synth.L), atol=1e-12)


# ------------------------------------------------------------------------- noise metric
def _planar(nx=16, ny=13, period=None):
    """periodic uniform mesh with equal areas (a planar grid): residuals of affine fields vanish"""
    lon, lat, el, ed = synth.grid_mesh(nx=nx, ny=ny, dlon=1.0, lat0=0.0, dlat=1.0)
    return lon, lat, ed, np.ones(lon.size)


def test_neighbour_weights_are_area_weighted():
    W = ca.neighbour_weights(np.array([[0, 1], [0, 2], [0, 3]]), np.array([9.0, 1.0, 2.0, 5.0]), 4)
    np.testing.assert_allclose(W.toarray()[0], [0, 1 / 8, 2 / 8, 5 / 8])
    np.testing.assert_allclose(np.asarray(W.sum(axis=1)).ravel(), 1.0)


def test_noise_zero_for_affine_fields_on_uniform_mesh():
    lon, lat, ed, a = _planar()
    W = ca.neighbour_weights(ed, a, lon.size)
    inner = (lat > 0) & (lat < lat.max())
    r = ca.residual(W, 3.0 * lat - 2.0)
    assert np.max(np.abs(r[inner])) < 1e-12
    rx = ca.affine_residual(W, lon, period=16.0)                    # across the seam too
    assert np.max(np.abs(rx)) < 1e-12
    np.testing.assert_allclose(ca.affine_residual(W, lat), r / 3.0, atol=1e-12)


def test_noise_checkerboard_is_large():
    lon, lat, ed, a = _planar()
    W = ca.neighbour_weights(ed, a, lon.size)
    i, j = np.round(lon).astype(int), np.round(lat).astype(int)
    f = np.where((i + j) % 2 == 0, 1.0, -1.0)
    inner = (lat > 0) & (lat < lat.max())
    b = ca.Bins(0, 16, 1.0, period=16.0)
    p = ca.noise_profiles(np.stack([f, 3.0 * lat]), W, a, np.where(inner, b.index(lon), -1), b.n, inner)
    np.testing.assert_allclose(p['noise'][0], 2.0, rtol=1e-12)        # |f - mean of 4 opposite| / |f|
    np.testing.assert_allclose(p['noise_rel'][0], 1.0, rtol=1e-12)
    assert np.max(p['rms_resid'][1]) < 1e-12                           # the affine level: 0


def test_noise_zero_rms_is_missing():
    lon, lat, ed, a = _planar()
    W = ca.neighbour_weights(ed, a, lon.size)
    b = ca.Bins(0, 16, 1.0, period=16.0)
    f = np.zeros((2, lon.size))
    f[1] = np.where((lon >= 10) & (lon <= 13), np.cos(lat), 0.0)      # zero in the "fine part" lon <= 8 and
    #                                                                     on all its neighbours (seam included)
    with np.errstate(all='raise'):
        p = ca.noise_profiles(f, W, a, b.index(lon), b.n, lon <= 8)
    assert np.all(np.isnan(p['noise'])) and np.all(np.isnan(p['noise_rel']))


def test_eddy_baseline_matches_the_discrete_laplacian():
    """on a uniform lon/lat mesh the eddy field's residual / field = (k_x^2 h_x^2 + k_y^2 h_y^2)/4 to O(h^4)"""
    m = synth.mesh_object(period=40.0, nx=480, ny=60, dlon=1 / 12, lat0=36.0, dlat=1 / 12)
    meta = dict(kind='uniform', fine_lon=None, fine_lat=None, strips_lon=[], strips_lat=[])
    lat_s, lat_n = 36.0, 36.0 + 59 / 12
    b = ca.mesh_baseline(m, lat_s, lat_n, 0.5, meta, ca.Bins(0, 40, 0.25, period=40.0), ca.Bins(lat_s, lat_n, 0.25))
    phi = np.radians(0.5 * (lat_s + lat_n))
    assert b['eddy_k'] == 10 and b['eddy_lam_deg'] == pytest.approx(4.0 * np.cos(phi))   # isotropic 4-deg eddies
    kx = 2 * np.pi / (np.radians(4.0) * np.cos(phi))                   # per radian of arc (x)
    ky = kx
    hx, hy = np.radians(1 / 12) * np.cos(phi), np.radians(1 / 12)
    want = (kx ** 2 * hx ** 2 + ky ** 2 * hy ** 2) / 4
    assert np.nanmedian(b['eddy_noise_lon']) == pytest.approx(want, rel=0.05)
    assert b['affx_steps_fine'] < 1e-9


# ------------------------------------------------------------------------- meta, masks, configs
META_UNI = 'name: uni_q12\nmesh: uniform periodic quad channel, all quads, no triangles\n'
META_MERID = ('name: ch40_merid_off\nfine box (ORCA12): 9.000 - 31.000 E, beyond both walls in latitude\n'
              'frames (39 fine steps = 13 coarse cells = 3.25 deg): 5.750 - 9.000 E and 31.000 - 34.250 E; '
              'transition middles 7.375 E and 32.625 E\n')
META_ZONAL = ('name: ch385_zonal_off\nfine part (ORCA12) north of 38.7739 N; frame (39 fine steps = 13 coarse rows) '
              '36.1954 - 38.7739 N; coarse part (ORCA025) south of 36.1954 N; transition middle 37.4847 N (ORCA025)\n')


def test_parse_meta_formats():
    assert ca.parse_meta(META_UNI)['kind'] == 'uniform'
    d = ca.parse_meta(META_MERID)
    assert d['kind'] == 'merid' and d['fine_lon'] == (9.0, 31.0)
    assert d['strips_lon'] == [(5.75, 9.0), (31.0, 34.25)] and d['middles_lon'] == [7.375, 32.625]
    z = ca.parse_meta(META_ZONAL)
    assert z['kind'] == 'zonal' and z['fine_lat'] == (38.7739, 90.0) and z['strips_lat'] == [(36.1954, 38.7739)]


def test_fine_and_coarse_masks():
    lon = np.array([4.0, 9.5, 10.0, 20.0, 30.0, 30.5, 35.0, 36.0])
    lat = np.full(lon.size, 37.0)
    band = np.ones(lon.size, bool)
    d = ca.parse_meta(META_MERID)
    assert list(ca.fine_mask(lon, lat, d, band, 1.0)) == [False, False, True, True, True, False, False, False]
    assert list(ca.coarse_mask(lon, lat, d, band, 1.0)) == [True, False, False, False, False, False, False, True]


def test_comparison_check():
    base = {'run.dir': '/a', 'mesh.path': '/m1', 'phys.momadv_opt': '1', 'phys.C_d': '0.001', 'time.nsteps': '10'}
    other = dict(base, **{'run.dir': '/b', 'mesh.path': '/m2', 'phys.momadv_opt': '2', 'time.nsteps': '20'})
    assert [p[1] for p in ca.comparison_problems([base, other], ['a', 'b'])] == ['phys.momadv_opt']
    assert ca.comparison_problems([base, other], ['a', 'b'], ['momadv']) == []
    bad = dict(other, **{'phys.C_d': '0.0025'})
    assert [p[1] for p in ca.comparison_problems([base, bad], ['a', 'b'], ['momadv'])] == ['phys.C_d']


# ------------------------------------------------------------------------- run folders end to end
def _run_analysis(run, outdir, years, extra=()):
    import analyse_run
    rc = analyse_run.main([run, '--years', years, '--outdir', outdir, '--no-maps', '--name', 'synth', *extra])
    return rc, os.path.join(outdir, f'synth_y{years}.nc')


@pytest.fixture(scope='module')
def synth_run(tmp_path_factory):
    """one five-year synthetic run in two launches (1-2, 3-5), shared by the tests that only read it"""
    root = tmp_path_factory.mktemp('synth')
    return synth.make_run(str(root)) + (root,)


def test_end_to_end_synthetic_run(synth_run, tmp_path):
    xr = pytest.importorskip('xarray')
    run, m, _ = synth_run
    rc, fn = _run_analysis(run, str(tmp_path / 'out'), '2-5')
    assert rc == 0
    ds = xr.open_dataset(fn)
    exp = synth.expected(m, [2, 3, 4, 5])
    b = ca.Bins(0, synth.L, 0.25, period=synth.L)
    band = ca.band_mask(m.lat, synth.LAT_S, synth.LAT_N, synth.RELAX)
    rows = band & (m.lat == m.lat[band].min())                          # one band row: fields depend on lon only
    order = np.argsort(m.lon[rows])
    eb = ca.band_mask(m.elem_lat, synth.LAT_S, synth.LAT_N, synth.RELAX)
    erow = eb & (np.abs(m.elem_lat - m.elem_lat[eb].min()) < 1e-9)
    eord = np.argsort(m.elem_lon[erow])
    np.testing.assert_allclose(ds['std_ssh'].values, exp['std_ssh'][rows][order], rtol=1e-10)
    for v in ('std_T', 'R_eddy', 'R_ref', 'R_diff', 'std_zeta'):
        np.testing.assert_allclose(ds[v].values, exp[v][:, rows][:, order], rtol=1e-8, atol=1e-18, err_msg=v)
    np.testing.assert_allclose(ds['std_w'].values[:-1], exp['std_w'][:-1, rows][:, order], rtol=1e-10)
    assert np.all(np.isnan(ds['std_w'].values[-1]))                    # zero area below the last layer
    np.testing.assert_allclose(ds['eke'].values, exp['eke'][:, erow][:, eord], rtol=1e-10)
    assert ds['eke'].dims == ('nz1', 'lon') and ds['lon'].size == b.n
    assert ds.attrs['window_days_covered'] == 4 * 365 and 'out_means_r0003.001.00000' in ds.attrs['input_stores']
    assert 'snapshots' in ds.attrs['snapshots_w'] and ds.attrs['snapshots_w'].startswith('20 snapshots')
    assert ds.attrs['run_git'] == 'synthetic-0001'
    assert 'R_eddy' in ds and 'not DW15' in ds['R_eddy'].attrs['long_name']


def test_window_not_in_run_refused(synth_run, tmp_path):
    run, _, _ = synth_run
    rc, _ = _run_analysis(run, str(tmp_path / 'out'), '6', ('--no-snapshots',))
    assert rc == 1


def test_died_launch_is_superseded(tmp_path):
    xr = pytest.importorskip('xarray')
    run, m = synth.make_run(str(tmp_path), launches=((1, 1), (2, 2)), died=True)
    rc, fn = _run_analysis(run, str(tmp_path / 'out'), '1-2')
    assert rc == 0
    ds = xr.open_dataset(fn)
    assert ds.attrs['snapshots_w'].startswith('10 snapshots')          # 5 per year, the died year's 2 dropped
    assert 'superseded' in ds.attrs['notes']


def test_changed_knob_in_resumed_launch_refused(tmp_path):
    run, _ = synth.make_run(str(tmp_path), extra_second={'phys.C_d': '0.0025'}, stores=False)
    with pytest.raises(ca.AnalysisError, match='phys.C_d'):
        ca.find_segments(run)


def test_float32_moments_refused(tmp_path):
    run, m = synth.make_run(str(tmp_path), launches=((1, 1),), snap=False)
    st = os.path.join(run, 'out_means', 'temp2.fesom.0001.zarr')
    import shutil
    shutil.rmtree(st)
    synth._store(os.path.join(run, 'out_means'), 'temp2', 1, [365 * synth.DT], synth.moments(m, 1)['temp2'][None], m,
                 prec=4)
    with pytest.raises(ca.AnalysisError, match='float64'):
        ca.read_field_records(ca.find_segments(run), 'means', 'temp2', m)


def test_relative_paths_resolve_against_the_run_folder(tmp_path):
    run, m = synth.make_run(str(tmp_path), launches=((1, 1),), stores=False)
    fn = os.path.join(run, 'run_config.txt')
    txt = open(fn).read().replace(os.path.join(run, 'out_means'), 'out_means') \
        .replace(os.path.join(run, 'out_snap'), 'out_snap').replace(str(tmp_path / 'mesh'), '../mesh')
    open(fn, 'w').write(txt)
    cwd = os.getcwd()
    try:
        os.chdir(str(tmp_path / 'mesh'))                                # anywhere but the run folder
        s = ca.find_segments(run)[0]
    finally:
        os.chdir(cwd)
    assert s['means'] == os.path.join(run, 'out_means') and s['cfg']['mesh.path'] == str(tmp_path / 'mesh')


def test_map_triangulation_closes_the_seam():
    import analyse_run
    m = synth.mesh_object()
    x, y, tri, orig, tri_el = analyse_run.triangulation(m, ca.wrap_lon(m.lon, synth.L))
    span = x[tri].max(axis=1) - x[tri].min(axis=1)
    assert span.max() < 0.3 and tri.shape[0] == 2 * m.ne and np.all(orig < m.n)


# ------------------------------------------------------------------------- against the model's own files
@pytest.mark.skipif(not os.path.isdir(f'{PROJECT}/runs/v5_q12_m1/fesom.mesh.diag.zarr'), reason='no V5 run')
def test_mesh_files_reproduce_the_model_areas():
    md = ca.load_mesh_diag(f'{PROJECT}/runs/v5_q12_m1/fesom.mesh.diag.zarr', 40.0)
    mf = ca.load_mesh_files(f'{PROJECT}/meshes/uni_q12', 40.0)
    np.testing.assert_allclose(mf.elem_area, md.elem_area, rtol=1e-12)
    np.testing.assert_allclose(mf.nod_area_lev, md.nod_area_lev, rtol=1e-12)
    assert set(map(tuple, np.sort(md.edges, 1))) == set(map(tuple, np.sort(mf.edges, 1)))


def _runs_on_meshom_meshes():
    """run folders under runs/ that have a mesh diag and a mesh with transitions (E1 and later)"""
    import glob
    out = []
    found = glob.glob(f'{PROJECT}/runs/*/fesom.mesh.diag.zarr') + glob.glob(f'{PROJECT}/runs/*/*/fesom.mesh.diag.zarr')
    for d in sorted(found):
        run = os.path.dirname(d)
        try:
            cfg = ca.cc.read_config(run)
            if ca.read_meta(cfg['mesh.path'])['kind'] in ('merid', 'zonal'):
                out.append((run, cfg['mesh.path'], float(cfg['grid.cyclic_deg'])))
        except (OSError, KeyError):
            continue
    return out[:1]


@pytest.mark.skipif(not _runs_on_meshom_meshes(), reason='no run on a meshom mesh yet (E1)')
def test_mesh_files_reproduce_the_model_kite_areas():
    """irregular quads and triangles: the kite weights of the nodal areas as the model computes them"""
    run, mesh_dir, period = _runs_on_meshom_meshes()[0]
    md = ca.load_mesh_diag(os.path.join(run, 'fesom.mesh.diag.zarr'), period)
    mf = ca.load_mesh_files(mesh_dir, period)
    np.testing.assert_allclose(mf.elem_area, md.elem_area, rtol=1e-10)
    np.testing.assert_allclose(mf.nod_area_lev, md.nod_area_lev, rtol=1e-10)
