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
    odd = ca.Bins(0.0, 38.6, 0.25, period=38.6)                      # last bin [38.5, 38.6): wrap before binning
    assert odd.n == 155 and list(odd.index(np.array([38.7, -0.2, 38.55]))) == [0, 153, 154]


def test_flat_profile_is_not_zoomed_into_roundoff():
    mpl = pytest.importorskip('matplotlib')
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    import plotstyle as ps
    fig, ax = plt.subplots()
    x = np.arange(50)
    y = 7.36 + 1e-12 * np.sin(x)                                       # h on a uniform mesh: constant to roundoff
    ax.plot(x, y)
    ps.flat_ylim(ax, y)
    fig.canvas.draw()
    lo, hi = ax.get_ylim()
    assert hi - lo >= 0.1 * 7.36 and lo < 7.36 < hi
    assert ax.yaxis.get_major_formatter().get_offset() == ''
    ax2 = fig.add_subplot(2, 1, 2)
    y2 = 1.0 + 0.5 * np.sin(x)
    ax2.plot(x, y2)
    before = ax2.get_ylim()
    ps.flat_ylim(ax2, y2)
    assert ax2.get_ylim() == before                                    # a varying profile keeps its limits
    plt.close(fig)


def test_lat_bins_partial_last_bin():
    b = ca.Bins(29.9151593474, 44.9122610802, 0.25)
    assert b.n == 60 and b.edges[-1] == pytest.approx(44.9122610802)
    assert list(b.index(np.array([29.9151593474, 44.9122610802, 29.0]))) == [0, -1, -1]


META_MERID_SYNTH = 'name: msyn\nfine box (fine): 1.500 - 2.500 E\nframes (x): 0.750 - 1.500 E and 2.500 - 3.250 E\n'


def test_regions_from_checks_walls_and_period(synth_run, tmp_path):
    """--regions-from: the regions mesh must have the run's walls; its period must be the run's when the
    regions are longitudes (latitude strips do not depend on the period: accepted with a note)"""
    run, m, _ = synth_run
    opts = ('--fine-margin', '0.05', '--no-snapshots')

    def go(name, **kw):
        d = tmp_path / name
        synth.write_mesh_files(str(d), m, **kw)
        return _run_analysis(run, str(tmp_path / 'out'), '2-5', ('--regions-from', str(d)) + opts, name=name)
    rc, fn = go('zon_period', period=3.5, meta=ZONAL_SYNTH)
    assert rc == 0 and 'period' in _load(fn).attrs['notes']
    assert go('zon_walls', wall_shift=0.01, meta=ZONAL_SYNTH)[0] == 1
    assert go('mer_period', period=3.5, meta=META_MERID_SYNTH)[0] == 1
    assert go('mer_same', meta=META_MERID_SYNTH)[0] == 0
    d = tmp_path / 'meta_only'
    d.mkdir()
    (d / 'meta.txt').write_text(ZONAL_SYNTH)
    assert _run_analysis(run, str(tmp_path / 'out'), '2-5', ('--regions-from', str(d)) + opts, name='mo')[0] == 1


def test_bins_put_points_on_an_edge_into_the_bin_east_of_it():
    """nodes exactly on a 0.25-deg edge, stored with a +-1e-14 roundoff (uni_q4: every node), must not
    change bins by roundoff"""
    b = ca.Bins(0.0, 40.0, 0.25, period=40.0)
    k = np.arange(160)
    for j in (-1e-14, 0.0, 1e-14):
        assert np.array_equal(b.index(k * 0.25 + j), k), j
    assert list(b.index(np.array([40.0 - 1e-14, -1e-14, 40.0]))) == [0, 0, 0]
    x = np.arange(480) / 12 + 1e-14 * (-1.0) ** np.arange(480)        # uni_q12: every third column on an edge
    assert np.all(np.bincount(b.index(x), minlength=160) == 3)
    lat = ca.Bins(29.9151593474, 44.9122610802, 0.25)                 # edges that are not round numbers
    kk = np.arange(1, 59)
    for j in (-1e-14, 1e-14):
        assert np.array_equal(lat.index(29.9151593474 + kk * 0.25 + j), kk), j
    assert lat.index(np.array([44.9122610802 - 1e-14]))[0] == 59         # the narrow last bin


def test_fine_and_coarse_masks_on_their_edges():
    d = ca.parse_meta(META_MERID)
    band = np.ones(4, bool)
    for j in (-1e-14, 1e-14):
        lon = np.array([10.0, 30.0, 4.75, 35.25]) + j                 # fine box 9-31 and frames 5.75-34.25, margin 1
        lat = np.full(4, 37.0)
        assert list(ca.fine_mask(lon, lat, d, band, 1.0)) == [True, True, False, False], j
        assert list(ca.coarse_mask(lon, lat, d, band, 1.0)) == [False, False, True, True], j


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


def test_plateau_expectation_follows_the_local_resolution():
    h = np.array([7.0, 7.0, 7.0, 7.0, 8.0, 10.0, 14.0, 18.0, 22.0, 22.0, 22.0])
    fine, coarse = h == 7.0, h == 22.0
    n = np.stack([0.05 * (h / 7.0) ** 1.3, 0.02 * (h / 7.0) ** 0.7])       # two levels, two exponents
    e = ca.plateau_expectation(n, h, fine, coarse)
    np.testing.assert_allclose(e['expect'], n, rtol=1e-12)
    np.testing.assert_allclose(e['exponent'], [1.3, 0.7], rtol=1e-12)
    n2 = n.copy()
    n2[0, 6] *= 2.4                                                    # a real excess in the frame
    e2 = ca.plateau_expectation(n2, h, fine, coarse)
    np.testing.assert_allclose(e2['excess'][0], np.where(np.arange(11) == 6, 2.4, 1.0), rtol=1e-12)
    u = np.array([[0.10, 0.11, 0.09, 0.10, 0.12]])                     # a uniform mesh: the fine plateau
    e3 = ca.plateau_expectation(u, np.full(5, 7.0), np.ones(5, bool), np.zeros(5, bool))
    np.testing.assert_allclose(e3['expect'], 0.10)
    assert np.isnan(e3['exponent'][0])
    np.testing.assert_allclose(e3['excess'], u / 0.10)


def test_plateau_expectation_with_equal_resolution_is_constant():
    """fine and coarse parts of (nearly) the same h (a uniform run measured over the strips of a
    transition mesh): no power law, the expectation is the mean of the two plateaus"""
    h = np.full(8, 22.09)
    h[5:] *= 1 + 1e-13
    fine, coarse = np.arange(8) < 3, np.arange(8) >= 5
    n = np.array([[0.148, 0.150, 0.146, 0.20, 0.16, 0.147, 0.146, 0.145]])
    e = ca.plateau_expectation(n, h, fine, coarse)
    want = 0.5 * (0.148 + 0.146)
    np.testing.assert_allclose(e['expect'], want, rtol=1e-12)
    assert np.isnan(e['exponent'][0]) and e['flat']
    np.testing.assert_allclose(e['excess'][0, 3], 0.20 / want, rtol=1e-12)
    assert ca.plateau_expectation(n, np.where(coarse, 22.09 * 1.05, 22.09), fine, coarse)['flat']   # |log| 0.049
    e3 = ca.plateau_expectation(n, np.where(coarse, 22.09 * 1.2, 22.09), fine, coarse)              # |log| 0.18
    assert not e3['flat'] and np.isfinite(e3['exponent'][0])


def test_bin_classes_mixed_bins_are_frame_bins():
    idx = np.array([0, 0, 1, 1, 2, 2, 3, -1])
    fine = np.array([1, 1, 1, 0, 0, 0, 0, 1], bool)
    coarse = np.array([0, 0, 0, 0, 1, 1, 0, 0], bool)
    fb, cb, xb = ca.bin_classes(idx, 5, fine, coarse)
    assert fb.tolist() == [True, False, False, False, False]        # bin 1 mixes fine and frame points
    assert cb.tolist() == [False, False, True, False, False]
    assert xb.tolist() == [False, True, False, True, False]         # bin 4 empty; idx -1 ignored
    fb, cb, xb = ca.bin_classes(idx, 5, fine, None)                   # no coarse part
    assert not cb.any() and xb.tolist() == [False, True, True, True, False]


def test_first_order_part_of_the_residual():
    """geom_i = -d_i . grad f_i (d: area-weighted neighbour-centroid offset, grad: least squares over the
    neighbour differences, local metric): equal to the residual for an affine field on an asymmetric
    stencil, 0 for a constant"""
    m = synth.mesh_object()                                            # unequal rows, jittered columns
    W = ca.neighbour_weights(m.edges, m.nod_area, m.n)
    G = ca.first_order_operator(W, m.lon, m.lat, synth.L)
    f = ca.R_EARTH * np.radians(m.lat)                                 # affine in the local metric
    r = ca.residual(W, f[None])[0]
    assert np.max(np.abs(r)) > 1.0
    np.testing.assert_allclose(G @ f, r, rtol=1e-9, atol=1e-9 * np.max(np.abs(r)))
    np.testing.assert_allclose(G @ np.full(m.n, 3.0), 0.0, atol=1e-12)
    rnd = np.random.default_rng(0).normal(size=(2, m.n))
    np.testing.assert_allclose((G @ rnd.T).T, own_geom(rnd, m), rtol=1e-9, atol=1e-12)


def test_reference_expectation_through_uniform_runs():
    ref = [(22.0, 0.20), (7.335, 0.055)]                               # (h km, plateau) of q4 and q12 runs
    p = np.log(0.20 / 0.055) / np.log(22.0 / 7.335)
    h = np.array([7.335, 22.0, np.sqrt(7.335 * 22.0), 5.0, 30.0])
    want = 0.055 * (h / 7.335) ** p
    np.testing.assert_allclose(ca.reference_expectation(h, ref), want, rtol=1e-12)
    np.testing.assert_allclose(ca.reference_expectation(h, [(7.335, 0.055)]), 0.055)
    three = [(5.0, 0.03), (10.0, 0.05), (20.0, 0.2)]                    # piecewise between neighbours
    np.testing.assert_allclose(ca.reference_expectation(np.array([7.0710678118654755, 14.142135623730951]), three),
                               [np.sqrt(0.03 * 0.05), np.sqrt(0.05 * 0.2)], rtol=1e-12)
    same = [(22.0, 0.20), (22.0, 0.24), (7.335, 0.055)]                # two runs at one h: their mean
    np.testing.assert_allclose(ca.reference_expectation(h, same),
                               ca.reference_expectation(h, [(22.0, 0.22), (7.335, 0.055)]), rtol=1e-12)
    np.testing.assert_allclose(ca.reference_expectation(h, [(22.0, 0.20), (22.0 * (1 + 1e-12), 0.24)]), 0.22)
    np.testing.assert_allclose(ca.reference_expectation(h, [(22.0, 0.20), (7.335, np.nan)]), 0.20)  # NaN dropped
    assert np.all(np.isnan(ca.reference_expectation(h, [])))


# ------------------------------------------------------------------------- meta, masks, configs
META_UNI = 'name: uni_q12\nmesh: uniform periodic quad channel, all quads, no triangles\n'
META_MERID = ('name: ch40_merid_off\nfine box (ORCA12): 9.000 - 31.000 E, beyond both walls in latitude\n'
              'frames (39 fine steps = 13 coarse cells = 3.25 deg): 5.750 - 9.000 E and 31.000 - 34.250 E; '
              'transition middles 7.375 E and 32.625 E\n')
META_ZONAL = ('name: ch385_zonal_off\nfine part (ORCA12) north of 38.7739 N; frame (39 fine steps = 13 coarse rows) '
              '36.1954 - 38.7739 N; coarse part (ORCA025) south of 36.1954 N; transition middle 37.4847 N (ORCA025)\n')
META_LADDER = ('name: ch42_ladder_off\nfine part (ORCA12) south of 35.1802 N; ladder strip 35.1802 - 39.7417 N (ORCA025 '
               'F row 324 to ORCA12 F row 1042 of the southern build: 69 fine rows = 23 coarse rows, 42 strip rows; '
               'coarse row index middle 335.5); strip middle 37.4610 N; coarse part (ORCA025) north of 39.7417 N\n'
               'seam longitude: 0 E (= 42 E), the ORCA025 F column 1148 of the southern build\n')


def test_parse_meta_formats():
    assert ca.parse_meta(META_UNI)['kind'] == 'uniform'
    d = ca.parse_meta(META_MERID)
    assert d['kind'] == 'merid' and d['fine_lon'] == (9.0, 31.0)
    assert d['strips_lon'] == [(5.75, 9.0), (31.0, 34.25)] and d['middles_lon'] == [7.375, 32.625]
    z = ca.parse_meta(META_ZONAL)
    assert z['kind'] == 'zonal' and z['fine_lat'] == (38.7739, 90.0) and z['strips_lat'] == [(36.1954, 38.7739)]
    assert z['middles_lat'] == [37.4847]


def test_parse_meta_ladder_strip():
    z = ca.parse_meta(META_LADDER)
    assert z['kind'] == 'zonal' and z['fine_lat'] == (-90.0, 35.1802)
    assert z['strips_lat'] == [(35.1802, 39.7417)] and z['middles_lat'] == [37.461]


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
    prov = dict(base, **{'grid.cyclic_source': '3 file(s): ini_2 ini_128 ini_16'})     # provenance only
    assert ca.comparison_problems([dict(base, **{'grid.cyclic_source': '2 file(s): ini_128 ini_16'}), prov],
                                  ['a', 'b']) == []


# ------------------------------------------------------------------------- run folders end to end
def _load(fn):
    """the whole dataset in memory, file closed (no netCDF handle outlives the call)"""
    import xarray as xr
    with xr.open_dataset(fn) as ds:
        return ds.load()


def _run_analysis(run, outdir, years, extra=(), name='synth'):
    import analyse_run
    rc = analyse_run.main([run, '--years', years, '--outdir', outdir, '--no-maps', '--name', name, *extra])
    return rc, os.path.join(outdir, f'{name}_y{years}.nc')


@pytest.fixture(scope='module')
def synth_run(tmp_path_factory):
    """one five-year synthetic run in two launches (1-2, 3-5), shared by the tests that only read it"""
    root = tmp_path_factory.mktemp('synth')
    return synth.make_run(str(root)) + (root,)


@pytest.fixture(scope='module')
def synth_nc(synth_run, tmp_path_factory):
    """the analysis of synth_run, years 2-5"""
    pytest.importorskip('xarray')
    run, m, root = synth_run
    rc, fn = _run_analysis(run, str(tmp_path_factory.mktemp('ana')), '2-5')
    assert rc == 0
    return fn


# independent reference implementation (test side): straight numpy over the synthetic mesh
NB_LON = int(round(synth.L / 0.25))
NB_LAT = int(round((synth.LAT_N - synth.LAT_S) / 0.25))


def own_band(lat):
    return (lat >= synth.LAT_S + synth.RELAX - 1e-9) & (lat <= synth.LAT_N - synth.RELAX + 1e-9)


def own_cols(m):
    """lon bin of every node (on the west edge of its bin) and element (centroid in the bin middle)"""
    col = np.mod(np.round(m.lon / 0.25).astype(int), NB_LON)
    ecol = np.floor(np.mod(m.elem_lon, synth.L) / 0.25).astype(int)
    return col, ecol


def own_rows(lat):
    return np.floor((lat - synth.LAT_S) / 0.25 + 1e-6).astype(int)


def own_prof(v, w, sel, binid, nb):
    v = np.asarray(v, dtype=np.float64)
    w = np.broadcast_to(np.asarray(w, dtype=np.float64), v.shape)
    out = np.full(v.shape[:-1] + (nb,), np.nan)
    for b in range(nb):
        s = sel & (binid == b)
        ws = w[..., s].sum(-1)
        with np.errstate(invalid='ignore', divide='ignore'):
            out[..., b] = np.where(ws > 0, (v[..., s] * w[..., s]).sum(-1) / ws, np.nan)
    return out


def own_mean(v, w, sel):
    return own_prof(v, w, sel, np.zeros(sel.size, int), 1)[..., 0]


def own_residual(f, edges, area):
    """f_i - sum_j a_j f_j / sum_j a_j over the edge neighbours j (np.add.at, no sparse matrices)"""
    f = np.asarray(f, dtype=np.float64)
    a, b = edges[:, 0], edges[:, 1]
    num = np.zeros(f.shape)
    den = np.zeros(f.shape[-1])
    np.add.at(num.T, a, (area[b] * f[..., b]).T)
    np.add.at(num.T, b, (area[a] * f[..., a]).T)
    np.add.at(den, a, area[b])
    np.add.at(den, b, area[a])
    return f - num / den


def own_ratio(a, b):
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(np.isfinite(b) & (b > 0), a / b, np.nan)


def own_noise(f2, r2, a, sel, fine, binid, nb):
    """dict of the noise outputs from the mean squares of a field and its residual"""
    rb = np.sqrt(own_prof(r2, a, sel, binid, nb))
    ff = np.sqrt(own_mean(f2, a, fine))
    rf = np.sqrt(own_mean(r2, a, fine))
    return dict(rms_resid=rb, rms_field_fine=ff, rms_resid_fine=rf, noise=own_ratio(rb, ff[..., None]),
                noise_rel=own_ratio(rb, rf[..., None]), noise_local=own_ratio(rb, np.sqrt(own_prof(f2, a, sel, binid, nb))))


def own_geom(f, m):
    """-d_i . grad f_i node by node: d = sum_j w_ij e_ij, grad from the weighted least-squares fit
    f_j - f_i = e_ij . grad (w_ij = area_j / sum of the neighbour areas, e_ij in metres)"""
    f = np.asarray(f, dtype=np.float64)
    nbr = [[] for _ in range(m.n)]
    for i, j in m.edges:
        nbr[i].append(j)
        nbr[j].append(i)
    out = np.zeros(f.shape)
    for i in range(m.n):
        j = np.array(nbr[i])
        w = m.nod_area[j] / m.nod_area[j].sum()
        dlon = np.radians(np.mod(m.lon[j] - m.lon[i] + 0.5 * synth.L, synth.L) - 0.5 * synth.L)
        e = np.stack([ca.R_EARTH * np.cos(np.radians(0.5 * (m.lat[i] + m.lat[j]))) * dlon,
                      ca.R_EARTH * np.radians(m.lat[j] - m.lat[i])], 1)
        M = np.einsum('k,ka,kb->ab', w, e, e)
        d = w @ e
        rhs = ((f[..., j] - f[..., i:i + 1]) * w) @ e                   # (..., 2)
        grad = np.linalg.solve(M, rhs.reshape(-1, 2).T).T.reshape(rhs.shape)
        out[..., i] = -(grad @ d)
    return out


def own_h(m):
    """area-weighted mean distance [m] to the edge neighbours"""
    a, b = m.edges[:, 0], m.edges[:, 1]
    dlon = np.radians(np.mod(m.lon[b] - m.lon[a] + 0.5 * synth.L, synth.L) - 0.5 * synth.L)
    d = ca.R_EARTH * np.hypot(np.cos(np.radians(0.5 * (m.lat[a] + m.lat[b]))) * dlon, np.radians(m.lat[b] - m.lat[a]))
    A = m.nod_area
    num, den = np.zeros(m.n), np.zeros(m.n)
    np.add.at(num, a, A[b] * d)
    np.add.at(num, b, A[a] * d)
    np.add.at(den, a, A[b])
    np.add.at(den, b, A[a])
    return num / den


def own_affine(m, coord, period=None):
    """residual of an affine field from the neighbour differences (wrapped with period)"""
    a, b = m.edges[:, 0], m.edges[:, 1]
    d = coord[b] - coord[a]
    if period is not None:
        d = np.mod(d + 0.5 * period, period) - 0.5 * period
    A = m.nod_area
    num, den = np.zeros(m.n), np.zeros(m.n)
    np.add.at(num, a, A[b] * d)
    np.add.at(num, b, -A[a] * d)
    np.add.at(den, a, A[b])
    np.add.at(den, b, A[a])
    return -num / den


def own_plateau(nl, fine_bins, coarse_bins, h):
    """expected noise per bin: n_f (h/h_f)^p through the fine and coarse medians (n_f without coarse;
    the mean of the two medians when |log(h_c/h_f)| < 0.1)"""
    nf = np.nanmedian(nl[..., fine_bins], axis=-1)
    if not np.any(coarse_bins):
        return np.broadcast_to(nf[..., None], nl.shape)
    nc = np.nanmedian(nl[..., coarse_bins], axis=-1)
    hf, hc = np.nanmedian(h[fine_bins]), np.nanmedian(h[coarse_bins])
    if abs(np.log(hc / hf)) < 0.1:
        return np.broadcast_to(0.5 * (nf + nc)[..., None], nl.shape)
    p = np.log(nc / nf) / np.log(hc / hf)
    return nf[..., None] * (h / hf) ** p[..., None]


def test_end_to_end_synthetic_run(synth_run, synth_nc):
    """every variable of the run netCDF against the closed form and the reference implementation"""
    run, m, _ = synth_run
    ds = _load(synth_nc)
    checked = set()

    def check(name, want, rtol=1e-9, atol=None):
        want = np.asarray(want, dtype=np.float64)
        if atol is None:                                              # cancellation near 0: relative to the field
            atol = 1e-12 * np.nanmax(np.abs(want)) if np.any(np.isfinite(want)) else 0.0
        np.testing.assert_allclose(ds[name].values, want, rtol=rtol, atol=atol, err_msg=name)
        checked.add(name)

    exp = synth.expected(m, [2, 3, 4, 5])
    band, eband = own_band(m.lat), own_band(m.elem_lat)
    col, ecol = own_cols(m)
    row = own_rows(m.lat)
    nl = synth.NL
    wl, wv, we, a = m.nod_area_lev[:nl - 1], m.nod_area_lev, m.elem_area, m.nod_area
    L_SURF, L_MID, V_SURF, V_MID = 0, 1, 1, 2            # layers 5/20/45 m, levels 0/10/30/60 m; bottom 60 m
    dz = np.array([10.0, 20.0, 30.0])
    check('std_ssh', own_prof(exp['std_ssh'], a, band, col, NB_LON))
    layer = dict(std_T=(exp['std_T'], wl, band, col), std_zeta=(exp['std_zeta'], wl, band, col),
                 R_eddy=(exp['R_eddy'], wl, band, col), R_ref=(exp['R_ref'], wl, band, col),
                 R_diff=(exp['R_diff'], wl, band, col), eke=(exp['eke'], we, eband, ecol),
                 mean_u=(exp['u'], we, eband, ecol))
    for v, (x, w, sel, bid) in layer.items():
        p = own_prof(x, w, sel, bid, NB_LON)
        check(v, p)
        check(v + '_surf', p[L_SURF])
        check(v + '_mid', p[L_MID])
        assert ds[v + '_mid'].attrs['depth'] == 20.0 and ds[v + '_surf'].attrs['depth'] == 5.0
    p = own_prof(exp['std_w'], wv, band, col, NB_LON)
    assert np.all(np.isnan(p[-1]))                                    # no area below the last layer
    check('std_w', p)
    check('std_w_surf', p[V_SURF])
    check('std_w_mid', p[V_MID])
    assert ds['std_w_mid'].attrs['depth'] == 30.0
    for v in ('R_eddy', 'R_ref', 'R_diff'):
        check(v + '_vint', own_prof((exp[v] * dz[:, None]).sum(0), a, band, col, NB_LON))
    # the same quantities along latitude (surface and mid-depth only), for transitions along a parallel
    erow = own_rows(m.elem_lat)
    check('std_ssh_lat', own_prof(exp['std_ssh'], a, band, row, NB_LAT))
    for v, (x, w, sel, bid) in layer.items():
        rid = erow if bid is ecol else row
        p = own_prof(x, w, sel, rid, NB_LAT)
        check(v + '_surf_lat', p[L_SURF])
        check(v + '_mid_lat', p[L_MID])
        assert ds[v + '_mid_lat'].attrs['depth'] == 20.0 and ds[v + '_surf_lat'].dims == ('lat',)
    p = own_prof(exp['std_w'], wv, band, row, NB_LAT)
    check('std_w_surf_lat', p[V_SURF])
    check('std_w_mid_lat', p[V_MID])
    for v in ('R_eddy', 'R_ref', 'R_diff'):
        check(v + '_vint_lat', own_prof((exp[v] * dz[:, None]).sum(0), a, band, row, NB_LAT))
    # grid-scale noise: time-mean w, std(w), w snapshots (years 2-5: 4 x 5 snapshots)
    snaps = [synth.snap_field(m, y, d).astype(np.float64) for y in (2, 3, 4, 5) for d in synth.snap_days()]
    rs = [own_residual(f, m.edges, a) for f in snaps]
    fields = dict(wmean=(exp['wmean'] ** 2, own_residual(exp['wmean'], m.edges, a) ** 2),
                  wstd=(exp['std_w'] ** 2, own_residual(exp['std_w'], m.edges, a) ** 2),
                  wsnap=(np.mean([f * f for f in snaps], 0), np.mean([r * r for r in rs], 0)))
    geoms = dict(wmean=own_geom(exp['wmean'], m) ** 2, wstd=own_geom(exp['std_w'], m) ** 2,
                 wsnap=np.mean([own_geom(f, m) ** 2 for f in snaps], 0))
    hk = own_h(m) / 1e3
    for tag, (f2, r2) in fields.items():
        for sfx, bid, nb in (('', col, NB_LON), ('_lat', row, NB_LAT)):
            o = own_noise(f2, r2, a, band, band, bid, nb)                # uniform mesh: fine = the band
            for k in ('noise', 'noise_rel', 'noise_local'):
                check(f'{k}_{tag}{sfx}', o[k])
            fine_bins = np.isfinite(o['noise_local'][0])
            ex = own_plateau(o['noise_local'], fine_bins, np.zeros(nb, bool), own_prof(hk, a, band, bid, nb))
            check(f'noise_expect_{tag}{sfx}', ex)
            check(f'noise_excess_{tag}{sfx}', o['noise_local'] / ex)
            geo = own_ratio(np.sqrt(own_prof(geoms[tag], a, band, bid, nb)), np.sqrt(own_prof(f2, a, band, bid, nb)))
            check(f'noise_geom_{tag}{sfx}', geo)
            check(f'noise_excess_geom_{tag}{sfx}', o['noise_local'] / np.sqrt(ex ** 2 + geo ** 2))
            if sfx == '':
                for k in ('rms_resid', 'rms_field_fine', 'rms_resid_fine'):
                    check(f'{k}_{tag}', o[k])
    nm = ds['noise_mid']
    for i, tag in enumerate(('wmean', 'wstd', 'wsnap')):
        o = own_noise(*fields[tag], a, band, band, col, NB_LON)
        st = dict(zip([str(s) for s in ds['noise_stat'].values], nm.values[i]))
        assert st['fine'] == pytest.approx(np.nanmedian(o['noise_local'][V_MID]), rel=1e-9)
        assert np.isnan(st['coarse']) and np.isnan(st['frames_max_excess']) and np.isnan(st['exponent'])
        assert st['band_max_excess'] == pytest.approx(np.nanmax(o['noise_local'][V_MID]) / st['fine'], rel=1e-9)
        f2 = fields[tag][0]
        geo = own_ratio(np.sqrt(own_prof(geoms[tag], a, band, col, NB_LON)), np.sqrt(own_prof(f2, a, band, col, NB_LON)))
        eg = np.sqrt(st['fine'] ** 2 + geo[V_MID] ** 2)
        assert st['band_max_excess_geom'] == pytest.approx(np.nanmax(o['noise_local'][V_MID] / eg), rel=1e-9)
        assert np.isnan(st['frames_max_excess_geom']) and np.isnan(st['expect_flat'])      # no coarse part
        assert st['h_fine_km'] == pytest.approx(np.nanmedian(own_prof(hk, a, band, col, NB_LON)), rel=1e-9)
    checked.add('noise_mid')
    # the mesh baseline: analytic eddy fields (k = 1 wave in L = 4 deg), affine fields, h
    lat_mid = 0.5 * (synth.LAT_S + synth.LAT_N)
    lam = synth.L * np.cos(np.radians(lat_mid))
    A, B = 2 * np.pi * m.lon / synth.L, 2 * np.pi * (m.lat - lat_mid) / lam
    ef = np.stack([np.cos(A) * np.cos(B), np.cos(A) * np.sin(B), np.sin(A) * np.cos(B), np.sin(A) * np.sin(B)])
    er = np.stack([own_residual(x, m.edges, a) for x in ef])
    xm = ca.R_EARTH * np.cos(np.radians(lat_mid)) * np.radians(m.lon)
    rx = own_affine(m, xm, ca.R_EARTH * np.cos(np.radians(lat_mid)) * np.radians(synth.L)) / (hk * 1e3)
    ry = own_affine(m, ca.R_EARTH * np.radians(m.lat)) / (hk * 1e3)
    for sfx, bid, nb in (('', col, NB_LON), ('_lat', row, NB_LAT)):
        o = own_noise(np.mean(ef ** 2, 0), np.mean(er ** 2, 0), a, band, band, bid, nb)
        check(f'base_eddy_noise{sfx}', o['noise'])
        check(f'base_eddy_noise_rel{sfx}', o['noise_rel'])
        check(f'base_affx_steps{sfx}', np.sqrt(own_prof(rx ** 2, a, band, bid, nb)), atol=1e-12)
        check(f'base_affy_steps{sfx}', np.sqrt(own_prof(ry ** 2, a, band, bid, nb)), atol=1e-12)
        check(f'h_km{sfx}', own_prof(hk, a, band, bid, nb))
    # summary: area means over the band (= the fine part on a uniform mesh); no coarse part, no frames
    want = [own_mean(exp['std_ssh'], a, band), own_mean(exp['std_T'][L_SURF], wl[L_SURF], band),
            own_mean(exp['std_T'][L_MID], wl[L_MID], band), own_mean(exp['std_w'][V_MID], wv[V_MID], band),
            own_mean(exp['std_zeta'][L_SURF], wl[L_SURF], band), own_mean(exp['eke'][L_SURF], we, eband),
            own_mean(exp['eke'][L_MID], we, eband), own_mean(exp['u'][L_SURF], we, eband),
            own_mean((exp['R_ref'] * dz[:, None]).sum(0), a, band), own_mean((exp['R_eddy'] * dz[:, None]).sum(0), a, band)]
    assert [str(r) for r in ds['region'].values] == ['band', 'fine', 'coarse', 'frames']
    want = np.array(want)[:, None] * np.array([1.0, 1.0, np.nan, np.nan])
    check('summary', want)
    check('lon_bnds', np.stack([np.arange(NB_LON) * 0.25, np.arange(1, NB_LON + 1) * 0.25], 1))
    check('lat_bnds', np.stack([synth.LAT_S + np.arange(NB_LAT) * 0.25, synth.LAT_S + np.arange(1, NB_LAT + 1) * 0.25], 1))
    assert set(ds.data_vars) == checked, f'not checked: {sorted(set(ds.data_vars) - checked)}'
    assert ds.attrs['window_days_covered'] == 4 * 365 and 'out_means_r0003.001.00000' in ds.attrs['input_stores']
    assert ds.attrs['snapshots_n'] == 20 and ds.attrs['snapshots_stride'] == 1
    assert ds.attrs['run_git'] == 'synthetic-0001' and 'not DW15' in ds['R_eddy'].attrs['long_name']
    assert ds.attrs['level_mid_layer'].startswith('1 (20') and ds.attrs['level_mid_level'].startswith('2 (30')


ZONAL_SYNTH = ('name: zsyn\nfine part (fine) north of 31.5 N; frame (x) 30.75 - 31.5 N; coarse part (c) south of '
               '30.75 N; transition middle 31.1 N\n')


def test_regions_from_another_mesh(synth_run, tmp_path):
    """a uniform run measured over the fine / coarse / frame strips of another mesh (meta.txt)"""
    run, m, _ = synth_run
    zdir = tmp_path / 'zmesh'
    synth.write_mesh_files(str(zdir), m, meta=ZONAL_SYNTH)
    opts = ('--regions-from', str(zdir), '--fine-margin', '0.05', '--no-snapshots')
    rc, fn = _run_analysis(run, str(tmp_path / 'out'), '2-5', opts)
    assert rc == 0
    ds = _load(fn)
    exp = synth.expected(m, [2, 3, 4, 5])
    band = own_band(m.lat)
    fine, coarse = band & (m.lat >= 31.55 - 1e-9), band & (m.lat <= 30.70 + 1e-9)
    frames = band & ~fine & ~coarse
    assert sorted(set(m.lat[frames])) == [30.9, 31.4]
    s = ds['summary'].values[0]                                       # std_ssh
    for j, sel in enumerate((band, fine, coarse, frames)):
        assert s[j] == pytest.approx(own_mean(exp['std_ssh'], m.nod_area, sel), rel=1e-12)
    a = m.nod_area
    f2 = exp['std_w'] ** 2
    o = own_noise(f2, own_residual(exp['std_w'], m.edges, a) ** 2, a, band, fine, own_rows(m.lat), NB_LAT)
    np.testing.assert_allclose(ds['noise_wstd_lat'].values, o['noise'], rtol=1e-9)
    # the frames lie along latitude here: plateaus over the fine bins 6, 8, 10 and the coarse bin 2,
    # frame bins 3 and 5 (rows 30.9, 31.4)
    hl = own_prof(own_h(m) / 1e3, a, band, own_rows(m.lat), NB_LAT)
    b = np.arange(NB_LAT)
    fb, cb, xb = np.isin(b, [6, 8, 10]), np.isin(b, [2]), np.isin(b, [3, 5])
    ex = own_plateau(o['noise_local'], fb, cb, hl)
    np.testing.assert_allclose(ds['noise_expect_wstd_lat'].values, ex, rtol=1e-9)
    st = dict(zip([str(x) for x in ds['noise_stat'].values], ds['noise_mid'].values[1]))      # wstd
    nl = o['noise_local'][2]                                                                   # level 2 = 30 m
    assert st['fine'] == pytest.approx(np.median(nl[fb]), rel=1e-9)
    assert st['coarse'] == pytest.approx(nl[cb][0], rel=1e-9)
    assert st['frames_max_excess'] == pytest.approx(np.max((nl / ex[2])[xb]), rel=1e-9)
    hf, hc = np.median(hl[fb]), hl[cb][0]
    assert st['expect_flat'] == (1.0 if abs(np.log(hc / hf)) < 0.1 else 0.0)
    g2 = own_geom(exp['std_w'], m) ** 2
    rows = own_rows(m.lat)
    f2 = exp['std_w'] ** 2
    geo = own_ratio(np.sqrt(own_prof(g2, a, band, rows, NB_LAT)), np.sqrt(own_prof(f2, a, band, rows, NB_LAT)))
    np.testing.assert_allclose(ds['noise_geom_wstd_lat'].values, geo, rtol=1e-9, atol=1e-15)
    assert st['frames_max_excess_geom'] == pytest.approx(np.max((nl / np.sqrt(ex[2] ** 2 + geo[2] ** 2))[xb]), rel=1e-9)
    assert ds.attrs['noise_profile_axis'] == 'lat'
    assert ds.attrs['regions_from'] == os.path.realpath(str(zdir)) and 'lat (31.5, 90.0)' in ds.attrs['regions_def']
    assert ds.attrs['strips_lat'] == '30.75 31.5'


def test_window_not_in_run_refused(synth_run, tmp_path):
    run, _, _ = synth_run
    rc, _ = _run_analysis(run, str(tmp_path / 'out'), '6', ('--no-snapshots',))
    assert rc == 1


def test_died_launch_is_superseded(tmp_path):
    pytest.importorskip('xarray')
    run, m = synth.make_run(str(tmp_path), launches=((1, 1), (2, 2)), died=True)
    rc, fn = _run_analysis(run, str(tmp_path / 'out'), '1-2')
    assert rc == 0
    ds = _load(fn)
    assert ds.attrs['snapshots_w'].startswith('10 snapshots')          # 5 per year, the died year's 2 dropped
    assert 'superseded' in ds.attrs['notes']


def test_resumed_launch_from_another_commit_refused(tmp_path):
    run, _ = synth.make_run(str(tmp_path), extra_second={'run.git': 'synthetic-0002',
                                                         'grid.cyclic_source': 'other partitions'}, stores=False)
    with pytest.raises(ca.AnalysisError, match='run.git'):
        ca.find_segments(run)
    segs = ca.find_segments(run, allow_mixed_git=True)                 # declared: accepted
    assert len(segs) == 2


def test_launch_without_stores(tmp_path):
    """the last launch may not have written yet (a note); a launch in the middle must have (REFUSED,
    not a traceback)"""
    import shutil
    pytest.importorskip('xarray')
    run, m = synth.make_run(str(tmp_path / 'a'), launches=((1, 1), (2, 2), (3, 3)))
    for d in ('out_means_r0003.001.00000', 'out_snap_r0003.001.00000'):
        shutil.rmtree(os.path.join(run, d))
        os.makedirs(os.path.join(run, d))
    rc, fn = _run_analysis(run, str(tmp_path / 'o'), '1-2')
    assert rc == 0 and 'no store' in _load(fn).attrs['notes']
    rc, _ = _run_analysis(run, str(tmp_path / 'o'), '2-3')
    assert rc == 1                                                     # year 3 not covered
    for d in ('out_means_r0002.001.00000',):
        shutil.rmtree(os.path.join(run, d))
        os.makedirs(os.path.join(run, d))
    rc, _ = _run_analysis(run, str(tmp_path / 'o'), '1-1', ('--no-snapshots',))
    assert rc == 1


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


# ------------------------------------------------------------------------- compare_runs.py
@pytest.fixture(scope='module')
def flux_nc(tmp_path_factory):
    """the same synthetic fields in a second run that differs in phys.momadv_opt and the partitions"""
    pytest.importorskip('xarray')
    root = tmp_path_factory.mktemp('flux')
    run, _ = synth.make_run(str(root), extra_all={'phys.momadv_opt': '2', 'grid.cyclic_source': '1 file(s): ini_16'})
    rc, fn = _run_analysis(run, str(root / 'ana'), '2-5', name='flux')
    assert rc == 0
    return fn


def _variant(src, dst, attrs=None, cfg=None):
    """a copy of an analysis with other attributes / run_config entries (another run folder name)"""
    import re
    ds = _load(src)
    ds.attrs.update(attrs or {})
    for k, v in (cfg or {}).items():
        txt = ds.attrs['run_config']
        if re.search(rf'^{re.escape(k)} = ', txt, flags=re.M):
            ds.attrs['run_config'] = re.sub(rf'^{re.escape(k)} = .*$', f'{k} = {v}', txt, flags=re.M)
        else:                                                         # a key the synthetic run does not write
            ds.attrs['run_config'] = txt.rstrip('\n') + f'\n{k} = {v}\n'
    ds.attrs['run_dir'] = ds.attrs['run_dir'] + '_' + os.path.basename(dst)
    ds.to_netcdf(dst)
    return dst


def test_compare_runs_accepts_the_declared_knob(synth_nc, flux_nc, tmp_path):
    import compare_runs
    out = tmp_path / 'cmp'
    assert compare_runs.main([synth_nc, flux_nc, '--outdir', str(out)]) == 1             # momadv not declared
    assert compare_runs.main([synth_nc, flux_nc, '--vary', 'momadv', '--outdir', str(out), '--labels', 'a,b']) == 0
    for f in ('summary.txt', 'std_ssh.png', 'eke.png', 'noise_wsnap.png', 'conversion.png', 'section_R_ref.png'):
        assert (out / f).exists(), f
    rows = [ln.split() for ln in (out / 'summary.txt').read_text().splitlines() if ln.startswith('std_ssh ')]
    assert rows and all(float(r[-1]) == pytest.approx(1.0, rel=1e-12) for r in rows)  # same fields: ratio 1


@pytest.mark.parametrize('what,attrs,cfg,vary', [
    ('days', dict(window_days_covered=400.0), None, 'window'),
    ('regions', dict(regions_def='fine lon (9.0, 31.0) lat None; coarse lon outside (4.75, 35.25); margin 1'), None,
     'regions'),
    ('git', dict(run_git='m10-999-gdeadbee'), None, 'git'),
    ('snaps', dict(snapshots_n=10), None, 'snapshots'),
    ('stride', dict(snapshots_stride=2), None, 'snapshots'),
    ('eddy', dict(eddy_k=3), None, 'eddy'),
    ('cd', None, {'phys.C_d': '2.5E-03'}, 'phys.C_d'),
])
def test_compare_runs_refuses_undeclared_differences(synth_nc, tmp_path, what, attrs, cfg, vary):
    import compare_runs
    v = _variant(synth_nc, str(tmp_path / f'{what}.nc'), attrs, cfg)
    assert compare_runs.main([synth_nc, v, '--outdir', str(tmp_path / 'c'), '--no-figures']) == 1
    assert compare_runs.main([synth_nc, v, '--outdir', str(tmp_path / 'c'), '--no-figures', '--vary', vary]) == 0


def _scaled_ref(src, dst, factor):
    """a copy of an analysis (another run folder) whose noise_mid fine plateaus are multiplied by factor"""
    ds = _load(src)
    stats = [str(x) for x in ds['noise_stat'].values]
    ds['noise_mid'].values[:, stats.index('fine')] *= factor
    ds.attrs['run_dir'] = ds.attrs['run_dir'] + '_' + os.path.basename(dst)
    ds.to_netcdf(dst)
    return dst


def test_compare_runs_reference_runs(synth_nc, flux_nc, tmp_path):
    """--ref: each run's fine plateau divided by the uniform runs of its own scheme (phys.momadv_opt);
    a reference that is not uniform or differs in an undeclared way is refused"""
    import compare_runs
    out = tmp_path / 'cmp'
    ref1 = _scaled_ref(synth_nc, str(tmp_path / 'ref_vinv.nc'), 2.0)        # momadv 1, plateaus x2
    args = [synth_nc, flux_nc, '--vary', 'momadv', '--outdir', str(out), '--labels', 'a,b']
    assert compare_runs.main(args + ['--ref', ref1, '--ref', flux_nc]) == 0
    assert (out / 'noise_wsnap.png').exists()
    rows = {}
    for ln in (out / 'summary.txt').read_text().splitlines():
        w = ln.split()
        if w and w[0].startswith('noise_') and 'fine/uniform' in w:
            rows[(w[0], w[1])] = float(w[w.index('fine/uniform') + 1])
    assert len(rows) == 6                                                    # 3 fields x 2 runs
    for (tag, lab), v in rows.items():
        assert v == pytest.approx(0.5 if lab == 'a' else 1.0, rel=1e-3), (tag, lab)
    zon = _variant(synth_nc, str(tmp_path / 'ref_zonal.nc'), dict(mesh_kind='zonal'))
    assert compare_runs.main(args + ['--ref', zon, '--no-figures']) == 1
    win = _variant(synth_nc, str(tmp_path / 'ref_win.nc'), dict(window_years='1-1', window_days_covered=365.0))
    assert compare_runs.main(args + ['--ref', win, '--no-figures']) == 1
    assert compare_runs.main(args + ['--ref', win, '--no-figures', '--vary', 'window']) == 0


def _scaled_local(src, dst, factor):
    """a copy of an analysis (another run folder) whose noise_local profiles are multiplied by factor"""
    ds = _load(src)
    for v in list(ds.data_vars):
        if v.startswith('noise_local_'):
            ds[v].values[...] *= factor
    ds.attrs['run_dir'] = ds.attrs['run_dir'] + '_' + os.path.basename(dst)
    ds.to_netcdf(dst)
    return dst


def test_compare_runs_reference_over_the_same_strips(synth_run, tmp_path):
    """a reference analysed over the same strips: each frame bin is divided by the same bin of the
    reference (with and without the stencil geometry); the null-test limits stand next to the numbers"""
    import compare_runs
    run, m, _ = synth_run
    zdir = tmp_path / 'zmesh'
    synth.write_mesh_files(str(zdir), m, meta=ZONAL_SYNTH)
    rc, a = _run_analysis(run, str(tmp_path / 'ana'), '2-5', ('--regions-from', str(zdir), '--fine-margin', '0.05'),
                          name='zon')
    assert rc == 0
    b = _variant(a, str(tmp_path / 'b.nc'), cfg={'phys.momadv_opt': '2'})
    ref = _scaled_local(a, str(tmp_path / 'ref.nc'), 2.0)
    out = tmp_path / 'cmp'
    assert compare_runs.main([a, b, '--vary', 'momadv', '--labels', 'a,b', '--ref', ref, '--no-figures',
                              '--outdir', str(out)]) == 0
    ds = _load(a)
    k = int(ds.attrs['level_mid_level'].split()[0])
    xb = np.isin(np.arange(NB_LAT), [3, 5])                                      # frame bins (rows 30.9, 31.4)
    lines = (out / 'summary.txt').read_text().splitlines()
    for tag in ('wmean', 'wstd', 'wsnap'):
        row = [ln for ln in lines if ln.split()[:2] == [f'noise_{tag}', 'a']][0]
        w = row.split()
        assert 'same strips' in row
        assert float(w[w.index('frames_max/uniform') + 1]) == pytest.approx(0.5, rel=2e-3)
        nl, geo = ds[f'noise_local_{tag}_lat'].values[k], ds[f'noise_geom_{tag}_lat'].values[k]
        want = np.max((nl / np.sqrt((2 * nl) ** 2 + geo ** 2))[xb])
        assert float(w[w.index('above_geometry') + 1]) == pytest.approx(want, rel=2e-3)
        brow = [ln for ln in lines if ln.split()[:2] == [f'noise_{tag}', 'b']][0]
        assert 'uniform' not in brow                                             # no reference of scheme 2
        limit = '[null tests 1.01-1.04]' if tag == 'wsnap' else '[no signal below ~1.6, ~2.6 at the band edges]'
        assert limit in row and limit in brow


def test_compare_runs_free_keys_and_same_run(synth_nc, tmp_path):
    import compare_runs
    v = _variant(synth_nc, str(tmp_path / 'prov.nc'), None, {'grid.cyclic_source': '9 file(s)', 'run.npes': '16'})
    assert compare_runs.main([synth_nc, v, '--outdir', str(tmp_path / 'c'), '--no-figures']) == 0
    assert compare_runs.main([synth_nc, synth_nc, '--outdir', str(tmp_path / 'c'), '--no-figures']) == 1


# ------------------------------------------------------------------------- against the model's own files
@pytest.mark.skipif(not os.path.isdir(f'{PROJECT}/runs/v5_q12_m1/fesom.mesh.diag.zarr'), reason='no V5 run')
def test_mesh_files_reproduce_the_model_areas():
    md = ca.load_mesh_diag(f'{PROJECT}/runs/v5_q12_m1/fesom.mesh.diag.zarr', 40.0)
    mf = ca.load_mesh_files(f'{PROJECT}/meshes/uni_q12', 40.0)
    np.testing.assert_allclose(mf.elem_area, md.elem_area, rtol=1e-12)
    np.testing.assert_allclose(mf.nod_area_lev, md.nod_area_lev, rtol=1e-12)
    assert set(map(tuple, np.sort(md.edges, 1))) == set(map(tuple, np.sort(mf.edges, 1)))


E1_KITE_RUNS = ('e1_off_m1', 'e1_cen_m1')   # the two transition meshes: orthogonal "off" and "centroid"


@pytest.mark.parametrize('name', E1_KITE_RUNS)
def test_mesh_files_reproduce_the_model_kite_areas(name):
    """irregular quads and triangles of the meshom transitions: element areas, the kite weights of the nodal
    areas and the edges from the mesh files as the model computed them (the E1 mesh diag stores)"""
    run = f'{PROJECT}/runs/{name}'
    if not os.path.isdir(f'{run}/fesom.mesh.diag.zarr'):
        pytest.skip(f'no mesh diag store of {name}')
    cfg = ca.cc.read_config(run)
    mesh_dir = os.path.join(run, cfg['mesh.path'])
    assert ca.read_meta(mesh_dir)['kind'] == 'merid'
    period = float(cfg['grid.cyclic_deg'])
    md = ca.load_mesh_diag(os.path.join(run, 'fesom.mesh.diag.zarr'), period)
    mf = ca.load_mesh_files(mesh_dir, period)
    np.testing.assert_allclose(mf.elem_area, md.elem_area, rtol=1e-10)
    np.testing.assert_allclose(mf.nod_area_lev, md.nod_area_lev, rtol=1e-10)
    assert set(map(tuple, np.sort(md.edges, 1))) == set(map(tuple, np.sort(mf.edges, 1)))
