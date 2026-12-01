#!/usr/bin/env python3
"""Diagnostics of one channel run: one netCDF per run with along-channel profiles.

    module load python3; export PYTHONNOUSERSITE=1      # (or: source tools/channel/analysis/env.sh)
    python3 tools/channel/analysis/analyse_run.py <run_dir> [--years 2-5] [--outdir DIR] [--name NAME]

Reads every launch of the run (run_config*.txt, out_means[_r<tag>]/, out_snap[_r<tag>]/), the
run's fesom.mesh.diag.zarr and the mesh's meta.txt, and writes <outdir>/<name>_y<Y0>-<Y1>.nc and
<outdir>/<name>_y<Y0>-<Y1>_maps.png. What every variable means: docs/agents/channel.md, "Analysis".
Exit status: 0 written, 1 the run was refused (message says why), 2 bad arguments.
"""
import argparse
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import chan_analysis as ca     # noqa: E402


def need_xarray():
    try:
        import netCDF4  # noqa: F401  (the netcdf4 engine of to_netcdf)
        import xarray as xr
    except Exception as e:                                    # noqa: BLE001
        sys.exit(f'analysis: cannot import xarray/netCDF4 ({e}). Use `module load python3` with '
                 f'PYTHONNOUSERSITE=1 (python3 -s): a numpy 2.x in ~/.local breaks the module\'s packages.')
    return xr


def level_choice(mesh):
    """surface and mid-depth indices: layers (nz1) 0 and the layer whose middle is nearest half the
    bottom depth; levels (nz, w) 1 (the base of the top layer: w at level 0 is the free-surface
    motion in linfs) and the level nearest half the bottom depth"""
    d = -mesh.zbar[-1]
    return dict(surf_layer=0, mid_layer=int(np.argmin(np.abs(-mesh.zmid - d / 2))),
                surf_level=1, mid_level=int(np.argmin(np.abs(-mesh.zbar - d / 2))))


def _fmt_strips(strips):
    return '; '.join(f'{a:g} {b:g}' for a, b in strips)


NOISE_FIELDS = ('wmean', 'wstd', 'wsnap')
NOISE_STATS = ('fine', 'coarse', 'h_fine_km', 'h_coarse_km', 'exponent', 'expect_flat', 'frames_max_excess',
               'band_max_excess', 'frames_max_excess_geom', 'band_max_excess_geom')


def analyse(run_dir, years='2-5', allow_partial=False, bin_width=0.25, fine_margin=1.0, snapshots=True,
            snap_stride=1, fine_lon=None, fine_lat=None, eddy_wavelength=4.0, log=print, regions_from=None,
            allow_mixed_git=False):
    """Returns (variables {name: (dims, array, attrs)}, global attrs, coords, map fields).
    regions_from: a mesh folder whose meta.txt defines the fine / coarse parts and the frames instead
    of the run's own mesh (to measure a uniform run over the strips of a transition mesh)."""
    t_begin = time.time()
    run_dir = os.path.realpath(run_dir)
    segs = ca.find_segments(run_dir, allow_mixed_git)
    cfg = segs[0]['cfg']
    P = float(cfg['grid.cyclic_deg'])
    lat_s, lat_n = float(cfg['grid.lat_s']), float(cfg['grid.lat_n'])
    width = float(cfg['relax.width_deg'])
    r_earth = float(cfg.get('ic.r_earth', ca.R_EARTH))
    y0, y1 = ca.parse_years(years)
    notes = []
    diag = os.path.join(run_dir, 'fesom.mesh.diag.zarr')
    if os.path.isdir(diag):
        mesh = ca.load_mesh_diag(diag, P)
    else:
        mesh = ca.load_mesh_files(cfg['mesh.path'], P, r_earth)
        notes.append('no fesom.mesh.diag.zarr in the run folder: areas computed from the mesh files')
    for key, val in (('mesh.nod2D', mesh.n), ('mesh.elem2D', mesh.ne)):
        if key in cfg and int(cfg[key]) != val:
            raise ca.AnalysisError(f'{key} = {cfg[key]} in run_config but {val} in {mesh.source}')
    meta = ca.read_meta(cfg['mesh.path'])
    if regions_from:
        rmeta = ca.read_meta(regions_from)
        if rmeta['kind'] == 'unknown':
            raise ca.AnalysisError(f'--regions-from {regions_from}: no meta.txt that names a fine part')
        ws, wn = ca.mesh_walls(regions_from)
        if abs(ws - lat_s) > ca.WALL_TOL or abs(wn - lat_n) > ca.WALL_TOL:
            raise ca.AnalysisError(f'--regions-from {regions_from}: walls {ws:.6f} / {wn:.6f} N, the run has '
                                   f'{lat_s:.6f} / {lat_n:.6f} N')
        pr = ca.mesh_cyclic_deg(regions_from)
        if abs(pr - P) > 1e-9:
            if rmeta['fine_lon'] is not None or rmeta['strips_lon']:
                raise ca.AnalysisError(f'--regions-from {regions_from}: period {pr:g} deg, the run {P:g} deg, and '
                                       f'its regions are longitudes')
            notes.append(f'regions from a mesh with period {pr:g} deg (the run: {P:g} deg): only its latitude '
                         f'strips are used')
    else:
        rmeta = meta
    lev = level_choice(mesh)
    log(f'analyse_run: {run_dir}: {len(segs)} launch(es), mesh {meta.get("name")} ({meta["kind"]}), '
        f'{mesh.n} nodes, period {P:g} deg, window years {y0}-{y1}')

    lb = ca.Bins(0.0, P, bin_width, period=P)
    latb = ca.Bins(lat_s, lat_n, bin_width)
    lon_w = ca.wrap_lon(mesh.lon, P)
    band = ca.band_mask(mesh.lat, lat_s, lat_n, width)
    ilon = np.where(band, lb.index(lon_w), -1)
    ilat = np.where(band, latb.index(mesh.lat), -1)
    fine = ca.fine_mask(lon_w, mesh.lat, rmeta, band, fine_margin, fine_lon, fine_lat)
    coarse = ca.coarse_mask(lon_w, mesh.lat, rmeta, band, fine_margin)
    frames = ca.frames_mask(band, fine, coarse)
    band_e = ca.band_mask(mesh.elem_lat, lat_s, lat_n, width)
    ilon_e = np.where(band_e, lb.index(mesh.elem_lon), -1)
    ilat_e = np.where(band_e, latb.index(mesh.elem_lat), -1)
    fine_e = ca.fine_mask(mesh.elem_lon, mesh.elem_lat, rmeta, band_e, fine_margin, fine_lon, fine_lat)
    coarse_e = ca.coarse_mask(mesh.elem_lon, mesh.elem_lat, rmeta, band_e, fine_margin)
    frames_e = ca.frames_mask(band_e, fine_e, coarse_e)
    # the profile axis across the frames: latitude for a zonal frame, else longitude
    paxis = 'lat' if rmeta['strips_lat'] else 'lon'
    bin_cls = {'': ca.bin_classes(ilon, lb.n, fine, coarse), '_lat': ca.bin_classes(ilat, latb.n, fine, coarse)}

    # ---- moments over the window -------------------------------------------------------------
    M, window, stores, negs = {}, None, [], {}
    for name in ca.ALL_MOMENTS:
        r = ca.read_field_records(segs, 'means', name, mesh)
        idx, days, cov = ca.select_window(r['t_start'], r['t_end'], y0, y1, allow_partial)
        key = (tuple(np.round(r['t_start'][idx])), tuple(np.round(r['t_end'][idx])))
        if window is None:
            window = dict(key=key, days=days, covered=cov, t0=r['t_start'][idx], t1=r['t_end'][idx])
        elif key != window['key']:
            raise ca.AnalysisError(f'{name}: other records in the window than the other moments')
        if name in ca.MOMENTS_ELEM3:
            dl = np.max(np.abs(ca.wrap_diff(r['lon'] - mesh.elem_lon, P)))
            if dl > 1e-6 or np.max(np.abs(r['lat'] - mesh.elem_lat)) > 1e-6:
                raise ca.AnalysisError(f'{name}: element lon/lat of the store differ from the mesh centroids by {dl:g} deg')
        elif np.max(np.abs(r['lon'] - mesh.lon)) > 1e-9 or np.max(np.abs(r['lat'] - mesh.lat)) > 1e-9:
            raise ca.AnalysisError(f'{name}: node lon/lat of the store differ from {mesh.source}')
        M[name] = ca.weighted_mean(r['data'][idx], days)
        stores.extend(sorted(set(r['rec_store'][idx])))
        notes.extend(r['notes'])
        del r
    want = (y1 - y0 + 1) * 365
    if window['covered'] < want - 1e-6:
        notes.append(f'PARTIAL WINDOW: the records cover {window["covered"]:g} of {want} days of years {y0}-{y1}')
    log(f'analyse_run: moments read, {len(window["days"])} record(s), {window["covered"]:g} days '
        f'({time.time() - t_begin:.1f} s)')

    def var(m1, m2, label):
        v, n, w = ca.variance(M[m1], M[m2])
        negs[label] = (n, w)
        if n and w > 1e-8:
            notes.append(f'{label}: {n} negative variances down to {w:.2e} of <x^2> (not roundoff)')
        return v

    std_ssh = np.sqrt(var('ssh', 'ssh2', 'ssh'))
    std_T = np.sqrt(var('temp', 'temp2', 'temp'))
    std_w = np.sqrt(var('w', 'w2', 'w'))
    std_zeta = np.sqrt(var('zeta', 'zeta2', 'zeta'))
    eke = ca.eke(var('u', 'u2', 'u'), var('v', 'v2', 'v'))
    eos_mode = cfg.get('eos.mode', '?')
    rho0, alpha = float(cfg['eos.density_0']), float(cfg['eos.alpha'])
    tref, beta = float(cfg['eos.tref']), float(cfg.get('eos.beta', 0))
    R_eddy, R_ref, R_diff = ca.conversion_rates(M['twmid'], M['temp'], M['wmid'], ca.G, rho0, alpha, tref)
    if eos_mode != 'linear':
        notes.append(f'eos.mode {eos_mode}: R needs the linear EOS, all R set to NaN')
        R_eddy = R_ref = R_diff = np.full_like(R_eddy, np.nan)
    if beta != 0:
        notes.append(f'eos.beta = {beta:g}: R uses the temperature term only (salinity is uniform)')
    dz = mesh.zbar[:-1] - mesh.zbar[1:]

    def vint(x):
        return np.nansum(x * dz[:, None], axis=0)

    # ---- profiles ------------------------------------------------------------------------------
    nl = mesh.nl
    wl = mesh.nod_area_lev[:nl - 1]
    wv = mesh.nod_area_lev
    we = mesh.elem_area

    def prof(x, w, idx):
        return ca.bin_mean(x, w, idx, lb.n)

    V = {}
    L, S = lev['surf_layer'], lev['mid_layer']
    LS, LM = lev['surf_level'], lev['mid_level']
    dl, dv = -mesh.zmid, -mesh.zbar

    def put(name, dims, arr, units, long, **extra):
        V[name] = (dims, arr, dict(units=units, long_name=long, **extra))

    def put3(name, x, w, idx, idx_lat, layer, units, long):
        p = prof(x, w, idx)
        ks, km = (L, S) if layer else (LS, LM)
        dd = dl if layer else dv
        put(name, ('nz1' if layer else 'nz', 'lon'), p, units, long)
        put(name + '_surf', ('lon',), p[ks], units, long + f' at {dd[ks]:g} m', depth=float(dd[ks]))
        put(name + '_mid', ('lon',), p[km], units, long + f' at {dd[km]:g} m', depth=float(dd[km]))
        for k, tag in ((ks, '_surf'), (km, '_mid')):        # along latitude: surface and mid-depth only
            q = ca.bin_mean(x[k], w[k] if np.ndim(w) == 2 else w, idx_lat, latb.n)
            put(name + tag + '_lat', ('lat',), q, units, long + f' at {dd[k]:g} m, along latitude',
                depth=float(dd[k]))
        return p

    a_n = mesh.nod_area
    put('std_ssh', ('lon',), prof(std_ssh, a_n, ilon), 'm', 'std of SSH (bin mean of the node std)')
    put('std_ssh_lat', ('lat',), ca.bin_mean(std_ssh, a_n, ilat, latb.n), 'm', 'std of SSH along latitude')
    put3('std_T', std_T, wl, ilon, ilat, True, 'K', 'std of temperature')
    put3('std_w', std_w, wv, ilon, ilat, False, 'm/s', 'std of vertical velocity')
    put3('std_zeta', std_zeta, wl, ilon, ilat, True, '1/s', 'std of relative vorticity')
    put3('eke', eke, we, ilon_e, ilat_e, True, 'm2/s2', 'eddy kinetic energy 0.5 (Var u + Var v)')
    put3('R_eddy', R_eddy, wl, ilon, ilat, True, 'W/m3', 'eddy conversion g rho0 alpha (<T w> - <T><w>) (not DW15 R)')
    put3('R_ref', R_ref, wl, ilon, ilat, True, 'W/m3', 'reference-density conversion g rho0 alpha (<T w> - Tref <w>)')
    put3('R_diff', R_diff, wl, ilon, ilat, True, 'W/m3', 'R_ref - R_eddy = g rho0 alpha (<T> - Tref) <w>')
    put3('mean_u', M['u'], we, ilon_e, ilat_e, True, 'm/s', 'time-mean zonal velocity')
    for nm, x in (('R_eddy', R_eddy), ('R_ref', R_ref), ('R_diff', R_diff)):
        put(nm + '_vint', ('lon',), prof(vint(x), a_n, ilon), 'W/m2', f'vertical integral of {nm}')
        put(nm + '_vint_lat', ('lat',), ca.bin_mean(vint(x), a_n, ilat, latb.n), 'W/m2',
            f'vertical integral of {nm} along latitude')

    # ---- grid-scale noise ------------------------------------------------------------------------
    if not mesh.flat_bottom():
        raise ca.AnalysisError('the noise metric is implemented for a flat bottom only (all columns full)')
    W = ca.neighbour_weights(mesh.edges, mesh.nod_area, mesh.n)
    a = mesh.nod_area
    G = ca.first_order_operator(W, mesh.lon, mesh.lat, P, r_earth)
    hkm = ca.neighbour_distance(W, mesh.lon, mesh.lat, P, r_earth) / 1e3
    h_prof = {'': ca.bin_mean(hkm, a, ilon, lb.n), '_lat': ca.bin_mean(hkm, a, ilat, latb.n)}
    noise_mid = np.full((len(NOISE_FIELDS), len(NOISE_STATS)), np.nan)

    def put_noise(tag, p, bins_tag, desc):
        dim = 'lon' if bins_tag == '' else 'lat'
        put(f'noise_{tag}{bins_tag}', ('nz', dim), p['noise'], '1',
            f'grid-scale noise of {desc}: residual RMS / field RMS in the fine part')
        put(f'noise_rel_{tag}{bins_tag}', ('nz', dim), p['noise_rel'], '1',
            f'grid-scale noise of {desc}: residual RMS / residual RMS in the fine part')
        put(f'noise_local_{tag}{bins_tag}', ('nz', dim), p['noise_local'], '1',
            f'grid-scale noise of {desc}: residual RMS / field RMS in the same bin')
        fb, cb, xb = bin_cls[bins_tag]
        e = ca.plateau_expectation(p['noise_local'], h_prof[bins_tag], fb, cb)
        put(f'noise_expect_{tag}{bins_tag}', ('nz', dim), e['expect'], '1',
            f'expected noise_local of {desc} from the fine and coarse plateaus, power law in h')
        put(f'noise_excess_{tag}{bins_tag}', ('nz', dim), e['excess'], '1',
            f'noise_local / noise_expect of {desc}: 1 = no transition effect')
        put(f'noise_geom_{tag}{bins_tag}', ('nz', dim), p['noise_geom'], '1',
            f'stencil-geometry part of the residual of {desc}: RMS of -d . grad f (d: neighbour-centroid offset) / '
            f'field RMS in the bin; 0 on a symmetric stencil')
        exg = ca.safe_ratio(p['noise_local'], np.sqrt(e['expect'] ** 2 + p['noise_geom'] ** 2))
        put(f'noise_excess_geom_{tag}{bins_tag}', ('nz', dim), exg, '1',
            f'noise_local / sqrt(noise_expect^2 + noise_geom^2) of {desc}: the excess above the plateaus and the '
            f'stencil geometry')
        if (dim == 'lat') == (paxis == 'lat'):
            def top(x, sel):
                return np.nanmax(x[sel]) if np.any(sel & np.isfinite(x)) else np.nan
            band_bins = np.ones(xb.size, bool)
            ex, eg = e['excess'][LM], exg[LM]
            st = dict(fine=e['n_fine'][LM], coarse=e['n_coarse'][LM], h_fine_km=e['h_fine'], h_coarse_km=e['h_coarse'],
                      exponent=e['exponent'][LM], expect_flat=float(e['flat']) if cb.any() else np.nan,
                      frames_max_excess=top(ex, xb), band_max_excess=top(ex, band_bins),
                      frames_max_excess_geom=top(eg, xb), band_max_excess_geom=top(eg, band_bins))
            noise_mid[NOISE_FIELDS.index(tag)] = [st[k] for k in NOISE_STATS]
        if bins_tag == '':
            put(f'rms_resid_{tag}', ('nz', 'lon'), p['rms_resid'], 'm/s', f'residual RMS of {desc}')
            put(f'rms_field_fine_{tag}', ('nz',), p['rms_field_fine'], 'm/s', f'RMS of {desc} in the fine part')
            put(f'rms_resid_fine_{tag}', ('nz',), p['rms_resid_fine'], 'm/s', f'residual RMS of {desc} in the fine part')

    for tag, f, desc in (('wmean', M['w'], 'time-mean w'), ('wstd', std_w, 'std(w)')):
        for btag, idx, nb in (('', ilon, lb.n), ('_lat', ilat, latb.n)):
            put_noise(tag, ca.noise_profiles(f, W, a, idx, nb, fine, G), btag, desc)

    snap_info = dict(n=0, first='', last='')
    w_snap_mid = None
    if snapshots:
        w0, w1 = (y0 - 1) * ca.YEAR, y1 * ca.YEAR
        allsnaps, snotes = ca.snapshot_index(segs, 'w')
        notes.extend(snotes)
        snaps = [s for s in allsnaps if w0 + ca.TOL_T < s[2] <= w1 + ca.TOL_T][::max(1, snap_stride)]
        if not snaps:
            notes.append('no w snapshot in the window')
        else:
            s_r2 = np.zeros((nl, mesh.n))
            s_f2 = np.zeros((nl, mesh.n))
            s_g2 = np.zeros((nl, mesh.n))
            for p, i, t in snaps:
                f = ca.read_record(p, 'w', i)
                if not np.all(np.isfinite(f)):
                    raise ca.AnalysisError(f'{p} record {i}: non-finite w')
                r = ca.residual(W, f)
                g = ca.apply_rows(G, f)
                s_r2 += r * r
                s_f2 += f * f
                s_g2 += g * g
            ns = len(snaps)
            for btag, idx, nb in (('', ilon, lb.n), ('_lat', ilat, latb.n)):
                put_noise('wsnap', ca.noise_from_squares(s_r2 / ns, s_f2 / ns, a, idx, nb, fine, s_g2 / ns), btag,
                          f'w in {ns} snapshots (RMS over time)')
            w_snap_mid = (ca.read_record(snaps[-1][0], 'w', snaps[-1][1])[LM], snaps[-1][2])
            snap_info = dict(n=ns, first=ca.cc.clock_tag(snaps[0][2]), last=ca.cc.clock_tag(snaps[-1][2]))
            stores.extend(sorted(set(os.path.realpath(s[0]) for s in snaps)))
        log(f'analyse_run: {snap_info["n"]} w snapshots ({time.time() - t_begin:.1f} s)')

    # ---- the mesh's own baseline (analytic smooth fields) ----------------------------------------
    put('noise_mid', ('noise_field', 'noise_stat'), noise_mid, 'mixed',
        f'noise_local at mid-depth ({dv[LM]:g} m) along {paxis}: medians over the fine / coarse bins, their h [km], '
        f'the exponent p of the power law (NaN when expect_flat = 1: |log(h_coarse/h_fine)| < {ca.FLAT_LOG_H:g}, the '
        f'expectation is then the mean of the two plateaus), the largest excess over the expectation in the frames '
        f'and in the band, and the same above the stencil geometry (_geom)')
    b = ca.mesh_baseline(mesh, lat_s, lat_n, width, rmeta, lb, latb, fine_margin, eddy_wavelength, r_earth,
                         fine_lon, fine_lat)
    for btag, dim in (('', 'lon'), ('_lat', 'lat')):
        t = 'lon' if btag == '' else 'lat'
        put(f'base_eddy_noise{btag}', (dim,), b[f'eddy_noise_{t}'], '1',
            'baseline: eddy-scale analytic field, residual RMS / field RMS in the fine part')
        put(f'base_eddy_noise_rel{btag}', (dim,), b[f'eddy_noise_rel_{t}'], '1',
            'baseline: eddy-scale analytic field, residual RMS / residual RMS in the fine part')
        put(f'base_affx_steps{btag}', (dim,), b[f'affx_steps_{t}'], 'grid steps',
            'baseline: affine field in x, residual / (|grad| h): neighbour-centroid offset along x')
        put(f'base_affy_steps{btag}', (dim,), b[f'affy_steps_{t}'], 'grid steps',
            'baseline: affine field in y, residual / (|grad| h): neighbour-centroid offset along y')
        put(f'h_km{btag}', (dim,), b[f'h_km_{t}'], 'km', 'mean distance to the edge neighbours')

    # ---- summary numbers ---------------------------------------------------------------------------
    qn = [('std_ssh', std_ssh, a, 'n'), ('std_T_surf', std_T[L], wl[L], 'n'), ('std_T_mid', std_T[S], wl[S], 'n'),
          ('std_w_mid', std_w[LM], wv[LM], 'n'), ('std_zeta_surf', std_zeta[L], wl[L], 'n'),
          ('eke_surf', eke[L], we, 'e'), ('eke_mid', eke[S], we, 'e'), ('mean_u_surf', M['u'][L], we, 'e'),
          ('R_ref_vint', vint(R_ref), a, 'n'), ('R_eddy_vint', vint(R_eddy), a, 'n')]
    regions = ['band', 'fine', 'coarse', 'frames']
    summ = np.full((len(qn), len(regions)), np.nan)
    for i, (_, x, w, kind) in enumerate(qn):
        masks = (band, fine, coarse, frames) if kind == 'n' else (band_e, fine_e, coarse_e, frames_e)
        for j, m in enumerate(masks):
            if m is not None and m.any():
                summ[i, j] = ca.region_mean(x, w, m)
    put('summary', ('quantity', 'region'), summ, 'mixed',
        'area means of quantities over the band (relaxation zones excluded), the fine part, the coarse part, '
        'the frames with their margins')

    coords = dict(lon=lb.centres, lon_bnds=lb.edges, lat=latb.centres, lat_bnds=latb.edges,
                  nz1=dl, nz=dv, quantity=[q[0] for q in qn], region=regions, noise_field=list(NOISE_FIELDS),
                  noise_stat=list(NOISE_STATS))
    segtxt = '\n'.join(f'{s["cfg"]["run.segment_start"]} nsteps {s["cfg"]["time.nsteps"]} '
                       f'git {s["cfg"].get("run.git", "?")} {s["config_file"]}' for s in segs)
    gits = sorted(set(s['cfg'].get('run.git', 'unknown') for s in segs))
    attrs = dict(
        title=f'channel toy-setup diagnostics of {os.path.basename(run_dir)}',
        run_dir=run_dir, run_git=', '.join(gits), segments=segtxt,
        window_years=f'{y0}-{y1}', window_start=f'{y0:04d}.001.00000', window_end=ca.cc.clock_tag(y1 * ca.YEAR),
        window_days_covered=float(window['covered']),
        window_records='\n'.join(f'{ca.cc.clock_tag(a0)} .. {ca.cc.clock_tag(a1)} weight {d:g} d'
                                 for a0, a1, d in zip(window['t0'], window['t1'], window['days'])),
        window_partial_allowed=int(bool(allow_partial)),
        snapshots_w=f'{snap_info["n"]} snapshots {snap_info["first"]} .. {snap_info["last"]} (stride {snap_stride})',
        snapshots_n=int(snap_info['n']), snapshots_stride=int(snap_stride) if snapshots else 0,
        input_stores='\n'.join(stores), mesh_source=mesh.source, mesh_path=cfg['mesh.path'],
        mesh_name=meta.get('name', ''), mesh_kind=meta['kind'], mesh_meta=meta.get('text', ''),
        regions_from=os.path.realpath(regions_from) if regions_from else 'the run\'s own mesh',
        regions_def=ca.regions_def(rmeta, fine_margin, fine_lon, fine_lat),
        strips_lon=_fmt_strips(rmeta['strips_lon']), strips_lat=_fmt_strips(rmeta['strips_lat']),
        fine_region=(f'{ca.regions_def(rmeta, fine_margin, fine_lon, fine_lat)}; inside the band; '
                     f'{int(fine.sum())} nodes'),
        coarse_region=(f'{int(coarse.sum())} nodes' if coarse is not None else 'none (no frames)'),
        frames_region=(f'{int(frames.sum())} nodes' if frames is not None else 'none (no frames)'),
        noise_profile_axis=paxis, run_git_mixed_allowed=int(bool(allow_mixed_git)),
        cyclic_deg=P, lat_s=lat_s, lat_n=lat_n, relax_width_deg=width,
        band='lat_s + relax_width <= lat <= lat_n - relax_width (relaxation zones excluded)',
        bin_width_deg=bin_width, g=ca.G, rho0=rho0, eos_alpha=alpha, eos_tref=tref, eos_mode=eos_mode,
        eddy_k=int(b['eddy_k']), eddy_lambda_lat_deg=float(b['eddy_lam_deg']),
        base_eddy_rms_resid_fine=b['eddy_rms_resid_fine'], base_affx_steps_fine=b['affx_steps_fine'],
        base_affy_steps_fine=b['affy_steps_fine'], base_affx_steps_max=b['affx_steps_max'],
        base_affy_steps_max=b['affy_steps_max'], h_km_fine=b['h_km_fine'], h_km_coarse=b['h_km_coarse'],
        level_surf_layer=f'{L} ({dl[L]:g} m)', level_mid_layer=f'{S} ({dl[S]:g} m)',
        level_surf_level=f'{LS} ({dv[LS]:g} m)', level_mid_level=f'{LM} ({dv[LM]:g} m)',
        negative_variances='\n'.join(f'{k}: {n} values, worst -Var/<x^2> = {w:.2e}' for k, (n, w) in negs.items()),
        notes='\n'.join(notes) or 'none',
        run_config=open(segs[0]['config_file']).read(),
        analysis_code=ca.code_version(), created=ca.now_utc(), command=' '.join(sys.argv),
    )
    maps = dict(mesh=mesh, lon_w=lon_w, std_ssh=std_ssh, eke_surf=eke[L], wmean_mid=M['w'][LM], wstd_mid=std_w[LM],
                w_snap_mid=w_snap_mid, depth_mid=float(dv[LM]), meta=rmeta, lat_s=lat_s, lat_n=lat_n, width=width)
    log(f'analyse_run: done ({time.time() - t_begin:.1f} s)')
    return V, attrs, coords, maps


def write_netcdf(path, V, attrs, coords):
    xr = need_xarray()
    ds = xr.Dataset()
    ds = ds.assign_coords(lon=('lon', coords['lon'], dict(units='degrees_east',
                                                          long_name='bin centre, wrapped into [0, L)')),
                          lat=('lat', coords['lat'], dict(units='degrees_north', long_name='latitude bin centre')),
                          nz1=('nz1', coords['nz1'], dict(units='m', long_name='depth of layer middles', positive='down')),
                          nz=('nz', coords['nz'], dict(units='m', long_name='depth of levels', positive='down')),
                          quantity=('quantity', np.array(coords['quantity'], dtype=object)),
                          region=('region', np.array(coords['region'], dtype=object)),
                          noise_field=('noise_field', np.array(coords['noise_field'], dtype=object)),
                          noise_stat=('noise_stat', np.array(coords['noise_stat'], dtype=object)))
    ds['lon_bnds'] = (('lon', 'two'), np.stack([coords['lon_bnds'][:-1], coords['lon_bnds'][1:]], axis=1))
    ds['lat_bnds'] = (('lat', 'two'), np.stack([coords['lat_bnds'][:-1], coords['lat_bnds'][1:]], axis=1))
    for k, (dims, arr, at) in V.items():
        ds[k] = (dims, np.asarray(arr, dtype=np.float64), at)
    ds.attrs.update({k: (v if isinstance(v, (int, float, np.integer, np.floating)) else str(v)) for k, v in attrs.items()})
    tmp = path + '.tmp'
    ds.to_netcdf(tmp, engine='netcdf4', format='NETCDF4')
    os.replace(tmp, path)


def triangulation(mesh, lon_w):
    """matplotlib triangles of the mesh (quads split), seam triangles closed by copies of their west
    vertices shifted by +L. Returns (x, y, triangles, node index of every point, element of every
    triangle)."""
    el = mesh.elem
    quad = el[:, 3] >= 0
    t1 = el[:, :3]
    t2 = el[quad][:, [0, 2, 3]]
    tri = np.concatenate([t1, t2])
    tri_el = np.concatenate([np.arange(mesh.ne), np.where(quad)[0]])
    P = mesh.period
    lw = lon_w[tri]
    seam = (lw.max(axis=1) - lw.min(axis=1)) > P / 2
    x, y, orig = list(lon_w), list(mesh.lat), list(range(mesh.n))
    ts = tri[seam].copy()
    m = lon_w[ts] < P / 2
    new = mesh.n + np.arange(int(m.sum()))
    xs = lon_w[ts[m]] + P
    x = np.concatenate([np.asarray(x), xs])
    y = np.concatenate([np.asarray(y), mesh.lat[ts[m]]])
    orig = np.concatenate([np.asarray(orig), ts[m]])
    ts[m] = new
    tri[seam] = ts
    return x, y, tri, orig, tri_el


def plot_maps(path, maps, title):
    import plotstyle as ps
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    ps.setup()
    mesh, lon_w = maps['mesh'], maps['lon_w']
    x, y, tri, orig, tri_el = triangulation(mesh, lon_w)
    T = mtri.Triangulation(x, y, tri)
    panels = [('std(SSH) [m]', maps['std_ssh'], 'node', 'seq'),
              ('EKE at the surface [m2/s2]', maps['eke_surf'], 'elem', 'seq'),
              (f'time-mean w at {maps["depth_mid"]:g} m [m/s]', maps['wmean_mid'], 'node', 'div'),
              (f'std(w) at {maps["depth_mid"]:g} m [m/s]', maps['wstd_mid'], 'node', 'seq')]
    if maps['w_snap_mid'] is not None:
        panels.append((f'w at {maps["depth_mid"]:g} m, snapshot {ca.cc.clock_tag(maps["w_snap_mid"][1])} [m/s]',
                       maps['w_snap_mid'][0], 'node', 'div'))
    P = mesh.period
    aspect = 1.0 / np.cos(np.radians(0.5 * (maps['lat_s'] + maps['lat_n'])))
    fw = 11.0
    ph = fw * (maps['lat_n'] - maps['lat_s']) * aspect / P * 0.85 + 0.6
    fig, axs = plt.subplots(len(panels), 1, figsize=(fw, ph * len(panels)), squeeze=False)
    for ax, (lab, v, kind, cm) in zip(axs[:, 0], panels):
        v = np.asarray(v, dtype=np.float64)
        if cm == 'div':
            lim = np.nanpercentile(np.abs(v), 99.5) or 1.0
            kw = dict(cmap=ps.DIVERGING, vmin=-lim, vmax=lim)
        else:
            kw = dict(cmap=ps.SEQUENTIAL, vmin=0.0, vmax=np.nanpercentile(v, 99.5) or 1.0)
        ax.grid(False)
        if kind == 'node':
            im = ax.tripcolor(T, v[orig], shading='gouraud', rasterized=True, **kw)
        else:
            im = ax.tripcolor(T, facecolors=v[tri_el], rasterized=True, **kw)
        for a, b in maps['meta']['strips_lon']:
            for xx in (a, b):
                ax.axvline(xx, color=ps.TEXT2, lw=0.7, ls='--')
        for a, b in maps['meta']['strips_lat']:
            for yy in (a, b):
                ax.axhline(yy, color=ps.TEXT2, lw=0.7, ls='--')
        for yy in (maps['lat_s'] + maps['width'], maps['lat_n'] - maps['width']):
            ax.axhline(yy, color=ps.TEXT2, lw=0.7, ls=':')
        ax.set_xlim(0, P)
        ax.set_ylim(maps['lat_s'], maps['lat_n'])
        ax.set_aspect(aspect)
        ax.grid(False)
        ax.set_title(lab, loc='left')
        ps.colorbar(fig, im, ax, fraction=0.025, pad=0.01)
    axs[-1, 0].set_xlabel('longitude [deg E]  (dashed: transition strips; dotted: relaxation zones)')
    fig.suptitle(title, x=0.01, y=0.998, ha='left', va='top', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_figheight()))
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run_dir')
    ap.add_argument('--years', default='2-5',
                    help='window in absolute model years as the model clock counts them (the cold start begins '
                         'year 1), N or N-M (default 2-5)')
    ap.add_argument('--allow-partial-window', action='store_true',
                    help='accept a window that the records do not cover completely (the covered days are recorded)')
    ap.add_argument('--outdir', default='.', help='output folder (default: the working directory)')
    ap.add_argument('--name', help='output name (default: the run folder name)')
    ap.add_argument('--bin-width', type=float, default=0.25, help='bin width [deg] (default 0.25)')
    ap.add_argument('--fine-margin', type=float, default=1.0,
                    help='the fine part keeps this distance [deg] from the transition frames (default 1)')
    ap.add_argument('--fine-lon', type=float, nargs=2, metavar=('A', 'B'),
                    help='fine part in longitude (overrides meta.txt)')
    ap.add_argument('--fine-lat', type=float, nargs=2, metavar=('A', 'B'),
                    help='fine part in latitude (overrides meta.txt)')
    ap.add_argument('--regions-from', metavar='MESH_DIR',
                    help='take the fine / coarse parts and frames from this mesh\'s meta.txt (e.g. measure a uniform '
                         'run over the strips of a transition mesh, so a comparison uses the same latitudes)')
    ap.add_argument('--allow-mixed-git', action='store_true',
                    help='accept resumed launches built from another commit (run.git differs between launches)')
    ap.add_argument('--eddy-wavelength', type=float, default=4.0, help='zonal wavelength [deg] of the analytic eddy field')
    ap.add_argument('--no-snapshots', action='store_true', help='skip the w snapshots')
    ap.add_argument('--snap-stride', type=int, default=1, help='use every n-th snapshot (default 1)')
    ap.add_argument('--no-maps', action='store_true', help='skip the map figure')
    a = ap.parse_args(argv)
    need_xarray()
    try:
        ca.parse_years(a.years)
    except ValueError as e:
        ap.error(str(e))
    if not os.path.isdir(a.run_dir):
        ap.error(f'{a.run_dir}: not a folder')
    name = a.name or os.path.basename(os.path.realpath(a.run_dir))
    y0, y1 = ca.parse_years(a.years)
    os.makedirs(a.outdir, exist_ok=True)
    base = os.path.join(a.outdir, f'{name}_y{y0}-{y1}')
    try:
        V, attrs, coords, maps = analyse(a.run_dir, a.years, a.allow_partial_window, a.bin_width, a.fine_margin,
                                         not a.no_snapshots, a.snap_stride,
                                         tuple(a.fine_lon) if a.fine_lon else None,
                                         tuple(a.fine_lat) if a.fine_lat else None, a.eddy_wavelength,
                                         regions_from=a.regions_from, allow_mixed_git=a.allow_mixed_git)
    except ca.AnalysisError as e:
        print(f'analyse_run: REFUSED {a.run_dir}: {e}')
        return 1
    write_netcdf(base + '.nc', V, attrs, coords)
    print(f'analyse_run: wrote {base}.nc')
    if not a.no_maps:
        plot_maps(base + '_maps.png', maps, f'{name}: years {a.years}, {attrs["mesh_name"]}, git {attrs["run_git"]}')
        print(f'analyse_run: wrote {base}_maps.png')
    print('analyse_run: notes: ' + attrs['notes'].replace('\n', '; '))
    return 0


if __name__ == '__main__':
    sys.exit(main())
