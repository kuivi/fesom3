"""Synthetic channel runs for the analysis tests: a tiny periodic lon/lat quad mesh, a
fesom.mesh.diag.zarr, run_config files and uncompressed Zarr v2 stores in the layout fesom_channel
writes (one store per field and year, time counted from the store's own year), with moments whose
window means, variances and covariances are known in closed form.

The rows are unequally spaced (nodal areas differ by row) and every field depends on latitude inside
the band, so an area weight that is wrong changes the profiles. Node longitudes carry a +-1e-14 jitter
around the 0.25-deg bin edges, as the model's stores do (a column must not change bins by roundoff)."""
import json
import os

import numpy as np

import chan_analysis as ca

L = 4.0                         # period [deg]
NX = 16                         # columns: dlon 0.25 = the bin width, one node column per bin (on its west edge)
LAT0, DLAT = 30.0, 0.25         # (uniform rows for grid_mesh callers that ask for them)
LATS = np.array([30.0, 30.25, 30.5, 30.6, 30.9, 31.4, 31.6, 32.1, 32.5, 32.75, 33.0])   # unequal rows
NY = LATS.size
LAT_S, LAT_N = float(LATS[0]), float(LATS[-1])
RELAX = 0.5                     # relaxation width [deg]: band 30.5 .. 32.5 (7 rows)
LAT_C = 31.5                    # the latitude about which fields vary
JITTER = 1e-14                  # [deg] roundoff of the stored longitudes
ZBAR = np.array([0.0, -10.0, -30.0, -60.0])
NL = ZBAR.size
G, RHO0, ALPHA, TREF = 9.81, 1030.0, 2.5e-4, 20.0
DT = 86400.0
SNAP_DAYS = 73


def grid_mesh(nx=NX, ny=NY, dlon=L / NX, lat0=LAT0, dlat=DLAT, lats=None, jitter=0.0):
    """nodes row by row from the south, quads SW NW NE SE, periodic in lon; rows at `lats` when
    given (else lat0 + j dlat); longitudes shifted by +-jitter in a checkerboard"""
    if lats is not None:
        ny = len(lats)
    else:
        lats = lat0 + np.arange(ny) * dlat
    i, j = np.meshgrid(np.arange(nx), np.arange(ny))
    lon = (i * dlon + jitter * (-1.0) ** (i + j)).ravel()
    lat = np.repeat(np.asarray(lats, dtype=np.float64), nx)
    el = []
    for j in range(ny - 1):
        for i in range(nx):
            ip = (i + 1) % nx
            el.append([j * nx + i, (j + 1) * nx + i, (j + 1) * nx + ip, j * nx + ip])
    el = np.array(el)
    ed = set()
    for e in el:
        for k in range(4):
            a, b = e[k], e[(k + 1) % 4]
            ed.add((min(a, b), max(a, b)))
    return lon, lat, el, np.array(sorted(ed))


def mesh_object(period=L, **kw):
    """the test mesh (default: the unequal rows LATS with the longitude jitter)"""
    if not kw:
        kw = dict(lats=LATS, jitter=JITTER)
    lon, lat, el, ed = grid_mesh(**kw)
    cx, cy, area, wk = ca._elem_geometry(lon, lat, el, period, ca.R_EARTH)
    na = np.zeros(lon.size)
    for k in range(4):
        np.add.at(na, el[:, k], area * wk[:, k])
    lev = np.arange(NL)[:, None]
    return ca.Mesh(lon=lon, lat=lat, elem=el, elem_lon=cx, elem_lat=cy, elem_area=area,
                   nod_area_lev=np.where(lev < NL - 1, na[None, :], 0.0), edges=ed,
                   nlev_nod=np.full(lon.size, NL), nlev_elem=np.full(el.shape[0], NL), zbar=ZBAR.copy(),
                   period=float(period), source='synthetic')


def write_array(store, name, data, dims, attrs=None, fill=None, time_chunks=False):
    p = os.path.join(store, name)
    os.makedirs(p)
    a = np.ascontiguousarray(data)
    chunks = list(a.shape)
    if time_chunks and a.ndim > 1:
        chunks[0] = 1
    meta = dict(zarr_format=2, shape=list(a.shape), chunks=chunks, dtype=a.dtype.str, compressor=None,
                fill_value=fill, order='C', filters=None, dimension_separator='.')
    with open(os.path.join(p, '.zarray'), 'w') as f:
        json.dump(meta, f)
    at = {'_ARRAY_DIMENSIONS': dims}
    at.update(attrs or {})
    with open(os.path.join(p, '.zattrs'), 'w') as f:
        json.dump(at, f)
    if time_chunks and a.ndim > 1:
        for i in range(a.shape[0]):
            a[i].tofile(os.path.join(p, '.'.join([str(i)] + ['0'] * (a.ndim - 1))))
    else:
        a.tofile(os.path.join(p, '.'.join(['0'] * max(1, a.ndim))))


def write_mesh_files(mesh_dir, m, period=None, wall_shift=0.0, meta=None):
    """nod2d.out (wall rows flagged 1, shifted by wall_shift deg) and ini_1/namelist.config with the
    cyclic length (default the run's period) in mesh_dir: what a regions mesh must provide"""
    os.makedirs(os.path.join(mesh_dir, 'ini_1'), exist_ok=True)
    wall = np.isclose(m.lat, LAT_S) | np.isclose(m.lat, LAT_N)
    lat = np.where(wall, m.lat + wall_shift, m.lat)
    with open(os.path.join(mesh_dir, 'nod2d.out'), 'w') as f:
        f.write(f'{m.n}\n')
        for i in range(m.n):
            f.write(f'{i + 1} {m.lon[i]:.15f} {lat[i]:.15f} {int(wall[i])}\n')
    with open(os.path.join(mesh_dir, 'ini_1', 'namelist.config'), 'w') as f:
        f.write(f'&geometry\ncyclic_length = {L if period is None else period}\n/\n')
    if meta is not None:
        with open(os.path.join(mesh_dir, 'meta.txt'), 'w') as f:
            f.write(meta)


def write_diag(run, m):
    st = os.path.join(run, 'fesom.mesh.diag.zarr')
    os.makedirs(st)
    write_array(st, 'lon', m.lon, ['nod2'])
    write_array(st, 'lat', m.lat, ['nod2'])
    write_array(st, 'face_nodes', (m.elem.T + 1).astype(np.int32), ['n4', 'elem'], dict(start_index=1), fill=-1)
    write_array(st, 'edge_nodes', (m.edges.T + 1).astype(np.int32), ['n2', 'edg_n'], dict(start_index=1))
    write_array(st, 'elem_area', m.elem_area, ['elem'])
    write_array(st, 'nod_area', m.nod_area_lev, ['nz', 'nod2'])
    write_array(st, 'nlevels_nod2D', m.nlev_nod.astype(np.int32), ['nod2'])
    write_array(st, 'nlevels', m.nlev_elem.astype(np.int32), ['elem'])
    write_array(st, 'nz', -ZBAR, ['nz'])
    write_array(st, 'nz1', -m.zmid, ['nz1'])


# ---------------------------------------------------------------------------------------------
# known moments: per year y (1-based) and point, mean a_y and within-year spread s_y
# ---------------------------------------------------------------------------------------------
def zone(lat):
    """1 inside the relaxation zones (a field there must never reach a profile)"""
    return ((lat - LAT_S < RELAX - 1e-9) | (LAT_N - lat < RELAX - 1e-9)).astype(float)


def moments(m, y):
    """{name: array} of the yearly means of year y; 3-D (nlev, nh)"""
    lw = 2 * np.pi * m.lon / L
    le = 2 * np.pi * m.elem_lon / L
    pn, pe = m.lat - LAT_C, m.elem_lat - LAT_C                        # latitude dependence in the band
    zn, ze = zone(m.lat), zone(m.elem_lat)
    k1 = np.arange(NL - 1)[:, None] + 1.0
    kv = np.arange(NL)[:, None] + 1.0
    out = {}
    a = 20.0 + 0.1 * y * np.cos(lw) + 0.5 * k1 + 0.8 * pn + 100.0 * zn            # <T>_y
    s = 0.2 + 0.05 * y + 0.1 * np.sin(lw) * k1 / 3 + 0.04 * (pn + 1.5)          # within-year std of T
    out['temp'] = a
    out['temp2'] = a ** 2 + s ** 2
    b = 1e-5 * (y - 3) * np.sin(lw) * k1 + 2e-6 * pn + 1e-3 * zn               # <w_mid>_y
    c = 1e-6 * (1 + 0.1 * y) * (1 + np.cos(lw)) * k1 * (1 + 0.3 * pn)          # within-year cov(T, w_mid)
    out['wmid'] = b
    out['twmid'] = a * b + c
    bw = 2e-5 * y * np.cos(lw) * kv + 5e-6 * pn * kv + 1e-3 * zn               # <w>_y on levels
    sw = 1e-4 * (1 + 0.2 * y) * (1 + 0.5 * np.sin(lw)) * kv * (1 + 0.2 * pn)
    out['w'] = bw
    out['w2'] = bw ** 2 + sw ** 2
    z = 1e-5 * y * np.sin(lw) * k1 + 3e-6 * pn
    sz = 2e-5 * (1 + 0.1 * y) * (2 + np.cos(lw)) * k1 * (1 + 0.1 * pn)
    out['zeta'] = z
    out['zeta2'] = z ** 2 + sz ** 2
    out['ssh'] = 0.1 * y * np.cos(lw) + 0.05 * pn + 5.0 * zn
    out['ssh2'] = out['ssh'] ** 2 + (0.05 * (1 + 0.1 * y) * (2 + np.sin(lw)) * (1 + 0.2 * pn)) ** 2
    u = 0.1 * y * np.cos(le) * k1 + 0.2 * pe * k1 + 10.0 * ze
    su = 0.05 * (1 + 0.1 * y) * (2 + np.sin(le)) * k1 * (1 + 0.2 * pe)
    v = -0.05 * y * np.sin(le) * k1 + 0.03 * pe
    sv = 0.03 * (1 + 0.2 * y) * (2 + np.cos(le)) * k1 * (1 + 0.1 * pe)
    out['u'], out['u2'] = u, u ** 2 + su ** 2
    out['v'], out['v2'] = v, v ** 2 + sv ** 2
    return out


def expected(m, years):
    """the window results in closed form: std_T, std_w, std_zeta, std_ssh, eke, R_eddy, R_ref, R_diff
    per point (equal weights: whole years)"""
    ms = [moments(m, y) for y in years]
    mean = {k: np.mean([x[k] for x in ms], axis=0) for k in ms[0]}
    var = lambda a, b: mean[b] - mean[a] ** 2                      # noqa: E731
    c = G * RHO0 * ALPHA
    return dict(std_T=np.sqrt(var('temp', 'temp2')), std_w=np.sqrt(var('w', 'w2')),
                std_zeta=np.sqrt(var('zeta', 'zeta2')), std_ssh=np.sqrt(var('ssh', 'ssh2')),
                eke=0.5 * (var('u', 'u2') + var('v', 'v2')),
                R_eddy=c * (mean['twmid'] - mean['temp'] * mean['wmid']),
                R_ref=c * (mean['twmid'] - TREF * mean['wmid']),
                R_diff=c * (mean['temp'] - TREF) * mean['wmid'], wmean=mean['w'], u=mean['u'])


def snap_field(m, y, day):
    """the w snapshot of model year y, day of year `day` (nlev, n), as stored (float32): an eddy-scale
    part that moves and a checkerboard part (grid-scale), both varying with latitude"""
    i = np.round(m.lon / (L / NX)).astype(int)
    j = np.searchsorted(LATS, m.lat - 1e-9)                          # the row (LATS meshes)
    kv = np.arange(NL)[:, None] + 1.0
    f = (1e-4 * np.cos(2 * np.pi * 3 * m.lon / L + 0.7 * day + y) * (1 + 0.3 * (m.lat - LAT_C)) * kv
         + 3e-5 * (-1.0) ** (i + j) * np.sin(0.3 * day + y) * kv)
    return f.astype(np.float32)


DIMS = {'ssh': ['time', 'nod2'], 'ssh2': ['time', 'nod2'], 'w': ['time', 'nz', 'nod2'], 'w2': ['time', 'nz', 'nod2'],
        'u': ['time', 'nz1', 'elem'], 'v': ['time', 'nz1', 'elem'], 'u2': ['time', 'nz1', 'elem'],
        'v2': ['time', 'nz1', 'elem']}


def _store(out_dir, name, year, times, data, m, prec=8):
    st = os.path.join(out_dir, f'{name}.fesom.{year:04d}.zarr')
    os.makedirs(st)
    dims = DIMS.get(name, ['time', 'nz1', 'nod2'])
    el = dims[-1] == 'elem'
    write_array(st, 'lon', m.elem_lon if el else m.lon, [dims[-1]])
    write_array(st, 'lat', m.elem_lat if el else m.lat, [dims[-1]])
    write_array(st, 'time', np.asarray(times, dtype=np.float64), ['time'],
                dict(units=f'seconds since {year:04d}-01-01 00:00:00', calendar='noleap'))
    write_array(st, name, np.asarray(data, dtype=np.float64 if prec == 8 else np.float32), dims,
                fill=9.969209968386869e36, time_chunks=True)


def config_text(run, start, nsteps, resumed, tag, mesh_dir, m, extra=None):
    tagged = f'_r{tag}' if tag else ''
    lst_m = '; '.join(f'{n} 1 y mean 8' for n in ca.ALL_MOMENTS)
    lst_s = f'w {SNAP_DAYS} d snap 4'
    d = {
        'run.driver': 'fesom_channel', 'run.git': 'synthetic-0001', 'run.npes': '1', 'run.dir': run,
        'run.resumed': 'true' if resumed else 'false', 'run.segment_start': start,
        'out.means': os.path.join(run, 'out_means' + tagged), 'out.snap': os.path.join(run, 'out_snap' + tagged),
        'out.list_means': lst_m, 'out.list_snap': lst_s,
        'mesh.path': mesh_dir, 'mesh.nod2D': str(m.n), 'mesh.elem2D': str(m.ne),
        'grid.cyclic_deg': repr(L), 'grid.lat_s': repr(LAT_S), 'grid.lat_n': repr(LAT_N), 'grid.nl': str(NL),
        'time.dt': repr(DT), 'time.step_per_day': '1', 'time.calendar': 'noleap',
        'time.start_clock': '0 1 1', 'time.run_length': '5 y', 'time.nsteps': str(nsteps),
        'phys.momadv_opt': '1', 'phys.C_d': '0.001',
        'eos.mode': 'linear', 'eos.alpha': repr(ALPHA), 'eos.beta': '0', 'eos.tref': repr(TREF),
        'eos.density_0': repr(RHO0), 'ic.r_earth': repr(ca.R_EARTH), 'relax.on': 'true',
        'relax.width_deg': repr(RELAX), 'relax.days': '3',
    }
    d.update(extra or {})
    return ''.join(f'{k} = {v}\n' for k, v in d.items())


def snap_days():
    return list(range(SNAP_DAYS, 366, SNAP_DAYS))


def make_run(root, launches=((1, 2), (3, 5)), died=False, extra_second=None, snap=True, stores=True, extra_all=None,
             meta='name: synth\nmesh: uniform periodic quad channel, all quads\n'):
    """A run folder under root with one launch per (first year, last year); died=True: the first
    launch was planned one year longer and wrote snapshots into that year before it died (no mean).
    extra_all: run_config entries of every launch; extra_second: of the resumed launches."""
    m = mesh_object()
    run = os.path.join(root, 'run')
    mesh_dir = os.path.join(root, 'mesh')
    os.makedirs(run)
    os.makedirs(mesh_dir)
    with open(os.path.join(mesh_dir, 'meta.txt'), 'w') as f:
        f.write(meta)
    write_diag(run, m)
    for k, (y0, y1) in enumerate(launches):
        tag = None if k == 0 else f'{y0:04d}.001.00000'
        nyears = y1 - y0 + 1 + (1 if (died and k == 0) else 0)
        extra = dict(extra_all or {})
        extra.update((extra_second or {}) if k > 0 else {})
        txt = config_text(run, f'{y0:04d}.001.00000', int(nyears * 365), k > 0, tag, mesh_dir, m, extra)
        with open(os.path.join(run, 'run_config.txt' if k == 0 else f'run_config_r{tag}.txt'), 'w') as f:
            f.write(txt)
        sfx = '' if k == 0 else f'_r{tag}'
        om, osn = os.path.join(run, 'out_means' + sfx), os.path.join(run, 'out_snap' + sfx)
        os.makedirs(om)
        os.makedirs(osn)
        if not stores:
            continue
        for y in range(y0, y1 + 1):
            mo = moments(m, y)
            for name in ca.ALL_MOMENTS:
                _store(om, name, y, [365 * DT], mo[name][None], m)
        if snap:
            last = y1 + (1 if (died and k == 0) else 0)
            for y in range(y0, last + 1):
                days = snap_days()
                if died and k == 0 and y == last:
                    days = days[:2]                                   # died in its last year
                data = np.stack([snap_field(m, y, d) for d in days])
                _store(osn, 'w', y, [d * DT for d in days], data, m, prec=4)
    return run, m
