"""Shared helpers for the channel-driver verification scripts (tools/channel/verify/v*.py).

- read_config(run_dir): <run>/run_config.txt as a dict (key = value lines). The path-valued keys
  (run.dir, run.restart, run.restart_in, out.means, out.snap, out.namelist_*, mesh.path) come back
  absolute: a relative value is relative to the directory the launch ran in (run.cwd; for runs
  written before run.cwd existed: the run folder without a relative run.dir), NOT to the directory
  the script runs in.
- read_diag(log): the driver's diagnostics lines ("fesom_channel: step N clock YYYY.DDD.SSSSS day X
  key=value ...") as a dict of numpy arrays (step, day = days since the launch, max|uv|, max|eta|, max|w|, Tmin, Tmax, cflz, halo_dT, heat,
  relax_src, resid, resid/heat). Several launches appended to one log come back in order.
- read_field(out_dir, name): one output field over every per-period store <name>.fesom.<YYYY>.zarr
  of an output folder, concatenated in time: (data, time, lon, lat). time is ABSOLUTE model time,
  seconds since 0001-01-01 00:00:00 (noleap), decoded from each store's own "seconds since
  <its year>-01-01" units; the times must increase strictly across the stores (else ValueError).
  3-D below-bottom cells (fill value 9.96921e36) become NaN.
- clock_tag(t): an absolute time as the driver's clock tag YYYY.DDD.SSSSS (end-of-step convention:
  the end of day d is d.86400, not d+1.00000).
- output_entries(cfg, kind): the fields of the 'means' or 'snap' object: {id: (freq, unit, op, prec)}.
- expected_times(cfg, freq, unit): the absolute times of the output events of one launch (a replay
  of the driver's clock from run_config: run.segment_start, time.dt, time.nsteps).
- field_problems(cfg, out_dir, kind, name, data, time): what is wrong with one field read by
  read_field: record count and times against expected_times, non-finite values at wet points, values
  at dry points (the dry mask comes from the mesh files nlvls.out / elem2d.out, not from the data).
- segment_config(run, out_dir): the run_config of the launch that wrote an output folder.
- last_launch_config(run): the run_config of the newest launch (run_config_r<tag>.txt with the latest
  tag, else run_config.txt). A resumed launch counts its steps from 0 again, so the last step of
  run.log is compared with this launch's time.nsteps, not with the cold start's.
- segment_start_abs(cfg): absolute time of a launch start.
- config_diff(ca, cb, allowed): run_config keys that differ (own folder paths normalised; run.cwd and
  grid.cyclic_source, which describe the launch rather than the model, are never compared).
- distinct_runs(paths, label) / distinct_dirs(paths, label, what): stop (exit 2) unless the run folders,
  or the data folders the scripts actually read, resolve to different directories.
- finish(ok, label): print '<label> PASS|FAIL' and exit 0 / 1.
"""
import glob
import os
import re
import sys

import numpy as np

from zarr_np import read_array, read_attrs

FILL = 9.0e36
DAY = 86400.0
YEAR = 365 * DAY
_MDAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
_HEAD = re.compile(r'fesom_channel: step (\d+)(?: clock (\S+))? day\s+(\S+)')
_KV = re.compile(r'([A-Za-z_|/]+)=\s*([-+0-9.EeNnAaIiFf]+)')
_UNITS = re.compile(r'seconds since (\d+)-(\d+)-(\d+)(?:[ T](\d+):(\d+):(\d+))?')
_BUILTIN = {'means': ('ssh ssh2 temp temp2 w w2 wmid zeta zeta2 twmid u v u2 v2', 1, 'y', 'mean', 8),
            'snap': ('ssh temp u v w zeta', 5, 'd', 'snap', 4)}


PATH_KEYS = ('run.dir', 'run.restart', 'run.restart_in', 'out.means', 'out.snap', 'out.namelist_means',
             'out.namelist_snap', 'mesh.path')
_NOT_PATH = ('', 'off', 'built-in')
NOT_COMPARED = {'run.cwd', 'grid.cyclic_source'}


def _launch_dir(run_folder, cfg, name):
    """the directory the launch ran in (relative paths of its run_config are relative to it)"""
    if cfg.get('run.cwd', 'unknown') != 'unknown':
        return cfg['run.cwd']
    rf = os.path.abspath(run_folder)
    rd = cfg.get('run.dir', '.')
    if os.path.isabs(rd):
        return rf          # template and verification launches: run in their run folder
    parts = [p for p in os.path.normpath(rd).split(os.sep) if p not in ('', '.')]
    base = rf
    for p in reversed(parts):
        if p == '..' or os.path.basename(base) != p:
            print(f'{os.path.join(run_folder, name)}: run.dir = {rd} is relative and the launch directory is not '
                  f'recorded (no run.cwd): cannot resolve the relative paths of this run_config')
            sys.exit(2)
        base = os.path.dirname(base)
    return base


def read_config(run_dir, name='run_config.txt'):
    cfg = {}
    with open(os.path.join(run_dir, name)) as f:
        for line in f:
            if '=' in line:
                k, v = line.split('=', 1)
                cfg[k.strip()] = v.strip()
    base = None
    for k in PATH_KEYS:
        v = cfg.get(k)
        if v is None or v in _NOT_PATH or os.path.isabs(v):
            continue
        base = base or _launch_dir(run_dir, cfg, name)
        cfg[k] = os.path.normpath(os.path.join(base, v))
    return cfg


def read_diag(log):
    rows = []
    with open(log) as f:
        for line in f:
            if not line.startswith('fesom_channel: step '):
                continue
            m = _HEAD.match(line)
            row = {'step': int(m.group(1)), 'clock': m.group(2), 'day': float(m.group(3))}
            for k, v in _KV.findall(line):
                row[k] = float(v)
            rows.append(row)
    if not rows:
        raise ValueError(f'{log}: no diagnostics lines')
    keys = rows[0].keys()
    out = {k: np.array([r.get(k, np.nan) for r in rows]) for k in keys if k != 'clock'}
    out['clock'] = [r['clock'] for r in rows]
    return out


def field_stores(out_dir, name):
    st = sorted(glob.glob(os.path.join(out_dir, f'{name}.fesom.*.zarr')))
    if not st:
        raise FileNotFoundError(f'no {name}.fesom.*.zarr in {out_dir}')
    return st


def decode_times(store):
    """the store's raw time values as absolute model time (s since 0001-01-01, noleap)"""
    at = read_attrs(store, 'time')
    m = _UNITS.fullmatch(at.get('units', '').strip())
    if m is None or at.get('calendar') != 'noleap':
        raise ValueError(f'{store}/time: units "{at.get("units")}", calendar "{at.get("calendar")}" '
                         f'(expected "seconds since YYYY-MM-DD[ hh:mm:ss]", noleap)')
    y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
    hms = [int(g) if g else 0 for g in m.group(4, 5, 6)]
    origin = (y - 1) * YEAR + (sum(_MDAYS[:mo - 1]) + d - 1) * DAY + hms[0] * 3600 + hms[1] * 60 + hms[2]
    return origin + read_array(store, 'time').astype(np.float64)


def read_field(out_dir, name):
    data, time = [], []
    lon = lat = None
    for s in field_stores(out_dir, name):
        d = read_array(s, name).astype(np.float64)
        d[np.abs(d) > FILL] = np.nan
        data.append(d)
        time.append(decode_times(s))
        lo = read_array(s, 'lon').astype(np.float64)
        la = read_array(s, 'lat').astype(np.float64)
        if lon is None:
            lon, lat = lo, la
        elif not (np.array_equal(lo, lon) and np.array_equal(la, lat)):
            raise ValueError(f'{s}: lon/lat differ from the first store of {name} in {out_dir}')
    t = np.concatenate(time)
    if t.size > 1 and not np.all(np.diff(t) > 0):
        k = int(np.argmin(np.diff(t)))
        raise ValueError(f'{out_dir}/{name}: times not strictly increasing across the stores '
                         f'(record {k}: {clock_tag(t[k])}, record {k + 1}: {clock_tag(t[k + 1])})')
    return np.concatenate(data, axis=0), t, lon, lat


def clock_tag(t):
    """absolute time -> 'YYYY.DDD.SSSSS' in the end-of-step convention (time of day in (0, 86400])"""
    t = float(t)
    if t <= 0:
        return f'{1:04d}.{1:03d}.{0:05d}'
    y = int(np.ceil(t / YEAR))
    r = t - (y - 1) * YEAR
    d = int(np.ceil(r / DAY))
    s = r - (d - 1) * DAY
    return f'{y:04d}.{d:03d}.{int(round(s)):05d}'


def output_entries(cfg, kind):
    """{id: (freq, unit, op, prec)} of the 'means' or 'snap' object of a run (empty if off)"""
    if cfg.get(f'out.{kind}', 'off') == 'off':
        return {}
    lst = cfg.get(f'out.list_{kind}')
    out = {}
    if lst:                                   # the resolved list the driver wrote
        for e in lst.split(';'):
            i, f, u, op, p = e.split()
            out[i] = (int(f), u, op, int(p))
        return out
    nml = cfg.get(f'out.namelist_{kind}', 'built-in')
    if nml == 'built-in':
        ids, f, u, op, p = _BUILTIN[kind]
        return {i: (f, u, op, p) for i in ids.split()}
    txt = open(nml).read()
    for i, f, u, p, op in re.findall(r"'\s*(\w+)\s*'\s*,\s*(\d+)\s*,\s*'(\w)'\s*,\s*(\d+)\s*,\s*'(\w+)'", txt):
        out[i] = (int(f), u, op, int(p))
    return out


def _month_of(d):
    a = 0
    for m, n in enumerate(_MDAYS, start=1):
        if a < d <= a + n:
            return m, d - a, n
        a += n
    return 12, d - a, 31


def _event(unit, fr, istep, y, ystart, d, t, mon, dim, ndim):
    """the driver's cal_event / mod_io_means event_due"""
    fr = max(1, fr)
    if unit == 'y':
        return (y - ystart + 1) % fr == 0 and d == 365 and t == DAY
    if unit == 'm':
        return mon % fr == 0 and dim == ndim and t == DAY
    if unit == 'd':
        return d % fr == 0 and t == DAY
    if unit == 'h':
        return t % (3600.0 * fr) == 0.0
    if unit == 's':
        return istep % fr == 0
    raise ValueError(f'unknown output unit {unit}')


def expected_times(cfg, freq, unit):
    """absolute times of the output events (freq, unit) in the launch run_config describes"""
    y, d, t = cfg['run.segment_start'].split('.')
    y, d, t = int(y), int(d), float(t)
    ystart = y
    dt = float(cfg['time.dt'])
    out = []
    for n in range(1, int(cfg['time.nsteps']) + 1):
        t += dt
        if t > DAY:
            d += 1
            t -= DAY
        if d > 365:
            d = 1
            y += 1
        mon, dim, ndim = _month_of(d)
        if _event(unit, freq, n, y, ystart, d, t, mon, dim, ndim):
            out.append((y - 1) * YEAR + (d - 1) * DAY + t)
    return np.array(out)


def _mesh_levels(mesh, hdim):
    nl = np.loadtxt(os.path.join(mesh, 'nlvls.out'), dtype=int).ravel()
    if hdim == 'nod2':
        return nl
    with open(os.path.join(mesh, 'elem2d.out')) as f:
        ne = int(f.readline().split()[0])
        el = [np.array(f.readline().split(), dtype=int) for _ in range(ne)]
    # an element is wet only where all its vertices are (bottom at vertices): min over its vertices
    return np.array([nl[e - 1].min() for e in el])


def wet_mask(cfg, out_dir, name, shape):
    """True where the field must hold a value, from the mesh files (None for a 2-D field)"""
    dims = read_attrs(field_stores(out_dir, name)[0], name).get('_ARRAY_DIMENSIONS', [])
    if len(shape) == 2:
        return None
    vdim, hdim = dims[1], dims[2]
    lev = _mesh_levels(cfg['mesh.path'], hdim)
    if lev.size != shape[2]:
        raise ValueError(f'{name}: {shape[2]} {hdim} entries but {lev.size} in the mesh files of {cfg["mesh.path"]}')
    nwet = lev - 1 if vdim == 'nz1' else lev
    return np.arange(shape[1])[:, None] < nwet[None, :]


def field_problems(cfg, out_dir, kind, name, data, time):
    """list of problems of one field (empty = complete: expected records at the expected times,
    finite at every wet point, NaN (fill) at every dry point)"""
    ent = output_entries(cfg, kind)
    if name not in ent:
        return [f'{name}: not in the {kind} list of the run ({cfg.get("out.list_" + kind, "")})']
    f, u, _, _ = ent[name]
    exp = expected_times(cfg, f, u)
    prob = []
    if data.shape[0] != exp.size or time.size != exp.size:
        prob.append(f'{name}: {data.shape[0]} records, expected {exp.size} ({f} {u} over {cfg["time.nsteps"]} steps '
                    f'from {cfg["run.segment_start"]})')
    elif not np.array_equal(time, exp):
        k = int(np.argmax(time != exp))
        prob.append(f'{name}: record {k} at {clock_tag(time[k])}, expected {clock_tag(exp[k])}')
    mask = wet_mask(cfg, out_dir, name, data.shape)
    if mask is None:
        nbad = int(np.count_nonzero(~np.isfinite(data)))
        ndry = 0
    else:
        nbad = int(np.count_nonzero(~np.isfinite(data[:, mask])))
        ndry = int(np.count_nonzero(~np.isnan(data[:, ~mask])))
    if nbad:
        prob.append(f'{name}: {nbad} non-finite values at wet points')
    if ndry:
        prob.append(f'{name}: {ndry} values at dry points (expected the fill value)')
    return prob


def segment_config(run, out_dir):
    """the run_config of the launch that wrote out_dir: <base>_r<tag> -> run_config_r<tag>.txt"""
    m = re.search(r'_r(\d{4}\.\d{3}\.\d{5})$', os.path.basename(os.path.normpath(out_dir)))
    return read_config(run, f'run_config_r{m.group(1)}.txt' if m else 'run_config.txt')


def last_launch_config(run):
    """the run_config of the newest launch: run_config_r<tag>.txt with the latest tag, else run_config.txt"""
    tags = sorted(m.group(1) for f in os.listdir(run)
                  for m in [re.fullmatch(r'run_config_r(\d{4}\.\d{3}\.\d{5})\.txt', f)] if m)
    return read_config(run, f'run_config_r{tags[-1]}.txt' if tags else 'run_config.txt')


def segment_start_abs(cfg):
    """absolute time of the launch start (run.segment_start, the clock after clock_init)"""
    y, d, t = cfg['run.segment_start'].split('.')
    return (int(y) - 1) * YEAR + (int(d) - 1) * DAY + float(t)


def config_diff(ca, cb, allowed=()):
    """keys whose values differ between two run_configs, after replacing each run's own folder by
    <run> and dropping _r<tag> segment suffixes; keys in `allowed` are skipped"""
    def norm(c):
        root = c.get('run.dir', '')
        out = {}
        for k, v in c.items():
            if root:
                v = v.replace(root, '<run>')
            out[k] = re.sub(r'_r\d{4}\.\d{3}\.\d{5}', '', v)
        return out
    na, nb = norm(ca), norm(cb)
    skip = set(allowed) | NOT_COMPARED
    return sorted(k for k in set(na) | set(nb) if k not in skip and na.get(k) != nb.get(k))


def distinct_dirs(paths, label, what):
    """exit 2 unless the folders resolve (symlinks, '.', '..') to different directories"""
    real = [os.path.realpath(p) for p in paths]
    if len(set(real)) != len(real):
        print(f'{label}: the {what} must differ, got {paths} (resolved {real})')
        sys.exit(2)


def distinct_runs(paths, label):
    distinct_dirs(paths, label, 'run folders')


def lat_rows(lat, decimals=6):
    """Group index per latitude row (uniform meshes: every row has one latitude)."""
    key = np.round(lat, decimals)
    rows, inv = np.unique(key, return_inverse=True)
    return rows, inv


def zonal_deviation(x, inv, nrows):
    """max |x - zonal mean| and max |zonal mean| over rows for x[..., n] (NaN ignored: the caller
    checks completeness with field_problems first)."""
    xm = np.zeros(x.shape[:-1] + (nrows,))
    cnt = np.zeros(nrows)
    np.add.at(cnt, inv, 1.0)
    xx = np.where(np.isnan(x), 0.0, x)
    ok = (~np.isnan(x)).astype(float)
    s = np.zeros_like(xm)
    c = np.zeros_like(xm)
    for r in range(nrows):
        sel = inv == r
        s[..., r] = xx[..., sel].sum(axis=-1)
        c[..., r] = ok[..., sel].sum(axis=-1)
    with np.errstate(invalid='ignore', divide='ignore'):
        xm = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    dev = np.abs(x - xm[..., inv])
    return np.nanmax(dev), np.nanmax(np.abs(xm))


def verdict(ok):
    return 'PASS' if ok else 'FAIL'


def finish(ok, label):
    """print the final verdict and exit with status 0 (PASS) or 1 (FAIL)"""
    print(f'{label} {verdict(ok)}')
    sys.exit(0 if ok else 1)
