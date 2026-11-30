"""Shared helpers for the channel-driver verification scripts (tools/channel/verify/v*.py).

- read_config(run_dir): <run>/run_config.txt as a dict (key = value lines).
- read_diag(log): the driver's diagnostics lines ("fesom_channel: step N clock YYYY.DDD.SSSSS day X
  key=value ...") as a dict of numpy arrays (step, day = days since the launch, max|uv|, max|eta|, max|w|, Tmin, Tmax, cflz, halo_dT, heat,
  relax_src, resid, resid/heat). Several launches appended to one log come back in order.
- read_field(out_dir, name): one output field over every per-period store <name>.fesom.<YYYY>.zarr
  of an output folder, concatenated in time: (data, time, lon, lat). 3-D below-bottom cells
  (fill value 9.96921e36) become NaN.
"""
import glob
import os
import re

import numpy as np

from zarr_np import read_array

FILL = 9.0e36
_HEAD = re.compile(r'fesom_channel: step (\d+)(?: clock (\S+))? day\s+(\S+)')
_KV = re.compile(r'([A-Za-z_|/]+)=\s*([-+0-9.EeNnAaIiFf]+)')


def read_config(run_dir, name='run_config.txt'):
    cfg = {}
    with open(os.path.join(run_dir, name)) as f:
        for line in f:
            if '=' in line:
                k, v = line.split('=', 1)
                cfg[k.strip()] = v.strip()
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


def read_field(out_dir, name):
    data, time = [], []
    lon = lat = None
    for s in field_stores(out_dir, name):
        d = read_array(s, name).astype(np.float64)
        d[np.abs(d) > FILL] = np.nan
        data.append(d)
        time.append(read_array(s, 'time'))
        if lon is None:
            lon = read_array(s, 'lon').astype(np.float64)
            lat = read_array(s, 'lat').astype(np.float64)
    return np.concatenate(data, axis=0), np.concatenate(time), lon, lat


def lat_rows(lat, decimals=6):
    """Group index per latitude row (uniform meshes: every row has one latitude)."""
    key = np.round(lat, decimals)
    rows, inv = np.unique(key, return_inverse=True)
    return rows, inv


def zonal_deviation(x, inv, nrows):
    """max |x - zonal mean| and max |zonal mean| over rows for x[..., n] (NaN ignored)."""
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
