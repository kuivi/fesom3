#!/usr/bin/env python3
"""V5 instability and time step: full IC on the 1/12-deg uniform mesh for one year.
Stability: the run completes (no non-finite stop) and the diagnostics stay bounded (max|uv|, cflz).
Instability: from run.log the first day max|uv| exceeds 1 m/s (the jet, DW15: > ~1 m/s); from the
5-day snapshots of ssh and surface u, the eddy amplitude = RMS over the interior band (outside the
two relaxation zones) of x minus its zonal mean, per snapshot; reported as a time series and the
first day it exceeds --eddy-ssh (default 0.05 m).

The ssh and u snapshots must be complete (field_problems) first; days count from the launch start
(absolute model times decoded per store).

    python3 v5_instab.py <run_dir> [--eddy-ssh 0.05]      (exit 0 = PASS, 1 = FAIL)
"""
import argparse
import glob
import os

import numpy as np

from chan_common import DAY, field_problems, finish, lat_rows, last_launch_config, read_config, read_diag, \
    read_field, segment_start_abs

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('--eddy-ssh', type=float, default=0.05)
a = ap.parse_args()
cfg = read_config(a.run)
d = read_diag(os.path.join(a.run, 'run.log'))
last = last_launch_config(a.run)          # a resumed launch counts its steps from 0 again
nsteps = int(last['time.nsteps'])
done = d['step'][-1] == nsteps
uv = d['max|uv|']
k1 = np.argmax(uv > 1.0) if np.any(uv > 1.0) else None
print(f'V5 {a.run}: mesh {cfg["mesh.path"]}, dt {cfg["time.dt"]} s, momadv {cfg["phys.momadv_opt"]}, '
      f'np {cfg["run.npes"]}, {d["day"][-1]:.1f} of {nsteps / int(cfg["time.step_per_day"]):.0f} days'
      + (f' of the launch from {last["run.segment_start"]}' if last.get('run.resumed') == 'true' else ''))
print(f'  completed: {done};  max over run: max|uv| = {np.nanmax(uv):.3f} m/s, max|eta| = '
      f'{np.nanmax(d["max|eta|"]):.3f} m, max|w| = {np.nanmax(d["max|w|"]):.3e} m/s, cflz = {np.nanmax(d["cflz"]):.3f}')
print(f'  first day with max|uv| > 1 m/s: {d["day"][k1]:.1f}' if k1 is not None else '  max|uv| never exceeds 1 m/s')
lat_s, lat_n, wdeg = float(cfg['grid.lat_s']), float(cfg['grid.lat_n']), float(cfg['relax.width_deg'])
snap = cfg.get('out.snap', 'off')     # resolved by read_config
first_eddy = None
if snap != 'off' and glob.glob(os.path.join(snap, 'ssh.fesom.*.zarr')):
    s, t, lon, lat = read_field(snap, 'ssh')
    u, tu, lonu, latu = read_field(snap, 'u')
    prob = field_problems(cfg, snap, 'snap', 'ssh', s, t) + field_problems(cfg, snap, 'snap', 'u', u, tu)
    for p in prob:
        print(f'  FAIL: {p}')
    if prob:
        finish(False, 'V5')
    band = (lat > lat_s + wdeg) & (lat < lat_n - wdeg)
    bandu = (latu > lat_s + wdeg) & (latu < lat_n - wdeg)
    rows, inv = lat_rows(lat)
    rowsu, invu = lat_rows(latu)

    def eddy_rms(x, inv, nrows, sel):
        cnt = np.bincount(inv, minlength=nrows)
        zm = np.bincount(inv, weights=x, minlength=nrows) / np.maximum(cnt, 1)
        return np.sqrt(np.mean((x - zm[inv])[sel] ** 2))

    print('  day    eddy RMS ssh [m]   eddy RMS u_surf [m/s]   max|zonal-mean u_surf| [m/s]')
    for i in range(len(t)):
        es = eddy_rms(s[i], inv, len(rows), band)
        eu = eddy_rms(u[i, 0], invu, len(rowsu), bandu)
        cnt = np.bincount(invu, minlength=len(rowsu))
        zmu = np.bincount(invu, weights=u[i, 0], minlength=len(rowsu)) / np.maximum(cnt, 1)
        day = (t[i] - segment_start_abs(cfg)) / DAY
        if first_eddy is None and es > a.eddy_ssh:
            first_eddy = day
        if i % 6 == 0 or i == len(t) - 1:
            print(f'  {day:5.0f}  {es:14.4e}  {eu:20.4e}  {np.max(np.abs(zmu)):24.4f}')
    print(f'  first snapshot with eddy RMS ssh > {a.eddy_ssh:g} m: '
          f'{"day %.0f" % first_eddy if first_eddy is not None else "none"}')
ok = done and k1 is not None and d['day'][k1] <= 182.5 and first_eddy is not None and first_eddy <= 182.5
print('  criteria: completed; jet > 1 m/s and eddies within half a year')
finish(ok, 'V5')
