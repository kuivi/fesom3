#!/usr/bin/env python3
"""V8 rank-count agreement and halo equality. The same run at several rank counts
(1-deg mesh, relaxation on, float64 daily snapshots): for each field the largest difference to the
first run over all records, relative to the field's largest magnitude; and from each run.log the
driver's halo check halo_dT = max |T_halo - T_owner| after the relaxation (must be exactly 0).

    python3 v8_mpi.py <run_np1> <run_np2> [<run_np16> ...] [--tol 1e-6]
PASS: halo_dT == 0 in every multi-rank run and every relative difference <= tol (the SSH solver
level; the measured values are the result).
"""
import argparse
import os

import numpy as np

from chan_common import read_config, read_diag, read_field, verdict

ap = argparse.ArgumentParser()
ap.add_argument('runs', nargs='+')
ap.add_argument('--tol', type=float, default=1e-6)
a = ap.parse_args()
ok = True
cfgs = [read_config(r) for r in a.runs]
print('V8 runs: ' + ', '.join(f'{r} (np {c["run.npes"]})' for r, c in zip(a.runs, cfgs)))
for r, c in zip(a.runs, cfgs):
    d = read_diag(os.path.join(r, 'run.log'))
    h = np.nanmax(d['halo_dT'])
    good = h == 0.0
    ok &= good
    print(f'  np {c["run.npes"]:>3s}: halo_dT max over {len(d["step"])} checks = {h:.3e}  '
          f'heat resid/heat0 end = {d["resid/heat"][-1]:.3e}  {verdict(good)}')
ref = a.runs[0]
for name in ('ssh', 'temp', 'u', 'v', 'w', 'zeta'):
    x0, t0, lon0, lat0 = read_field(os.path.join(ref, 'out_snap'), name)
    mag = np.nanmax(np.abs(x0))
    line = f'  {name:5s} max|x| = {mag:.3e}:'
    for r, c in zip(a.runs[1:], cfgs[1:]):
        x, t, lon, lat = read_field(os.path.join(r, 'out_snap'), name)
        assert np.array_equal(t, t0) and np.array_equal(lon, lon0), f'{r}: time or node order differs'
        dmax = np.nanmax(np.abs(x - x0))
        rel = dmax / mag if mag > 0 else 0.0
        good = rel <= a.tol
        ok &= good
        line += f'  np {c["run.npes"]}: {dmax:.3e} (rel {rel:.2e}) {verdict(good)}'
    print(line)
print(f'V8 {verdict(ok)}')
