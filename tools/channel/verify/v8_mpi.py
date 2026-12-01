#!/usr/bin/env python3
"""V8 rank-count agreement and halo equality. The same run at several rank counts
(1-deg mesh, relaxation on, float64 daily snapshots): for each snapshot field the largest difference
to the first run over all records, relative to the field's largest magnitude (a field that is exactly
zero in the first run must be exactly zero in the others); and from each run.log the driver's halo
check halo_dT = max |T_halo - T_owner| after the relaxation (must be exactly 0).

Inputs are checked first: at least two run folders, all different, all with different rank counts
(run.npes), and the folders actually read (out.snap of each run_config, resolved against the launch
directory, and each run.log) all different too; their run_configs equal except run.npes (own folder
paths normalised); every field of the snapshot list complete in every run (expected records at the
expected times, finite at every wet point).

    python3 v8_mpi.py <run_np1> <run_np2> [<run_np16> ...] [--tol 1e-6]     (exit 0 = PASS, 1 = FAIL)
PASS: halo_dT == 0 in every run and every relative difference <= tol (the SSH solver level; the
measured values are the result).
"""
import argparse
import os
import sys

import numpy as np

from chan_common import config_diff, distinct_dirs, distinct_runs, field_problems, finish, output_entries, \
    read_config, read_diag, read_field, verdict

ap = argparse.ArgumentParser()
ap.add_argument('runs', nargs='+')
ap.add_argument('--tol', type=float, default=1e-6)
a = ap.parse_args()
if len(a.runs) < 2:
    print('V8: needs at least two runs')
    sys.exit(2)
distinct_runs(a.runs, 'V8')
cfgs = [read_config(r) for r in a.runs]
nps = [c['run.npes'] for c in cfgs]
if len(set(nps)) != len(nps):
    print(f'V8: the runs must have different rank counts, got {nps}')
    sys.exit(2)
if any(c.get('out.snap', 'off') == 'off' for c in cfgs):
    print('V8: every run needs snapshot output (out.snap)')
    sys.exit(2)
distinct_dirs([c['out.snap'] for c in cfgs], 'V8', 'snapshot folders')
distinct_dirs([os.path.join(r, 'run.log') for r in a.runs], 'V8', 'run logs')
ok = True
print('V8 runs: ' + ', '.join(f'{r} (np {n})' for r, n in zip(a.runs, nps)))
for r, c in zip(a.runs[1:], cfgs[1:]):
    diff = config_diff(cfgs[0], c, {'run.npes'})
    if diff:
        ok = False
        print(f'  FAIL: run_config of {r} differs from {a.runs[0]} in: '
              + ', '.join(f'{k} ({cfgs[0].get(k)} / {c.get(k)})' for k in diff))
print('  run_configs equal except run.npes' if ok else '')
for r, c in zip(a.runs, cfgs):
    d = read_diag(os.path.join(r, 'run.log'))
    h = np.nanmax(d['halo_dT'])
    good = h == 0.0
    ok &= good
    print(f'  np {c["run.npes"]:>3s}: halo_dT max over {len(d["step"])} checks = {h:.3e}  '
          f'heat resid/heat0 end = {d["resid/heat"][-1]:.3e}  {verdict(good)}')
names = list(output_entries(cfgs[0], 'snap'))
if not names:
    print('  FAIL: no snapshot output in the first run')
    ok = False
for name in names:
    fields = []
    for r, c in zip(a.runs, cfgs):
        x, t, lon, lat = read_field(c['out.snap'], name)
        prob = field_problems(c, c['out.snap'], 'snap', name, x, t)
        for p in prob:
            print(f'  FAIL: np {c["run.npes"]}: {p}')
        ok &= not prob
        fields.append((x, t, lon))
    x0, t0, lon0 = fields[0]
    mag = np.nanmax(np.abs(x0))
    line = f'  {name:5s} max|x| = {mag:.3e}:'
    for (x, t, lon), c in zip(fields[1:], cfgs[1:]):
        if not (np.array_equal(t, t0) and np.array_equal(lon, lon0) and x.shape == x0.shape):
            ok = False
            line += f'  np {c["run.npes"]}: times, node order or shape differ FAIL'
            continue
        dmax = np.nanmax(np.abs(x - x0))
        if mag > 0:
            rel = dmax / mag
            good = rel <= a.tol
            line += f'  np {c["run.npes"]}: {dmax:.3e} (rel {rel:.2e}) {verdict(good)}'
        else:                          # zero reference: only an exact zero agrees
            good = dmax == 0.0
            line += f'  np {c["run.npes"]}: {dmax:.3e} (reference exactly 0: must be 0) {verdict(good)}'
        ok &= good
    print(line)
finish(ok, 'V8')
