#!/usr/bin/env python3
"""V3 rest state: T = T0 + T0z z only, no relaxation, flat bottom -> the state stays at rest.
Reads the driver's diagnostics lines from <run>/run.log; reports the maxima over the run of
max|uv|, max|eta|, max|w| and the T range drift. PASS if the run reached its last step
(time.nsteps) and max|uv| <= --tol (default 1e-10 m/s); exit 0 = PASS, 1 = FAIL.

    python3 v3_rest.py <run_dir> [--tol 1e-10]
"""
import argparse
import os

import numpy as np

from chan_common import finish, read_config, read_diag

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('--tol', type=float, default=1e-10)
a = ap.parse_args()
cfg = read_config(a.run)
d = read_diag(os.path.join(a.run, 'run.log'))
for k in ('ic.T0y', 'ic.pert_amp', 'relax.on'):
    print(f'  {k} = {cfg.get(k)}')
uv, eta, w = np.nanmax(d['max|uv|']), np.nanmax(d['max|eta|']), np.nanmax(d['max|w|'])
print(f'V3 {a.run}: mesh {cfg["mesh.path"]}, np {cfg["run.npes"]}, {d["day"][-1]:.2f} days')
print(f'  max over run: max|uv| = {uv:.3e} m/s  max|eta| = {eta:.3e} m  max|w| = {w:.3e} m/s')
print(f'  Tmin {d["Tmin"][0]:.12f} -> {d["Tmin"][-1]:.12f}   Tmax {d["Tmax"][0]:.12f} -> {d["Tmax"][-1]:.12f}')
done = int(d['step'][-1]) == int(cfg['time.nsteps'])
print(f'  reached the last step: {done} (step {int(d["step"][-1])} of {cfg["time.nsteps"]});  '
      f'criterion max|uv| <= {a.tol:g} m/s')
finish(done and uv <= a.tol, 'V3')
