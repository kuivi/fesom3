#!/usr/bin/env python3
"""V4 seam / zonal symmetry and the moment-path check.

Part 1: full IC WITHOUT perturbation on a uniform mesh: every field must stay zonally uniform.
For each snapshot field (float64 daily snapshots, namelist.io.snap8_1d) and each record: the
largest |x - zonal mean of x| over the mesh (rows = equal latitude: node rows, or element-centroid
rows), against the largest |zonal mean|. Reported per field as the maximum over the records.

Part 2 (moment path, from the float64 daily means, namelist.io.means8_1d): chk_c (constant c = T0)
must give mean c and variance <chk_c2> - <chk_c>^2 = 0; chk_a = c + 1e-3 sin(2 pi t / day) must give
mean c and variance 5e-7 over whole days (to 1e-13 of <chk_a2>: float64 roundoff); no negative variance <x2> - <x>^2 beyond roundoff
(1e-12 relative to <x2>) for ssh, temp, w, zeta, u, v.

    python3 v4_zonal.py <run_dir> [--tol 1e-9]     (PASS: every relative zonal deviation <= tol)
"""
import argparse
import os

import numpy as np

from chan_common import lat_rows, read_config, read_field, verdict, zonal_deviation

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('--tol', type=float, default=1e-9)
a = ap.parse_args()
cfg = read_config(a.run)
snap = os.path.join(a.run, 'out_snap')
means = os.path.join(a.run, 'out_means')
print(f'V4 {a.run}: mesh {cfg["mesh.path"]}, momadv {cfg["phys.momadv_opt"]}, pert_amp {cfg["ic.pert_amp"]}, '
      f'np {cfg["run.npes"]}, nsteps {cfg["time.nsteps"]}')
ok = True
print('  part 1: zonal deviation (max over records)')
for name in ('ssh', 'temp', 'u', 'v', 'w', 'zeta'):
    x, t, lon, lat = read_field(snap, name)
    rows, inv = lat_rows(lat)
    dev = mag = 0.0
    for i in range(x.shape[0]):
        dv, mg = zonal_deviation(x[i], inv, len(rows))
        dev, mag = max(dev, dv), max(mag, mg)
    rel = dev / mag if mag > 0 else (0.0 if dev == 0 else np.inf)
    good = rel <= a.tol or dev == 0.0
    ok &= good
    print(f'    {name:5s} {len(t):3d} rec, {len(rows):4d} rows: max|x - zonal mean| = {dev:.3e}  '
          f'max|zonal mean| = {mag:.3e}  ratio = {rel:.3e}  {verdict(good)}')
print('  part 2: moment path')
c = float(cfg['ic.T0'])
mc, _, _, _ = read_field(means, 'chk_c')
mc2, _, _, _ = read_field(means, 'chk_c2')
ma, ta, _, _ = read_field(means, 'chk_a')
ma2, _, _, _ = read_field(means, 'chk_a2')
e1 = np.max(np.abs(mc - c)); v1 = np.max(np.abs(mc2 - mc ** 2))
e2 = np.max(np.abs(ma - c))
var_a = ma2 - ma ** 2
e3 = np.max(np.abs(var_a - 5e-7) / ma2)      # float64 roundoff relative to <a2> (float32 would give ~1e-7)
good = e1 <= 1e-13 * c and v1 <= 1e-12 * c * c and e2 <= 1e-12 * c and e3 <= 1e-13
ok &= good
print(f'    chk_c: max|mean - c| = {e1:.3e}  max|var| = {v1:.3e};  chk_a: max|mean - c| = {e2:.3e}  '
      f'var/5e-7 - 1 in [{np.min(var_a / 5e-7 - 1):.3e}, {np.max(var_a / 5e-7 - 1):.3e}], '
      f'max|var - 5e-7|/<a2> = {e3:.2e} '
      f'({len(ta)} daily means)  {verdict(good)}')
for name in ('ssh', 'temp', 'w', 'zeta', 'u', 'v'):
    m, _, _, _ = read_field(means, name)
    m2, _, _, _ = read_field(means, name + '2')
    var = m2 - m ** 2
    scale = np.nanmax(np.abs(m2))
    nneg = int(np.sum(var < -1e-12 * np.abs(m2)))
    good = nneg == 0
    ok &= good
    print(f'    {name:5s}: min var = {np.nanmin(var):.3e} (max <x2> = {scale:.3e}), '
          f'{nneg} values below -1e-12 <x2>  {verdict(good)}')
print(f'V4 {verdict(ok)}')
