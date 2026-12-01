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

Every field read is first checked for completeness (field_problems: the expected number of records
at the expected times, finite values at every wet point of the mesh files, the fill value at dry
points); an incomplete field is a FAIL and is not used for the checks.

    python3 v4_zonal.py <run_dir> [--tol 1e-9]     (exit 0 = PASS: complete fields and every relative
                                                    zonal deviation <= tol; 1 = FAIL)
"""
import argparse
import sys

import numpy as np

from chan_common import field_problems, finish, lat_rows, read_config, read_field, verdict, zonal_deviation

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('--tol', type=float, default=1e-9)
a = ap.parse_args()
cfg = read_config(a.run)
snap, means = cfg.get('out.snap', 'off'), cfg.get('out.means', 'off')   # resolved by read_config
if 'off' in (snap, means):
    print(f'V4 {a.run}: needs both output objects (out.snap = {snap}, out.means = {means})')
    sys.exit(2)
print(f'V4 {a.run}: mesh {cfg["mesh.path"]}, momadv {cfg["phys.momadv_opt"]}, pert_amp {cfg["ic.pert_amp"]}, '
      f'np {cfg["run.npes"]}, nsteps {cfg["time.nsteps"]}')
ok = True


def get(kind, folder, name):
    """read one field and check that it is complete; None (and FAIL) if not"""
    global ok
    x, t, lon, lat = read_field(folder, name)
    prob = field_problems(cfg, folder, kind, name, x, t)
    for p in prob:
        print(f'    FAIL: {kind} {p}')
    if prob:
        ok = False
        return None
    return x, t, lon, lat


print('  part 1: zonal deviation (max over records)')
for name in ('ssh', 'temp', 'u', 'v', 'w', 'zeta'):
    r = get('snap', snap, name)
    if r is None:
        continue
    x, t, lon, lat = r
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
chk = [get('means', means, n) for n in ('chk_c', 'chk_c2', 'chk_a', 'chk_a2')]
if any(r is None for r in chk):
    finish(False, 'V4')
mc, mc2, ma, ma2 = (r[0] for r in chk)
ta = chk[2][1]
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
    r1, r2 = get('means', means, name), get('means', means, name + '2')
    if r1 is None or r2 is None:
        continue
    m, m2 = r1[0], r2[0]
    var = m2 - m ** 2
    scale = np.nanmax(np.abs(m2))
    nneg = int(np.sum(var < -1e-12 * np.abs(m2)))
    good = nneg == 0
    ok &= good
    print(f'    {name:5s}: min var = {np.nanmin(var):.3e} (max <x2> = {scale:.3e}), '
          f'{nneg} values below -1e-12 <x2>  {verdict(good)}')
finish(ok, 'V4')
