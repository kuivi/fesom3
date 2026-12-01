#!/usr/bin/env python3
"""V7 relaxation rate. Run with the dynamics off in effect: FESOM3_EOS_ALPHA=0 (T passive),
T0y = T0z = 0, no perturbation, a uniform IC offset FESOM3_CHANNEL_IC_OFFSET = A0, so T - T0 = A0
everywhere at t = 0 and only the wall relaxation changes it. Expected per node, after n steps:
    discrete (the driver's implicit update)  A_n = A0 / (1 + dt r)^n
    continuous                               A(t) = A0 exp(-r t)
with r = min(1, max(0, 1 - d/relax_deg)) / relax_time (d = latitude distance to the nearer wall).
Reads daily float64 snapshots of temp (namelist.io.snap8_1d) and run_config.txt. Reports the
largest relative deviation from the discrete law (roundoff expected), from the continuous law
(the time-discretisation error, about n (dt r)^2 / 2), the decay rate fitted at the wall nodes
against r, and the largest change of the anomaly at unrelaxed nodes (r = 0; expected 0 to roundoff,
about n eps T after n steps; tolerance 1e-10 K).

The temp snapshots must be complete (field_problems) first.

    python3 v7_relax.py <run_dir>      (exit 0 = PASS, 1 = FAIL)
"""
import argparse
import os

import numpy as np

from chan_common import field_problems, finish, read_config, read_field, segment_start_abs

ap = argparse.ArgumentParser()
ap.add_argument('run')
a = ap.parse_args()
cfg = read_config(a.run)
dt = float(cfg['time.dt'])
T0 = float(cfg['ic.T0'])
A0 = float(cfg['ic.offset'])
tau = float(cfg['relax.days']) * 86400.0
wdeg = float(cfg['relax.width_deg'])
lat_s, lat_n = float(cfg['grid.lat_s']), float(cfg['grid.lat_n'])
for k in ('eos.alpha', 'ic.T0y', 'ic.T0z', 'ic.pert_amp'):
    assert float(cfg[k]) == 0.0, f'V7 needs {k} = 0 (found {cfg[k]})'
assert A0 != 0.0 and cfg['relax.on'] == 'true'

snap = cfg['out.snap']                                  # resolved by read_config
T, time, lon, lat = read_field(snap, 'temp')            # (t, nz1, nod2)
prob = field_problems(cfg, snap, 'snap', 'temp', T, time)
for p in prob:
    print(f'  FAIL: {p}')
if prob:
    finish(False, 'V7')
if np.nanmax(np.abs(lat)) < 3.2:
    lat = np.degrees(lat)
d = np.minimum(lat - lat_s, lat_n - lat)
r = np.clip(1.0 - d / wdeg, 0.0, 1.0) / tau                  # (nod2)
nstep = np.rint((time - segment_start_abs(cfg)) / dt)          # steps since the launch start
A = T - T0                                                    # anomaly (t, nz1, nod2)
# depth uniformity (vertical diffusion of a uniform column must not create structure)
spread = np.nanmax(np.nanmax(A, axis=1) - np.nanmin(A, axis=1))
Ad = A0 / (1.0 + dt * r[None, None, :]) ** nstep[:, None, None]
Ac = A0 * np.exp(-r[None, None, :] * (nstep * dt)[:, None, None])
relaxed = r > 0
err_d = np.nanmax(np.abs(A[:, :, relaxed] / Ad[:, :, relaxed] - 1.0))
err_c = np.nanmax(np.abs(A[:, :, relaxed] / Ac[:, :, relaxed] - 1.0))
interior = np.nanmax(np.abs(A[:, :, ~relaxed] - A0)) if (~relaxed).any() else 0.0
wall = r >= 0.999999 / tau
tl = nstep[-1] * dt
rfit = -np.log(np.nanmean(A[-1][:, wall], axis=0) / A0) / tl
rel_rate = np.max(np.abs(rfit * tau - 1.0))
bound = nstep[-1] * (dt / tau) ** 2 / 2.0
print(f'V7 {a.run}: mesh {cfg["mesh.path"]}, dt {dt:g} s, {len(time)} snapshots to day {tl / 86400:.2f}, '
      f'A0 {A0:g} K, {relaxed.sum()} relaxed / {(~relaxed).sum()} unrelaxed nodes, {wall.sum()} wall nodes')
print(f'  max rel. deviation from the discrete law A0/(1+dt r)^n : {err_d:.3e}')
print(f'  max rel. deviation from A0 exp(-r t)                  : {err_c:.3e} '
      f'(time-discretisation estimate n (dt r)^2/2 at the wall = {bound:.3e})')
print(f'  wall nodes: fitted rate / r - 1 = {rel_rate:.3e} (max over wall nodes)')
print(f'  unrelaxed nodes: max |A - A0| = {interior:.3e} K;  max depth spread of A = {spread:.3e} K')
# roundoff floor for the absolute checks: the tracer solve of a uniform column (implicit vertical
# diffusion, FCT with zero velocity) changes T by about one ulp of T per step, i.e. ~ n eps T
# (1440 steps x 2.2e-16 x 21 K = 7e-12 K); the tolerance is 1e-10 K (first set at 1e-12 K, below that floor)
ok = err_d <= 1e-9 and err_c <= 2.0 * bound and interior <= 1e-10 and spread <= 1e-10
print(f'  criteria: discrete <= 1e-9, continuous <= 2x estimate, unrelaxed and depth spread <= 1e-10 K '
      f'(roundoff floor n eps T = {nstep[-1] * 2.2e-16 * (T0 + A0):.1e} K)')
finish(ok, 'V7')
