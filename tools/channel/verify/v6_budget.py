#!/usr/bin/env python3
"""V6 heat budget: heat content change = integrated relaxation source + residual. The
driver prints, every diagnostics step, heat = sum(T hnode areasvol), relax_src (cumulative
relaxation source since the launch) and resid = (heat - heat0) - relax_src (linfs: the surface
advective leak + roundoff). Reports the final values, resid relative to heat0 and to |relax_src|,
and the largest |resid| over the run; a table every --every days (heat change, source, residual and
its ratios) to see whether a linfs leak grows; the step cost from the run's TIMING block. With --tol,
PASS if max |resid|/heat0 <= tol. Every run must have reached its last step (time.nsteps of its newest
launch); the
verdict covers all inputs (exit 0 = PASS, 1 = FAIL; without --tol only completeness is judged and
the last line says COMPLETE / INCOMPLETE, not PASS / FAIL).
For a linfs run with float64 snapshots of ssh and temp, it also
compares resid with the heat in the free-surface layer, int(T_top eta area), at the snapshot days.

    python3 v6_budget.py <run_dir> [<run_dir> ...] [--tol 1e-13]
"""
import argparse
import glob
import os
import sys

import numpy as np

from chan_common import DAY, field_problems, finish, last_launch_config, read_config, read_diag, read_field, \
    segment_start_abs, verdict
from zarr_np import read_array

ap = argparse.ArgumentParser()
ap.add_argument('runs', nargs='+')
ap.add_argument('--tol', type=float, default=None)
ap.add_argument('--every', type=float, default=5.0, help='table rows every this many days')
a = ap.parse_args()


def step_cost(log):
    """mean ms/step of step_oce, tracer and dynamics ssh from the last TIMING block (None if absent)"""
    val = {}
    with open(log) as f:
        for line in f:
            for key, tag in (('step_oce (ocean)', 'step'), ('> tracer', 'tracer'), ('> dynamics ssh', 'ssh')):
                if line.strip().startswith(key):
                    val[tag] = float(line.split()[-4])
    return (val['step'], val.get('tracer', np.nan), val.get('ssh', np.nan)) if 'step' in val else None

ok = True
for run in a.runs:
    cfg = read_config(run)
    d = read_diag(os.path.join(run, 'run.log'))
    last = last_launch_config(run)        # a resumed launch counts its steps from 0 again
    done = int(d['step'][-1]) == int(last['time.nsteps'])
    ok &= done
    if not done:
        print(f'  FAIL: {run} stopped at step {int(d["step"][-1])} of {last["time.nsteps"]} '
              f'(launch from {last["run.segment_start"]})')
    heat0 = d['heat'][0] - d['resid'][0] - d['relax_src'][0]
    r = d['resid']
    k = int(np.nanargmax(np.abs(r)))
    print(f'V6 {run}: ale {cfg["phys.which_ale"]}, LINFS_CONSERVE {cfg.get("env.FESOM3_LINFS_CONSERVE")}, '
          f'relax {cfg["relax.on"]}, momadv {cfg["phys.momadv_opt"]}, np {cfg["run.npes"]}, {d["day"][-1]:.2f} days')
    print(f'  heat0 = {heat0:.16e}  final heat - heat0 = {d["heat"][-1] - heat0:.6e}  '
          f'relax_src = {d["relax_src"][-1]:.6e}')
    print(f'  final resid = {r[-1]:.6e}  resid/heat0 = {r[-1] / heat0:.3e}  '
          f'resid/|relax_src| = {r[-1] / max(abs(d["relax_src"][-1]), 1e-300):.3e}')
    print(f'  max |resid| over run = {abs(r[k]):.6e} at day {d["day"][k]:.2f} (/heat0 = {abs(r[k]) / heat0:.3e})')
    dh = d['heat'] - heat0
    src = d['relax_src']
    print(f'  {"day":>6s} {"heat-heat0":>13s} {"relax_src":>13s} {"resid":>13s} {"resid/dheat":>11s} '
          f'{"resid/src":>10s} {"resid/heat0":>11s}')
    for i in range(len(d['day'])):
        day = d['day'][i]
        if i == len(d['day']) - 1 or (day > 0 and abs(day / a.every - round(day / a.every)) < 1e-9) or day in (1.0, 2.0):
            print(f'  {day:6.2f} {dh[i]:13.5e} {src[i]:13.5e} {r[i]:13.5e} '
                  f'{r[i] / dh[i] if dh[i] != 0 else np.nan:11.3e} {r[i] / src[i] if src[i] != 0 else np.nan:10.3e} '
                  f'{r[i] / heat0:11.3e}')
    t = step_cost(os.path.join(run, 'run.log'))
    if t is not None:
        spd = int(cfg['time.step_per_day'])
        print(f'  cost: step_oce {t[0]:.4f} ms/step (tracer {t[1]:.4f}, ssh {t[2]:.4f}) on {cfg["run.npes"]} ranks '
              f'= {t[0] * spd / 1000:.3f} s per model day')
    snap = cfg.get('out.snap', 'off')      # resolved by read_config
    if cfg['phys.which_ale'] == 'linfs' and glob.glob(os.path.join(snap, 'ssh.fesom.*.zarr')):
        # linfs: the layer between z = 0 and eta is not part of the model volume; its heat content
        # int(T_top eta area) is what the budget misses (resid = -that, if the residual is this term)
        T, t, _, _ = read_field(snap, 'temp')
        eta, te, _, _ = read_field(snap, 'ssh')
        prob = field_problems(cfg, snap, 'snap', 'temp', T, t) + field_problems(cfg, snap, 'snap', 'ssh', eta, te)
        for p in prob:
            print(f'  FAIL: {p}')
        ok &= not prob
        area = read_array(os.path.join(cfg.get('run.dir', run), 'fesom.mesh.diag.zarr'), 'nod_area')
        area = area[0] if area.ndim == 2 else area
        print(f'  {"day":>6s} {"int(T_top eta A)":>17s} {"resid":>13s} {"-resid/int":>10s}')
        for i in range(len(t)):
            day = (t[i] - segment_start_abs(cfg)) / DAY
            j = int(np.argmin(np.abs(d['day'] - day)))
            if abs(d['day'][j] - day) > 1e-9:
                continue
            I = float(np.sum(T[i, 0] * eta[i] * area))
            print(f'  {day:6.2f} {I:17.5e} {r[j]:13.5e} {-r[j] / I:10.4f}')
    if a.tol is not None:
        good = abs(r[k]) / heat0 <= a.tol
        ok &= good
        print(f'  {verdict(good)} (max |resid|/heat0 <= {a.tol:g})')
if a.tol is None:                      # nothing physical was judged: say so
    print(f'V6 {"COMPLETE" if ok else "INCOMPLETE"} (no --tol: only completeness judged)')
    sys.exit(0 if ok else 1)
finish(ok, 'V6')
