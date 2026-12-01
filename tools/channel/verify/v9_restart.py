#!/usr/bin/env python3
"""V9 / V9b restart exactness: an uninterrupted run vs the same run split into launches
(checkpoint + resume).

1. The two run folders must differ, and so must every folder read (each launch's output folders and
   the two restart folders, from run_config, resolved against the launch directory); the straight run
   must be one launch (not resumed); the split run
   must hold a PROVEN resumed launch: an out_snap_r<tag>/ (or out_means_r<tag>/) folder whose
   run_config_r<tag>.txt says run.resumed = true and whose stores have records.
2. run_config: straight vs every launch of the split run, equal except time.nsteps (and, for a
   resumed launch, run.resumed and run.segment_start); the run folders themselves are normalised.
3. The newest checkpoint of each restart folder: same time tag, every array of every store bitwise
   equal, checkpoint.json equal except globalstep (counted per launch).
4. Every output object that is on (snapshots, and means: V9b): for each field of its list, every
   launch's folder must be complete (field_problems: expected records and times, finite at wet points),
   the launches' records together must cover the straight run's records exactly (same absolute times,
   no gap, no overlap), and the data must be bitwise equal.

    python3 v9_restart.py <straight_run_dir> <split_run_dir>        (exit 0 = PASS, 1 = FAIL)
"""
import argparse
import glob
import json
import os
import re

import numpy as np

from chan_common import (clock_tag, config_diff, distinct_dirs, distinct_runs, field_problems, finish,
                         output_entries, read_config, read_field, segment_config)
from zarr_np import list_arrays, read_array

ap = argparse.ArgumentParser()
ap.add_argument('straight')
ap.add_argument('split')
a = ap.parse_args()
distinct_runs([a.straight, a.split], 'V9')
ok = True


def bad(msg):
    global ok
    ok = False
    print('  FAIL: ' + msg)


def launches(run):
    """[(cfg, {'snap': dir or None, 'means': dir or None})] of a run folder, in time order"""
    out = [(read_config(run), {})]
    tags = sorted({re.search(r'_r(\d{4}\.\d{3}\.\d{5})$', p).group(1)
                   for p in glob.glob(os.path.join(run, 'out_*_r*'))
                   if re.search(r'_r(\d{4}\.\d{3}\.\d{5})$', p)})
    for t in tags:
        out.append((read_config(run, f'run_config_r{t}.txt'), {}))
    for cfg, dirs in out:
        for kind in ('snap', 'means'):
            d = cfg.get(f'out.{kind}', 'off')
            dirs[kind] = None if d == 'off' else d
    return out


cs, ls = read_config(a.straight), launches(a.split)
data = [d for kind in ('snap', 'means') for d in [cs.get(f'out.{kind}', 'off')] if d != 'off']
data += [d for _, dirs in ls for d in dirs.values() if d]
distinct_dirs(data, 'V9', 'output folders of the straight run and of the launches')


def restart_dir(run, cfg):
    return cfg.get('run.restart') or os.path.join(run, 'restart')


distinct_dirs([restart_dir(a.straight, cs), restart_dir(a.split, ls[-1][0])], 'V9', 'restart folders')
if cs.get('run.resumed') != 'false' or glob.glob(os.path.join(a.straight, 'out_*_r*')):
    bad(f'the straight run {a.straight} is not a single cold launch')
resumed = [(c, d) for c, d in ls[1:] if c.get('run.resumed') == 'true']
print(f'V9 straight {a.straight}  vs  split {a.split} ({len(ls)} launches: '
      + ', '.join(c['run.segment_start'] + (' resumed' if c.get('run.resumed') == 'true' else ' cold') for c, _ in ls)
      + ')')
if not resumed:
    bad('the split run has no resumed launch (no out_*_r<tag> with run.resumed = true)')

# ---- 2. configurations ----
for c, _ in ls:
    allowed = {'time.nsteps'} | ({'run.resumed', 'run.segment_start'} if c.get('run.resumed') == 'true' else set())
    diff = config_diff(cs, c, allowed)
    if diff:
        bad(f'run_config of launch {c["run.segment_start"]} differs from the straight run in: '
            + ', '.join(f'{k} ({cs.get(k)} / {c.get(k)})' for k in diff))
    else:
        print(f'  run_config of launch {c["run.segment_start"]}: equal to the straight run except '
              f'{", ".join(sorted(allowed))}')


# ---- 3. checkpoints ----
def latest(rd):
    with open(os.path.join(rd, 'restart.latest')) as f:
        return os.path.join(rd, f.read().split()[0])


ca, cb = latest(restart_dir(a.straight, cs)), latest(restart_dir(a.split, ls[-1][0]))
if os.path.basename(ca) != os.path.basename(cb):
    bad(f'newest checkpoints differ in time: {os.path.basename(ca)} / {os.path.basename(cb)}')
nst = narr = ndiff = 0
for sa in sorted(glob.glob(os.path.join(ca, '*.zarr'))):
    sb = os.path.join(cb, os.path.basename(sa))
    nst += 1
    if not os.path.isdir(sb):
        bad(f'missing in the split run: {os.path.basename(sa)}')
        continue
    for name in list_arrays(sa):
        xa, xb = read_array(sa, name), read_array(sb, name)
        narr += 1
        if xa.shape != xb.shape or xa.tobytes() != xb.tobytes():
            ndiff += 1
            dm = np.nanmax(np.abs(xa.astype(float) - xb.astype(float))) if xa.shape == xb.shape else np.inf
            bad(f'{os.path.basename(sa)}/{name}: max|diff| = {dm:.3e}')
nsb = len(glob.glob(os.path.join(cb, '*.zarr')))
if nsb != nst or nst == 0:
    bad(f'{nst} stores in the straight checkpoint, {nsb} in the split one')
print(f'  checkpoint {os.path.basename(ca)}: {nst} stores, {narr} arrays compared bitwise, {ndiff} differ')
ja = json.load(open(os.path.join(ca, 'checkpoint.json')))
jb = json.load(open(os.path.join(cb, 'checkpoint.json')))
jd = sorted(k for k in set(ja) | set(jb) if k != 'globalstep' and ja.get(k) != jb.get(k))
if jd:
    bad('checkpoint.json differs in ' + ', '.join(jd))
print(f'  checkpoint.json: equal except globalstep ({ja.get("globalstep")} / {jb.get("globalstep")})'
      if not jd else '')

# ---- 4. output objects ----
for kind in ('snap', 'means'):
    ent = output_entries(cs, kind)
    if not ent:
        if any(d[kind] for _, d in ls):
            bad(f'{kind} output is off in the straight run but on in the split run')
        print(f'  {kind}: off')
        continue
    if not all(d[kind] for _, d in ls):
        bad(f'{kind} output is on in the straight run but off in a launch of the split run')
        continue
    for name in ent:
        xa, ta, _, _ = read_field(cs[f'out.{kind}'], name)
        prob = field_problems(cs, cs[f'out.{kind}'], kind, name, xa, ta)
        parts, times = [], []
        for c, d in ls:
            x, t, _, _ = read_field(d[kind], name)
            prob += [f'launch {c["run.segment_start"]}: ' + p
                     for p in field_problems(segment_config(a.split, d[kind]), d[kind], kind, name, x, t)]
            if c.get('run.resumed') == 'true' and t.size == 0:
                prob.append(f'launch {c["run.segment_start"]}: no {kind} records of {name}')
            parts.append(x)
            times.append(t)
        tb = np.concatenate(times)
        if prob:
            for p in prob:
                bad(f'{kind} {name}: {p}')
            continue
        if not np.array_equal(tb, ta):
            bad(f'{kind} {name}: the launches cover {tb.size} records ({clock_tag(tb[0]) if tb.size else "-"} .. '
                f'{clock_tag(tb[-1]) if tb.size else "-"}), the straight run {ta.size} '
                f'({clock_tag(ta[0])} .. {clock_tag(ta[-1])})')
            continue
        xb = np.concatenate(parts, axis=0)
        same = xa.tobytes() == xb.tobytes()
        if not same:
            bad(f'{kind} {name}: max|diff| = {np.nanmax(np.abs(xa - xb)):.3e}')
        else:
            print(f'  {kind} {name:6s}: {ta.size} records {clock_tag(ta[0])} .. {clock_tag(ta[-1])} = '
                  + ' + '.join(str(t.size) for t in times) + ' over the launches: bitwise equal')
finish(ok, 'V9')
