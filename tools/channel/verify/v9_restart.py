#!/usr/bin/env python3
"""V9 restart exactness: an uninterrupted run vs the same run split into two launches
(checkpoint + resume). Compares, bitwise, every array of every store in the newest checkpoint of
each restart folder (both at the same model time), and the float64 snapshots of the resumed
launch (out_snap_r<tag>/) against the same times in the uninterrupted run's out_snap/.

    python3 v9_restart.py <straight_run_dir> <split_run_dir>
(each run dir has restart/ with restart.latest; PASS = all bitwise equal)
"""
import argparse
import glob
import json
import os

import numpy as np

from chan_common import read_field, verdict
from zarr_np import list_arrays, read_array

ap = argparse.ArgumentParser()
ap.add_argument('straight')
ap.add_argument('split')
a = ap.parse_args()


def latest(run):
    rd = os.path.join(run, 'restart')
    with open(os.path.join(rd, 'restart.latest')) as f:
        return os.path.join(rd, f.read().split()[0])


ca, cb = latest(a.straight), latest(a.split)
print(f'V9 checkpoints: {ca}  vs  {cb}')
ok = os.path.basename(ca) == os.path.basename(cb)
print(f'  same checkpoint time tag: {os.path.basename(ca)} / {os.path.basename(cb)}  {verdict(ok)}')
nst = narr = ndiff = 0
for sa in sorted(glob.glob(os.path.join(ca, '*.zarr'))):
    sb = os.path.join(cb, os.path.basename(sa))
    nst += 1
    if not os.path.isdir(sb):
        print(f'  missing in split run: {os.path.basename(sa)}'); ok = False; continue
    for name in list_arrays(sa):
        xa, xb = read_array(sa, name), read_array(sb, name)
        narr += 1
        if xa.shape != xb.shape or xa.tobytes() != xb.tobytes():
            ndiff += 1; ok = False
            dm = np.nanmax(np.abs(xa.astype(float) - xb.astype(float))) if xa.shape == xb.shape else np.inf
            print(f'  DIFF {os.path.basename(sa)}/{name}: max|diff| = {dm:.3e}')
print(f'  {nst} stores, {narr} arrays compared bitwise, {ndiff} differ')
ja = json.load(open(os.path.join(ca, 'checkpoint.json')))
jb = json.load(open(os.path.join(cb, 'checkpoint.json')))
print(f'  checkpoint.json straight: { {k: ja[k] for k in ja if k != "fields"} }')
print(f'  checkpoint.json split   : { {k: jb[k] for k in jb if k != "fields"} }')
seg = sorted(glob.glob(os.path.join(a.split, 'out_snap_r*')))
if seg:
    for name in ('ssh', 'temp', 'u', 'v', 'w', 'zeta'):
        xb, tb, _, _ = read_field(seg[-1], name)
        xa, ta, _, _ = read_field(os.path.join(a.straight, 'out_snap'), name)
        idx = [int(np.where(ta == t)[0][0]) for t in tb]
        same = np.array_equal(xa[idx], xb, equal_nan=True)
        ok &= same
        print(f'  snapshots {name:5s}: {len(tb)} records of {os.path.basename(seg[-1])} vs straight run: '
              f'{"bitwise equal" if same else "max|diff| = %.3e" % np.nanmax(np.abs(xa[idx] - xb))}')
else:
    print('  no out_snap_r* in the split run: snapshot comparison skipped')
print(f'V9 {verdict(ok)}')
