"""Shared helpers of the channel tools (numpy only): mesh files, periodic wrap, Mercator rows,
the vertical grid of the channel toy setup.

Mesh directory (FESOM3 format, ids 1-based, ASCII):
  nod2d.out  : nod2D, then  id lon lat flag   (degrees; flag 1 = wall node)
  elem2d.out : elem2D, then 4 node ids per element (a triangle repeats its 1st vertex as
               the 4th); 3-column files are read too (4th := 1st)
  aux3d.out  : nl, then nl lines zbar (m, <= 0), then nod2D lines node depth (m, < 0)
fesom_ini writes the derived files DERIVED and dist_<NP>/ into the same folder and keeps
existing derived files (it does not overwrite them), so they must not exist before it runs
on a changed mesh.
"""
import glob
import math
import os
import subprocess

import numpy as np

R_EARTH = 6367500.0             # FESOM r_earth (m), src/params/mod_constants.F90
DERIVED = ('edges.out', 'edge_tri.out', 'edgenum.out', 'nlvls.out', 'elvls.out',
           'elvls_raw.out')

# Vertical grid of the channel toy setup: 24 layers, geometric thickness from
# DZ_TOP at the surface, summing to H_BOTTOM.
N_LAYERS = 24
DZ_TOP = 10.0
H_BOTTOM = 1600.0


def derived_present(d):
    """fesom_ini outputs present in mesh folder d (file names and dist_* folders)."""
    have = [f for f in DERIVED if os.path.exists(os.path.join(d, f))]
    have += sorted(os.path.basename(p) for p in glob.glob(os.path.join(d, 'dist_*')))
    return have


# ---------------------------------------------------------------- reading

def read_nodes(d):
    """(lon, lat, flag) of nod2d.out; stops unless the ids are 1..nod2D (the model's
    multi-rank reader uses the line number)."""
    with open(os.path.join(d, 'nod2d.out')) as f:
        n = int(f.readline())
        v = np.array(f.read().split(), dtype=float)
    if v.size != 4 * n:
        raise SystemExit('%s/nod2d.out: %d values for %d nodes (4 per line expected)'
                         % (d, v.size, n))
    v = v.reshape(n, 4)
    if not np.array_equal(v[:, 0], np.arange(1, n + 1)):
        raise SystemExit('%s/nod2d.out: node ids are not 1..%d' % (d, n))
    flag = v[:, 3]
    if not np.all(flag == np.round(flag)):
        raise SystemExit('%s/nod2d.out: non-integer flags' % d)
    return v[:, 1].copy(), v[:, 2].copy(), flag.astype(np.int64)


def read_elems(d):
    """(elem (elem2D, 4) 0-based, ncol) of elem2d.out; a 3-column file gets slot 4 = slot 1.
    Every line must have the column count of the first element line."""
    with open(os.path.join(d, 'elem2d.out')) as f:
        n = int(f.readline())
        lines = f.read().split('\n')
    lines = [s for s in lines if s.strip()]
    if len(lines) != n:
        raise SystemExit('%s/elem2d.out: %d element lines, %d in the header' % (d, len(lines), n))
    ncol = len(lines[0].split())
    if ncol not in (3, 4):
        raise SystemExit('%s/elem2d.out: %d columns (3 or 4 expected)' % (d, ncol))
    e = np.array(' '.join(lines).split(), dtype=np.int64)
    if e.size != ncol * n:
        raise SystemExit('%s/elem2d.out: not every line has %d columns' % (d, ncol))
    e = e.reshape(n, ncol) - 1
    if ncol == 3:
        e = np.hstack([e, e[:, :1]])
    return e, ncol


def read_aux3d(d, nod2d):
    """(zbar (nl,) made <= 0, depth (nod2D,) made < 0) of aux3d.out, as the model reads it
    (zbar negated when zbar(2) > 0, node depths negated when positive)."""
    with open(os.path.join(d, 'aux3d.out')) as f:
        tok = f.read().split()
    nl = int(tok[0])
    v = np.array(tok[1:], dtype=float)
    if v.size != nl + nod2d:
        raise SystemExit('%s/aux3d.out: %d values after nl, %d expected (nl + nod2D)'
                         % (d, v.size, nl + nod2d))
    zbar, depth = v[:nl].copy(), v[nl:].copy()
    if zbar[1] > 0:
        zbar = -zbar
    depth = np.where(depth > 0, -depth, depth)
    return zbar, depth


def read_ints(path):
    with open(path) as f:
        return np.array(f.read().split(), dtype=np.int64)


# ---------------------------------------------------------------- geometry

def wrap(d, L):
    """Longitude difference(s) d wrapped into [-L/2, L/2)."""
    return (np.asarray(d) + 0.5 * L) % L - 0.5 * L


def merc_y(lat_deg):
    """Mercator ordinate (radians) of latitude(s) in degrees."""
    return np.log(np.tan(0.25 * np.pi + 0.5 * np.radians(lat_deg)))


def merc_lat(y):
    """Latitude (degrees) of Mercator ordinate(s) y (radians): the Gudermannian."""
    return np.degrees(2.0 * np.arctan(np.exp(y)) - 0.5 * np.pi)


def element_xy(lon, lat, elem, L):
    """(x, y) of the 4 slots of every element, longitudes unwrapped relative to slot 1."""
    x = lon[elem]
    x = x[:, :1] + wrap(x - x[:, :1], L)
    return x, lat[elem]


def sides(elem):
    """Directed element sides slot k -> k+1 (4 -> 1); a triangle's degenerate side 4 -> 1
    is dropped. Returns (a, b, el, slot) flat arrays of the real sides."""
    a, b = elem, np.roll(elem, -1, axis=1)
    real = a != b
    el = np.broadcast_to(np.arange(len(elem))[:, None], elem.shape)
    sl = np.broadcast_to(np.arange(4)[None, :], elem.shape)
    return a[real], b[real], el[real], sl[real]


# ---------------------------------------------------------------- vertical

def geometric_ratio(n=N_LAYERS, dz0=DZ_TOP, h=H_BOTTOM):
    """r with dz0 * (r**n - 1) / (r - 1) == h (bisection, numpy only)."""
    f = lambda r: dz0 * (r ** n - 1.0) / (r - 1.0) - h
    lo, hi = 1.0 + 1e-12, 2.0
    if f(hi) < 0:
        raise SystemExit('geometric_ratio: no root below 2')
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def channel_zbar():
    """(zbar (N_LAYERS+1,) <= 0 rounded to 0.01 m with zbar[-1] = -H_BOTTOM exactly, r).
    Layer k (1-based) has thickness dz0 r**(k-1) before rounding."""
    r = geometric_ratio()
    k = np.arange(N_LAYERS + 1)
    z = DZ_TOP * (r ** k - 1.0) / (r - 1.0)
    z = np.round(z, 2)
    z[0], z[-1] = 0.0, H_BOTTOM
    return 0.0 - z, r              # 0.0 - z: +0.0 at the surface, not -0.0


# ---------------------------------------------------------------- provenance

def git_describe(path):
    """Short commit (+ '-dirty' if tools/channel has uncommitted changes) of the checkout
    that holds path, or 'unknown'. Read-only git."""
    gits = ['git', '/sw/spack-levante/git-2.50.1-nrsgo3/bin/git']
    here = os.path.dirname(os.path.abspath(path))
    for g in gits:
        try:
            c = subprocess.run([g, '-C', here, 'rev-parse', '--short', 'HEAD'],
                               capture_output=True, text=True, timeout=20)
            if c.returncode != 0:
                continue
            s = subprocess.run([g, '-C', here, 'status', '--porcelain', '--', '.'],
                               capture_output=True, text=True, timeout=20)
            dirty = '-dirty' if s.stdout.strip() else ''
            return c.stdout.strip() + dirty
        except (OSError, subprocess.SubprocessError):
            continue
    return 'unknown'


def km_per_deg():
    return R_EARTH * math.pi / 180.0 / 1000.0
