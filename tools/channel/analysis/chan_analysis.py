"""Diagnostics of the channel toy-setup runs: the library behind analyse_run.py,
noise_baseline.py and compare_runs.py.

Inputs of a run folder (written by src/drivers/fesom_channel.F90, docs/agents/channel.md):
run_config.txt and run_config_r<tag>.txt (one per launch), out_means[_r<tag>]/ (yearly float64
moments), out_snap[_r<tag>]/ (5-daily snapshots), fesom.mesh.diag.zarr. A mesh folder without a run
(nod2d.out, elem2d.out, edges.out, nlvls.out, meta.txt) serves the noise baseline.

Pure functions (tested in tests/): weighted_mean, select_window, variance, eke, conversion_rates,
wrap_lon, Bins, band_mask, bin_mean, region_mean, neighbour_weights, residual, affine_residual,
noise_profiles, eddy_fields, parse_meta, region masks, config checks.

Conventions
- Longitudes are wrapped into [0, L) with the run's own period L (grid.cyclic_deg).
- The latitude band of every profile excludes the two relaxation zones: a point counts when its
  latitude distance to BOTH walls (grid.lat_s, grid.lat_n) is at least relax.width_deg, i.e. where
  the relaxation rate is exactly 0.
- Profiles are area-weighted bin means over that band, 0.25-deg longitude bins; nodes weigh with
  their nodal area at the level (fesom.mesh.diag.zarr nod_area), elements with elem_area.
- Std = sqrt(Var), Var = <x^2> - <x>^2 of the moments combined over the window (weights = days).
"""
import datetime
import glob
import json
import os
import re
import subprocess
import sys

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'verify'))
import chan_common as cc                       # noqa: E402  (per-store time decoding, run_config)
from zarr_np import read_array, read_attrs     # noqa: E402

G = 9.81                    # src/params/mod_constants.F90:23
R_EARTH = 6367500.0         # FESOM3 r_earth (run_config ic.r_earth)
DAY = cc.DAY
YEAR = cc.YEAR
TOL_T = 0.5                 # [s] tolerance when comparing absolute times
SEG_FILE = re.compile(r'^run_config(?:_r(\d{4}\.\d{3}\.\d{5}))?\.txt$')
# run_config keys that may differ between the launches of ONE run
# (run.git is checked separately: find_segments refuses launches of other commits unless allowed)
SEGMENT_FREE_PREFIX = ('run.', 'out.')
SEGMENT_FREE_KEYS = ('time.start_clock', 'time.nsteps', 'grid.cyclic_source')
# run_config keys that may differ between the runs of a comparison without being declared
# (grid.cyclic_source: which partition namelists gave the period, provenance only)
COMPARE_FREE_PREFIX = ('run.', 'out.', 'mesh.')
COMPARE_FREE_KEYS = ('time.nsteps', 'time.run_length', 'grid.cyclic_source')
EDGE_TOL = 1e-7             # [bin widths] a point this close to a bin edge counts as on it
MASK_TOL = 1e-9             # [deg] slack of the fine / coarse region limits (stored coordinates: +-1e-14)
FLAT_LOG_H = 0.1            # |log(h_coarse / h_fine)| below this: no power law in h (constant expectation)
WALL_TOL = 1e-6             # [deg] walls of a --regions-from mesh vs the run's grid.lat_s / lat_n
# shorthand names for compare_runs.py --vary
VARY_ALIASES = {
    'momadv': ('phys.momadv_opt',),
    'cyclic': ('grid.cyclic_deg', 'ic.pert_period_deg'),
    'dt': ('time.dt', 'time.step_per_day'),
    'ale': ('phys.which_ale',),
}
MOMENTS_NODE3_LAYER = ('temp', 'temp2', 'wmid', 'twmid', 'zeta', 'zeta2')
MOMENTS_NODE3_LEVEL = ('w', 'w2')
MOMENTS_ELEM3 = ('u', 'v', 'u2', 'v2')
MOMENTS_NODE2 = ('ssh', 'ssh2')
ALL_MOMENTS = MOMENTS_NODE2 + MOMENTS_NODE3_LAYER + MOMENTS_NODE3_LEVEL + MOMENTS_ELEM3


class AnalysisError(Exception):
    """A run or a mesh that the analysis refuses (message says why)."""


# ----------------------------------------------------------------------------------------------
# moments
# ----------------------------------------------------------------------------------------------
def weighted_mean(data, weights):
    """sum_i w_i data[i] / sum_i w_i over the leading axis (records)."""
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or w.size != data.shape[0] or np.any(w < 0) or w.sum() <= 0:
        raise ValueError(f'weights {w} do not fit {data.shape[0]} records')
    return np.tensordot(w, np.asarray(data, dtype=np.float64), axes=1) / w.sum()


def variance(m1, m2):
    """Var = m2 - m1^2 from the first and second moments. Returns (var clipped at 0, number of
    negative values before clipping, largest -var/m2 among them: roundoff is ~1e-15, more means the
    moments were not accumulated in float64)."""
    m1 = np.asarray(m1, dtype=np.float64)
    m2 = np.asarray(m2, dtype=np.float64)
    var = m2 - m1 * m1
    neg = var < 0
    nneg = int(np.count_nonzero(neg))
    worst = 0.0
    if nneg:
        with np.errstate(invalid='ignore', divide='ignore'):
            rel = -var[neg] / np.abs(m2[neg])
        rel = rel[np.isfinite(rel)]
        worst = float(rel.max()) if rel.size else float('inf')
    return np.where(neg, 0.0, var), nneg, worst


def eke(var_u, var_v):
    """eddy kinetic energy 0.5 (Var u + Var v) [m2/s2]"""
    return 0.5 * (np.asarray(var_u) + np.asarray(var_v))


def conversion_rates(tw, t, wmid, g, rho0, alpha, tref):
    """APE -> KE conversion rates [W/m3] from the moments <T w_mid>, <T>, <w_mid>;
    linear EOS rho - rho0 = -rho0 alpha (T - Tref), so -g rho' w = g rho0 alpha (T - Tref) w:
      R_eddy = g rho0 alpha (<T w> - <T><w>)      (the eddy correlation only)
      R_ref  = g rho0 alpha (<T w> - Tref <w>)    (rho' relative to the constant reference, DW15 L211-212)
      R_diff = R_ref - R_eddy = g rho0 alpha (<T> - Tref) <w>   (the mean-flow part)
    """
    c = g * rho0 * alpha
    r_eddy = c * (tw - t * wmid)
    r_ref = c * (tw - tref * wmid)
    return r_eddy, r_ref, r_ref - r_eddy


# ----------------------------------------------------------------------------------------------
# averaging window
# ----------------------------------------------------------------------------------------------
def parse_years(spec):
    """'2-5' -> (2, 5); '1' -> (1, 1)"""
    m = re.fullmatch(r'\s*(\d+)\s*(?:-\s*(\d+))?\s*', str(spec))
    if not m:
        raise ValueError(f'years "{spec}": expected N or N-M')
    y0 = int(m.group(1))
    y1 = int(m.group(2)) if m.group(2) else y0
    if y0 < 1 or y1 < y0:
        raise ValueError(f'years "{spec}": need 1 <= first <= last')
    return y0, y1


def select_window(t_start, t_end, y0, y1, allow_partial=False):
    """Records (periods [t_start, t_end], absolute s) inside the model years y0..y1.
    Returns (indices, weights in days, covered days). A record that straddles a window edge, two
    records that overlap, or a window that the records do not cover completely (unless
    allow_partial) raise AnalysisError."""
    t_start = np.asarray(t_start, dtype=np.float64)
    t_end = np.asarray(t_end, dtype=np.float64)
    w0, w1 = (y0 - 1) * YEAR, y1 * YEAR
    idx = []
    for i, (a, b) in enumerate(zip(t_start, t_end)):
        if b <= w0 + TOL_T or a >= w1 - TOL_T:
            continue
        if a < w0 - TOL_T or b > w1 + TOL_T:
            raise AnalysisError(f'record {cc.clock_tag(a)}..{cc.clock_tag(b)} straddles the window '
                                f'years {y0}-{y1}')
        idx.append(i)
    if not idx:
        raise AnalysisError(f'no record in the window years {y0}-{y1} (records end at '
                            f'{[cc.clock_tag(b) for b in t_end]})')
    idx = np.array(sorted(idx, key=lambda i: t_start[i]))
    a, b = t_start[idx], t_end[idx]
    if np.any(a[1:] < b[:-1] - TOL_T):
        raise AnalysisError('overlapping records in the window')
    days = (b - a) / DAY
    covered = float(days.sum())
    want = (w1 - w0) / DAY
    if covered < want - TOL_T / DAY and not allow_partial:
        raise AnalysisError(f'window years {y0}-{y1} covered for {covered:g} of {want:g} days '
                            f'(missing records; --allow-partial-window accepts it)')
    return idx, days, covered


# ----------------------------------------------------------------------------------------------
# geometry
# ----------------------------------------------------------------------------------------------
def wrap_lon(lon, period):
    """longitudes into [0, period)"""
    x = np.mod(np.asarray(lon, dtype=np.float64), period)
    x = np.where(x >= period, x - period, x)        # np.mod(-1e-17, P) == P in floating point
    return np.where(x < 0, 0.0, x)


def wrap_diff(d, period):
    """differences into [-period/2, period/2)"""
    return np.mod(np.asarray(d, dtype=np.float64) + 0.5 * period, period) - 0.5 * period


class Bins:
    """Bins of width `width` over [x0, x1) (longitudes: x0 = 0, x1 = period, wrapped; latitudes:
    not wrapped). The last bin is narrower when the range is not a whole number of bins.
    A point within EDGE_TOL bin widths of an edge counts as on the edge and goes into the bin east
    (north) of it: mesh columns that lie on the 0.25-deg edges (all of uni_q4, every third uni_q12
    column, the ORCA025 nodes of the meshom meshes) are stored with a +-1e-14 roundoff and would
    otherwise fall into either bin at random."""

    def __init__(self, x0, x1, width=0.25, period=None):
        self.x0, self.x1, self.width, self.period = float(x0), float(x1), float(width), period
        n = int(round((x1 - x0) / width))
        if abs(n * width - (x1 - x0)) > 1e-9 * max(1.0, abs(x1 - x0)):
            n = int(np.ceil((x1 - x0) / width))
        self.n = n
        self.edges = np.minimum(x0 + np.arange(n + 1) * width, x1)
        self.centres = 0.5 * (self.edges[:-1] + self.edges[1:])

    def index(self, x):
        """bin index of every point, -1 outside [x0, x1)"""
        x = np.asarray(x, dtype=np.float64)
        if self.period is not None:
            x = self.x0 + wrap_lon(x - self.x0, self.period)
        q = (x - self.x0) / self.width
        qr = np.round(q)
        q = np.where(np.abs(q - qr) < EDGE_TOL, qr, q)
        i = np.floor(q).astype(np.int64)
        if self.period is not None:
            i = np.mod(i, self.n)                     # the edge at the period is the edge at 0
            return i
        out = (i < 0) | (x >= self.x1) | (i >= self.n)
        i = np.minimum(i, self.n - 1)
        i[out] = -1
        return i


def band_mask(lat, lat_s, lat_n, width):
    """True outside both relaxation zones: latitude distance to each wall >= width (relaxation
    rate exactly 0 there; a relative slack of 1e-9 absorbs the roundoff of the stored latitudes)."""
    lat = np.asarray(lat, dtype=np.float64)
    tol = 1e-9 * max(1.0, width)
    return (lat - lat_s >= width - tol) & (lat_n - lat >= width - tol)


def bin_mean(values, weights, idx, nbins):
    """Weighted mean per bin of values[..., n]; points with idx < 0, weight 0 or a non-finite value
    do not count; a bin without weight is NaN. Returns (..., nbins)."""
    v = np.asarray(values, dtype=np.float64)
    lead = v.shape[:-1]
    v2 = v.reshape(-1, v.shape[-1])
    w = np.asarray(weights, dtype=np.float64)
    w2 = np.broadcast_to(w, v2.shape) if w.ndim == 1 else w.reshape(v2.shape)
    idx = np.asarray(idx)
    out = np.full((v2.shape[0], nbins), np.nan)
    for r in range(v2.shape[0]):
        ok = (idx >= 0) & np.isfinite(v2[r]) & (w2[r] > 0)
        num = np.bincount(idx[ok], weights=v2[r, ok] * w2[r, ok], minlength=nbins)
        den = np.bincount(idx[ok], weights=w2[r, ok], minlength=nbins)
        good = den > 0
        out[r, good] = num[good] / den[good]
    return out.reshape(lead + (nbins,))


def region_mean(values, weights, mask):
    """Weighted mean over the points where mask is True (and the value finite) for values[..., n];
    NaN where nothing counts."""
    m = np.asarray(mask)
    idx = np.where(m, 0, -1)
    return bin_mean(values, weights, idx, 1)[..., 0]


# ----------------------------------------------------------------------------------------------
# mesh
# ----------------------------------------------------------------------------------------------
class Mesh:
    """Horizontal mesh plus vertical levels.
    lon, lat [deg] nodes (lon as stored, in [0, L) for the channel meshes, [-180, 180) for the band);
    elem (ne, 4) 0-based node ids, -1 in the 4th column of a triangle; elem_lon (wrapped into
    [0, L)), elem_lat: area centroids as FESOM3 computes them (mod_mesh_areas elem_center);
    elem_area [m2]; nod_area_lev (nl, n) [m2] nodal area per level (0 below the bottom: the
    model's nod_area); edges (nedge, 2) 0-based; nlev_nod, nlev_elem: number of levels; zbar (nl)
    [m, negative down]; period [deg]; source (text)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)
        self.n = self.lon.size
        self.ne = self.elem.shape[0]
        self.zmid = 0.5 * (self.zbar[:-1] + self.zbar[1:])
        self.nl = self.zbar.size

    @property
    def nod_area(self):
        return self.nod_area_lev[0]

    def flat_bottom(self):
        return np.all(self.nlev_nod == self.nlev_nod[0]) and np.all(self.nlev_elem == self.nlev_nod[0])


def _elem_geometry(lon, lat, elem, period, r_earth):
    """element area centroids, areas [m2] and kite weights (ne, 4), as src/mesh/mod_mesh_areas.F90:
    vertices unwrapped against the westmost vertex; quads split into (1,3,4) + (1,2,3); area =
    lon/lat area * cos(lat_centroid) * r_earth^2; vertex weights = kite shares of the area
    centroid, triangles 1/3."""
    tri = elem[:, 3] < 0
    e4 = np.where(tri[:, None], elem[:, [0, 1, 2, 0]], elem)
    ax = lon[e4].astype(np.float64)
    ay = lat[e4].astype(np.float64)
    amin = ax.min(axis=1, keepdims=True)
    ax = np.where(ax - amin >= period / 2, ax - period, ax)
    ax = np.where(ax - amin < -period / 2, ax + period, ax)
    s1 = np.abs((ax[:, 2] - ax[:, 3]) * (ay[:, 0] - ay[:, 3]) - (ay[:, 2] - ay[:, 3]) * (ax[:, 0] - ax[:, 3]))
    s2 = np.abs((ax[:, 2] - ax[:, 1]) * (ay[:, 0] - ay[:, 1]) - (ay[:, 2] - ay[:, 1]) * (ax[:, 0] - ax[:, 1]))
    cx = ((ax[:, 0] + ax[:, 2] + ax[:, 3]) * s1 + (ax[:, 0] + ax[:, 1] + ax[:, 2]) * s2) / (3 * (s1 + s2))
    cy = ((ay[:, 0] + ay[:, 2] + ay[:, 3]) * s1 + (ay[:, 0] + ay[:, 1] + ay[:, 2]) * s2) / (3 * (s1 + s2))
    sarea = 0.5 * (s1 + s2)
    area = sarea * np.cos(np.radians(cy)) * np.radians(1.0) ** 2 * r_earth ** 2
    dx = ax - cx[:, None]
    dy = ay - cy[:, None]
    t = np.abs(dx * np.roll(dy, -1, axis=1) - dy * np.roll(dx, -1, axis=1))       # 2 A(j, j+1, c)
    wk = 0.5 * (np.roll(t, 1, axis=1) + t) / t.sum(axis=1, keepdims=True)
    wk[tri] = np.array([1 / 3, 1 / 3, 1 / 3, 0.0])
    return wrap_lon(cx, period), cy, area, wk


def load_mesh_diag(store, period):
    """Mesh from a run's fesom.mesh.diag.zarr (the model's own areas and levels)."""
    def ra(n):
        return read_array(store, n)
    lon = ra('lon').astype(np.float64)
    lat = ra('lat').astype(np.float64)
    fn = ra('face_nodes').astype(np.int64).T - 1                     # (ne, 4), fill -1 -> -2
    fn[fn < 0] = -1
    edges = ra('edge_nodes').astype(np.int64).T - 1
    zbar = -np.abs(ra('nz').astype(np.float64))
    cx, cy, _, _ = _elem_geometry(lon, lat, fn, period, R_EARTH)
    return Mesh(lon=lon, lat=lat, elem=fn, elem_lon=cx, elem_lat=cy,
                elem_area=ra('elem_area').astype(np.float64),
                nod_area_lev=ra('nod_area').astype(np.float64), edges=edges,
                nlev_nod=ra('nlevels_nod2D').astype(np.int64), nlev_elem=ra('nlevels').astype(np.int64),
                zbar=zbar, period=float(period), source=f'diag {os.path.realpath(store)}')


def _read_table(fn, ncol, dtype):
    with open(fn) as f:
        first = f.readline().split()
        rest = np.array(f.read().split(), dtype=dtype)
    if len(first) == 1:                                   # a count line
        n = int(first[0])
    else:                                                 # no count line
        rest = np.concatenate([np.array(first, dtype=dtype), rest])
        n = rest.size // ncol
    if rest.size != n * ncol:
        raise AnalysisError(f'{fn}: {rest.size} values, expected {n} x {ncol}')
    return rest.reshape(n, ncol)


def read_zbar(mesh_dir):
    """level depths [m, negative] from zbar.txt (tools/channel/add_vertical.py)"""
    z = []
    with open(os.path.join(mesh_dir, 'zbar.txt')) as f:
        for line in f:
            s = line.split()
            if s and not s[0].startswith('#'):
                z.append(float(s[1]))
    return -np.abs(np.array(z))


def load_mesh_files(mesh_dir, period, r_earth=R_EARTH):
    """Mesh from the mesh files (nod2d.out, elem2d.out, edges.out, nlvls.out, zbar.txt), areas
    computed as the model computes them (checked against fesom.mesh.diag.zarr in the tests)."""
    nod = _read_table(os.path.join(mesh_dir, 'nod2d.out'), 4, np.float64)
    lon, lat = nod[:, 1].copy(), nod[:, 2].copy()
    el = _read_table(os.path.join(mesh_dir, 'elem2d.out'), 4, np.int64) - 1
    el[el[:, 3] == el[:, 0], 3] = -1                       # triangles stored as n1 n2 n3 n1
    edges = _read_table(os.path.join(mesh_dir, 'edges.out'), 2, np.int64) - 1
    nlev = np.loadtxt(os.path.join(mesh_dir, 'nlvls.out'), dtype=np.int64).ravel()
    zbar = read_zbar(mesh_dir)
    cx, cy, area, wk = _elem_geometry(lon, lat, el, period, r_earth)
    nod_area = np.zeros(lon.size)
    for k in range(4):
        ok = el[:, k] >= 0
        np.add.at(nod_area, el[ok, k], area[ok] * wk[ok, k])
    tri = el[:, 3] < 0
    e4 = np.where(tri[:, None], el[:, [0, 1, 2, 0]], el)
    nlev_elem = nlev[e4].min(axis=1)
    lev = np.arange(zbar.size)[:, None]
    nod_area_lev = np.where(lev < nlev[None, :] - 1, nod_area[None, :], 0.0)
    return Mesh(lon=lon, lat=lat, elem=el, elem_lon=cx, elem_lat=cy, elem_area=area,
                nod_area_lev=nod_area_lev, edges=edges, nlev_nod=nlev, nlev_elem=nlev_elem,
                zbar=zbar, period=float(period), source=f'files {os.path.realpath(mesh_dir)}',
                flag=nod[:, 3].astype(np.int64))


def mesh_cyclic_deg(mesh_dir):
    """cyclic_length of the mesh's partition namelists (ini_*/namelist.config); all must agree"""
    vals = set()
    for fn in glob.glob(os.path.join(mesh_dir, 'ini_*', 'namelist.config')):
        m = re.search(r'cyclic_length\s*=\s*([-+0-9.eEdD]+)', open(fn).read())
        if m:
            vals.add(float(m.group(1).replace('d', 'e').replace('D', 'e')))
    if len(vals) != 1:
        raise AnalysisError(f'{mesh_dir}: cyclic_length in ini_*/namelist.config: {sorted(vals) or "none"} '
                            f'(give --cyclic-deg)')
    return vals.pop()


def wall_latitudes(mesh):
    """median latitude of the wall-flagged nodes south / north of the middle (the driver's check)"""
    return _wall_lats(mesh.lat, mesh.flag)


def mesh_walls(mesh_dir):
    """wall latitudes (south, north) of a mesh folder, from nod2d.out as wall_latitudes"""
    fn = os.path.join(mesh_dir, 'nod2d.out')
    if not os.path.isfile(fn):
        raise AnalysisError(f'{mesh_dir}: no nod2d.out (needed to check its walls)')
    nod = _read_table(fn, 4, np.float64)
    return _wall_lats(nod[:, 2], nod[:, 3].astype(np.int64))


def _wall_lats(lat, flag):
    f = np.asarray(flag) == 1
    lat = np.asarray(lat, dtype=np.float64)
    mid = 0.5 * (lat.min() + lat.max())
    s, n = lat[f & (lat < mid)], lat[f & (lat > mid)]
    if s.size == 0 or n.size == 0:
        raise AnalysisError('no wall-flagged nodes on one side')
    return float(np.median(s)), float(np.median(n))


# ----------------------------------------------------------------------------------------------
# mesh description (meta.txt): fine part and transition strips
# ----------------------------------------------------------------------------------------------
_NUM = r'([-+]?\d+(?:\.\d*)?)'


def parse_meta(text):
    """What the mesh's meta.txt says about its resolution parts.
    kind: 'uniform' (tools/channel/make_channel_mesh.py), 'merid' (meshom frame, transitions along
    meridians: fine box in longitude), 'zonal' (meshom C1 / C2: fine part north or south of a latitude,
    a frame or a ladder strip between), 'unknown'. fine_lon / fine_lat: (a, b) or None; strips_lon /
    strips_lat: [(a, b), ...] the transition frames or strips; middles_lon / middles_lat: their middles."""
    out = dict(kind='unknown', fine_lon=None, fine_lat=None, strips_lon=[], strips_lat=[], middles_lon=[],
               middles_lat=[], name='')
    m = re.search(r'^name:\s*(\S+)', text, re.M)
    if m:
        out['name'] = m.group(1)
    if re.search(r'^mesh:\s*uniform', text, re.M):
        out['kind'] = 'uniform'
        return out
    m = re.search(rf'^fine box \([^)]*\):\s*{_NUM}\s*-\s*{_NUM}\s*E', text, re.M)
    if m:
        out['kind'] = 'merid'
        out['fine_lon'] = (float(m.group(1)), float(m.group(2)))
        m = re.search(rf'^frames \([^)]*\):\s*{_NUM}\s*-\s*{_NUM}\s*E\s+and\s+{_NUM}\s*-\s*{_NUM}\s*E', text, re.M)
        if not m:
            raise AnalysisError('meta.txt: a fine box but no "frames (...): a - b E and c - d E" line')
        out['strips_lon'] = [(float(m.group(1)), float(m.group(2))), (float(m.group(3)), float(m.group(4)))]
        m = re.search(rf'transition middles\s+{_NUM}\s*E\s+and\s+{_NUM}\s*E', text)
        if m:
            out['middles_lon'] = [float(m.group(1)), float(m.group(2))]
        return out
    m = re.search(rf'^fine part \([^)]*\)\s+(north|south) of\s+{_NUM}\s*N;\s*(?:frame \([^)]*\)|ladder strip)\s*'
                  rf'{_NUM}\s*-\s*{_NUM}\s*N', text, re.M)
    if m:
        out['kind'] = 'zonal'
        x = float(m.group(2))
        out['fine_lat'] = (x, 90.0) if m.group(1) == 'north' else (-90.0, x)
        out['strips_lat'] = [(float(m.group(3)), float(m.group(4)))]
        m = re.search(rf'(?:transition|strip) middle\s+{_NUM}\s*N', text)
        if m:
            out['middles_lat'] = [float(m.group(1))]
    return out


def read_meta(mesh_dir):
    fn = os.path.join(mesh_dir, 'meta.txt')
    if not os.path.exists(fn):
        return dict(kind='unknown', fine_lon=None, fine_lat=None, strips_lon=[], strips_lat=[], middles_lon=[],
                    middles_lat=[], name=os.path.basename(os.path.normpath(mesh_dir)), text='')
    text = open(fn).read()
    d = parse_meta(text)
    d['text'] = text
    return d


def fine_mask(lon_w, lat, meta, band, margin=1.0, fine_lon=None, fine_lat=None):
    """True in the uniform fine part, inside the band: uniform meshes everywhere; meshom meshes the
    fine box (meta.txt) shrunk by `margin` deg on each side that borders a frame, so the residual
    stencil and the adjustment next to the frame stay out. fine_lon / fine_lat override meta."""
    flon, flat = fine_limits(meta, fine_lon, fine_lat)
    m = band.copy()
    t = MASK_TOL
    if flon is not None:
        m &= (lon_w >= flon[0] + margin - t) & (lon_w <= flon[1] - margin + t)
    if flat is not None:
        lo = flat[0] + margin if flat[0] > -90 else -90.0
        hi = flat[1] - margin if flat[1] < 90 else 90.0
        m &= (lat >= lo - t) & (lat <= hi + t)
    if not np.any(m):
        raise AnalysisError('the fine part (with its margin) holds no point of the band')
    return m


def fine_limits(meta, fine_lon=None, fine_lat=None):
    """(lon limits, lat limits) of the fine part before the margin; overrides first"""
    flon = fine_lon if fine_lon is not None else meta.get('fine_lon')
    flat = fine_lat if fine_lat is not None else meta.get('fine_lat')
    if fine_lon is None and fine_lat is None and meta.get('kind') == 'unknown':
        raise AnalysisError('the mesh has no meta.txt that names its fine part: give --fine-lon/--fine-lat')
    return (tuple(flon) if flon is not None else None), (tuple(flat) if flat is not None else None)


def coarse_limits(meta, margin=1.0):
    """text of the coarse part's definition (outside the frames by the margin); 'none' if no frames"""
    k = meta.get('kind')
    if k == 'merid':
        lo = min(a for a, _ in meta['strips_lon']) - margin
        hi = max(b for _, b in meta['strips_lon']) + margin
        return f'lon outside ({lo:g}, {hi:g})'
    if k == 'zonal':
        a, b = meta['strips_lat'][0]
        return f'lat <= {a - margin:g}' if meta['fine_lat'][0] > -90 else f'lat >= {b + margin:g}'
    return 'none'


def regions_def(meta, margin=1.0, fine_lon=None, fine_lat=None):
    """the definition of the fine and coarse parts (no point counts): equal text = same regions"""
    flon, flat = fine_limits(meta, fine_lon, fine_lat)
    return f'fine lon {flon} lat {flat}; coarse {coarse_limits(meta, margin)}; margin {margin:g}'


def coarse_mask(lon_w, lat, meta, band, margin=1.0):
    """True in the coarse part (meshom meshes: outside the fine box and the frames, by `margin`,
    points on the limit included); None for a uniform or unknown mesh."""
    k = meta.get('kind')
    t = MASK_TOL
    if k == 'merid':
        lo = min(a for a, _ in meta['strips_lon']) - margin
        hi = max(b for _, b in meta['strips_lon']) + margin
        return band & ((lon_w <= lo + t) | (lon_w >= hi - t))
    if k == 'zonal':
        a, b = meta['strips_lat'][0]
        if meta['fine_lat'][0] > -90:                       # fine north: coarse south of the frame
            return band & (lat <= a - margin + t)
        return band & (lat >= b + margin - t)
    return None


def frames_mask(band, fine, coarse):
    """the transition frames with their margins: band points neither fine nor coarse; None on a
    mesh without frames"""
    if coarse is None:
        return None
    return band & ~fine & ~coarse


# ----------------------------------------------------------------------------------------------
# grid-scale noise (node value minus the area-weighted mean of its edge neighbours)
# ----------------------------------------------------------------------------------------------
def neighbour_weights(edges, area, n):
    """W (n x n, CSR): W[i, j] = area_j / sum of the areas of i's edge neighbours."""
    e = np.asarray(edges)
    rows = np.concatenate([e[:, 0], e[:, 1]])
    cols = np.concatenate([e[:, 1], e[:, 0]])
    W = sp.csr_matrix((np.asarray(area, dtype=np.float64)[cols], (rows, cols)), shape=(n, n))
    W.sum_duplicates()
    s = np.asarray(W.sum(axis=1)).ravel()
    if np.any(s <= 0):
        raise AnalysisError(f'{int(np.count_nonzero(s <= 0))} nodes without a neighbour of positive area')
    return sp.diags(1.0 / s) @ W


def residual(W, f):
    """f - W f: the node value minus the area-weighted mean of its edge neighbours, for f[..., n]."""
    f = np.asarray(f, dtype=np.float64)
    lead = f.shape[:-1]
    f2 = f.reshape(-1, f.shape[-1])
    r = f2 - (W @ f2.T).T
    return r.reshape(lead + (f.shape[-1],))


def affine_residual(W, coord, period=None):
    """residual(W, coord) computed from the neighbour differences (coord_j - coord_i), wrapped with
    `period` when given: the residual of the field f = coord, which is affine but not periodic in
    longitude (f - W f = -sum_j W_ij (f_j - f_i))."""
    C = W.tocoo()
    d = np.asarray(coord, dtype=np.float64)[C.col] - np.asarray(coord, dtype=np.float64)[C.row]
    if period is not None:
        d = wrap_diff(d, period)
    return -np.bincount(C.row, weights=C.data * d, minlength=W.shape[0])


def neighbour_distance(W, lon, lat, period, r_earth=R_EARTH):
    """h_i = area-weighted mean distance [m] from node i to its edge neighbours (local metric)"""
    C = W.tocoo()
    dlon = np.radians(wrap_diff(lon[C.col] - lon[C.row], period))
    phim = np.radians(0.5 * (lat[C.col] + lat[C.row]))
    dist = r_earth * np.hypot(np.cos(phim) * dlon, np.radians(lat[C.col] - lat[C.row]))
    return np.bincount(C.row, weights=C.data * dist, minlength=W.shape[0])


def first_order_operator(W, lon, lat, period, r_earth=R_EARTH):
    """G (n x n, CSR): (G f)_i = -d_i . grad f_i, the first-order part of the residual f - W f that an
    asymmetric neighbour stencil gives a smooth field. d_i = sum_j W_ij e_ij is the offset of the
    area-weighted neighbour centroid, grad f_i the least-squares fit of f_j - f_i = e_ij . grad with the
    weights W_ij (e_ij in metres, the local metric of neighbour_distance). Equal to the residual for an
    affine field, 0 on a symmetric stencil; a node whose neighbours are collinear gets 0."""
    C = W.tocoo()
    i, j, w = C.row, C.col, C.data
    n = W.shape[0]
    lon, lat = np.asarray(lon, dtype=np.float64), np.asarray(lat, dtype=np.float64)
    ex = r_earth * np.cos(np.radians(0.5 * (lat[i] + lat[j]))) * np.radians(wrap_diff(lon[j] - lon[i], period))
    ey = r_earth * np.radians(lat[j] - lat[i])
    sxx, sxy, syy = (np.bincount(i, weights=w * a * b, minlength=n) for a, b in ((ex, ex), (ex, ey), (ey, ey)))
    dx, dy = np.bincount(i, weights=w * ex, minlength=n), np.bincount(i, weights=w * ey, minlength=n)
    det = sxx * syy - sxy * sxy
    ok = det > 1e-12 * sxx * syy
    with np.errstate(invalid='ignore', divide='ignore'):
        ax = np.where(ok, (syy * dx - sxy * dy) / det, 0.0)              # a = M^-1 d
        ay = np.where(ok, (sxx * dy - sxy * dx) / det, 0.0)
    c = w * (ax[i] * ex + ay[i] * ey)                                    # (G f)_i = -sum_j c_ij (f_j - f_i)
    G = sp.diags(np.bincount(i, weights=c, minlength=n)) - sp.csr_matrix((c, (i, j)), shape=(n, n))
    return G.tocsr()


def apply_rows(A, f):
    """A f along the last axis of f[..., n] (A sparse n x n)"""
    f = np.asarray(f, dtype=np.float64)
    f2 = f.reshape(-1, f.shape[-1])
    return (A @ f2.T).T.reshape(f.shape)


def noise_profiles(f, W, weights, idx, nbins, fine, G=None):
    """The grid-scale noise measure of a field f[(q,) nlev, n] (q: an optional leading axis of
    quadrature components, combined as the mean of their squares).
    Returns a dict of arrays (nlev, nbins) / (nlev,):
      rms_resid  RMS of the residual per bin
      rms_field_fine, rms_resid_fine   RMS of the field / of the residual in the fine part
      noise      rms_resid / rms_field_fine          (NaN where the divisor is 0)
      noise_rel  rms_resid / rms_resid_fine          (1 in the fine part; NaN where the divisor is 0)
    """
    f = np.asarray(f, dtype=np.float64)
    if f.ndim == 2:
        f = f[None]
    r = residual(W, f)
    g2 = None
    if G is not None:
        g = apply_rows(G, f)
        g2 = np.mean(g * g, axis=0)
    return noise_from_squares(np.mean(r * r, axis=0), np.mean(f * f, axis=0), weights, idx, nbins, fine, g2)


def noise_from_squares(r2, f2, weights, idx, nbins, fine, g2=None):
    """noise_profiles from the mean squares of the residual r2 and of the field f2 (nlev, n), e.g.
    averaged over snapshots (the RMS over time); with g2 (mean square of first_order_operator f) also
    noise_geom = RMS of the stencil-geometry part / field RMS in the bin"""
    rms_resid = np.sqrt(bin_mean(r2, weights, idx, nbins))
    rms_field_fine = np.sqrt(region_mean(f2, weights, fine))
    rms_resid_fine = np.sqrt(region_mean(r2, weights, fine))
    rms_field_bin = np.sqrt(bin_mean(f2, weights, idx, nbins))
    out = dict(rms_resid=rms_resid, rms_field_fine=rms_field_fine, rms_resid_fine=rms_resid_fine,
               noise=safe_ratio(rms_resid, rms_field_fine[:, None]),
               noise_rel=safe_ratio(rms_resid, rms_resid_fine[:, None]),
               noise_local=safe_ratio(rms_resid, rms_field_bin))
    if g2 is not None:
        out['noise_geom'] = safe_ratio(np.sqrt(bin_mean(g2, weights, idx, nbins)), rms_field_bin)
    return out


def bin_classes(idx, nbins, fine, coarse):
    """(fine bins, coarse bins, frame bins): bins whose points (idx >= 0) are all fine / all coarse /
    the other bins that hold points (the frames and their margins)"""
    ok = np.asarray(idx) >= 0
    n = np.bincount(idx[ok], minlength=nbins)
    nf = np.bincount(idx[ok & fine], minlength=nbins)
    nc = np.bincount(idx[ok & coarse], minlength=nbins) if coarse is not None else np.zeros(nbins, int)
    fb = (n > 0) & (nf == n)
    cb = (n > 0) & (nc == n)
    return fb, cb, (n > 0) & ~fb & ~cb


def plateau_expectation(noise, h, fine_bins, coarse_bins):
    """The noise a bin would have without a transition effect, from the run's own plateaus: the
    power law n(h) = n_f (h / h_f)^p through the medians (h_f, n_f) over the fine bins and (h_c, n_c)
    over the coarse bins (per level), evaluated at each bin's mean neighbour distance h. Without a
    coarse part (uniform mesh) the fine plateau n_f. When |log(h_c / h_f)| < FLAT_LOG_H (a uniform run
    measured over the strips of a transition mesh) p is undefined: the expectation is the mean of the two
    plateaus, p = NaN, flat = True. noise (..., nbins), h (nbins,).
    Returns dict(expect, excess = noise / expect, exponent p, n_fine, n_coarse, h_fine, h_coarse, flat)."""
    noise = np.asarray(noise, dtype=np.float64)
    h = np.asarray(h, dtype=np.float64)
    lead = noise.shape[:-1]
    nf = _nanmedian(noise[..., fine_bins])
    hf = _nanmedian(h[fine_bins])
    flat = False
    if coarse_bins is None or not np.any(coarse_bins):
        nc = np.full(lead, np.nan)
        hc = np.nan
        p = np.full(lead, np.nan)
        expect = np.broadcast_to(nf[..., None], noise.shape).copy()
    else:
        nc = _nanmedian(noise[..., coarse_bins])
        hc = _nanmedian(h[coarse_bins])
        with np.errstate(invalid='ignore', divide='ignore'):
            flat = bool(hf > 0 and hc > 0 and abs(np.log(hc / hf)) < FLAT_LOG_H)
            if flat:
                p = np.full(lead, np.nan)
                expect = np.broadcast_to(0.5 * (nf + nc)[..., None], noise.shape).copy()
            else:
                p = np.where((nf > 0) & (nc > 0), np.log(nc / nf) / np.log(hc / hf), np.nan)
                expect = nf[..., None] * (h / hf) ** p[..., None]
    return dict(expect=expect, excess=safe_ratio(noise, expect), exponent=p, n_fine=nf, n_coarse=nc,
                h_fine=hf, h_coarse=hc, flat=flat)


def _nanmedian(x):
    """median over the last axis ignoring NaN; NaN (no warning) where nothing is finite"""
    x = np.asarray(x, dtype=np.float64)
    if x.shape[-1] == 0:
        return np.full(x.shape[:-1], np.nan)
    ok = np.isfinite(x).any(axis=-1)
    out = np.full(x.shape[:-1], np.nan)
    if np.any(ok):
        out[ok] = np.nanmedian(x[ok], axis=-1)
    return out


def reference_expectation(h, ref_points):
    """The noise uniform meshes of the same scheme give at resolution h: the power law through the
    reference points [(h_k, n_k)] (uniform runs: mean neighbour distance, fine plateau), piecewise
    between neighbouring points and extended with the end segments; points that share an h (relative
    1e-9) are averaged, non-finite or non-positive ones dropped; one point: a constant; none: NaN."""
    h = np.asarray(h, dtype=np.float64)
    groups = []
    for a, b in sorted((float(a), float(b)) for a, b in ref_points
                       if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0):
        if groups and a - groups[-1][0][0] <= 1e-9 * a:
            groups[-1][0].append(a)
            groups[-1][1].append(b)
        else:
            groups.append(([a], [b]))
    pts = [(float(np.mean(x)), float(np.mean(y))) for x, y in groups]
    if not pts:
        return np.full(h.shape, np.nan)
    if len(pts) == 1:
        return np.full(h.shape, pts[0][1])
    hs = np.log([p[0] for p in pts])
    ns = np.log([p[1] for p in pts])
    with np.errstate(invalid='ignore', divide='ignore'):
        x = np.log(h)
    k = np.clip(np.searchsorted(hs, x) - 1, 0, len(pts) - 2)
    slope = (ns[k + 1] - ns[k]) / (hs[k + 1] - hs[k])
    return np.exp(ns[k] + slope * (x - hs[k]))


def safe_ratio(a, b):
    """a / b with NaN (missing) where b is 0 or not finite: zero RMS is reported, never divided"""
    a = np.asarray(a, dtype=np.float64)
    b = np.broadcast_to(np.asarray(b, dtype=np.float64), a.shape)
    out = np.full(a.shape, np.nan)
    ok = np.isfinite(b) & (b > 0)
    out[ok] = a[ok] / b[ok]
    return out


def eddy_fields(lon, lat, period, lat_mid, wavelength_deg=4.0):
    """Smooth analytic fields of the eddy scale: the four quadrature products of cos/sin(2 pi k lon/L)
    and cos/sin(2 pi (lat - lat_mid)/lam), k = round(L / wavelength) waves per period, lam =
    (L/k) cos(lat_mid) deg (isotropic). The mean of their squares is 1/4 everywhere, so their
    combined residual RMS does not depend on the phase. Returns (4, n), k, lam."""
    k = max(1, int(round(period / wavelength_deg)))
    lam = period / k * np.cos(np.radians(lat_mid))
    a = 2 * np.pi * k * np.asarray(lon) / period
    b = 2 * np.pi * (np.asarray(lat) - lat_mid) / lam
    return np.stack([np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a) * np.cos(b), np.sin(a) * np.sin(b)]), k, lam


def mesh_baseline(mesh, lat_s, lat_n, relax_width, meta, lon_bins, lat_bins, margin=1.0,
                  wavelength_deg=4.0, r_earth=R_EARTH, fine_lon=None, fine_lat=None):
    """The noise metric of analytic smooth fields on a mesh: the mesh's own baseline.
    - eddy: eddy_fields (quadrature set), normalised as the run's metric (noise, noise_rel);
    - affine_x = r_earth cos(lat_mid) lon (affine in longitude, through wrapped differences),
      affine_y = r_earth lat: residual / h_i (h_i = mean neighbour distance), i.e. the offset of the
      area-weighted neighbour centroid from the node along x / y in grid steps (0 on a mesh that is
      symmetric about every node); RMS per bin.
    Also h (mean neighbour distance, km) per bin. Returns a dict of 1-D profiles (lon and lat)."""
    lon_w = wrap_lon(mesh.lon, mesh.period)
    band = band_mask(mesh.lat, lat_s, lat_n, relax_width)
    fine = fine_mask(lon_w, mesh.lat, meta, band, margin, fine_lon, fine_lat)
    W = neighbour_weights(mesh.edges, mesh.nod_area, mesh.n)
    a = mesh.nod_area
    lat_mid = 0.5 * (lat_s + lat_n)
    ilon = np.where(band, lon_bins.index(lon_w), -1)
    ilat = np.where(band, lat_bins.index(mesh.lat), -1)
    h = neighbour_distance(W, mesh.lon, mesh.lat, mesh.period, r_earth)
    ef, k, lam = eddy_fields(mesh.lon, mesh.lat, mesh.period, lat_mid, wavelength_deg)
    out = dict(eddy_k=k, eddy_lam_deg=lam, fine_points=int(fine.sum()), band_points=int(band.sum()))
    for tag, idx, nb in (('lon', ilon, lon_bins.n), ('lat', ilat, lat_bins.n)):
        p = noise_profiles(ef[:, None, :], W, a, idx, nb, fine)
        out[f'eddy_noise_{tag}'] = p['noise'][0]
        out[f'eddy_noise_rel_{tag}'] = p['noise_rel'][0]
        out[f'h_km_{tag}'] = bin_mean(h, a, idx, nb) / 1e3
    out['eddy_rms_field_fine'] = float(p['rms_field_fine'][0])
    out['eddy_rms_resid_fine'] = float(p['rms_resid_fine'][0])
    rx = affine_residual(W, r_earth * np.cos(np.radians(lat_mid)) * np.radians(mesh.lon),
                         period=r_earth * np.cos(np.radians(lat_mid)) * np.radians(mesh.period))
    ry = affine_residual(W, r_earth * np.radians(mesh.lat))
    for name, r in (('affx', rx / h), ('affy', ry / h)):
        out[f'{name}_steps_lon'] = np.sqrt(bin_mean(r * r, a, ilon, lon_bins.n))
        out[f'{name}_steps_lat'] = np.sqrt(bin_mean(r * r, a, ilat, lat_bins.n))
        out[f'{name}_steps_fine'] = float(np.sqrt(region_mean(r * r, a, fine)))
        out[f'{name}_steps_max'] = float(np.max(np.abs(r[band])))
    out['h_km_fine'] = float(np.median(h[fine]) / 1e3)
    cm = coarse_mask(lon_w, mesh.lat, meta, band, margin)
    out['h_km_coarse'] = float(np.median(h[cm]) / 1e3) if cm is not None and cm.any() else float('nan')
    return out


# ----------------------------------------------------------------------------------------------
# run folders
# ----------------------------------------------------------------------------------------------
def run_path(run_dir, path):
    """a path from run_config: absolute as written, relative against the run folder (never the
    working directory)"""
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(run_dir, path))


def _resolve_out(run_dir, path):
    """an output folder named in run_config (relative: against the run folder); when the run folder
    moved, the same name inside it"""
    if path in (None, '', 'off'):
        return None
    path = run_path(run_dir, path)
    if os.path.isdir(path):
        return path
    alt = os.path.join(run_dir, os.path.basename(os.path.normpath(path)))
    if os.path.isdir(alt):
        return alt
    raise AnalysisError(f'output folder {path} not found (nor {alt})')


def _differs(ca, cb, free_prefix, free_keys, extra=()):
    d = cc.config_diff(ca, cb)
    out = []
    for k in d:
        if k.startswith(free_prefix) or k in free_keys:
            continue
        if any(k == x or (x.endswith('.') and k.startswith(x)) for x in extra):
            continue
        out.append(k)
    return out


def find_segments(run_dir, allow_mixed_git=False):
    """The launches of a run, in time order: [{config_file, cfg, tag, start, end, means, snap}].
    The first must be the cold start (run_config.txt), the others resumed launches whose tag equals
    their start clock; every launch must share the run_config of the first except run.*, out.*,
    time.start_clock, time.nsteps and grid.cyclic_source, and run.git unless allow_mixed_git (a
    resumed launch from another commit); a launch must start where the previous one ended or earlier
    (a launch that died is superseded from the next launch's start on)."""
    segs = []
    for fn in sorted(os.listdir(run_dir)):
        m = SEG_FILE.match(fn)
        if not m:
            continue
        cfg = cc.read_config(run_dir, fn)
        if 'mesh.path' in cfg:
            cfg['mesh.path'] = run_path(run_dir, cfg['mesh.path'])
        for k in ('out.namelist_means', 'out.namelist_snap'):     # read by chan_common.output_entries
            if cfg.get(k, 'built-in') != 'built-in':
                cfg[k] = run_path(run_dir, cfg[k])
        start = cc.segment_start_abs(cfg)
        end = start + int(cfg['time.nsteps']) * float(cfg['time.dt'])
        segs.append(dict(config_file=os.path.join(run_dir, fn), cfg=cfg, tag=m.group(1), start=start, end=end,
                         means=_resolve_out(run_dir, cfg.get('out.means')),
                         snap=_resolve_out(run_dir, cfg.get('out.snap'))))
    if not segs:
        raise AnalysisError(f'{run_dir}: no run_config*.txt')
    segs.sort(key=lambda s: s['start'])
    if segs[0]['tag'] is not None or segs[0]['cfg'].get('run.resumed', 'false') != 'false':
        raise AnalysisError(f'{run_dir}: the first launch is not the cold start run_config.txt')
    for k, s in enumerate(segs[1:], start=1):
        if s['tag'] != s['cfg']['run.segment_start']:
            raise AnalysisError(f'{s["config_file"]}: tag {s["tag"]} but run.segment_start {s["cfg"]["run.segment_start"]}')
        bad = _differs(segs[0]['cfg'], s['cfg'], SEGMENT_FREE_PREFIX, SEGMENT_FREE_KEYS)
        if not allow_mixed_git and s['cfg'].get('run.git') != segs[0]['cfg'].get('run.git'):
            bad.append('run.git')
        if bad:
            raise AnalysisError(f'{s["config_file"]} differs from run_config.txt in ' +
                                ', '.join(f'{x} ({segs[0]["cfg"].get(x)} vs {s["cfg"].get(x)})' for x in bad) +
                                ('; launches of another commit: --allow-mixed-git' if 'run.git' in bad else ''))
        prev = segs[k - 1]
        if s['start'] > prev['end'] + TOL_T:
            raise AnalysisError(f'gap between launches: {prev["cfg"]["run.segment_start"]} ends at '
                                f'{cc.clock_tag(prev["end"])}, the next starts at {s["tag"]}')
        if s['start'] <= prev['start'] + TOL_T:
            raise AnalysisError(f'two launches start at {s["tag"]}')
    for k, s in enumerate(segs):
        s['limit'] = segs[k + 1]['start'] if k + 1 < len(segs) else s['end']
    return segs


def _check_wet(name, data, mask, where):
    if mask is None:
        nbad = int(np.count_nonzero(~np.isfinite(data)))
    else:
        nbad = int(np.count_nonzero(~np.isfinite(data[:, mask])))
    if nbad:
        raise AnalysisError(f'{where}: {name} has {nbad} non-finite values at wet points')


def wet_mask(mesh, dims):
    """(nlev, nh) True where a field must hold a value (None for a 2-D field), from the mesh levels"""
    if len(dims) == 2:
        return None
    vdim, hdim = dims[1], dims[2]
    lev = mesh.nlev_nod if hdim == 'nod2' else mesh.nlev_elem
    nwet = lev - 1 if vdim == 'nz1' else lev
    nv = mesh.nl - 1 if vdim == 'nz1' else mesh.nl
    return np.arange(nv)[:, None] < nwet[None, :]


def read_field_records(segs, kind, name, mesh, ops=('mean',), want_float64=True, limit_records=None):
    """Every record of one output field over the launches of a run (kind 'means' or 'snap').
    Returns dict(data (nrec, ...), t_start, t_end (abs s), lon, lat, dims, stores, notes).
    Each launch must hold exactly the records its clock gives (chan_common.expected_times) up to the
    next launch's start (later records of a launch that died are dropped as superseded, with a note);
    the last launch may stop early (a note; the window check decides). Records must be finite at
    every wet point. want_float64: the stores must be float64 (moments)."""
    datas, t0s, t1s, stores, notes, rec_store = [], [], [], [], [], []
    lon = lat = dims = None
    for k, s in enumerate(segs):
        out_dir = s[kind]
        where = f'{s["config_file"]}'
        if out_dir is None:
            raise AnalysisError(f'{where}: the {kind} output is off')
        ent = cc.output_entries(s['cfg'], kind)
        if name not in ent:
            raise AnalysisError(f'{where}: {name} is not in the {kind} list ({sorted(ent)})')
        freq, unit, op, _ = ent[name]
        if op not in ops:
            raise AnalysisError(f'{where}: {name} has op {op}, expected {ops}')
        st = _stores_or_none(out_dir, name, k, segs, notes, kind)
        if not st:
            continue
        for p in st:
            dt = json.load(open(os.path.join(p, name, '.zarray')))['dtype']
            if want_float64 and np.dtype(dt) != np.float64:
                raise AnalysisError(f'{p}: {name} is {np.dtype(dt)}, the moments must be float64 (precision 8)')
        data, time, lo, la = cc.read_field(out_dir, name)
        rs = np.array([os.path.realpath(p) for p in st for _ in range(cc.decode_times(p).size)])
        if dims is None:
            dims = read_attrs(st[0], name).get('_ARRAY_DIMENSIONS', [])
            lon, lat = lo, la
        elif not (np.array_equal(lo, lon) and np.array_equal(la, lat)):
            raise AnalysisError(f'{out_dir}: {name} lon/lat differ from the first launch')
        exp = cc.expected_times(s['cfg'], freq, unit)
        exp = exp[exp <= s['limit'] + TOL_T]
        keep = time <= s['limit'] + TOL_T
        if np.any(~keep):
            notes.append(f'{name}: {int(np.count_nonzero(~keep))} records of the launch {s["cfg"]["run.segment_start"]} '
                         f'after the next launch start dropped (superseded)')
            data, time, rs = data[keep], time[keep], rs[keep]
        n = time.size
        if n > exp.size or not np.allclose(time, exp[:n], rtol=0, atol=TOL_T):
            raise AnalysisError(f'{out_dir}: {name} record times {[cc.clock_tag(t) for t in time[:5]]}... do not '
                                f'match the clock of the launch {[cc.clock_tag(t) for t in exp[:5]]}...')
        if n < exp.size:
            if k + 1 < len(segs):
                raise AnalysisError(f'{out_dir}: {name} has {n} of {exp.size} records before the next launch starts')
            notes.append(f'{name}: the last launch wrote {n} of {exp.size} records (stopped early)')
        _check_wet(name, data, wet_mask(mesh, dims), out_dir)
        starts = np.concatenate([[s['start']], exp[:-1]])[:n]
        datas.append(data)
        t0s.append(starts)
        t1s.append(time)
        rec_store.append(rs)
        stores.extend(os.path.realpath(p) for p in st)
    if not datas:
        raise AnalysisError(f'{name}: no {kind} store in any launch')
    return dict(data=np.concatenate(datas, axis=0), t_start=np.concatenate(t0s), t_end=np.concatenate(t1s),
                lon=lon, lat=lat, dims=dims, stores=stores, notes=notes, rec_store=np.concatenate(rec_store))


def _stores_or_none(out_dir, name, k, segs, notes, kind):
    """the stores of a field in the output folder of launch k; none in the last launch is a note (it
    has not written yet), none in an earlier launch a refusal"""
    try:
        return cc.field_stores(out_dir, name)
    except FileNotFoundError:
        s = segs[k]
        if k + 1 < len(segs):
            raise AnalysisError(f'{out_dir}: no {name} store, but a later launch exists (launch '
                                f'{s["cfg"]["run.segment_start"]} must have written its {kind} records)') from None
        notes.append(f'{name}: no store of the last launch {s["cfg"]["run.segment_start"]} in {out_dir} '
                     f'(not written yet)')
        return []


def snapshot_index(segs, name):
    """([(store path, record index in the store, absolute time)], notes) of every snapshot of a field
    over the launches (superseded records of a launch that died are skipped, with a note), checked
    against the clocks."""
    out, notes = [], []
    for k, s in enumerate(segs):
        if s['snap'] is None:
            raise AnalysisError(f'{s["config_file"]}: the snapshot output is off')
        ent = cc.output_entries(s['cfg'], 'snap')
        if name not in ent:
            raise AnalysisError(f'{s["config_file"]}: {name} is not in the snapshot list')
        freq, unit, _, _ = ent[name]
        exp = cc.expected_times(s['cfg'], freq, unit)
        exp = exp[exp <= s['limit'] + TOL_T]
        got, dropped = [], 0
        for p in _stores_or_none(s['snap'], name, k, segs, notes, 'snapshot'):
            t = cc.decode_times(p)
            got.extend((p, i, float(x)) for i, x in enumerate(t) if x <= s['limit'] + TOL_T)
            dropped += int(np.count_nonzero(t > s['limit'] + TOL_T))
        if dropped:
            notes.append(f'{name} snapshots: {dropped} of the launch {s["cfg"]["run.segment_start"]} after the next '
                         f'launch start dropped (superseded)')
        tt = np.array([g[2] for g in got])
        n = tt.size
        if n > exp.size or not np.allclose(tt, exp[:n], rtol=0, atol=TOL_T):
            raise AnalysisError(f'{s["snap"]}: {name} snapshot times do not match the launch clock')
        if n < exp.size and k + 1 < len(segs):
            raise AnalysisError(f'{s["snap"]}: {name} has {n} of {exp.size} snapshots before the next launch')
        out.extend(got)
    return out, notes


def read_record(store, name, i):
    """one time record of a (time, ...) array with time chunks of 1, without reading the rest"""
    apath = os.path.join(store, name)
    m = json.load(open(os.path.join(apath, '.zarray')))
    shape, chunks = m['shape'], m['chunks']
    if chunks[0] != 1 or list(chunks[1:]) != list(shape[1:]) or m.get('compressor') or m.get('filters'):
        a = read_array(store, name)[i].astype(np.float64)
    else:
        sep = m.get('dimension_separator', '.')
        fn = os.path.join(apath, sep.join([str(i)] + ['0'] * (len(shape) - 1)))
        a = np.fromfile(fn, dtype=np.dtype(m['dtype'])).reshape(shape[1:], order=m.get('order', 'C')).astype(np.float64)
    a[np.abs(a) > cc.FILL] = np.nan
    return a


# ----------------------------------------------------------------------------------------------
# provenance and comparisons
# ----------------------------------------------------------------------------------------------
def code_version():
    """git describe of the analysis code (read only); 'unknown' without git"""
    for git in ('git', '/sw/spack-levante/git-2.50.1-nrsgo3/bin/git'):
        try:
            r = subprocess.run([git, '-C', HERE, 'describe', '--always', '--dirty'], capture_output=True,
                               text=True, timeout=20)
            if r.returncode == 0:
                d = r.stdout.strip()
                st = subprocess.run([git, '-C', HERE, 'status', '--porcelain', '--', HERE], capture_output=True,
                                    text=True, timeout=20)
                if st.returncode == 0 and st.stdout.strip() and not d.endswith('-dirty'):
                    d += '+uncommitted(tools/channel/analysis)'
                return d
        except (OSError, subprocess.SubprocessError):
            continue
    return 'unknown'


def now_utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def config_text_to_dict(text):
    cfg = {}
    for line in text.splitlines():
        if '=' in line:
            k, v = line.split('=', 1)
            cfg[k.strip()] = v.strip()
    return cfg


def expand_vary(vary):
    """--vary names -> run_config keys (or prefixes ending in '.')"""
    out = []
    for v in vary:
        out.extend(VARY_ALIASES.get(v, (v,)))
    return tuple(out)


def comparison_problems(cfgs, labels, vary=()):
    """run_config keys in which runs differ from the first beyond run.*, out.*, mesh.*,
    time.nsteps, time.run_length and the declared `vary` keys: [(label, key, value0, value)]"""
    extra = expand_vary(vary)
    probs = []
    for lab, c in zip(labels[1:], cfgs[1:]):
        for k in _differs(cfgs[0], c, COMPARE_FREE_PREFIX, COMPARE_FREE_KEYS, extra):
            probs.append((lab, k, cfgs[0].get(k), c.get(k)))
    return probs
