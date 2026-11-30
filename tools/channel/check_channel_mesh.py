#!/usr/bin/env python3
"""Periodic-aware checks of a zonal channel mesh for FESOM3 (numpy only). Exit status 1 on
any failure; the last line is "check_channel_mesh: PASS" or "... FAIL (<n>)".

Longitude differences are wrapped into [-L/2, L/2) with the period L = --cyclic-deg, as
FESOM3 does with cyclic_length (trim_cyclic). Checks:
  nodes     ids 1..nod2D, flags 0/1, longitudes within one period, no duplicate nodes
            (lon mod L, lat at 1e-7 deg), no unused node;
  elements  3 or 4 distinct vertices; clockwise (b1*c2 - b2*c1 < 0 for vertices 1-2-3, so
            neither fesom_ini nor the model flips one); convex (every corner turns
            clockwise; also fesom_ini's own quad test); area > 0; lon extent < L/4;
  edges     every edge in 1 or 2 elements, interior edges used in opposite directions
            (consistent orientation); every element has >= 2 neighbours (fesom_ini stops
            otherwise); <= 32 elements per node (MAX_ADJACENT); one connected piece;
            Euler characteristic V - E + F = 0 (an annulus);
  walls     the boundary edges form exactly two closed chains, each going once around the
            period, the southern one running west and the northern one east (walls on the
            outside of clockwise elements), holding the southernmost / northernmost node;
            every chain node within --wall-tol deg of its row (the most frequent latitude
            of the chain; default 0 = exactly on one row); flag 1 <=> node on a wall;
  lattice   (uniform quad lattice only: nod2D = distinct lons x distinct lats) counts as
            predicted for nx columns and ny rows: nodes nx*ny, elements nx*(ny-1), edges
            nx*(2ny-1), boundary edges 2nx; columns equally spaced over L; rows on the
            Mercator lattice with step dlon;
  aux3d.out (if present) --nl levels, zbar(1) = 0, strictly deeper, bottom -(--bottom) m,
            flat bottom (every node depth = the bottom level);
  fesom_ini outputs (if edgenum.out is present) edgenum.out counts, edges.out == element
            sides, interior edges first, boundary edges == the wall chains, edge_tri.out ==
            elements holding each edge (-999 on the wall), the 1st element left of
            edges(1) -> edges(2) and the 2nd right (periodic), nlvls.out / elvls.out = nl;
  --dist NP rpart.out of dist_<NP> (NP parts, node counts sum to nod2D), then FESOM3's
            tools/mesh/check_dist.py checks of the edge files and every dist_<NP> list,
            run with its unit-sphere positions taken at longitudes scaled by 360/L so that
            the seam closes (needs scipy: re-runs itself with PYTHONNOUSERSITE=1 if a user
            numpy breaks the module scipy).

Usage: check_channel_mesh.py <meshdir> --cyclic-deg L [--wall-tol DEG] [--nl 25]
                             [--bottom 1600] [--dist NP [NP ...]]
"""
import argparse
import os
import sys

import numpy as np

sys.dont_write_bytecode = True          # no __pycache__ next to the tools (or in tools/mesh/)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import channel_mesh as cm  # noqa: E402

EXACT = 1e-9           # deg: "on the row" for --wall-tol 0
MAX_ADJACENT = 32      # src/types/mod_mesh.F90, mesh_part/src/MOD_MESH.F90


class Checker:
    def __init__(self):
        self.nfail = 0

    def check(self, cond, what):
        cond = bool(cond)
        print(('  ok: ' if cond else '  FAILED: ') + what)
        if not cond:
            self.nfail += 1
        return cond

    @staticmethod
    def info(what):
        print('  info: ' + what)


def cross(ax, ay, bx, by):
    return ax * by - ay * bx


def components(n, p1, p2):
    """Number of connected pieces of n items linked by the pairs (p1, p2)."""
    lab = np.arange(n)
    while True:
        m = np.minimum(lab[p1], lab[p2])
        new = lab.copy()
        np.minimum.at(new, p1, m)
        np.minimum.at(new, p2, m)
        new = new[new]
        if np.array_equal(new, lab):
            break
        lab = new
    return len(np.unique(lab))


def import_check_dist():
    """tools/mesh/check_dist.py and mesh_io (they need scipy). With a user-site numpy that
    breaks the module scipy, re-run this script once with PYTHONNOUSERSITE=1."""
    sys.path.insert(0, os.path.join(HERE, '..', 'mesh'))
    try:
        import check_dist  # noqa: F401
        import mesh_io  # noqa: F401
        return check_dist, mesh_io
    except ImportError as e:
        if os.environ.get('PYTHONNOUSERSITE'):
            raise SystemExit('cannot import tools/mesh/check_dist.py: %s' % e)
        env = dict(os.environ, PYTHONNOUSERSITE='1')
        print('(scipy import failed: %s; re-running with PYTHONNOUSERSITE=1)' % e, flush=True)
        os.execve(sys.executable, [sys.executable, os.path.abspath(__file__)] + sys.argv[1:], env)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('meshdir')
    p.add_argument('--cyclic-deg', type=float, required=True, help='zonal period L (deg)')
    p.add_argument('--wall-tol', type=float, default=0.0,
                   help='largest wall-chain deviation from its row (deg); 0 = exact rows')
    p.add_argument('--nl', type=int, default=cm.N_LAYERS + 1, help='expected levels in aux3d.out')
    p.add_argument('--bottom', type=float, default=cm.H_BOTTOM, help='expected flat depth (m)')
    p.add_argument('--dist', type=int, nargs='+', default=[], metavar='NP',
                   help='also check dist_<NP> (fesom_ini partitions)')
    a = p.parse_args()
    d = os.path.abspath(a.meshdir)
    L = a.cyclic_deg
    wtol = max(a.wall_tol, EXACT)
    if a.dist:
        check_dist, mesh_io = import_check_dist()
    c = Checker()
    kmd = cm.km_per_deg()

    # ------------------------------------------------------------------ nodes
    lon, lat, flag = cm.read_nodes(d)
    N = len(lon)
    print('== %s: nodes (nod2D %d), period %.10g deg' % (d, N, L))
    c.check(np.isin(flag, (0, 1)).all(), 'flags are 0 or 1 (%d nodes flag 1)' % int((flag == 1).sum()))
    span = lon.max() - lon.min()
    c.check(span < L - EXACT, 'longitudes within one period: %.6f .. %.6f (span %.6f < %.10g)'
            % (lon.min(), lon.max(), span, L))
    if lon.min() < 0 or lon.max() >= L:
        c.info('longitudes not in [0, %.10g) (allowed: only differences are wrapped)' % L)
    c.info('latitudes %.10f .. %.10f' % (lat.min(), lat.max()))
    q = np.stack([np.round(((lon - lon.min()) % L) / 1e-7), np.round(lat / 1e-7)], axis=1)
    ndup = N - len(np.unique(q, axis=0))
    c.check(ndup == 0, 'no duplicate nodes (lon mod L, lat at 1e-7 deg): %d duplicates' % ndup)

    # ------------------------------------------------------------------ elements
    elem, ncol = cm.read_elems(d)
    E = len(elem)
    tri = elem[:, 3] == elem[:, 0]
    quad = ~tri
    print('== elements (elem2D %d: %d quads, %d triangles; elem2d.out has %d columns)'
          % (E, int(quad.sum()), int(tri.sum()), ncol))
    if not c.check(elem.min() >= 0 and elem.max() < N, 'vertex ids in 1..nod2D'):
        sys.exit('check_channel_mesh: FAIL (vertex ids out of range; no further checks)')
    e = elem
    distinct = np.where(tri, (e[:, 0] != e[:, 1]) & (e[:, 1] != e[:, 2]) & (e[:, 0] != e[:, 2]),
                        (e[:, 0] != e[:, 1]) & (e[:, 0] != e[:, 2]) & (e[:, 0] != e[:, 3])
                        & (e[:, 1] != e[:, 2]) & (e[:, 1] != e[:, 3]) & (e[:, 2] != e[:, 3]))
    c.check(distinct.all(), 'distinct vertices (3 for a triangle with 4th = 1st, else 4): %d bad'
            % int((~distinct).sum()))
    used = np.zeros(N, dtype=bool)
    used[e.ravel()] = True
    c.check(used.all(), 'every node in an element: %d unused' % int((~used).sum()))

    x, y = cm.element_xy(lon, lat, e, L)
    ext = x.max(1) - x.min(1)
    c.check(ext.max() < 0.25 * L, 'element lon extent after the wrap < L/4: largest %.6f deg'
            % ext.max())
    raw = lon[e].max(1) - lon[e].min(1)
    nseam = int((raw > 0.5 * L).sum())
    c.info('%d elements cross the seam (use nodes from both ends of the period)' % nseam)
    bx, by = x[:, 1] - x[:, 0], y[:, 1] - y[:, 0]
    cx, cy = x[:, 2] - x[:, 0], y[:, 2] - y[:, 0]
    dx, dy = x[:, 3] - x[:, 0], y[:, 3] - y[:, 0]
    r = cross(bx, by, cx, cy)
    c.check((r < 0).all(), 'clockwise: b1*c2 - b2*c1 < 0 for vertices 1-2-3 (no flip in fesom_ini '
            'or the model): %d not' % int((r >= 0).sum()))
    # every corner turns clockwise
    conv = np.ones(E, dtype=bool)
    for idx, mask in (((0, 1, 2, 3), quad), ((0, 1, 2), tri)):
        n = len(idx)
        for k in range(n):
            i0, i1, i2 = idx[(k - 1) % n], idx[k], idx[(k + 1) % n]
            t = cross(x[:, i1] - x[:, i0], y[:, i1] - y[:, i0],
                      x[:, i2] - x[:, i1], y[:, i2] - y[:, i1])
            conv &= ~mask | (t < 0)
    c.check(conv.all(), 'convex: every corner turns clockwise: %d elements not' % int((~conv).sum()))
    r1 = cross(cx, cy, dx, dy)
    r2 = cross(bx, by, dx, dy)
    r3 = cross(cx - bx, cy - by, dx - bx, dy - by)
    stop = quad & ((r * r1 <= 0) | (r * r2 <= 0) | (r * r3 <= 0))
    c.check(not stop.any(), "fesom_ini's quad test (test_tri_ini) passes: %d quads would stop it"
            % int(stop.sum()))
    shoe = (x * np.roll(y, -1, 1) - np.roll(x, -1, 1) * y).sum(1)
    nv = np.where(tri, 3, 4)
    latc = np.where(tri, y[:, :3].sum(1) / 3.0, y.sum(1) / 4.0)
    area = -0.5 * shoe * np.cos(np.radians(latc)) * (kmd * 1000.0) ** 2      # m^2
    c.check(area.min() > 0, 'element areas > 0 (planar lon/lat x cos(lat)): min %.4g km2, '
            'max %.4g km2, max/min %.3f' % (area.min() / 1e6, area.max() / 1e6,
                                             area.max() / area.min()))

    # ------------------------------------------------------------------ edges
    a_, b_, el, _ = cm.sides(e)
    key = np.minimum(a_, b_) * np.int64(N) + np.maximum(a_, b_)
    order = np.argsort(key, kind='stable')
    uk, start, cnt = np.unique(key[order], return_index=True, return_counts=True)
    ned, nin, nbd = len(uk), int((cnt == 2).sum()), int((cnt == 1).sum())
    print('== edges (%d: %d interior, %d boundary)' % (ned, nin, nbd))
    c.check(cnt.max() <= 2, 'every edge in 1 or 2 elements: %d in more' % int((cnt > 2).sum()))
    i2 = cnt == 2
    s1, s2 = order[start[i2]], order[start[i2] + 1]
    c.check(np.all((a_[s1] == b_[s2]) & (b_[s1] == a_[s2])),
            'interior edges used in opposite directions by their two elements (consistent '
            'orientation)')
    sb = order[start[cnt == 1]]
    s0 = order[start]
    ea, eb = a_[s0], b_[s0]
    elen = np.hypot(cm.wrap(lon[eb] - lon[ea], L) * np.cos(np.radians(0.5 * (lat[ea] + lat[eb]))),
                    lat[eb] - lat[ea]) * kmd
    c.check(elen.min() > 1e-3 * np.median(elen),
            'edge lengths: min %.4f km, median %.4f km, max %.4f km (min > 1e-3 median)'
            % (elen.min(), np.median(elen), elen.max()))
    nb = np.bincount(el[s1], minlength=E) + np.bincount(el[s2], minlength=E)
    c.check(nb.min() >= 2, 'every element has >= 2 neighbours (fesom_ini stops otherwise): %d not'
            % int((nb < 2).sum()))
    adj = np.bincount(e[:, :3].ravel(), minlength=N) + np.bincount(e[quad, 3], minlength=N)
    c.check(adj.max() <= MAX_ADJACENT, 'elements per node <= %d: max %d'
            % (MAX_ADJACENT, adj.max()))
    ncomp = components(E, el[s1], el[s2])
    c.check(ncomp == 1, 'one connected piece: %d' % ncomp)
    chi = N - ned + E
    c.check(chi == 0, 'Euler characteristic V - E + F = %d - %d + %d = %d (annulus: 0)'
            % (N, ned, E, chi))

    # ------------------------------------------------------------------ walls
    print('== walls (boundary chains; --wall-tol %.4g deg)' % a.wall_tol)
    ba, bb = a_[sb], b_[sb]
    bnode = np.zeros(N, dtype=bool)
    bnode[ba] = True
    bnode[bb] = True
    outd = np.bincount(ba, minlength=N)
    ind = np.bincount(bb, minlength=N)
    simple = np.all(outd[bnode] == 1) and np.all(ind[bnode] == 1)
    c.check(simple, 'every boundary node has one incoming and one outgoing boundary edge '
            '(simple chains): %d not' % int(((outd != 1) | (ind != 1))[bnode].sum()))
    chains = []
    if simple:
        nxt = np.full(N, -1, dtype=np.int64)
        nxt[ba] = bb
        seen = np.zeros(N, dtype=bool)
        for s in ba:
            if seen[s]:
                continue
            ch = []
            k = s
            while not seen[k]:
                seen[k] = True
                ch.append(k)
                k = nxt[k]
            chains.append(np.array(ch))
    c.check(len(chains) == 2, 'two closed boundary chains (one per wall): %d' % len(chains))
    walls = {}
    if len(chains) == 2:
        chains.sort(key=lambda ch: lat[ch].mean())
        for name, ch in zip(('south', 'north'), chains):
            wind = cm.wrap(lon[np.roll(ch, -1)] - lon[ch], L).sum() / L
            vals, counts = np.unique(np.round(lat[ch], 8), return_counts=True)
            row = lat[ch][np.argmin(np.abs(lat[ch] - vals[np.argmax(counts)]))]
            dev = np.abs(lat[ch] - row).max()
            walls[name] = (ch, wind, row, dev)
            c.info('%s wall: %d nodes, row %.10f N (%d nodes on it), lat %.6f .. %.6f, largest '
                   'deviation %.6f deg (%.3f km), winding %+.6f'
                   % (name, len(ch), row, int(counts.max()), lat[ch].min(), lat[ch].max(), dev,
                      dev * kmd, wind))
        ws, wn = walls['south'][1], walls['north'][1]
        c.check(abs(ws + 1) < 1e-6 and abs(wn - 1) < 1e-6,
                'each wall chain goes once around the period, south westward, north eastward '
                '(walls outside the clockwise elements): windings %+.6f / %+.6f' % (ws, wn))
        c.check(lat.min() == lat[walls['south'][0]].min() and lat.max() == lat[walls['north'][0]].max(),
                'the southernmost / northernmost node lies on the southern / northern wall')
        c.check(walls['south'][3] <= wtol and walls['north'][3] <= wtol,
                'wall chains on their rows within %.4g deg: deviations %.6f / %.6f'
                % (a.wall_tol, walls['south'][3], walls['north'][3]))
    fb = flag == 1
    c.check(np.array_equal(fb, bnode), 'flag 1 <=> node on a wall: %d flag-1 nodes off the walls, '
            '%d wall nodes with flag 0' % (int((fb & ~bnode).sum()), int((bnode & ~fb).sum())))

    # ------------------------------------------------------------------ lattice
    ulon = np.unique(np.round(lon, 8))
    ulat = np.unique(np.round(lat, 8))
    nx, ny = len(ulon), len(ulat)
    if not tri.any() and N == nx * ny:
        print('== uniform lattice (nx %d columns, ny %d rows)' % (nx, ny))
        pred = (nx * ny, nx * (ny - 1), nx * (2 * ny - 1), 2 * nx)
        have = (N, E, ned, nbd)
        c.check(pred == have, 'counts as predicted: nodes %d, elements %d, edges %d, boundary '
                'edges %d (have %d, %d, %d, %d)' % (pred + have))
        dl = L / nx
        gaps = np.diff(np.r_[ulon, ulon[0] + L])
        c.check(np.abs(gaps - dl).max() < 1e-7, 'columns equally spaced: dlon = L/nx = %.10g deg'
                % dl)
        dym = np.diff(cm.merc_y(np.sort(lat[np.unique(np.round(lat, 8), return_index=True)[1]])))
        c.check(np.abs(dym / np.radians(dl) - 1).max() < 1e-7,
                'rows on the Mercator lattice, step dlon: largest relative step error %.2e'
                % np.abs(dym / np.radians(dl) - 1).max())
        if walls:
            c.check(np.all(np.isin(np.round(lat[walls['south'][0]], 8), ulat[:1]))
                    and np.all(np.isin(np.round(lat[walls['north'][0]], 8), ulat[-1:]))
                    and len(walls['south'][0]) == nx and len(walls['north'][0]) == nx,
                    'boundary edges are exactly the southern and northern rows (%d + %d nodes)'
                    % (len(walls['south'][0]), len(walls['north'][0])))
    else:
        c.info('not a uniform quad lattice (%d distinct lons x %d distinct lats != %d nodes or '
               'triangles present): count prediction skipped' % (nx, ny, N))

    # ------------------------------------------------------------------ aux3d.out
    nl = None
    if os.path.exists(os.path.join(d, 'aux3d.out')):
        zbar, depth = cm.read_aux3d(d, N)
        nl = len(zbar)
        print('== aux3d.out (nl %d)' % nl)
        c.check(nl == a.nl, 'levels: %d (expected %d)' % (nl, a.nl))
        c.check(zbar[0] == 0 and np.all(np.diff(zbar) < 0) and abs(zbar[-1] + a.bottom) < 1e-9,
                'zbar from 0 strictly deeper to -%.2f m: %s ... %s' % (a.bottom, zbar[:3], zbar[-2:]))
        c.check(np.all(depth == zbar[-1]), 'flat bottom: every node depth = zbar(nl) = %.2f m '
                '(min %.2f, max %.2f)' % (zbar[-1], depth.min(), depth.max()))
    else:
        c.info('no aux3d.out (add_vertical.py not run yet)')

    # ------------------------------------------------------------------ fesom_ini outputs
    if os.path.exists(os.path.join(d, 'edgenum.out')):
        print('== fesom_ini outputs (edgenum.out, edges.out, edge_tri.out, nlvls.out, elvls.out)')
        e2d, e2d_in = cm.read_ints(os.path.join(d, 'edgenum.out'))[:2]
        fed = cm.read_ints(os.path.join(d, 'edges.out')).reshape(-1, 2) - 1
        fet = cm.read_ints(os.path.join(d, 'edge_tri.out')).reshape(-1, 2)
        c.check(e2d == ned and e2d_in == nin and len(fed) == e2d and len(fet) == e2d,
                'edgenum.out %d / %d == edges / interior edges %d / %d; edges.out, edge_tri.out '
                'lengths %d, %d' % (e2d, e2d_in, ned, nin, len(fed), len(fet)))
        if len(fed) == ned and len(fet) == ned:
            fkey = np.minimum(fed[:, 0], fed[:, 1]) * np.int64(N) + np.maximum(fed[:, 0], fed[:, 1])
            same = np.array_equal(np.sort(fkey), uk)
            c.check(same, 'edges.out == element sides, each once')
            if same:
                pos = np.searchsorted(uk, fkey)
                fc = cnt[pos]
                c.check(np.all(fc[:e2d_in] == 2) and np.all(fc[e2d_in:] == 1),
                        'interior edges first, then the boundary edges')
                c.check(np.array_equal(np.sort(fkey[e2d_in:]), uk[cnt == 1]),
                        'boundary edges of edges.out == the two wall chains (%d)' % (e2d - e2d_in))
                hold1 = el[s0]
                hold2 = np.full(ned, -1, dtype=np.int64)
                hold2[i2] = el[s2]
                hold1[i2] = el[s1]
                h1, h2 = hold1[pos], hold2[pos]
                t1, t2 = fet[:, 0] - 1, fet[:, 1] - 1
                inn = np.arange(ned) < e2d_in
                ok = (np.all(np.sort(np.stack([t1, t2], 1)[inn], 1)
                             == np.sort(np.stack([h1, h2], 1)[inn], 1))
                      and np.all(t1[~inn] == h1[~inn]) and np.all(fet[~inn, 1] == -999))
                c.check(ok, 'edge_tri.out == elements holding each edge (-999 on the wall)')
                # sides: the element centre (vertex mean) against the edge, periodic
                xm = np.where(tri, x[:, :3].sum(1) / 3.0, x.sum(1) / 4.0)
                ym = latc
                xe = cm.wrap(lon[fed[:, 1]] - lon[fed[:, 0]], L)
                ye = lat[fed[:, 1]] - lat[fed[:, 0]]

                def side(t):
                    return cross(cm.wrap(xm[t] - lon[fed[:, 0]], L), ym[t] - lat[fed[:, 0]], xe, ye)
                left = side(t1) < 0
                right = side(np.where(inn, t2, t1)) > 0
                c.check(left.all() and right[inn].all(),
                        'edge_tri.out: 1st element left of edges(1) -> edges(2), 2nd right '
                        '(%d, %d wrong)' % (int((~left).sum()), int((~right[inn]).sum())))
        nlv = cm.read_ints(os.path.join(d, 'nlvls.out'))
        elv = cm.read_ints(os.path.join(d, 'elvls.out'))
        c.check(len(nlv) == N and len(elv) == E, 'nlvls.out / elvls.out lengths %d / %d'
                % (len(nlv), len(elv)))
        if nl is not None and len(nlv) == N and len(elv) == E:
            c.check(np.all(nlv == nl) and np.all(elv == nl),
                    'nlvls.out and elvls.out = nl = %d everywhere (flat bottom): nlvls %d..%d, '
                    'elvls %d..%d' % (nl, nlv.min(), nlv.max(), elv.min(), elv.max()))
    else:
        c.info('no fesom_ini outputs yet (edgenum.out absent)')

    # ------------------------------------------------------------------ dist_<NP>
    for npart in a.dist:
        dd = os.path.join(d, 'dist_%d' % npart)
        print('== %s' % dd)
        rp_path = os.path.join(dd, 'rpart.out')
        if not c.check(os.path.exists(rp_path), 'rpart.out exists'):
            continue
        rp = cm.read_ints(rp_path)
        c.check(rp[0] == npart and rp[1:1 + npart].sum() == N and rp[1:1 + npart].min() > 0,
                'rpart.out: %d parts, nodes per part %d..%d, sum %d (nod2D %d)'
                % (rp[0], rp[1:1 + npart].min(), rp[1:1 + npart].max(), rp[1:1 + npart].sum(), N))
    if a.dist:
        print('== tools/mesh/check_dist.py (longitudes scaled by 360/L = %.6g for its unit-sphere '
              'positions)' % (360.0 / L))
        orig = mesh_io.xyz
        mesh_io.xyz = lambda lo, la: orig(np.asarray(lo, dtype=float) * (360.0 / L), la)
        cd = check_dist.Checker()
        m = mesh_io.read_mesh(d)
        nvv = m.nnodes()
        _, side_edge, count = mesh_io.edges(m)
        fed0, elem_edges = check_dist.check_mesh_files(cd, d, m, nvv, side_edge, count)
        for npart in a.dist:
            check_dist.check_dist(cd, d, npart, m, nvv, side_edge, count, fed0, elem_edges)
        mesh_io.xyz = orig
        c.check(cd.nfail == 0, 'check_dist.py: edge files and dist_%s lists (%d failed)'
                % (','.join(str(n) for n in a.dist), cd.nfail))

    print('check_channel_mesh: %s' % ('PASS' if c.nfail == 0 else 'FAIL (%d)' % c.nfail))
    sys.exit(0 if c.nfail == 0 else 1)


if __name__ == '__main__':
    main()
