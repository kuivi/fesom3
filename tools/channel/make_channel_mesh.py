#!/usr/bin/env python3
"""Uniform periodic quad mesh of a zonal channel for FESOM3: nod2d.out, elem2d.out, meta.txt.

Columns: lon_i = i * L / nx, i = 0 .. nx-1, nx = L / dlon (must be an integer). The seam
nodes are shared: there is no node at lon = L; the elements of the last column use the
nodes of column 0 (FESOM3 unwraps longitude differences with cyclic_length = L).
Rows: on the Mercator lattice y = ln tan(pi/4 + phi/2) with step dy = dlon (radians), so a
cell is dlon x dlon cos(phi) (near square, the spacing of ORCA's Mercator part).
  default        n = round((y(lat_n) - y(lat_s)) / dy) row steps, placed symmetrically about
                 the target middle in y: both wall rows miss their target by the same y
                 amount (as close to lat_s and lat_n as the spacing allows).
  --anchor-lat A the rows lie on the lattice y(A) + k dy; the southern / northern wall is
                 the lattice row nearest lat_s / lat_n. The anchor row itself is written
                 as A exactly.
Walls: the southern and the northern row; their nodes get flag 1, all others 0.
Elements: quads (SW, NW, NE, SE) = clockwise in (lon, lat) seen from outside the sphere,
the order FESOM3 keeps (enforce_cw_orientation in src/mesh/mod_mesh_read.F90 and
test_tri_ini in mesh_part/src/fvom_init.F90 swap only when b1*c2 - b2*c1 > 0).
Node ids: row by row from the south, west to east: id = j*nx + i + 1.

The output folder must not hold mesh or fesom_ini files already (delete them by hand).
Next steps: add_vertical.py <out>, check_channel_mesh.py <out> --cyclic-deg L,
partition.sh <out> <NP> L (see README.md).

Usage: make_channel_mesh.py --dlon D [--lat-s 30] [--lat-n 45] [--anchor-lat A]
                            [--cyclic-deg 40] --out DIR
"""
import argparse
import datetime
import os
import sys

import numpy as np

sys.dont_write_bytecode = True          # no __pycache__ next to the tools (or in tools/mesh/)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import channel_mesh as cm  # noqa: E402


def rows(dlon, lat_s, lat_n, anchor=None):
    """Row latitudes (south to north) and a description of the rule."""
    dy = np.radians(dlon)
    ys, yn = cm.merc_y(lat_s), cm.merc_y(lat_n)
    if anchor is None:
        n = int(round((yn - ys) / dy))
        y0 = 0.5 * (ys + yn) - 0.5 * n * dy
        lat = cm.merc_lat(y0 + dy * np.arange(n + 1))
        rule = ('default: %d Mercator steps of %.10g deg centred on the targets (equal y miss '
                'at both walls)' % (n, dlon))
    else:
        ya = cm.merc_y(anchor)
        ks = int(round((ys - ya) / dy))
        kn = int(round((yn - ya) / dy))
        k = np.arange(ks, kn + 1)
        lat = cm.merc_lat(ya + dy * k)
        lat[k == 0] = anchor
        n = kn - ks
        rule = ('anchor: Mercator lattice through %.10f N (step %.10g deg), wall rows = lattice '
                'rows nearest the targets (k = %d .. %d)' % (anchor, dlon, ks, kn))
    if n < 2:
        raise SystemExit('fewer than 2 row steps between the walls (%d)' % n)
    return lat, rule


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--dlon', type=float, required=True, help='zonal spacing (deg)')
    p.add_argument('--lat-s', type=float, default=30.0, help='target southern wall (deg N)')
    p.add_argument('--lat-n', type=float, default=45.0, help='target northern wall (deg N)')
    p.add_argument('--anchor-lat', type=float, default=None,
                   help='put the rows on the Mercator lattice through this latitude')
    p.add_argument('--cyclic-deg', type=float, default=40.0, help='zonal period L (deg)')
    p.add_argument('--out', required=True, help='output mesh folder')
    a = p.parse_args()

    L = a.cyclic_deg
    nxf = L / a.dlon
    nx = int(round(nxf))
    if abs(nxf - nx) > 1e-9 * nxf or nx < 3:
        raise SystemExit('cyclic length %g is not an integer multiple (>= 3) of dlon %g'
                         % (L, a.dlon))
    if not a.lat_s < a.lat_n:
        raise SystemExit('--lat-s must be south of --lat-n')

    out = os.path.abspath(a.out)
    if os.path.isdir(out):
        busy = [f for f in ('nod2d.out', 'elem2d.out', 'aux3d.out')
                if os.path.exists(os.path.join(out, f))] + cm.derived_present(out)
        if busy:
            raise SystemExit('%s already holds %s: delete them by hand first'
                             % (out, ' '.join(busy)))
    os.makedirs(out, exist_ok=True)

    lat, rule = rows(a.dlon, a.lat_s, a.lat_n, a.anchor_lat)
    ny = len(lat)
    lon = np.arange(nx) * (L / nx)

    # nodes, row-major from the south
    LON, LAT = np.meshgrid(lon, lat)                     # (ny, nx)
    flag = np.zeros((ny, nx), dtype=np.int64)
    flag[0, :] = 1
    flag[-1, :] = 1
    nod = np.arange(ny * nx).reshape(ny, nx)             # 0-based ids
    with open(os.path.join(out, 'nod2d.out'), 'w') as f:
        f.write('%d\n' % (nx * ny))
        for k, (x, y, g) in enumerate(zip(LON.ravel(), LAT.ravel(), flag.ravel())):
            f.write('%d %.10f %.10f %d\n' % (k + 1, x, y, g))

    # quads SW, NW, NE, SE; column nx-1 closes over the seam onto column 0
    i = np.arange(nx)
    ip = (i + 1) % nx
    sw = nod[:-1, i]
    nw = nod[1:, i]
    ne = nod[1:, ip]
    se = nod[:-1, ip]
    elem = np.stack([sw, nw, ne, se], axis=-1).reshape(-1, 4) + 1
    with open(os.path.join(out, 'elem2d.out'), 'w') as f:
        f.write('%d\n' % len(elem))
        np.savetxt(f, elem, fmt='%d')

    # predicted counts (annulus: V - E + F = 0)
    n_nod, n_el = nx * ny, nx * (ny - 1)
    n_ed, n_bd = nx * (2 * ny - 1), 2 * nx
    kmd = cm.km_per_deg()
    dlat_s, dlat_n = lat[1] - lat[0], lat[-1] - lat[-2]
    lines = [
        'name: %s' % os.path.basename(out),
        'made by: tools/channel/make_channel_mesh.py (commit %s), %s'
        % (cm.git_describe(__file__), datetime.datetime.now().strftime('%Y-%m-%d %H:%M')),
        'command: make_channel_mesh.py %s' % ' '.join(sys.argv[1:]),
        'mesh: uniform periodic quad channel, all quads, no triangles',
        'zonal: period %.10g deg (cyclic_length for fesom_ini and the model), dlon %.10g deg, '
        'nx %d columns, lon = i * %.10g deg, i = 0 .. %d, in [0, %.10g); seam nodes shared '
        '(no node at %.10g)' % (L, a.dlon, nx, L / nx, nx - 1, L, L),
        'rows: %s; targets %.10g N / %.10g N' % (rule, a.lat_s, a.lat_n),
        'walls: south %.10f N, north %.10f N (miss vs target %+.4f / %+.4f deg); ny %d rows'
        % (lat[0], lat[-1], lat[0] - a.lat_s, lat[-1] - a.lat_n, ny),
        'row spacing: %.6f deg (%.3f km) at the south wall, %.6f deg (%.3f km) at the north '
        'wall; zonal spacing %.3f km / %.3f km there (R_earth %.0f m)'
        % (dlat_s, dlat_s * kmd, dlat_n, dlat_n * kmd,
           a.dlon * kmd * np.cos(np.radians(lat[0])), a.dlon * kmd * np.cos(np.radians(lat[-1])),
           cm.R_EARTH),
        'nodes %d, elements %d, edges %d (interior %d, boundary %d = the two wall rows)'
        % (n_nod, n_el, n_ed, n_ed - n_bd, n_bd),
        'flag 1 = the %d wall nodes (rows 1 and %d), 0 = all others' % (2 * nx, ny),
        'elem2d.out: 4 columns SW NW NE SE (clockwise seen from outside the sphere); '
        'nod2d.out: id lon lat flag, row by row from the south (id = j*nx + i + 1)',
    ]
    with open(os.path.join(out, 'meta.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print('wrote %s/{nod2d.out,elem2d.out,meta.txt}' % out)


if __name__ == '__main__':
    main()
