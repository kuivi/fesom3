#!/usr/bin/env python3
"""Write aux3d.out of the channel toy setup into a mesh folder that holds nod2d.out.

Vertical grid: 25 levels = 24 layers, layer thickness growing
geometrically from 10 m at the surface, summing to exactly 1600 m (level depths rounded to
0.01 m, the bottom level is -1600.00 exactly); flat bottom: every node depth = -1600.
aux3d.out: nl, then nl lines zbar (m, 0 to -1600), then nod2D lines node depth (-1600.00),
the FESOM2 format read by fesom_ini (use_depthfile = 'aux3d') and by the model.
The zbar list is printed and written to <meshdir>/zbar.txt.

Refuses a folder that already holds fesom_ini outputs (edges.out, edge_tri.out,
edgenum.out, nlvls.out, elvls.out, elvls_raw.out, dist_*/): fesom_ini keeps existing ones,
so they would not follow the new vertical grid. An existing aux3d.out is accepted only if
it is byte-identical to the one this tool writes. Touches no other file (meta.txt and
meshom's csv files stay as they are).

Usage: add_vertical.py <meshdir>
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True          # no __pycache__ next to the tools (or in tools/mesh/)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import channel_mesh as cm  # noqa: E402


def main():
    if len(sys.argv) != 2 or sys.argv[1].startswith('-'):
        sys.exit(__doc__)
    d = os.path.abspath(sys.argv[1])
    if not os.path.exists(os.path.join(d, 'nod2d.out')):
        raise SystemExit('%s: no nod2d.out' % d)
    busy = cm.derived_present(d)
    if busy:
        raise SystemExit('%s already holds fesom_ini outputs: %s\n(fesom_ini keeps them; delete '
                         'them by hand if the mesh or its vertical grid changed)'
                         % (d, ' '.join(busy)))
    with open(os.path.join(d, 'nod2d.out')) as f:
        n2d = int(f.readline())

    zbar, r = cm.channel_zbar()
    dz = -np.diff(zbar)
    text = ['%d' % len(zbar)] + ['%.2f' % z for z in zbar] + ['%.2f' % zbar[-1]] * n2d
    text = '\n'.join(text) + '\n'

    head = ['# zbar of the channel toy setup: %d levels, %d layers, geometric from %.0f m '
            '(ratio r = %.10f), bottom %.2f m' % (len(zbar), len(dz), cm.DZ_TOP, r, -zbar[-1]),
            '# level  zbar(m)  thickness of the layer above (m)']
    rows = ['%5d  %9.2f  %8.2f' % (1, zbar[0], 0.0)]
    rows += ['%5d  %9.2f  %8.2f' % (k + 1, zbar[k], dz[k - 1]) for k in range(1, len(zbar))]
    zlist = '\n'.join(head + rows) + '\n'

    aux = os.path.join(d, 'aux3d.out')
    if os.path.exists(aux):
        with open(aux) as f:
            if f.read() != text:
                raise SystemExit('%s exists and differs from the channel aux3d.out: delete it by '
                                 'hand first' % aux)
        print('%s exists and is identical: kept' % aux)
    else:
        with open(aux, 'w') as f:
            f.write(text)
        print('wrote %s (nl %d, %d node depths %.2f m)' % (aux, len(zbar), n2d, zbar[-1]))
    with open(os.path.join(d, 'zbar.txt'), 'w') as f:
        f.write(zlist)
    print(zlist, end='')
    print('sum of thicknesses %.2f m; wrote %s/zbar.txt' % (dz.sum(), d))


if __name__ == '__main__':
    main()
