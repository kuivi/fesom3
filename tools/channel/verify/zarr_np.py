"""Minimal Zarr v2 reader on numpy only, for the FESOM3 Zarr stores (field output, mesh diag,
checkpoints) written without compression (compressor 'none'). Used by the channel verification
scripts in this folder; `module load python3` is enough (no xarray / zarr package needed).

    from zarr_np import read_array, list_arrays, read_attrs
    a = read_array('<run>/out_snap/temp.fesom.0001.zarr', 'temp')   # numpy array, C order

A missing chunk is filled with the array's fill_value (Zarr semantics).
"""
import json
import os

import numpy as np


def _meta(path):
    with open(os.path.join(path, '.zarray')) as f:
        return json.load(f)


def read_attrs(path, name=None):
    """The .zattrs of a store (name None) or of one array in it ({} when absent)."""
    p = path if name is None else os.path.join(path, name)
    fn = os.path.join(p, '.zattrs')
    if not os.path.exists(fn):
        return {}
    with open(fn) as f:
        return json.load(f)


def list_arrays(path):
    """Names of the arrays directly under a store (folders that hold a .zarray)."""
    out = []
    for n in sorted(os.listdir(path)):
        if os.path.exists(os.path.join(path, n, '.zarray')):
            out.append(n)
    return out


def read_array(path, name=None):
    """Read one array: path = store folder and name = array inside it, or path = the array folder."""
    apath = path if name is None else os.path.join(path, name)
    m = _meta(apath)
    if m.get('compressor') not in (None, {}):
        raise ValueError(f'{apath}: compressed arrays not supported ({m["compressor"]})')
    if m.get('filters'):
        raise ValueError(f'{apath}: filters not supported')
    dtype = np.dtype(m['dtype'])
    shape = tuple(m['shape'])
    chunks = tuple(m['chunks'])
    order = m.get('order', 'C')
    sep = m.get('dimension_separator', '.')
    fill = m.get('fill_value')
    if fill is None or (isinstance(fill, str) and fill.lower() == 'nan'):
        fill = np.nan if dtype.kind == 'f' else 0
    out = np.full(shape, fill, dtype=dtype)
    if len(shape) == 0:
        fn = os.path.join(apath, '0')
        if os.path.exists(fn):
            out[...] = np.fromfile(fn, dtype=dtype, count=1)[0]
        return out
    nchunks = [-(-s // c) for s, c in zip(shape, chunks)]
    for idx in np.ndindex(*nchunks):
        fn = os.path.join(apath, sep.join(str(i) for i in idx))
        if not os.path.exists(fn):
            continue
        raw = np.fromfile(fn, dtype=dtype)
        if raw.size != int(np.prod(chunks)):
            raise ValueError(f'{fn}: {raw.size} values, expected {int(np.prod(chunks))}')
        blk = raw.reshape(chunks, order=order)
        sl = tuple(slice(i * c, min((i + 1) * c, s)) for i, c, s in zip(idx, chunks, shape))
        sub = tuple(slice(0, x.stop - x.start) for x in sl)
        out[sl] = blk[sub]
    return out
