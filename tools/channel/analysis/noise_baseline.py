#!/usr/bin/env python3
"""The grid-scale noise metric on analytic smooth fields, per mesh: a property of the
mesh (how far its stencil is from symmetric, how an eddy-scale field resolves), NOT the threshold a
run is judged by. The analytic eddy value scales as h^2 while real runs scale much more weakly (q12 ->
q4: x8.9 vs x3.7 for the flux form), so a run is judged against its own fine and coarse plateaus and
against uniform runs of the same scheme (analyse_run.py noise_expect / noise_excess, compare_runs.py
--ref). Needs no run: the mesh folder (nod2d.out, elem2d.out, edges.out, nlvls.out, zbar.txt,
meta.txt, ini_*/namelist.config).

    module load python3; export PYTHONNOUSERSITE=1
    python3 tools/channel/analysis/noise_baseline.py <mesh_dir>... --outdir DIR [--plot]

Per mesh: <outdir>/baseline_<mesh>.nc (profiles in 0.25-deg longitude and latitude bins over the band
between the relaxation zones) and one table row. Fields (chan_analysis.mesh_baseline):
  eddy   cos/sin(2 pi k lon/L) x cos/sin(2 pi (lat - lat_mid)/lam), k = round(L/4 deg), lam isotropic;
         residual RMS / field RMS in the fine part (as the run's metric) and / residual RMS there;
  affx, affy  affine fields in x and y: residual / (|grad| h) = neighbour-centroid offset in grid steps.
Walls: the median latitude of the wall-flagged nodes (as the driver checks); period: the partition
namelists. Exit 0 written, 1 a mesh refused, 2 bad arguments.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import chan_analysis as ca     # noqa: E402
from analyse_run import need_xarray, _fmt_strips   # noqa: E402


def strip_stats(prof, centres, strips, fine_rng, coarse_fn):
    """median of a profile over the fine bins and the coarse bins, max over the strip bins"""
    def sel(f):
        return prof[f & np.isfinite(prof)]
    in_strip = np.zeros(centres.size, bool)
    for a, b in strips:
        in_strip |= (centres >= a) & (centres <= b)
    fine = np.ones(centres.size, bool) if fine_rng is None else (centres >= fine_rng[0]) & (centres <= fine_rng[1])
    fine &= ~in_strip
    coarse = coarse_fn(centres) & ~in_strip
    med = lambda x: float(np.median(x)) if x.size else float('nan')     # noqa: E731
    mx = lambda x: float(np.max(x)) if x.size else float('nan')         # noqa: E731
    return med(sel(fine)), med(sel(coarse)), mx(sel(in_strip))


def baseline_mesh(mesh_dir, cyclic=None, lat_s=None, lat_n=None, relax_width=1.5, bin_width=0.25, margin=1.0,
                  wavelength=4.0):
    P = cyclic if cyclic is not None else ca.mesh_cyclic_deg(mesh_dir)
    mesh = ca.load_mesh_files(mesh_dir, P)
    ws, wn = ca.wall_latitudes(mesh)
    lat_s = ws if lat_s is None else lat_s
    lat_n = wn if lat_n is None else lat_n
    meta = ca.read_meta(mesh_dir)
    lb = ca.Bins(0.0, P, bin_width, period=P)
    latb = ca.Bins(lat_s, lat_n, bin_width)
    b = ca.mesh_baseline(mesh, lat_s, lat_n, relax_width, meta, lb, latb, margin, wavelength)
    return mesh, meta, lb, latb, b, dict(P=P, lat_s=lat_s, lat_n=lat_n, relax_width=relax_width, margin=margin)


def table_row(name, mesh, meta, lb, latb, b, prm):
    if meta['kind'] == 'zonal':
        cen, strips, tag = latb.centres, meta['strips_lat'], 'lat'
        fr = meta['fine_lat']
        if fr[0] > -90:
            cfn = lambda c: c < strips[0][0] - prm['margin']                  # noqa: E731
            fine_rng = (fr[0] + prm['margin'], 90)
        else:
            cfn = lambda c: c > strips[0][1] + prm['margin']                  # noqa: E731
            fine_rng = (-90, fr[1] - prm['margin'])
    else:
        cen, strips, tag = lb.centres, meta['strips_lon'], 'lon'
        fine_rng = None
        cfn = lambda c: np.zeros(c.size, bool)                               # noqa: E731
        if meta['kind'] == 'merid':
            fine_rng = (meta['fine_lon'][0] + prm['margin'], meta['fine_lon'][1] - prm['margin'])
            lo = min(a for a, _ in strips) - prm['margin']
            hi = max(c for _, c in strips) + prm['margin']
            cfn = lambda c: (c < lo) | (c > hi)                              # noqa: E731
    row = dict(mesh=name, kind=meta['kind'], nodes=mesh.n, period=prm['P'], profile=tag,
               h_fine=b['h_km_fine'], h_coarse=b['h_km_coarse'])
    for q in ('eddy_noise', 'eddy_noise_rel', 'affx_steps', 'affy_steps'):
        f, c, s = strip_stats(b[f'{q}_{tag}'], cen, strips, fine_rng, cfn)
        row[f'{q}_fine'], row[f'{q}_coarse'], row[f'{q}_strip_max'] = f, c, s
    return row


def write_nc(path, name, mesh_dir, mesh, meta, lb, latb, b, prm, row):
    xr = need_xarray()
    ds = xr.Dataset(coords=dict(lon=('lon', lb.centres, dict(units='degrees_east')),
                                lat=('lat', latb.centres, dict(units='degrees_north'))))
    for t, dim in (('lon', 'lon'), ('lat', 'lat')):
        sfx = '' if t == 'lon' else '_lat'
        for v, u, ln in (('eddy_noise', '1', 'eddy field: residual RMS / field RMS in the fine part'),
                         ('eddy_noise_rel', '1', 'eddy field: residual RMS / residual RMS in the fine part'),
                         ('affx_steps', 'grid steps', 'affine x: residual/(|grad| h)'),
                         ('affy_steps', 'grid steps', 'affine y: residual/(|grad| h)')):
            ds[f'{v}{sfx}'] = (dim, b[f'{v}_{t}'], dict(units=u, long_name=ln))
        ds[f'h_km{sfx}'] = (dim, b[f'h_km_{t}'], dict(units='km', long_name='mean distance to the edge neighbours'))
    ds.attrs.update(dict(
        title=f'noise baseline of {name}', mesh_dir=os.path.realpath(mesh_dir), mesh_source=mesh.source,
        mesh_kind=meta['kind'], mesh_meta=meta.get('text', ''), strips_lon=_fmt_strips(meta['strips_lon']),
        strips_lat=_fmt_strips(meta['strips_lat']), cyclic_deg=prm['P'], lat_s=prm['lat_s'], lat_n=prm['lat_n'],
        relax_width_deg=prm['relax_width'], fine_margin_deg=prm['margin'], eddy_k=int(b['eddy_k']),
        eddy_lambda_lat_deg=float(b['eddy_lam_deg']), fine_points=b['fine_points'], band_points=b['band_points'],
        summary='\n'.join(f'{k} = {v}' for k, v in row.items()),
        analysis_code=ca.code_version(), created=ca.now_utc(), command=' '.join(sys.argv)))
    tmp = path + '.tmp'
    ds.to_netcdf(tmp, engine='netcdf4')
    os.replace(tmp, path)


def plot(path, results):
    import plotstyle as ps
    import matplotlib.pyplot as plt
    ps.setup()
    qs = [('eddy_noise', 'ratio', 'eddy-scale field: residual RMS / field RMS in the fine part'),
          ('affx_steps', 'grid steps', 'affine field in x: neighbour-centroid offset along x'),
          ('affy_steps', 'grid steps', 'affine field in y: neighbour-centroid offset along y'),
          ('h_km', 'km', 'mean distance to the edge neighbours h')]
    fig, axs = plt.subplots(len(qs), 2, figsize=(12, 2.5 * len(qs)), squeeze=False,
                            gridspec_kw=dict(width_ratios=[2.2, 1]))
    for i, (name, mesh, meta, lb, latb, b, prm) in enumerate(results):
        c, d = ps.SERIES[i % len(ps.SERIES)], ps.DASHES[i % len(ps.DASHES)]
        for r, (q, unit, lab) in enumerate(qs):
            for col, (cen, t) in enumerate(((lb.centres, 'lon'), (latb.centres, 'lat'))):
                y = b[f'{q}_{t}']
                if q != 'h_km':
                    y = np.where(y > 0, y, np.nan)
                sparse = np.mean(np.isfinite(y)) < 0.5             # coarser than the bins: points, not a line
                axs[r, col].plot(cen, y, color=c, ls=d, lw=1.4, marker='.' if sparse else None, ms=4,
                                 label=name if (r == 0 and col == 0) else None)
            axs[r, 0].set_ylabel(unit)
            axs[r, 0].set_title(lab + ('  (along the channel)' if r == 0 else ''), loc='left')
            axs[r, 1].set_title('across the channel' if r == 0 else '', loc='left')
    strips_lon = sorted({s for (_, _, meta, *_rest) in results for s in meta['strips_lon']})
    strips_lat = sorted({s for (_, _, meta, *_rest) in results for s in meta['strips_lat']})
    for r, (q, _, _) in enumerate(qs):
        ps.shade_strips(axs[r, 0], strips_lon, 'transition frames (merid)' if r == 0 else None)
        ps.shade_strips(axs[r, 1], strips_lat, 'transition frame (zonal)' if r == 0 else None)
        axs[r, 0].set_xlim(0, 40)
        if q != 'h_km':
            axs[r, 0].set_yscale('log')
            axs[r, 1].set_yscale('log')
    axs[-1, 0].set_xlabel('longitude [deg E] (bins 0.25 deg; band only; first 40 deg of the global band)')
    axs[-1, 1].set_xlabel('latitude [deg N]')
    h, lab = axs[0, 0].get_legend_handles_labels()
    h2, lab2 = axs[0, 1].get_legend_handles_labels()
    fig.legend(h + h2, lab + lab2, loc='upper center', ncol=min(5, len(lab) + len(lab2)), fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mesh_dirs', nargs='+')
    ap.add_argument('--outdir', default='.')
    ap.add_argument('--cyclic-deg', type=float, help='period [deg] (default: ini_*/namelist.config)')
    ap.add_argument('--lat-s', type=float)
    ap.add_argument('--lat-n', type=float)
    ap.add_argument('--relax-width', type=float, default=1.5)
    ap.add_argument('--bin-width', type=float, default=0.25)
    ap.add_argument('--fine-margin', type=float, default=1.0)
    ap.add_argument('--eddy-wavelength', type=float, default=4.0)
    ap.add_argument('--plot', action='store_true', help='also <outdir>/baseline_profiles.png')
    a = ap.parse_args(argv)
    need_xarray()
    os.makedirs(a.outdir, exist_ok=True)
    results, rows, rc = [], [], 0
    for d in a.mesh_dirs:
        name = os.path.basename(os.path.normpath(d))
        try:
            mesh, meta, lb, latb, b, prm = baseline_mesh(d, a.cyclic_deg, a.lat_s, a.lat_n, a.relax_width,
                                                         a.bin_width, a.fine_margin, a.eddy_wavelength)
        except (ca.AnalysisError, OSError) as e:
            print(f'noise_baseline: REFUSED {d}: {e}')
            rc = 1
            continue
        row = table_row(name, mesh, meta, lb, latb, b, prm)
        write_nc(os.path.join(a.outdir, f'baseline_{name}.nc'), name, d, mesh, meta, lb, latb, b, prm, row)
        results.append((name, mesh, meta, lb, latb, b, prm))
        rows.append(row)
    if rows:
        cols = ['mesh', 'kind', 'nodes', 'profile', 'h_fine', 'h_coarse', 'eddy_noise_fine', 'eddy_noise_coarse',
                'eddy_noise_strip_max', 'affx_steps_fine', 'affx_steps_strip_max', 'affy_steps_fine',
                'affy_steps_strip_max']
        lines = ['  '.join(f'{c:>20s}' for c in cols)]
        for r in rows:
            lines.append('  '.join(f'{r[c]:>20}' if isinstance(r[c], (str, int)) else f'{r[c]:>20.4g}' for c in cols))
        txt = '\n'.join(lines)
        print(txt)
        with open(os.path.join(a.outdir, 'baseline_table.txt'), 'w') as f:
            f.write(f'# noise_baseline.py {" ".join(a.mesh_dirs)}  ({ca.code_version()}, {ca.now_utc()})\n'
                    f'# h in km (median); eddy_noise = residual RMS / field RMS (fine part); *_steps = '
                    f'neighbour-centroid offset in grid steps; fine/coarse = median over bins, strip_max = max '
                    f'over the bins in the transition frames (profile along lon, or lat for the zonal mesh)\n')
            f.write(txt + '\n')
    if a.plot and results:
        plot(os.path.join(a.outdir, 'baseline_profiles.png'), results)
    return rc


if __name__ == '__main__':
    sys.exit(main())
