#!/usr/bin/env python3
"""Compare the analyses of several channel runs (the netCDFs of analyse_run.py).

    module load python3; export PYTHONNOUSERSITE=1
    python3 tools/channel/analysis/compare_runs.py A.nc B.nc ... --outdir DIR [--vary momadv] [--labels a,b,...]

First the check: the runs' run_config (the cold-start launch, kept in each netCDF) may
differ only in run.*, out.*, mesh.* (the mesh is what a comparison varies), time.nsteps,
time.run_length, and the keys the caller declares with --vary (names: momadv = phys.momadv_opt,
cyclic = grid.cyclic_deg + ic.pert_period_deg, dt, ale, or any run_config key, or a prefix ending
in '.'). The analyses must share the window, bin width and relaxation width. Otherwise it refuses
(exit 1) and lists every difference.
Then one figure per quantity (runs overlaid, transition strips of every run's mesh shaded, from the
mesh's meta.txt as recorded in the netCDF) and <outdir>/summary.txt (area means band / fine / coarse).
Exit 0 done, 1 refused, 2 bad arguments.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import chan_analysis as ca     # noqa: E402
from analyse_run import need_xarray   # noqa: E402

ANALYSIS_KEYS = ('window_years', 'bin_width_deg', 'relax_width_deg')


def parse_strips(s):
    out = []
    for part in str(s).split(';'):
        p = part.split()
        if len(p) == 2:
            out.append((float(p[0]), float(p[1])))
    return out


def check(dss, labels, vary):
    """list of problems (empty = comparable)"""
    probs = []
    for k in ANALYSIS_KEYS:
        vals = [str(d.attrs.get(k)) for d in dss]
        if len(set(vals)) > 1:
            probs.append(f'analysis {k} differs: ' + ', '.join(f'{lab}={v}' for lab, v in zip(labels, vals)))
    cfgs = [ca.config_text_to_dict(d.attrs['run_config']) for d in dss]
    for lab, key, v0, v in ca.comparison_problems(cfgs, labels, vary):
        probs.append(f'run_config {key}: {labels[0]}={v0}  {lab}={v}')
    return probs


def style(i):
    import plotstyle as ps
    return dict(color=ps.SERIES[i % len(ps.SERIES)], ls=ps.DASHES[i % len(ps.DASHES)])


def shade(ax, dss, axis='lon'):
    import plotstyle as ps
    strips = sorted({s for d in dss for s in parse_strips(d.attrs.get(f'strips_{axis}', ''))})
    ps.shade_strips(ax, strips, 'transition frames' if strips else None)


def fig_profiles(path, dss, labels, panels, title, logy=False):
    """panels: [(variable, panel title)]"""
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(panels), 1, figsize=(10, 2.6 * len(panels) + 0.4), squeeze=False, sharex=True)
    for ax, (var, ptitle) in zip(axs[:, 0], panels):
        shade(ax, dss)
        units = ''
        for i, (d, lab) in enumerate(zip(dss, labels)):
            if var not in d:
                continue
            y = d[var].values
            if logy:
                y = np.where(y > 0, y, np.nan)
            ax.plot(d['lon'].values, y, lw=1.5, label=lab, **style(i))
            units = d[var].attrs.get('units', '')
        ax.set_title(ptitle, loc='left')
        ax.set_ylabel(units)
        if logy:
            import plotstyle as ps
            ps.log_or_linear(ax, np.concatenate([ln.get_ydata() for ln in ax.get_lines()]))
    axs[0, 0].legend(loc='upper right', fontsize=8, ncol=min(4, len(labels) + 1))
    axs[-1, 0].set_xlabel('longitude [deg E] (0.25-deg bins, band between the relaxation zones)')
    fig.suptitle(title, x=0.01, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)


def fig_noise(path, dss, labels, tag, desc, dim='lon'):
    """fine-part normalisation (top) and relative to the fine part with the mesh baseline (bottom), at
    mid-depth"""
    import matplotlib.pyplot as plt
    sfx = '' if dim == 'lon' else '_lat'
    fig, axs = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    for ax in axs:
        shade(ax, dss, dim)
    for i, (d, lab) in enumerate(zip(dss, labels)):
        v = f'noise_{tag}{sfx}'
        if v not in d:
            continue
        k = int(str(d.attrs['level_mid_level']).split()[0])
        dep = float(d['nz'].values[k])
        x = d[dim].values
        axs[0].plot(x, d[v].values[k], lw=1.5, label=f'{lab} ({dep:g} m)', **style(i))
        axs[1].plot(x, d[f'noise_rel_{tag}{sfx}'].values[k], lw=1.5, label=lab, **style(i))
        axs[1].plot(x, d[f'base_eddy_noise_rel{sfx}'].values, lw=1.0, color=style(i)['color'], ls=':', alpha=0.9,
                    label=f'{lab}: mesh baseline (eddy field)')
    axs[0].set_title(f'grid-scale noise of {desc} at mid-depth: residual RMS / field RMS in the fine part', loc='left')
    axs[1].set_title('the same relative to its fine-part value; dotted: the mesh baseline (analytic eddy-scale field)',
                     loc='left')
    import plotstyle as ps
    for ax in axs:
        ps.log_or_linear(ax, np.concatenate([ln.get_ydata() for ln in ax.get_lines()]))
        ax.legend(fontsize=7, loc='upper right')
    axs[1].set_xlabel(f'{"longitude [deg E]" if dim == "lon" else "latitude [deg N]"} (0.25-deg bins)')
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fig_sections(path, dss, labels, var, title, diverging):
    import matplotlib.pyplot as plt
    import plotstyle as ps
    fig, axs = plt.subplots(len(dss), 1, figsize=(10, 2.4 * len(dss) + 0.5), squeeze=False, sharex=True)
    vals = np.concatenate([d[var].values.ravel() for d in dss])
    lim = np.nanpercentile(np.abs(vals), 99) or 1.0
    kw = dict(cmap=ps.DIVERGING, vmin=-lim, vmax=lim) if diverging else dict(cmap=ps.SEQUENTIAL, vmin=0, vmax=lim)
    for ax, d, lab in zip(axs[:, 0], dss, labels):
        zdim = d[var].dims[0]
        z = d[zdim].values
        lon_b = np.append(d['lon_bnds'].values[:, 0], d['lon_bnds'].values[-1, 1])
        zb = np.concatenate([[0.0], 0.5 * (z[1:] + z[:-1]), [z[-1] + 0.5 * (z[-1] - z[-2])]]) if zdim == 'nz1' else \
            np.concatenate([[z[0]], 0.5 * (z[1:] + z[:-1]), [z[-1]]])
        ax.grid(False)
        im = ax.pcolormesh(lon_b, zb, d[var].values, shading='flat', **kw)
        ax.invert_yaxis()
        for a, b in parse_strips(d.attrs.get('strips_lon', '')):
            for x in (a, b):
                ax.axvline(x, color=ps.TEXT2, lw=0.7, ls='--')
        ax.set_title(lab, loc='left')
        ax.set_ylabel('depth [m]')
        ps.colorbar(fig, im, ax, fraction=0.025, pad=0.01, label=d[var].attrs.get('units', ''))
    axs[-1, 0].set_xlabel('longitude [deg E] (dashed: transition strips)')
    fig.suptitle(title, x=0.01, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)


def summary_text(dss, labels, vary):
    lines = [f'# compare_runs.py ({ca.code_version()}, {ca.now_utc()}); declared --vary: {list(vary) or "none"}']
    for d, lab in zip(dss, labels):
        lines.append(f'# {lab}: {d.attrs["run_dir"]}  git {d.attrs["run_git"]}  mesh {d.attrs.get("mesh_name")}  '
                     f'window years {d.attrs["window_years"]} ({d.attrs["window_days_covered"]:g} days)')
    q = [str(x) for x in dss[0]['quantity'].values]
    regs = [str(x) for x in dss[0]['region'].values]
    head = f'{"quantity":16s} {"region":7s} ' + ' '.join(f'{lab:>14s}' for lab in labels) + \
        ''.join(f' {lab + "/" + labels[0]:>14s}' for lab in labels[1:])
    lines.append(head)
    for i, qq in enumerate(q):
        for j, r in enumerate(regs):
            vals = [float(d['summary'].values[i, j]) for d in dss]
            if all(np.isnan(vals)):
                continue
            row = f'{qq:16s} {r:7s} ' + ' '.join(f'{v:14.5g}' for v in vals)
            row += ''.join(f' {(v / vals[0]) if vals[0] else np.nan:14.4g}' for v in vals[1:])
            lines.append(row)
    return '\n'.join(lines) + '\n'


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+', help='netCDFs written by analyse_run.py')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--vary', action='append', default=[], help='run_config key(s) the comparison varies on purpose')
    ap.add_argument('--labels', help='comma-separated labels (default: run folder names)')
    a = ap.parse_args(argv)
    xr = need_xarray()
    if len(a.files) < 2:
        ap.error('need at least two analyses')
    dss = [xr.open_dataset(f) for f in a.files]
    labels = a.labels.split(',') if a.labels else [os.path.basename(d.attrs['run_dir']) for d in dss]
    if len(labels) != len(dss):
        ap.error('one label per file')
    real = [os.path.realpath(d.attrs['run_dir']) for d in dss]
    if len(set(real)) != len(real):
        print(f'compare_runs: REFUSED: the same run twice ({real})')
        return 1
    probs = check(dss, labels, a.vary)
    if probs:
        print('compare_runs: REFUSED: the runs differ in more than the declared knobs:')
        for p in probs:
            print('  ' + p)
        return 1
    import plotstyle as ps
    ps.setup()
    os.makedirs(a.outdir, exist_ok=True)
    o = lambda n: os.path.join(a.outdir, n)          # noqa: E731
    head = ' vs '.join(labels) + f', years {dss[0].attrs["window_years"]}'
    fig_profiles(o('std_ssh.png'), dss, labels, [('std_ssh', 'std(SSH)')], f'std(SSH): {head}')
    for v, nm in (('eke', 'EKE'), ('std_T', 'std(T)'), ('std_w', 'std(w)'), ('std_zeta', 'std(zeta)')):
        d0 = dss[0]
        fig_profiles(o(f'{v}.png'), dss, labels,
                     [(f'{v}_surf', f'{nm}, {d0[v + "_surf"].attrs["long_name"].split(" at ")[-1]}'),
                      (f'{v}_mid', f'{nm}, {d0[v + "_mid"].attrs["long_name"].split(" at ")[-1]}')], f'{nm}: {head}')
    fig_profiles(o('conversion.png'), dss, labels,
                 [('R_ref_vint', 'R_ref vertical integral (rho relative to Tref: the DW15-like rate)'),
                  ('R_eddy_vint', 'R_eddy vertical integral (eddy correlation <T\'w\'> only)'),
                  ('R_diff_vint', 'R_ref - R_eddy (mean-flow part)')], f'APE conversion: {head}')
    fig_profiles(o('mean_u.png'), dss, labels,
                 [('mean_u_surf', 'time-mean zonal velocity at the surface'),
                  ('mean_u_mid', 'time-mean zonal velocity at mid-depth')], f'mean flow: {head}')
    fig_profiles(o('resolution.png'), dss, labels, [('h_km', 'mean distance to the edge neighbours')],
                 f'mesh resolution: {head}')
    for tag, desc in (('wmean', 'time-mean w'), ('wstd', 'std(w)'), ('wsnap', 'w snapshots')):
        if all(f'noise_{tag}' in d for d in dss):
            fig_noise(o(f'noise_{tag}.png'), dss, labels, tag, desc)
            if any(parse_strips(d.attrs.get('strips_lat', '')) for d in dss):
                fig_noise(o(f'noise_{tag}_lat.png'), dss, labels, tag, desc, 'lat')
    fig_sections(o('section_R_ref.png'), dss, labels, 'R_ref', f'R_ref (lon, depth) [W/m3]: {head}', True)
    fig_sections(o('section_std_w.png'), dss, labels, 'std_w', f'std(w) (lon, depth) [m/s]: {head}', False)
    fig_sections(o('section_eke.png'), dss, labels, 'eke', f'EKE (lon, depth) [m2/s2]: {head}', False)
    txt = summary_text(dss, labels, a.vary)
    with open(o('summary.txt'), 'w') as f:
        f.write(txt)
    print(txt)
    print(f'compare_runs: figures and summary.txt in {a.outdir}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
