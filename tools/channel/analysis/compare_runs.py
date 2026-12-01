#!/usr/bin/env python3
"""Compare the analyses of several channel runs (the netCDFs of analyse_run.py).

    module load python3; export PYTHONNOUSERSITE=1
    python3 tools/channel/analysis/compare_runs.py A.nc B.nc ... --outdir DIR [--vary momadv] [--labels a,b,...]

First the check: the runs' run_config (the cold-start launch, kept in each netCDF) may
differ only in run.*, out.*, mesh.* (the mesh is what a comparison varies), time.nsteps,
time.run_length, grid.cyclic_source (provenance), and the keys the caller declares with --vary
(names: momadv = phys.momadv_opt, cyclic = grid.cyclic_deg + ic.pert_period_deg, dt, ale, or any
run_config key, or a prefix ending in '.'). The analyses must share the bin and relaxation widths,
and unless declared: the window and its covered days (--vary window), the fine / coarse regions
(--vary regions; better: analyse the uniform run with --regions-from <the other mesh>), the snapshot
count and stride (--vary snapshots), the eddy wavenumber of the baseline (--vary eddy) and the code
commit of every launch (--vary git). Otherwise it refuses (exit 1) and lists every difference.
Then one figure per quantity (runs overlaid, transition strips of every run's mesh shaded, from the
mesh's meta.txt as recorded in the netCDF) and <outdir>/summary.txt (area means band / fine / coarse
/ frames, the noise table). --ref adds uniform runs (same check) as the reference noise of each scheme.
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

ANALYSIS_KEYS = ('bin_width_deg', 'relax_width_deg')           # always equal
# analysis attributes that must be equal unless the group is declared with --vary
ANALYSIS_GROUPS = {
    'window': ('window_years', 'window_days_covered'),
    'regions': ('regions_def',),
    'snapshots': ('snapshots_n', 'snapshots_stride'),
    'eddy': ('eddy_k',),
    'git': ('run_git',),
}


def load(xr, fn):
    """an analysis in memory, its file closed"""
    with xr.open_dataset(fn) as ds:
        return ds.load()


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
    keys = list(ANALYSIS_KEYS) + [k for g, ks in ANALYSIS_GROUPS.items() if g not in vary for k in ks]
    for k in keys:
        vals = [str(d.attrs.get(k)) for d in dss]
        if len(set(vals)) > 1:
            hint = [g for g, ks in ANALYSIS_GROUPS.items() if k in ks]
            probs.append(f'analysis {k} differs: ' + ', '.join(f'{lab}={v}' for lab, v in zip(labels, vals)) +
                         (f'  (--vary {hint[0]})' if hint else ''))
            if k == 'regions_def':
                probs.append('  to compare over the same strips, analyse the uniform run with --regions-from '
                             '<the transition mesh folder>')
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
        import plotstyle as ps
        ys = np.concatenate([ln.get_ydata() for ln in ax.get_lines()] or [np.array([])])
        if logy:
            ps.log_or_linear(ax, ys)
        ps.flat_ylim(ax, ys)
    axs[0, 0].legend(loc='upper right', fontsize=8, ncol=min(4, len(labels) + 1))
    axs[-1, 0].set_xlabel('longitude [deg E] (0.25-deg bins, band between the relaxation zones)')
    fig.suptitle(title, x=0.01, ha='left', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)


def mid(d):
    return int(str(d.attrs['level_mid_level']).split()[0])


def momadv(d):
    return ca.config_text_to_dict(d.attrs['run_config']).get('phys.momadv_opt', '?')


def ref_points(refs, tag):
    """{momadv: [(h_fine_km, fine plateau of noise_local at mid-depth)]} of the uniform reference runs"""
    out = {}
    for r in refs:
        nm = r['noise_mid']
        st = dict(zip([str(s) for s in r['noise_stat'].values], nm.values[[str(f) for f in r['noise_field'].values]
                                                                          .index(tag)]))
        if np.isfinite(st['fine']) and np.isfinite(st['h_fine_km']):
            out.setdefault(momadv(r), []).append((st['h_fine_km'], st['fine']))
    return out


def ref_curve(d, refs, tag, dim):
    """(the uniform-run reference of noise_local at mid-depth per bin along dim, its kind) for run d:
    'same strips' = the same bins of the --ref runs of d's scheme analysed over the same strips (equal
    regions_def), as a power law in h bin by bin between them; else 'plateau' = the power law through the
    (h_fine, fine plateau) points of the --ref runs of d's scheme; (None, None) without such a ref"""
    sfx = '' if dim == 'lon' else '_lat'
    x, h = d[dim].values, d[f'h_km{sfx}'].values
    same = [r for r in refs if momadv(r) == momadv(d) and r.attrs.get('regions_def') == d.attrs.get('regions_def')
            and r[dim].shape == x.shape and np.allclose(r[dim].values, x)]
    if same:
        hr = [r[f'h_km{sfx}'].values for r in same]
        nr = [r[f'noise_local_{tag}{sfx}'].values[mid(r)] for r in same]
        cur = np.array([ca.reference_expectation(h[b:b + 1], [(a[b], n[b]) for a, n in zip(hr, nr)])[0]
                        for b in range(x.size)])
        return cur, 'same strips'
    pts = ref_points(refs, tag).get(momadv(d))
    if pts:
        return ca.reference_expectation(h, pts), 'plateau'
    return None, None


def fig_noise(path, dss, labels, tag, desc, dim='lon', refs=()):
    """at mid-depth: the fine-part normalisation (top); noise_local with the run's own plateau expectation
    (dotted) and the reference of uniform runs of the same scheme (dash-dot, with --ref) (middle);
    the excess noise_local / own expectation (bottom)"""
    import matplotlib.pyplot as plt
    import plotstyle as ps
    sfx = '' if dim == 'lon' else '_lat'
    fig, axs = plt.subplots(3, 1, figsize=(10, 8.4), sharex=True)
    for ax in axs:
        shade(ax, dss, dim)
    for i, (d, lab) in enumerate(zip(dss, labels)):
        v = f'noise_{tag}{sfx}'
        if v not in d:
            continue
        k = mid(d)
        dep = float(d['nz'].values[k])
        x = d[dim].values
        c = style(i)['color']
        axs[0].plot(x, d[v].values[k], lw=1.5, label=f'{lab} ({dep:g} m)', **style(i))
        axs[1].plot(x, d[f'noise_local_{tag}{sfx}'].values[k], lw=1.5, label=lab, **style(i))
        axs[1].plot(x, d[f'noise_expect_{tag}{sfx}'].values[k], lw=1.0, color=c, ls=':', label=f'{lab}: own plateaus')
        cur, kind = ref_curve(d, refs, tag, dim)
        if cur is not None:
            axs[1].plot(x, cur, lw=1.0, color=c, ls='-.', label=f'{lab}: uniform runs, same scheme ({kind})')
        axs[2].plot(x, d[f'noise_excess_{tag}{sfx}'].values[k], lw=1.5, label=lab, **style(i))
        axs[2].plot(x, d[f'noise_excess_geom_{tag}{sfx}'].values[k], lw=0.9, color=c, ls=':',
                    label=f'{lab}: above the stencil geometry')
    axs[2].axhline(1.0, color=ps.TEXT2, lw=0.8)
    axs[0].set_title(f'grid-scale noise of {desc} at mid-depth: residual RMS / field RMS in the fine part',
                     loc='left')
    axs[1].set_title('residual RMS / field RMS in the same bin; dotted: expectation from the run\'s fine and coarse '
                     'plateaus (power law in h)', loc='left')
    axs[2].set_title('excess over the own expectation (1 = no transition effect); dotted: above the stencil geometry',
                     loc='left')
    for ax in axs[:2]:
        ps.log_or_linear(ax, np.concatenate([ln.get_ydata() for ln in ax.get_lines()]))
    for ax in axs:
        ps.flat_ylim(ax, np.concatenate([ln.get_ydata() for ln in ax.get_lines()] or [np.array([])]))
    for ax in axs:
        ax.legend(fontsize=7, loc='upper right')
    axs[-1].set_xlabel(f'{"longitude [deg E]" if dim == "lon" else "latitude [deg N]"} (0.25-deg bins)')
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


NULL_LIMITS = {'wsnap': '[null tests 1.01-1.04]',
               'wmean': '[no signal below ~1.6, ~2.6 at the band edges]',
               'wstd': '[no signal below ~1.6, ~2.6 at the band edges]'}
READING = [
    '# reading (null tests on the uniform q4 runs measured over the merid and C1 strips):',
    '#  - the robust reading of a transition: frames_max/uniform of wsnap against uniform runs of the same scheme over '
    'the same strips (--ref analysed with --regions-from the transition mesh): 1.01-1.04 without a transition',
    '#  - wmean / wstd excess: 1.4-1.6 in frame bins and 1.6-2.6 at the band edges without a transition; below ~1.6 '
    '(~2.6 near the edges) no signal: only support for a clear wsnap excess and the maps',
    '#  - C1 (frames along latitude; h_coarse / h_fine of a uniform run only 1.12): compare each frame bin with the same '
    'bin of the uniform runs over the same strips (same strips), not with the own power law',
    '#  - above_geometry: the same ratio with the run\'s stencil-geometry part (noise_geom) added in quadrature to the '
    'reference; the own-expectation version is frames_max_excess_geom',
]


def noise_text(dss, labels, refs):
    lines = ['', '# grid-scale noise at mid-depth (noise_local = residual RMS / field RMS in the bin): fine and coarse '
             'plateaus (medians), their h [km], the exponent p (NaN with expect_flat = 1), the largest excess over the '
             'own expectation in the frames and the band (also above the stencil geometry, _geom); with --ref: fine and '
             'coarse plateaus divided by the uniform runs of the same scheme at the same h, and the largest frame bin '
             'divided by the uniform reference (same strips: bin by bin; plateau: power law of their fine plateaus)']
    lines += READING
    for tag in NOISE_TAGS:
        rp = ref_points(refs, tag)
        for d, lab in zip(dss, labels):
            st = dict(zip([str(s) for s in d['noise_stat'].values],
                          d['noise_mid'].values[[str(f) for f in d['noise_field'].values].index(tag)]))
            row = f'noise_{tag:6s} {lab:>14s} ' + ' '.join(f'{k}={st[k]:.4g}' for k in st)
            pts = rp.get(momadv(d))
            if pts:
                for k in ('fine', 'coarse'):
                    hk = st[f'h_{k}_km']
                    if np.isfinite(hk):
                        row += f'  {k}/uniform {st[k] / ca.reference_expectation(np.array([hk]), pts)[0]:.3g}'
            ax = d.attrs.get('noise_profile_axis', 'lon')
            cur, kind = ref_curve(d, refs, tag, ax)
            if cur is not None:
                sfx = '_lat' if ax == 'lat' else ''
                k = mid(d)
                nl, geo = d[f'noise_local_{tag}{sfx}'].values[k], d[f'noise_geom_{tag}{sfx}'].values[k]
                x = d[ax].values
                inside = np.zeros(x.size, bool)
                for a, b in parse_strips(d.attrs.get(f'strips_{ax}', '')):
                    inside |= (x >= a) & (x <= b)
                if inside.any():
                    row += (f'  frames_max/uniform {np.nanmax((nl / cur)[inside]):.3g} above_geometry '
                            f'{np.nanmax((nl / np.sqrt(cur ** 2 + geo ** 2))[inside]):.3g} ({kind})')
            lines.append(row + '  ' + NULL_LIMITS[tag])
    return lines


NOISE_TAGS = ('wmean', 'wstd', 'wsnap')


def summary_text(dss, labels, vary, refs=()):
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
    if all('noise_mid' in d for d in dss):
        lines += noise_text(dss, labels, refs)
    for r in refs:
        lines.append(f'# reference: {r.attrs["run_dir"]}  mesh {r.attrs.get("mesh_name")}  momadv {momadv(r)}')
    return '\n'.join(lines) + '\n'


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='+', help='netCDFs written by analyse_run.py')
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--vary', action='append', default=[], help='run_config key(s) the comparison varies on purpose')
    ap.add_argument('--labels', help='comma-separated labels (default: run folder names)')
    ap.add_argument('--ref', action='append', default=[],
                    help='analysis of a uniform run (repeatable): the reference noise of its scheme (phys.momadv_opt)')
    ap.add_argument('--no-figures', action='store_true', help='only the check and summary.txt')
    a = ap.parse_args(argv)
    xr = need_xarray()
    if len(a.files) < 2:
        ap.error('need at least two analyses')
    dss = [load(xr, f) for f in a.files]
    labels = a.labels.split(',') if a.labels else [os.path.basename(d.attrs['run_dir']) for d in dss]
    if len(labels) != len(dss):
        ap.error('one label per file')
    real = [os.path.realpath(d.attrs['run_dir']) for d in dss]
    if len(set(real)) != len(real):
        print(f'compare_runs: REFUSED: the same run twice ({real})')
        return 1
    probs = check(dss, labels, a.vary)
    refs = [load(xr, f) for f in a.ref]
    for f, r in zip(a.ref, refs):
        if r.attrs.get('mesh_kind') != 'uniform':
            probs.append(f'--ref {f}: not a uniform mesh ({r.attrs.get("mesh_kind")})')
        probs += [f'--ref {os.path.basename(f)}: {p}' for p in check([dss[0], r], [labels[0], 'ref'], a.vary)
                  if not p.startswith('analysis regions_def') and not p.startswith('  to compare')]
    if probs:
        print('compare_runs: REFUSED: the runs differ in more than the declared knobs:')
        for p in probs:
            print('  ' + p)
        return 1
    os.makedirs(a.outdir, exist_ok=True)
    o = lambda n: os.path.join(a.outdir, n)          # noqa: E731
    if a.no_figures:
        txt = summary_text(dss, labels, a.vary, refs)
        with open(o('summary.txt'), 'w') as f:
            f.write(txt)
        print(txt)
        return 0
    import plotstyle as ps
    ps.setup()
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
    fig_profiles(o('resolution.png'), dss, labels,
                 [('h_km', 'mean distance to the edge neighbours'),
                  ('base_eddy_noise', 'noise metric of an analytic eddy-scale field (a mesh property, not a threshold)')],
                 f'mesh resolution: {head}', logy=True)
    for tag, desc in (('wmean', 'time-mean w'), ('wstd', 'std(w)'), ('wsnap', 'w snapshots')):
        if all(f'noise_{tag}' in d for d in dss):
            fig_noise(o(f'noise_{tag}.png'), dss, labels, tag, desc, refs=refs)
            if any(parse_strips(d.attrs.get('strips_lat', '')) for d in dss):
                fig_noise(o(f'noise_{tag}_lat.png'), dss, labels, tag, desc, 'lat', refs=refs)
    fig_sections(o('section_R_ref.png'), dss, labels, 'R_ref', f'R_ref (lon, depth) [W/m3]: {head}', True)
    fig_sections(o('section_std_w.png'), dss, labels, 'std_w', f'std(w) (lon, depth) [m/s]: {head}', False)
    fig_sections(o('section_eke.png'), dss, labels, 'eke', f'EKE (lon, depth) [m2/s2]: {head}', False)
    txt = summary_text(dss, labels, a.vary, refs)
    with open(o('summary.txt'), 'w') as f:
        f.write(txt)
    print(txt)
    print(f'compare_runs: figures and summary.txt in {a.outdir}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
