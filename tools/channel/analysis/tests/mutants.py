#!/usr/bin/env python3
"""Mutation check of the analysis tests: every test must fail when the function it guards is broken.

    module load python3; PYTHONNOUSERSITE=1 python3 tools/channel/analysis/tests/mutants.py [--full] [--jobs 4] [--out F]

Each mutant is one deliberate change (old -> new text, which must occur exactly once) applied to a
fresh copy of tools/channel/analysis + tools/channel/verify under $TMPDIR; the sources are never
edited (their sha256 is checked before and after). M0 is the unchanged copy: all tests must pass.
For each mutant the run must fail and every test it targets must be among the failures; with --full
every mutant runs the whole suite and the table lists all tests it breaks. Finally every test must
be broken by at least one mutant. Exit 0 when all of this holds.
"""
import argparse
import concurrent.futures as cf
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ANALYSIS = os.path.dirname(HERE)
VERIFY = os.path.join(os.path.dirname(ANALYSIS), 'verify')
CA = 'chan_analysis.py'
AR = 'analyse_run.py'
CR = 'compare_runs.py'
E2E = 'test_end_to_end_synthetic_run'
REF = 'test_compare_runs_reference_runs'

# (id, file, old, new, the tests it must break)
MUTANTS = [
    ('variance', CA, 'var = m2 - m1 * m1', 'var = m2 - m1', ['test_variance_from_unequal_records']),
    ('clip', CA, 'return np.where(neg, 0.0, var), nneg, worst', 'return var, nneg, worst',
     ['test_variance_clips_and_counts_negatives']),
    ('weights', CA, 'return np.tensordot(w, np.asarray(data, dtype=np.float64), axes=1) / w.sum()',
     'return np.asarray(data, dtype=np.float64).mean(axis=0)', ['test_variance_from_unequal_records']),
    ('eke', CA, 'return 0.5 * (np.asarray(var_u) + np.asarray(var_v))',
     'return 1.0 * (np.asarray(var_u) + np.asarray(var_v))', ['test_eke_from_series', 'test_end_to_end_synthetic_run']),
    ('r_eddy', CA, 'r_eddy = c * (tw - t * wmid)', 'r_eddy = c * (tw - tref * wmid)',
     ['test_conversion_rates_from_series', 'test_end_to_end_synthetic_run']),
    ('r_ref', CA, 'r_ref = c * (tw - tref * wmid)', 'r_ref = c * tw',
     ['test_conversion_rates_from_series', 'test_end_to_end_synthetic_run']),
    ('window_select', CA, 'if b <= w0 + TOL_T or a >= w1 - TOL_T:', 'if b < w0 - TOL_T or a > w1 + TOL_T:',
     ['test_window_years_2_to_5']),
    ('window_cover', CA, 'if covered < want - TOL_T / DAY and not allow_partial:', 'if False:',
     ['test_window_missing_year_refused']),
    ('window_straddle', CA, 'if a < w0 - TOL_T or b > w1 + TOL_T:', 'if False:',
     ['test_window_straddling_record_refused']),
    ('window_days', CA, 'days = (b - a) / DAY', 'days = np.full(a.size, 365.0)',
     ['test_window_partial_first_year_weights']),
    ('years', CA, 'if y0 < 1 or y1 < y0:', 'if y0 < 1:', ['test_parse_years']),
    ('wrap', CA, 'x = np.where(x >= period, x - period, x)', 'x = x', ['test_wrap_lon_and_bins']),
    ('bin_wrap', CA, 'x = self.x0 + wrap_lon(x - self.x0, self.period)', 'x = x', ['test_wrap_lon_and_bins']),
    ('bin_edges', CA, 'self.edges = np.minimum(x0 + np.arange(n + 1) * width, x1)',
     'self.edges = x0 + np.arange(n + 1) * width', ['test_lat_bins_partial_last_bin']),
    ('bin_weights', CA, 'w2 = np.broadcast_to(w, v2.shape) if w.ndim == 1 else w.reshape(v2.shape)',
     'w2 = np.ones(v2.shape)', ['test_bin_mean_area_weights']),
    ('band', CA, 'return (lat - lat_s >= width - tol) & (lat_n - lat >= width - tol)',
     'return (lat - lat_s >= 0.0) & (lat_n - lat >= 0.0)',
     ['test_band_mask_excludes_relaxation_zones', 'test_profile_ignores_relaxation_zone_values',
      'test_end_to_end_synthetic_run']),
    ('nb_area', CA, "W = sp.csr_matrix((np.asarray(area, dtype=np.float64)[cols], (rows, cols)), shape=(n, n))",
     "W = sp.csr_matrix((np.ones(cols.size), (rows, cols)), shape=(n, n))", ['test_neighbour_weights_are_area_weighted']),
    ('residual', CA, 'r = f2 - (W @ f2.T).T', 'r = f2 - 0.5 * (W @ f2.T).T',
     ['test_noise_zero_for_affine_fields_on_uniform_mesh', 'test_noise_checkerboard_is_large']),
    ('affine_wrap', CA, 'd = wrap_diff(d, period)', 'd = d', ['test_noise_zero_for_affine_fields_on_uniform_mesh']),
    ('noise_norm', CA, 'noise=safe_ratio(rms_resid, rms_field_fine[:, None])',
     'noise=safe_ratio(rms_resid, rms_resid_fine[:, None])', ['test_noise_checkerboard_is_large']),
    ('zero_guard', CA, 'ok = np.isfinite(b) & (b > 0)', 'ok = np.isfinite(b)', ['test_noise_zero_rms_is_missing']),
    ('eddy_lambda', CA, 'lam = period / k * np.cos(np.radians(lat_mid))', 'lam = period / k',
     ['test_eddy_baseline_matches_the_discrete_laplacian']),
    ('meta_frames', CA, r"m = re.search(rf'^frames \(", r"m = re.search(rf'^frame \(", ['test_parse_meta_formats']),
    ('meta_zonal', CA, "out['fine_lat'] = (x, 90.0) if m.group(1) == 'north' else (-90.0, x)",
     "out['fine_lat'] = (-90.0, x)", ['test_parse_meta_formats']),
    ('fine_margin', CA, 'm &= (lon_w >= flon[0] + margin - t) & (lon_w <= flon[1] - margin + t)',
     'm &= (lon_w >= flon[0] - t) & (lon_w <= flon[1] + t)', ['test_fine_and_coarse_masks']),
    ('compare_free', CA, "COMPARE_FREE_PREFIX = ('run.', 'out.', 'mesh.')",
     "COMPARE_FREE_PREFIX = ('run.', 'out.', 'mesh.', 'phys.')", ['test_comparison_check']),
    ('segment_check', CA, '        if bad:\n            raise AnalysisError(f\'{s["config_file"]} differs',
     '        if False:\n            raise AnalysisError(f\'{s["config_file"]} differs',
     ['test_changed_knob_in_resumed_launch_refused']),
    ('superseded', CA, "            got.extend((p, i, float(x)) for i, x in enumerate(t) if x <= s['limit'] + TOL_T)",
     "            got.extend((p, i, float(x)) for i, x in enumerate(t))", ['test_died_launch_is_superseded']),
    ('float64', CA, 'if want_float64 and np.dtype(dt) != np.float64:', 'if False:', ['test_float32_moments_refused']),
    ('relpath', CA, "return path if os.path.isabs(path) else os.path.normpath(os.path.join(run_dir, path))",
     "return path", ['test_relative_paths_resolve_against_the_run_folder']),
    ('window_check_run', AR, "elif key != window['key']:", "elif False:", []),       # not guarded: listed
    ('seam_tri', AR, 'seam = (lw.max(axis=1) - lw.min(axis=1)) > P / 2', 'seam = lw[:, 0] < -1',
     ['test_map_triangulation_closes_the_seam']),
    ('kite', CA, "wk = 0.5 * (np.roll(t, 1, axis=1) + t) / t.sum(axis=1, keepdims=True)",
     "wk = np.full(t.shape, 0.25)", []),   # guarded by test_mesh_files_reproduce_the_model_kite_areas once E1 runs exist
    ('refusal_status', AR, "        print(f'analyse_run: REFUSED {a.run_dir}: {e}')\n        return 1",
     "        print(f'analyse_run: REFUSED {a.run_dir}: {e}')\n        return 0", ['test_window_not_in_run_refused']),
    ('mesh_area_metric', CA, 'area = sarea * np.cos(np.radians(cy)) * np.radians(1.0) ** 2 * r_earth ** 2',
     'area = sarea * np.radians(1.0) ** 2 * r_earth ** 2', ['test_mesh_files_reproduce_the_model_areas']),
    # mutants that passed the earlier tests
    ('dz_sign', AR, 'dz = mesh.zbar[:-1] - mesh.zbar[1:]', 'dz = mesh.zbar[1:] - mesh.zbar[:-1]', [E2E]),
    ('node_weights', AR, 'wl = mesh.nod_area_lev[:nl - 1]', 'wl = np.ones_like(mesh.nod_area_lev[:nl - 1])', [E2E]),
    ('elem_weights', AR, 'we = mesh.elem_area', 'we = np.ones_like(mesh.elem_area)', [E2E]),
    ('snap_field', AR, 's_r2 += r * r', 's_r2 += f * f', [E2E]),
    ('mid_level', AR, 'surf_level=1, mid_level=int(np.argmin(np.abs(-mesh.zbar - d / 2))))',
     'surf_level=1, mid_level=0)', [E2E]),
    ('rho0', AR, "rho0, alpha = float(cfg['eos.density_0']), float(cfg['eos.alpha'])",
     "rho0, alpha = 1025.0, float(cfg['eos.alpha'])", [E2E]),
    ('wmean_field', AR, "for tag, f, desc in (('wmean', M['w'], 'time-mean w'), ('wstd', std_w, 'std(w)')):",
     "for tag, f, desc in (('wmean', M['wmid'], 'time-mean w'), ('wstd', std_w, 'std(w)')):", [E2E]),
    # bins, noise expectation, comparison checks
    ('bin_snap', CA, 'q = np.where(np.abs(q - qr) < EDGE_TOL, qr, q)', 'q = q',
     ['test_bins_put_points_on_an_edge_into_the_bin_east_of_it', E2E]),
    ('bin_period_edge', CA, 'i = np.mod(i, self.n)                     # the edge at the period is the edge at 0',
     'i = np.minimum(i, self.n - 1)', ['test_bins_put_points_on_an_edge_into_the_bin_east_of_it']),
    ('mask_tol', CA, 'MASK_TOL = 1e-9 ', 'MASK_TOL = 0.0 ', ['test_fine_and_coarse_masks_on_their_edges']),
    ('frames_region', CA, '    return band & ~fine & ~coarse', '    return band & ~fine',
     ['test_regions_from_another_mesh']),
    ('regions_from', AR, '        rmeta = ca.read_meta(regions_from)', '        rmeta = meta',
     ['test_regions_from_another_mesh']),
    ('bin_classes', CA, 'fb = (n > 0) & (nf == n)', 'fb = (n > 0) & (nf > 0)',
     ['test_bin_classes_mixed_bins_are_frame_bins']),
    ('noise_local', CA, 'noise_local=safe_ratio(rms_resid, rms_field_bin))',
     'noise_local=safe_ratio(rms_resid, rms_field_fine[:, None]))', [E2E]),
    ('plateau_p', CA, 'np.log(nc / nf) / np.log(hc / hf), np.nan)', 'np.log(nc / nf) / np.log(hc), np.nan)',
     ['test_plateau_expectation_follows_the_local_resolution', 'test_regions_from_another_mesh']),
    ('plateau_uniform', CA, 'expect = np.broadcast_to(nf[..., None], noise.shape).copy()',
     'expect = np.broadcast_to(np.nanmean(noise, axis=-1)[..., None], noise.shape).copy()',
     ['test_plateau_expectation_follows_the_local_resolution', E2E]),
    ('ref_piecewise', CA, 'k = np.clip(np.searchsorted(hs, x) - 1, 0, len(pts) - 2)', 'k = np.zeros(x.shape, int)',
     ['test_reference_expectation_through_uniform_runs']),
    ('seg_git', CA, "if not allow_mixed_git and s['cfg'].get('run.git') != segs[0]['cfg'].get('run.git'):",
     'if False:', ['test_resumed_launch_from_another_commit_refused']),
    ('seg_cyclic_free', CA, "SEGMENT_FREE_KEYS = ('time.start_clock', 'time.nsteps', 'grid.cyclic_source')",
     "SEGMENT_FREE_KEYS = ('time.start_clock', 'time.nsteps')", ['test_resumed_launch_from_another_commit_refused']),
    ('cmp_cyclic_free', CA, "COMPARE_FREE_KEYS = ('time.nsteps', 'time.run_length', 'grid.cyclic_source')",
     "COMPARE_FREE_KEYS = ('time.nsteps', 'time.run_length')",
     ['test_comparison_check', 'test_compare_runs_accepts_the_declared_knob',
      'test_compare_runs_free_keys_and_same_run']),
    ('missing_store', CA, '    except FileNotFoundError:\n        s = segs[k]', '    except KeyError:\n        s = segs[k]',
     ['test_launch_without_stores']),
    ('cmp_window', CR, "'window': ('window_years', 'window_days_covered'),", "'window': ('window_years',),",
     ['test_compare_runs_refuses_undeclared_differences']),
    ('cmp_regions', CR, "'regions': ('regions_def',),", "'regions': (),",
     ['test_compare_runs_refuses_undeclared_differences']),
    ('cmp_snapshots', CR, "'snapshots': ('snapshots_n', 'snapshots_stride'),", "'snapshots': ('snapshots_n',),",
     ['test_compare_runs_refuses_undeclared_differences']),
    ('cmp_eddy', CR, "'eddy': ('eddy_k',),", "'eddy': (),", ['test_compare_runs_refuses_undeclared_differences']),
    ('cmp_git', CR, "'git': ('run_git',),", "'git': (),", ['test_compare_runs_refuses_undeclared_differences']),
    ('cmp_same_run', CR, '    if len(set(real)) != len(real):', '    if False:',
     ['test_compare_runs_free_keys_and_same_run']),
    ('ref_ratio', CR, "row += f'  {k}/uniform {st[k] / ca.reference_expectation(np.array([hk]), pts)[0]:.3g}'",
     "row += f'  {k}/uniform {st[k]:.3g}'", [REF]),
    ('ref_scheme', CR, '            pts = rp.get(momadv(d))', '            pts = next(iter(rp.values()), None)', [REF]),
    ('ref_uniform', CR, "        if r.attrs.get('mesh_kind') != 'uniform':", '        if False:', [REF]),
    ('flat_ylim', 'plotstyle.py', '        ax.set_ylim(c - 0.1 * mag, c + 0.1 * mag)', '        pass',
     ['test_flat_profile_is_not_zoomed_into_roundoff']),
    # plateau expectation, stencil geometry, region checks
    ('flat_guard', CA, 'flat = bool(hf > 0 and hc > 0 and abs(np.log(hc / hf)) < FLAT_LOG_H)', 'flat = False',
     ['test_plateau_expectation_with_equal_resolution_is_constant']),
    ('flat_mean', CA, 'expect = np.broadcast_to(0.5 * (nf + nc)[..., None], noise.shape).copy()',
     'expect = np.broadcast_to(nc[..., None], noise.shape).copy()',
     ['test_plateau_expectation_with_equal_resolution_is_constant']),
    ('ref_merge', CA, 'if groups and a - groups[-1][0][0] <= 1e-9 * a:', 'if False:',
     ['test_reference_expectation_through_uniform_runs']),
    ('ref_finite', CA, 'if np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0):', 'if True):',
     ['test_reference_expectation_through_uniform_runs']),
    ('geom_operator', CA, 'c = w * (ax[i] * ex + ay[i] * ey)', 'c = w * (ax[i] * ex)',
     ['test_first_order_part_of_the_residual', E2E]),
    # (dropping cos(lat) in the x metric is no mutant: the least-squares estimate is invariant under a linear
    # change of the local coordinates at a node, and on the quad test mesh the factor is the same on all edges)
    ('geom_diag', CA, 'G = sp.diags(np.bincount(i, weights=c, minlength=n)) - sp.csr_matrix((c, (i, j)), shape=(n, n))',
     'G = -sp.csr_matrix((c, (i, j)), shape=(n, n))', ['test_first_order_part_of_the_residual']),
    ('geom_denominator', CA, "out['noise_geom'] = safe_ratio(np.sqrt(bin_mean(g2, weights, idx, nbins)), rms_field_bin)",
     "out['noise_geom'] = safe_ratio(np.sqrt(bin_mean(g2, weights, idx, nbins)), rms_field_fine[:, None])", [E2E]),
    ('geom_wsnap', AR, 's_g2 += g * g', 's_g2 += r * r', [E2E]),
    ('geom_excess', AR, "exg = ca.safe_ratio(p['noise_local'], np.sqrt(e['expect'] ** 2 + p['noise_geom'] ** 2))",
     "exg = e['excess']", [E2E, 'test_regions_from_another_mesh']),
    ('expect_flat_stat', AR, "expect_flat=float(e['flat']) if cb.any() else np.nan", 'expect_flat=np.nan',
     ['test_regions_from_another_mesh']),
    ('walls_check', AR, 'if abs(ws - lat_s) > ca.WALL_TOL or abs(wn - lat_n) > ca.WALL_TOL:', 'if False:',
     ['test_regions_from_checks_walls_and_period']),
    ('period_lon', AR, "if rmeta['fine_lon'] is not None or rmeta['strips_lon']:", 'if False:',
     ['test_regions_from_checks_walls_and_period']),
    ('period_note', AR, "notes.append(f'regions from a mesh with period", "str(f'regions from a mesh with period",
     ['test_regions_from_checks_walls_and_period']),
    ('same_strips', CR, '    if same:\n        hr =', '    if False:\n        hr =',
     ['test_compare_runs_reference_over_the_same_strips']),
    ('same_strips_scheme', CR, 'same = [r for r in refs if momadv(r) == momadv(d) and',
     'same = [r for r in refs if True and', ['test_compare_runs_reference_over_the_same_strips']),
    ('above_geometry', CR, '{np.nanmax((nl / np.sqrt(cur ** 2 + geo ** 2))[inside]):.3g} ({kind})',
     '{np.nanmax((nl / cur)[inside]):.3g} ({kind})', ['test_compare_runs_reference_over_the_same_strips']),
    ('null_limits', CR, "lines.append(row + '  ' + NULL_LIMITS[tag])", 'lines.append(row)',
     ['test_compare_runs_reference_over_the_same_strips']),
    ('ref_check', CR, "for p in check([dss[0], r], [labels[0], 'ref'], a.vary)", 'for p in []', [REF]),
]


def sha(paths):
    h = hashlib.sha256()
    for p in sorted(paths):
        with open(p, 'rb') as f:
            h.update(p.encode() + f.read())
    return h.hexdigest()


def sources():
    out = []
    for d in (ANALYSIS, VERIFY):
        for r, _, fs in os.walk(d):
            if '__pycache__' in r:
                continue
            out.extend(os.path.join(r, f) for f in fs if f.endswith(('.py', '.ini')))
    return out


def copy_tree(dst):
    shutil.copytree(ANALYSIS, os.path.join(dst, 'analysis'), ignore=shutil.ignore_patterns('__pycache__'))
    shutil.copytree(VERIFY, os.path.join(dst, 'verify'), ignore=shutil.ignore_patterns('__pycache__'))
    return os.path.join(dst, 'analysis')


def run_suite(adir, targets=None, verbose=False):
    # own --basetemp: parallel sessions sharing $TMPDIR/pytest-of-<user>/ prune each other's folders
    cmd = [sys.executable, '-m', 'pytest', '-v' if verbose else '-q', '-rfE', '-p', 'no:cacheprovider',
           '--basetemp', os.path.join(os.path.dirname(adir), 'pytest_tmp'), os.path.join(adir, 'tests')]
    if targets:
        cmd += ['-k', ' or '.join(targets)]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=adir)
    failed = sorted(set(re.findall(r'^(?:FAILED|ERROR) \S+::(\w+)', r.stdout, re.M)))
    summary = (r.stdout.strip().splitlines() or [''])[-1]
    if r.returncode not in (0, 1):                     # 1 = tests failed; anything else = the run broke
        summary = f'PYTEST RC {r.returncode}: {summary} {r.stderr.strip()[-300:]}'
    if verbose:
        return r.returncode, failed, summary, sorted(set(re.findall(r'::(test_\w+) SKIPPED', r.stdout)))
    return r.returncode, failed, summary


def one(mut, root, full):
    mid, fn, old, new, targets = mut
    d = os.path.join(root, mid)
    adir = copy_tree(d)
    path = os.path.join(adir, fn)
    txt = open(path).read()
    n = txt.count(old)
    if n != 1:
        return mid, None, [], f'old text occurs {n} times in {fn}', targets
    open(path, 'w').write(txt.replace(old, new))
    rc, failed, summary = run_suite(adir, None if full or not targets else targets)
    shutil.rmtree(d, ignore_errors=True)
    return mid, rc, failed, summary, targets


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--full', action='store_true', help='run the whole suite for every mutant')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--out', help='also write the table to this file')
    a = ap.parse_args(argv)
    before = sha(sources())
    root = tempfile.mkdtemp(prefix='diag_mut_', dir=os.environ.get('TMPDIR'))
    lines = []
    rc0, failed0, summ0, skipped0 = run_suite(copy_tree(os.path.join(root, 'M0')), verbose=True)
    all_tests = sorted(set(re.findall(r'^def (test_\w+)', open(os.path.join(HERE, 'test_analysis.py')).read(), re.M)))
    lines.append(f'M0 (unchanged copy): rc {rc0}  {summ0}')
    ok = rc0 == 0
    broken_by = {t: [] for t in all_tests}
    with cf.ThreadPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        res = list(ex.map(lambda m: one(m, root, a.full), MUTANTS))
    for mid, rc, failed, summary, targets in res:
        if rc is None:
            verdict = 'BAD MUTANT'
            ok = False
        elif not targets:
            verdict = 'caught' if rc != 0 else 'not caught (no test guards it: listed)'
        else:
            miss = [t for t in targets if t not in failed]
            verdict = 'caught' if rc != 0 and not miss else f'NOT CAUGHT (missing {miss})'
            ok &= rc != 0 and not miss
        for t in failed:
            broken_by.setdefault(t, []).append(mid)
        lines.append(f'{mid:18s} {verdict:40s} fails: {", ".join(failed) or "-"}   [{summary}]')
    lines.append('')
    unguarded = [t for t in all_tests if not broken_by.get(t) and t not in skipped0]
    if skipped0:
        lines.append(f'skipped in M0 (cannot fail, not counted): {skipped0}')
    for t in all_tests:
        lines.append(f'{t:55s} broken by: {", ".join(broken_by.get(t, [])) or "NONE"}')
    if unguarded:
        lines.append(f'tests no mutant breaks: {unguarded}')
        ok &= not a.full or not unguarded
    after = sha(sources())
    lines.append(f'sources unchanged: {before == after} (sha256 {after[:16]})')
    ok &= before == after
    lines.append('MUTANTS ' + ('PASS' if ok else 'FAIL'))
    txt = '\n'.join(lines)
    print(txt)
    if a.out:
        with open(a.out, 'w') as f:
            f.write(f'# mutants.py {"--full " if a.full else ""}(root {root})\n{txt}\n')
    shutil.rmtree(root, ignore_errors=True)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
