# Testing, gates and how to check a change

This page tells a coding agent how FESOM3 (FESOM_F in the human docs) is tested today: the `ctest`
suite registered in `test/CMakeLists.txt` (what each case checks, which external meshes and data it
needs, how to run all or one), the shell gates in `tools/` (which are current, which are retired
FESOM2-oracle byte-gates, which submit Slurm jobs), the conservation driver `fesom_conserve`, and the
checklist a reviewer expects before a change is accepted. Background and measured numbers are in
TESTING.md (§5 ctest, §6–§8 gates), docs/HANDOFF.md ("Tests and tools of the plan", "Gate migration
for hybrid meshes") and docs/LESSONS.md. Where this page and those docs disagree, this page follows the
code.

Key fact first: bit-identity with FESOM2 is **retired** (the vertex bottom made the model deliberately
different, TESTING.md §6). The live net is self-consistency: exact unit tests, conservation to
round-off, partition independence, restart exactness, and "switch off = byte-identical to the build
before".

## 1. The ctest suite

### 1.1 How cases are registered

| Helper | Where | What it does |
|---|---|---|
| `add_fesom_test(<name> <np>)` | `CMakeLists.txt:168` | builds `test/<name>.F90` once (linked with `fesom3` and `fesom3_test_util`), registers `<name>_np<np>` as `mpirun $FESOM3_MPI_LAUNCH_FLAGS -np <np> <bin>` |
| `require_files(<test> <file>...)` | `test/CMakeLists.txt:55` | sets `DISABLED TRUE` if any file is missing **at configure time** (ctest: "Not Run (Disabled)"; reconfigure after adding a mesh) |
| `add_mesh_test(<test> <target> <mesh> <np> [ENV...])` | `test/CMakeLists.txt:66` | runs `<target>` with `FESOM3_MESH_DIR=<mesh>` plus extra env; calls `require_files(<mesh>/nod2d.out)` |
| `add_default_mesh_test(<target> <mesh> <np>...)` | `test/CMakeLists.txt:75` | `add_fesom_test` at each np + `require_files` on the test's built-in default mesh |
| `fesom3_test_util` | `test/test_util.F90` | shared mesh setup (`FESOM3_MESH_DIR`, `FESOM3_TEST_ROTATE`), `check`, `finish` (prints `<test> (npes=N): ALL PASS`, else `error stop 1`, `test/test_util.F90:66`) |

Other mechanisms used in the file:
- **Per-test environment**: `set_tests_properties(... ENVIRONMENT "...")`. Knobs: `FESOM3_MESH_DIR`,
  `FESOM3_TEST_ROTATE` (1 = read pi/pi_w/core2_w rotated 50/15/-90), `FESOM3_TEST_PATCH=mixed|quad`
  (analytic patch, np 1), and model switches (`FESOM3_WHICH_ALE`, `FESOM3_SSH_SE`, `FESOM3_RK3`, ...).
- **Guard ("teeth") tests**: a `PASS_REGULAR_EXPRESSION` on the stop message plus a
  `FAIL_REGULAR_EXPRESSION` on a line printed only if the program went on (`did NOT stop`, the drift
  line, `fesom_conserve: step `). There is **no `WILL_FAIL`** anywhere: a PASS regex makes ctest ignore
  the exit code and WILL_FAIL would invert after the regexes (rationale `test/CMakeLists.txt:431-446`).
  Copy this regex-pair pattern for a new guard.
- **Fixtures**: an np 1 run writes a reference by global id, np 2/4/8 compare with it:
  `icdet_{piw,mixcut}`, `ichist_piw` (`test/CMakeLists.txt:561-584`), `se_p4_ref` (`:600-601`).
  `ctest -R` on a dependent case also runs its setup case.
- **Run-time skip**: pi-mesh `fesom_conserve_*` cases set `SKIP_REGULAR_EXPRESSION "cannot open;No such
  file"` instead of `require_files`.
- **Shared configs** kept in sync with scripts: `_prod_ocean` (`:378`, = `tools/prod_env.sh`) and
  `_wsplit_cfg` (`:415`, = `WSPLIT_CFG` in `tools/run_conserve_pi.sh`).

### 1.2 What is registered (hand count)

There was no build tree, so `ctest -N` could not be run; the numbers below are a **hand count** made by
expanding every loop in `test/CMakeLists.txt` (794 lines). Total: **222 cases** (TESTING.md still says
176/177).

| Group | Cases |
|---|---|
| `test_*.F90` programs, all registrations | 142 |
| — of these on the hybrid meshes (cut-outs, pi_w, core2_w) | 84 |
| `fesom_conserve_*` (driver `src/drivers/fesom_conserve.F90`) | 59 (47 runs + 12 guards) |
| other driver cases: `fesom_icgather_*` 8, `fesom_analytic_np{1,2}` 2, `fesom_cutoff_conserve_pi_w` 1, `fesom_stepfull_mr_rk3_noinit_np1` 1 | 12 |
| tool-based: `meshdiag_{mixed,quad,pi_w}` 3, `fesom_ini_{aux3d,nodepth,onelem,count1,nonconvex}` 5, `dump_diff_selftest` 1 | 9 |

By external data. The two mesh paths below are **installation-specific defaults hard-coded in
`test/CMakeLists.txt:47-53`** (Levante; the test sources repeat the pi default). They are plain
`set()` variables, not cache variables, so `-D` on the cmake line does not override them: to use
other meshes, edit those `set()` lines (or provide the same paths) and reconfigure. At run time a test
that uses the shared mesh setup also reads `FESOM3_MESH_DIR` (`test/test_util.F90:41-42`), but
`require_files` still checks the hard-coded path at configure time.

| Needs | Cases | If absent |
|---|---|---|
| nothing (synthetic partitions, analytic patches, in-memory meshes, early guards) | 27 | — |
| pi mesh, default `/home/a/a270088/port2/fesom2/tests/data/MESHES/pi` (installation-specific, `test/CMakeLists.txt:52`) (+ IC file for `fesom_conserve`) | 77 | 14 DISABLED (`require_files`/`add_mesh_test`); 41 driver cases SKIP at run time (if the error text matches the skip regex; unverified at np 1); **22 FAIL**: the plain `add_fesom_test` cases of `test_partit, test_halo, test_mesh, test_vinv, test_muscl_onthefly, test_ivertvisc, test_wsplit, test_wimpl_tra, test_bottom` (lines 12-33), `test_minlayers_np1`, `test_shared_elem_np1` |
| hybrid meshes, default under `/work/ab0995/a270029/meshes` (installation-specific, `test/CMakeLists.txt:47`) (`nemo025q_cut`, `nemo025mix_cut`, `pi_w`, `core2_w`), IC `/pool/data/AWICM/FESOM2/INITIAL/phc3.0/phc3.0_winter.nc`, JRA55 `/pool/data/AWICM/FESOM2/FORCING/JRA55-do-v1.4.0` | 118 | 117 DISABLED; `test_ice_mass_missing_col_np1` (`:179`) has no `require_files` and FAILS |

So "all green" only means something on a filesystem with these meshes. A missing `dist_N/` file in an
existing mesh directory FAILS (it is not disabled).

### 1.3 The unit tests (`test/test_*.F90`)

| Program | Checks | np registered |
|---|---|---|
| `test_params` | constants equal FESOM2 v2.7.3 bitwise; namelist readers accept valid, reject malformed | 1 |
| `test_types` | every derived type survives unformatted write/read, max\|Δ\| = 0 | 1 |
| `test_partit` | owned nodes/edges partition exactly, halos redundant; `dist_N/format.out` sections (`FESOM3_EXPECT_FORMAT=1`); 33 neighbour PEs must stop | 1,2,8 + hybrid |
| `test_halo` | halo identity (field = global id) for node/element exchanges; stale-halo probe | 1,2,8 |
| `test_dump` | `mod_dump` node + element records round-trip | 1 |
| `test_mesh` | clockwise orientation, areas, `gradient_sca` on constants / linear fields (pi + analytic) | 1 |
| `test_vert_spline` | spline d/dz on a stretched column vs the exact value for q = x² | 1 |
| `test_vinv` | vector-invariant momentum advection: exact cases on `cartesian=.true.` geometry (no oracle, L54) | 1,2 + patches/cut-outs |
| `test_muscl_onthefly` | on-the-fly MUSCL kernel == stored-array reference fed by the RK3 rule, bitwise (part R) | 1,2 + cut-outs |
| `test_ivertvisc` | implicit vertical viscosity: implicit `w_i` advection has the form of the momentum scheme (L57) | 1,2 + patch/cut-out |
| `test_wsplit` | smooth w split function (C¹ closed forms) + halo contract of `w_e/w_i` | 1,2 |
| `test_wimpl_tra` | implicit vertical advection of the FCT low order with `w_i` (`adv_tra_vert_impl`) | 1,2 |
| `test_bottom` | bottom-at-vertices contract: element bounds from vertex columns, edge interval, Redi wet-area average; full halo at np>1 | 1,2,8 |
| `test_io_decomp`, `test_io_decomp_gather` | writer redistribution and its inverse, bitwise, synthetic round-robin partition (no mesh) | 1,2,8 / 1,2 |
| `test_io_posix` | rename/unlink/rmdir/fsync/rmtree shims without fork after `MPI_Init` | 1 |
| `test_vector_rotate` | `vector_r2g` is the inverse of `vector_g2r` (round-off) | 1 |
| `test_io_means` | `namelist.io` parser round trip | 1 |
| `test_mesh_read` | `read_mesh` on tri/quad/mixed vs an independent file read; orientation; 5 malformed `elem2d.out` stops | 1,2 + hybrid |
| `test_geom_mixed` | mixed geometry identities G1–G6 (areas, kite weights `elem_w`, Green–Gauss gradient) | hybrid |
| `test_halo_ext` | `exchange_edge` / `exchange_nod_full` round trips; a dist_N without `format.out` stops | hybrid 1–8 |
| `test_ssh_stiff` | SSH matrix pattern, row sums, symmetry, triangle == old assembly, checkerboard null mode (L65) | hybrid |
| `test_pgf_mixed`, `test_updown_mixed`, `test_coupling_mixed` | PGF of resting/linear states; MUSCL up/downwind search + linear exactness; kite-weighted surface stress | hybrid |
| `test_ice_dyn_mixed`, `test_ice_mass` | EVP/mEVP strain/stress adjoint, rest state; ice FCT mass matrix, lumped mass, bounds | hybrid |
| `test_redi_kmin` | `init_Redi_GM` taper blend K1–K5 | mixed cut-out 1,2 |
| `test_minlayers` | a 1-layer column must stop the mesh walk (`fewer than 2 layers`) | 1 |
| `test_shared_elem` | `com_elem2D_shared` vs an allgather oracle, its exchange, the sync in `update_vel`; error stops | pi 1/2/8, hybrid |
| `test_ssh_se` | split-explicit: coefficients, knobs, CFL guard, substeps, invariants, restart registry, np 1 vs 2/8 | pi 1,2,8 |
| `test_rk3` | RK3 knobs, kernel hooks, stage blocks (K, R1–R12, Z), `rk3_init` guards | pi 1,2 |
| `test_ssh_ic0` | IC(0) preconditioner C1–C6 (no shift, L Lᵀ = B on the pattern, fewer iterations) | hybrid 1–8 |

The `fesom_conserve_*` cases cover zstar (np 1/2, Redi, KPP, TKE, w split, vector invariant), linfs
with `FESOM3_LINFS_CONSERVE=TS`, the cut-outs with PP/KPP/TKE/GM/Redi and with sea ice (EVP, mEVP),
the shared-element gate (`FESOM3_DIVSUM_TOL`), split-explicit and RK3 (linfs and zstar, CG and SE),
IC(0), and the guard stops of each switch. `fesom_icgather_*` checks that the deterministic IC fill
(`FESOM3_IC_EXTRAP_DET`) gives the np 1 IC bit for bit at np 2/4/8, and that the historical fill does
not (the teeth). `fesom_analytic_np{1,2}` only proves wiring: its step is a step counter (LESSONS L53).

### 1.4 Running

Builds go to `build_<compiler>_<precision>/` (`configure.sh`; README.md §2). From the build tree:

```bash
ctest -N                                   # list (after configure)
ctest -j 8 --output-on-failure             # all
ctest -R '^test_ssh_stiff' --output-on-failure   # one program, all its cases
ctest -R 'fesom_conserve_rk3_zstar_np1$' -V      # one case, full output
ctest -R '_np8$'                           # by rank count (names end in _np<N>, except
                                           #   meshdiag_*, fesom_ini_*, dump_diff_selftest,
                                           #   fesom_cutoff_conserve_pi_w)
ctest -E 'cutoff|_np8$'                    # exclude the slow / wide ones
```

- **Login-node MPI flags.** `FESOM3_MPI_LAUNCH_FLAGS` (cache, `CMakeLists.txt:157`) is
  `--mca pml ob1 --mca btl self,vader --mca btl_vader_single_copy_mechanism none --oversubscribe`.
  The single-copy switch is required: Open MPI 4.1.2's knem registration cache delivers stale payloads
  after glibc heap trims (LESSONS L61; repro `tools/run_mpi_knem_stale_repro.sh`). An old build tree
  gets the switch added on reconfigure (`CMakeLists.txt:161-166`). `env.sh:43` exports the same as
  `OMPI_MCA_btl_vader_single_copy_mechanism=none`. Any hand-written login-node `mpirun` needs it too.
- **Run time**: documented as "under a minute with `ctest -j 8`" (TESTING.md §5) and "~50 s" for 153
  cases (HANDOFF.md:732); the suite has grown since (unverified for 222 cases).
- TESTING.md §11 asks for `ulimit -s unlimited` before `ctest`.
- A new test file: add `add_fesom_test(test_<x> <np>)` lines (sources in `test/` are not globbed);
  mesh-dependent cases through `add_mesh_test` / `add_default_mesh_test` so a missing mesh disables
  them. New drivers in `src/drivers/` and library files are globbed (`CMakeLists.txt:104-130`).

## 2. Scripts in `tools/` (113 files + 9 in `tools/mesh/`)

### 2.1 Current gates (none runs the FESOM2 ocean model as an oracle)

The one comparison with FESOM2 that is still current is the partitioner check: `run_ini_compare.sh`
runs FESOM2's own `mesh_part` build (`F2_INI`, `tools/run_ini_compare.sh:46, 117`) and compares its
partition files with `fesom_ini`'s. That is a check of the mesh tool, not of the model; the retired
ocean-model oracle gates are in §2.2.

| Script | Checks | Mesh / ranks | Where | Pass line |
|---|---|---|---|---|
| `run_conserve_pi.sh` | `fesom_conserve`, ~67 configs by hand count: zstar (np 1/2/8, 15 physics combos), linfs (invariants only), linfs+TS, shared elements, SE and RK3 blocks with gated `SE_CHECK`/`RK3_CHECK` maxima | pi, 1/2/8 | login, mpirun | `run_conserve_pi: GATE OK` |
| `run_bottom_audit.sh` | element-bottom shift vs numbers predicted from the mesh files (pi 651/5839 changed, +1.55 %; core2 10465, +0.38 %; 0 stagnant cells) | pi, CORE2, 1 | login | `run_bottom_audit: AUDIT OK` |
| `run_cutoff_conserve_pi.sh` | conserving ice cut_off: per-step salt residual ≤ 1e-15, run ≤ 1e-14 with the switch; loss visible without; with `REF_BIN` switch-off checkpoints byte-identical to the base build | pi_w, 1/2 | login (also ctest, 48 steps) | `run_cutoff_conserve_pi: GATE OK` |
| `run_tri_regression.sh` | new build vs a frozen reference binary, tiered round-off tolerances (header table); `decomp:` np 1 vs N from one checkpoint; `conserve:` | pi, CORE2, pi_w; ≤ 8 | login (~5 min) | `PASS <case>` per case, exit 0 |
| `run_cutout_short.sh` | 5-day prod/prodpp/cons runs, np 1 vs 2/8 from one checkpoint, checkerboard series | NEMO cut-outs; ≤ 8 | login (~25 min) | `PASS <kind>:<mesh>` |
| `run_g0_se.sh` | G0: switch off → CORE2 checkpoint, dumps, step lines and the `run_conserve_pi.sh` log byte-identical to frozen references | CORE2 np 2, pi | **allocation** (header :32) | `G0 GREEN: byte-identical ...` |
| `run_restart_gate_core2.sh` | split run (K steps, checkpoint, fresh process) == straight run, checkpoint + live dumps max\|Δ\| = 0 | CORE2, 1/2 | login | `PRIMARY GATE GREEN` |
| `run_restart_gate_multirank.sh` | np 2 checkpoint restored at np 8 and rewritten equals the original | CORE2, 2→8 | login | `SECONDARY GATE GREEN` |
| `run_restart_gate_zstar.sh` | zstar exact restart with `FESOM3_RESTART_ZSTAR_EXACT=1`; restore round trip | pi or CORE2, 1/2/8 | login | `GATE GREEN` |
| `run_restartroundtrip.sh`, `run_restartstate.sh`, `run_restartsmoke.sh`, `run_restartcrash.sh`, `run_restart_lifecycle.sh` | restart write/read path, store set, atomic finalize, 2-segment resume | pi / CORE2, 1/2 | login | `GATE GREEN` / `FUNCTIONAL GATE GREEN` |
| `run_output_gate.sh`, `run_zarrsmoke.sh` | Zarr output against a generator formula; np 1 == 2 == 8 | pi | login | `GATE GREEN` |
| `run_ini_compare.sh`, `run_ini_mixed.sh` | `fesom_ini` byte-equal to FESOM2's own `mesh_part` build; quad/mixed outputs checked by `tools/mesh/check_dist.py` | pi, CORE2, NEMO | login | `PASS` |
| `run_clocktest.sh` | `mod_clock` calendar table and `.clock` round trip | none | login | `fesom_clocktest: PASS` |
| `tools/mesh/test_nemo_meshq.sh`, `tools/mesh/test_mesh_tools.sh` | Python mesh tools (NEMO→quad port vs MATLAB output, dead ends, split, cut) | NEMO | login | exit 0 |

Called by ctest, not run by hand: `check_meshdiag.py` (`MESHDIAG CHECK PASS`), `check_fesom_ini.sh`,
`dump_diff.py --selftest`.

**Defaults that point into other accounts' directories** (set the variable before running):
the run directory `RUN`/first argument defaults to a developer's scratch folder on Levante in
`run_restart_gate_core2.sh:37`, `run_restart_gate_multirank.sh:23`, `run_restartroundtrip.sh:24`,
`run_output_gate.sh:17`, `run_restart*.sh`, `run_zarrsmoke.sh:11`, `run_clocktest.sh:18`;
`run_tri_regression.sh` and `run_cutout_short.sh` default `ROOT` and the binaries to
a developer's work folder on Levante; `run_ini_compare.sh:47` and `run_ini_mixed.sh:35` default
`MESH_ROOT` to the shared hybrid-mesh folder of `test/CMakeLists.txt:47`, and **`fesom_ini` writes its outputs into those mesh
directories** (the ones ctest reads); `run_clocktest.sh:15` defaults `F3` to another user's tree (its
`mpirun` gets the single-copy setting from the sourced `env.sh`, `run_clocktest.sh:20`, `env.sh:43`).
`run_bottom_audit.sh` writes to `/tmp/bottom_audit_$USER`
unless given a run dir. `run_cutoff_conserve_pi.sh` creates `cutoff_conserve.XXXXXX` in `$PWD`.

### 2.2 Retired, perf and helper scripts

- **Retired FESOM2-oracle byte-gates** (do not use as evidence): every `run_*_gate*.sh` that compares
  with FESOM2 dumps (`run_step_gate*`, `run_stepdyn_gate_multirank`, `run_geom_gate*`,
  `run_pressure_gate*`, `run_advhor_gate*`, `run_forcing_gate`, `run_ic_gate_core2`, `run_ice*_gate*`,
  `run_evp_gate_core2`, `run_lifecycle_*_gate_*`, `run_tke_replay_gate_core2`, `run_meshdiag_gate`),
  the 16 oracle runners `run_*dump*.sh` plus `run_oracle_pi.sh`, `run_kppinit_oracle.sh`,
  `run_lifecycle_core2.sh`, `run_lifecycle_forced_core2.sh` (they run a FESOM2 build, `F2=`, in a developer's home folder),
  and the oracle diff tools `geom_diff.py`, `advhor_diff.py`, `pressure_diff.py`, `tke_dump_diff.py`,
  `extract_gid.py`, `onset_allnode.py`.
- **Slurm**: the 13 `*.sbatch` files are batch scripts (submit with `sbatch`; most call `srun`):
  `run_ab_forcing_*` (forcing A/B), `run_bench_f{2,3}_scaling`, `run_prof_f3_dist{128,512}` (perf),
  `run_lifecycle_{2yr_*,bisect_dumpall,ftz_gate,long_gate}_dist864` (oracle-era M8 runs),
  `run_se_screen_core2` (SE physics screens). `run_lifecycle_forced_core2.sh:132` and
  `run_lifecycle_fullynative_gate_multirank.sh:77` call `srun` when inside an allocation. No script
  calls `sbatch` itself. In a managed setup, ask before submitting any of these or before `salloc` for
  `run_g0_se.sh`.
- **Helpers**: `prod_env.sh` (production physics as `FESOM3_*` env), `lib_ini.sh`, `make_dist1.py`,
  `zarr_diff.py` (store comparison: `--output-cmp`, `--restart`, `--roundtrip`, ...), `cutout_diag.py`,
  `se_twin_diff.py`, `bottom_delta.py` (used by the bottom audit).
- **Mesh tools** (`tools/mesh/`): `nemo_meshq.py`, `remove_deadends.py`, `split_quads.py`,
  `cut_region.py`, `check_mesh.py`, `check_dist.py`, `mesh_io.py` (workflow: HANDOFF.md "Mixed-mesh
  setup workflow").
- **Debug**: `run_mpi_knem_stale_repro.sh` + `mpi_knem_stale_repro.F90` (L61 evidence).

## 3. Conservation gates

### 3.1 `fesom_conserve` (`src/drivers/fesom_conserve.F90`)

An **unforced** run (all surface fluxes zeroed, `:425-426`) of the multi-rank step `step_oce` with
per-step invariants, checked before step 1 and after every step in `subroutine check_invariants`
(`:745`):

1. heat and salt content Σ tr·hnode·areasvol over owned wet cells (`:753-775`, real64 sums);
2. volume Σ hnode·areasvol (`:779`), separate from (1) because errors in h and T can cancel;
3. T10: `UV(:,nz,e) == 0` exactly for `nz >= nlevels(e)` (no velocity in partly-land prisms, `:793`);
4. `zbar_e_bot(e) == zbar(nlevels(e))` and `helem == Σ elem_w·hnode` over the element range
   (`:807-830`, tolerance max(1e-13, 64 eps));
5. sea-ice masses Σ fct_lumpedmass·f of a_ice, m_ice, m_snow with `FESOM3_CONSERVE_ICE` (`:833`);
6. finiteness of UV, w, hnode, tracers and ice (`:862`).

Selection (env, parsed `:168-260`): `FESOM3_MESH_DIR` (default **CORE2**, `:170`), `FESOM3_IC_FILE`,
`FESOM3_NSTEPS` (default **3**), `FESOM3_WHICH_ALE` (default **linfs**), `FESOM3_CONSERVE_TOL` (unset
= **report only, exit 0 whatever the drift**), presence switches `FESOM3_REDI`, `FESOM3_FER_GM`,
`FESOM3_MIX_KPP`, `FESOM3_MIX_TKE`, `FESOM3_SHEAR_SPLINES`, `FESOM3_N2_SPLINES`, `FESOM3_WSPLIT`,
`FESOM3_CONSERVE_ICE`; value knobs `FESOM3_MOMADV_OPT`, `FESOM3_RVO_UPWIND`, `FESOM3_WSPLIT_MAXCFL`,
`FESOM3_WSPLIT_MINCFL`, `FESOM3_WSPLIT_EXPECT_SPLIT`, `FESOM3_WHICHEVP`, `FESOM3_DIVSUM_TOL`; and the
model's own `FESOM3_SSH_SE` / `FESOM3_SE_CHECK`, `FESOM3_RK3` / `FESOM3_RK3_CHECK(_TOL)`,
`FESOM3_LINFS_CONSERVE` (`src/oce/oce_ale_tracer.F90:67`), `FESOM3_SSH_PRECOND`,
`FESOM3_IC_EXTRAP_DET` (`:383`, needed for any np 1 vs np N comparison, L82).

Output (rank 0):

| Line | Meaning |
|---|---|
| `fesom_conserve: step <n>  heat=... salt=...` | per step (`:892`); `ice step` with ice |
| `... T10 VIOLATED`, `zbar_e_bot VIOLATED`, `helem VIOLATED`, `non-finite ...` | invariant broken, `error stop 1` |
| `relative drift over the run` / `heat:` `salt:` `vol :` / `done (N steps, which_ALE=...)` | end of run (`:611-618`) |
| `CONSERVATION OK within tol=` / `CONSERVATION VIOLATED, tol=` | only with `FESOM3_CONSERVE_TOL > 0` (`:639-654`); NaN drift fails |
| `shared elements (sync ON): max divsum=... -- OK within tol=` / `-- VIOLATED` | with `FESOM3_DIVSUM_TOL > 0` (`:620-638`) |
| `last-step w split ...`; `... (vacuous config)` | split statistics; with `EXPECT_SPLIT` too few split faces stop (`:689-743`) |
| `SE_CHECK step=`, `SE_CHECK_TAIL step=`, `RK3_CHECK step=` | per-step invariants from `src/oce/oce_ssh_se.F90:1739`, `:1861`, `src/oce/oce_rk3.F90:805` |

Plain linfs is not tracer-conserving (hnode frozen; pi 20 steps: heat -2.2e-4): gate drift only under
zstar or linfs with `FESOM3_LINFS_CONSERVE=TS`, at `1e-12` (measured ≤ ~4e-14, TESTING.md §6a).

### 3.2 The scripts around it

- `tools/run_conserve_pi.sh [NSTEPS]` — env `BIN`, `PIMESH`, `ICFILE`, `TOL` (1e-12), `MPIFLAGS`,
  `WSPLIT_CFG`. Each block's tail is printed; the SE/RK3 blocks gate the run maxima of the check lines
  with awk (thresholds = 1000-step levels × 100, in the header). Ends `GATE OK` / `GATE FAILED`.
- `tools/run_bottom_audit.sh [run_dir]` — `fesom_geomdump` + `bottom_delta.py`; skips a missing mesh.
- `tools/run_cutoff_conserve_pi.sh [NSTEPS]` — production driver `fesom_lifecycle_native_mr` on pi_w,
  June 1958 cold start; gates the `salt step` budget lines (`FESOM3_STEP_DIAG`).
- `tools/run_tri_regression.sh [case ...]` — exists; the triangle round-off regression of §2.1 with
  SSH solved to `FESOM3_SSH_SOLTOL=1e-14` so the comparison sees round-off, not CG tolerance (L60).

## 4. How to check a change

What a reviewer of this repository expects, derived from TESTING.md §4, §6a, §6c (G0), §6e and
LESSONS L9, L12, L53, L54, L58, L60, L64–L66, L81, L82:

1. **ctest green** on the Intel double-precision build, with the same DISABLED set as before (a newly
   disabled case is a missing mesh, not a pass).
2. **Default path byte-identical.** A new option is an opt-in `FESOM3_*` switch, default off. With it
   unset, outputs must be max|Δ| = 0 against a build of the base commit: checkpoints with
   `zarr_diff.py --output-cmp --rel-floor 0`, `FESOM_DUMP_ALL` dumps with `dump_diff.py --glob
   --rel-floor=0`, the `run_conserve_pi.sh` log. Templates: `run_g0_se.sh`, `REF_BIN` in
   `run_cutoff_conserve_pi.sh`. Build the base commit in a separate tree.
3. **An exact test for the new code** in `test/test_<x>.F90`: an analytic case or invariant that can
   fail (check it fails on a planted bug; a tautology is worse than nothing, L54); a positive control
   where the premise only holds locally (L81); split exactness by node class on mixed meshes (L66);
   apply operators to checkerboard/null patterns (L65); test intermediates so a failure localises (L9).
4. **Teeth for every knob**: an invalid value stops with a message; register it with the PASS/FAIL
   regex pair (§1.1). A gate config must be non-vacuous: measure the cap so the code path really runs
   (`FESOM3_WSPLIT_EXPECT_SPLIT`, L58).
5. **Conservation**: add a `fesom_conserve` config with `FESOM3_CONSERVE_TOL=1e-12` (ctest and
   `run_conserve_pi.sh`) and get `GATE OK`. Remember the driver only reports without the tolerance.
6. **np 1 vs np 2/8**: bitwise for partition-independent quantities; otherwise round-off, from one
   common state (one checkpoint or `FESOM3_IC_EXTRAP_DET`) with `FESOM3_SSH_SOLTOL=1e-14` (L60, L82).
   np 8 matters: at np 1 a local array sized with a global count is in bounds by accident.
7. **Restart exactness** if the change adds or reads state: register it in the restart set and run
   `run_restart_gate_core2.sh` (split == straight, max|Δ| = 0), `run_restartroundtrip.sh`, and for zstar
   `run_restart_gate_zstar.sh` (L78).
8. **Kernel changes on triangles/quads**: `run_tri_regression.sh` within its tiers; raise a tolerance
   only after a control run without the amplifier (mEVP for EVP, PP for TKE) and record the new
   measured level in the gate header (L64).
9. **Gate the real driver**, not an inline copy (L12), and read a driver's step before calling it a
   regression net (`fesom_analytic` steps a counter, L53).

## 5. Dumps and gid-keyed comparison

- `src/infra/mod_dump.F90`: env-gated per-substep dumps keyed by **global** id, so runs at different
  np compare record by record. Record: `int32 step | int32 substep | int32 gid | int32 nlevels |
  char[24] name | real64 values[nlevels]`. Env: `FESOM_DUMP_FILE` (nodes), `FESOM_DUMP_FILE_ELEM`,
  `FESOM_DUMP_MAXSTEPS`, `FESOM_DUMP_ALL` (every owned entity instead of 5 probes),
  `FESOM_DUMP_MINSTEP`. A no-op when unset. Same format as the old FESOM2 shim.
- `tools/dump_diff.py A B [--glob] [--threshold=T] [--rel-floor=R] [--ignore-substep=K]
  [--ignore-step]`: per-record max|Δ|, first diverging substep; exit 0 = match. Options take `=`
  (`--threshold T` with a space is a usage error). `--ignore-step` aligns a straight and a resumed run.
- Today the dumps serve the self-consistency gates: restart split vs straight
  (`run_restart_gate_core2.sh`, `run_restart_gate_zstar.sh`), G0 (`run_g0_se.sh`) and the frozen
  reference comparison (`run_tri_regression.sh`). `geom_diff.py` (format of `mod_geom_dump.F90`) is
  now used only through `bottom_delta.py`; the FESOM2-vs-FESOM3 use of all these tools is history.
