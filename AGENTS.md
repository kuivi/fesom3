# AGENTS.md: a guide to the FESOM3 code for coding agents

Read this page first. It says what lies where, how a step is computed, how to build, test and run,
and which traps cost the most time. Deeper pages are in [`docs/agents/`](docs/agents/). The human
docs (README.md, IMPLEMENTATION.md, TESTING.md, docs/LESSONS.md) have the full story; section 7 says
which doc answers which question.

Every statement about the code here points to a file you can open. Where a doc and the code disagree,
the code is right; the known cases are listed in
[docs/agents/doc-drift.md](docs/agents/doc-drift.md).

## 1. What the model is

FESOM3 (the docs call it **FESOM_F**; identifiers keep `fesom3`: the `FESOM3_` prefix, `fesom_*`
binaries, `build_*` folders) is a Fortran reimplementation of the FESOM2 ocean and sea-ice model.

- **Lineage.** The kernels were transcribed from FESOM2 v2.7.3 and matched it bit for bit up to
  milestone M10 (tags `m0` … `m10`). Since then the results differ on purpose (bottom at vertices,
  4-slot kernels); conservation, regression and self-consistency gates replace bit-identity
  (TESTING.md §6a).
- **Discretisation.** Cell-vertex finite volumes: scalars (T, S, η, w, Kv) on vertices, horizontal
  velocity on elements. Triangle, quad and mixed meshes run through one set of **4-slot** kernels
  (`MAX_NV = 4`, a triangle repeats its 1st vertex in slot 4; `src/types/mod_mesh.F90`).
- **Bottom at vertices.** `nlvls.out` (levels per vertex) is authoritative; an element is wet only
  where all its vertices are (IMPLEMENTATION.md §13).
- **Vertical coordinate.** ALE `linfs` (default) or `zstar` (`FESOM3_WHICH_ALE`). `zlevel` is not
  ported, and the driver does not reject it.
- **Time stepping.** AB2 (default) or three-stage RK3 (`FESOM3_RK3=1`).
- **Free surface.** Semi-implicit CG solve (default, Jacobi or IC(0) preconditioner) or split-explicit
  barotropic subcycling (`FESOM3_SSH_SE=1`).
- **Physics.** EOS (Jackett–McDougall form), PP / KPP / TKE vertical mixing, GM and Redi, MUSCL + QR4C
  tracer advection with an FCT limiter, a biharmonic horizontal viscosity, an optional
  vector-invariant momentum advection and a Courant-dependent implicit/explicit w split; sea ice with
  EVP or mEVP, FCT advection and thermodynamics; bulk air–sea fluxes from JRA55-do or CORE2 forcing.
- **Parallelism.** MPI only. Every kernel takes an optional `partit`; absent or one rank means the
  serial path (IMPLEMENTATION.md §4).
- **Platform.** Builds and runs on Levante (DKRZ) only: `env.sh` stops on any other host.

## 2. Repository map

```
src/params/   precision (WP, MP, WP_full), constants, physics parameters, mod_config
src/types/    t_mesh, t_partit, t_dyn, t_tracer, t_ice (section 3)
src/infra/    MPI halo layer, partition reading, loop bounds, shared elements, clock, timers, dumps
src/mesh/     mesh read, geometry, rotation, analytic test meshes
src/oce/      ocean kernels (30 files)
src/ice/      sea ice: EVP/mEVP, FCT, thermodynamics, ice-ocean coupling, ice step
src/forcing/  atmospheric forcing read and interpolation, bulk formulae, runoff/SSS climatologies
src/io/       Zarr writer, output means, mesh-diag store, restart, decomposition, netCDF, POSIX shims
src/step/     the ocean step: step_oce (AB2), step_oce_rk3, mod_model (analytic driver only)
src/drivers/  one program per file (35): the production driver, gates, smoke tests, the channel driver
mesh_part/    fesom_ini: FESOM2's mesh partitioner (METIS 5.1.0 in lib/metis-5.1.0)
test/         ctest unit and integration tests (test_*.F90, test/CMakeLists.txt)
tools/        gate scripts, sbatch examples, diff tools, tools/mesh/ Python mesh tools
config/       namelist.io example (output)
env/          Levante module files (shell.intel, shell.gnu)
cmake/        fesom_flags.cmake (compiler flags copied from FESOM2)
docs/         HANDOFF.md, LESSONS.md, plans/ (development logs), agents/ (this guide)
```

Key modules, one line each:

| File | What it holds |
|---|---|
| `src/params/mod_precision.F90` | `WP` (working precision), `MP` (mesh), `WP_full` (kept in real64 in single precision) |
| `src/params/mod_param_phys.F90` | physics parameters with FESOM2 defaults; drivers overwrite them in code |
| `src/params/mod_config.F90` | `which_ALE`, `dt`, `ab_epsilon`, run length, restart paths; `read_config` is not called by the model drivers |
| `src/params/mod_constants.F90` | g, density_0, r_earth, … |
| `src/infra/mod_halo.F90` | `exchange_nod`, `exchange_elem`, `exchange_elem_full`, `exchange_elem_shared`, `exchange_edge`, `exchange_nod_full`, `allreduce_sum/max` |
| `src/infra/mod_part_bounds.F90` | `owned_bounds`, `local_dims`, `is_multirank`: the loop bounds of every kernel |
| `src/infra/mod_partitioning.F90` | `par_init`, `par_ex`, `set_partition` (reads `dist_<NP>/`) |
| `src/infra/mod_shared_elem.F90` | one designated owner per border element; reads `FESOM3_SHARED_SYNC` |
| `src/infra/mod_clock.F90` | the FESOM2 calendar clock (`clock`, `clock_init`, `clock_nsteps`) |
| `src/infra/mod_timer.F90`, `mod_dump.F90` | timers (`TMR_*`); gid-keyed gate dumps (`FESOM_DUMP_FILE`) |
| `src/mesh/mod_mesh_read.F90` | `read_mesh` (one rank) / `read_mesh_local` (np > 1), file formats |
| `src/mesh/mod_mesh_areas.F90` | `compute_geometry`: areas, kite weights `elem_w`, gradients, edge vectors |
| `src/mesh/mod_mesh_rotate.F90` | rotated grid (`init_mesh_rotation`), cyclic wrap (`trim_cyclic`) |
| `src/mesh/mod_mesh_analytic.F90` | in-memory Cartesian test meshes |
| `src/oce/oce_ale.F90` | `compute_vel_nodes`, `update_vel`, `compute_hbar_ale`, `update_eta_n`, `vert_vel_ale`, w split, `update_thickness_ale` |
| `src/oce/oce_dyn_velrhs.F90`, `oce_dyn_vinv.F90` | momentum RHS: Coriolis, PGF, −g∇η, flux-form / vector-invariant advection |
| `src/oce/oce_dyn_visc.F90`, `oce_dyn_ivertvisc.F90` | horizontal viscosity (`opt_visc = 7` only); implicit vertical viscosity, wind, bottom drag |
| `src/oce/oce_ssh_rhs.F90`, `oce_ssh_solve.F90`, `oce_ssh_ic0.F90` | SSH stiffness matrix, RHS, CG solve, preconditioners |
| `src/oce/oce_ssh_se.F90` | split-explicit barotropic solver and its knobs |
| `src/oce/oce_rk3.F90` | RK3 stage helpers and knobs |
| `src/oce/oce_ale_tracer.F90` | tracer solve: advection call, diffusion, Redi, surface fluxes (`bc_surface`), S clamp |
| `src/oce/oce_adv_tra_*.F90`, `oce_muscl_adv.F90`, `oce_tracer_mod.F90` | tracer advection: dispatch, MUSCL, QR4C, upwind, FCT |
| `src/oce/oce_pressure_bv.F90`, `oce_pgf.F90` | EOS, hydrostatic pressure, N², slopes; pressure gradient |
| `src/oce/oce_ale_mixing_pp.F90`, `oce_mixing_kpp.F90`, `oce_mixing_tke.F90`, `oce_mo_conv.F90`, `oce_vert_spline.F90` | vertical mixing |
| `src/oce/oce_fer_gm.F90` | GM diffusivity, streamfunction, bolus velocity, Redi diffusivity |
| `src/oce/oce_initial_state.F90` | `do_ic3d`: T/S from netCDF climatology, hole filling |
| `src/step/mod_step_oce.F90`, `mod_step_oce_rk3.F90` | the ocean step |
| `src/io/mod_io_means.F90`, `mod_io_zarr.F90`, `mod_io_decomp.F90` | field output as Zarr stores |
| `src/io/mod_io_restart.F90` | checkpoints (one Zarr store per field + `checkpoint.json`) |
| `src/drivers/fesom_lifecycle_native_mr.F90` | **the production driver** (any rank count) |
| `src/drivers/fesom_conserve.F90` | the conservation and no-leakage gate driver (unforced, optional ice) |
| `src/drivers/fesom_channel.F90` | the idealised baroclinic channel (no rotation, cyclic length from env; [channel.md](docs/agents/channel.md)) |

The other drivers: `fesom_lifecycle*` (earlier lifecycle variants), `fesom_*dump*` (gate drivers that
write dumps, most of them written for the retired FESOM2 byte-gates), `fesom_*smoke`,
`fesom_restart*` (I/O gates), `fesom_icgather` (initial-state partition check), `fesom_analytic` and
`hello_mpi` (wiring tests). The first comment block of each file says what it does.

## 3. Data types (`src/types/`)

State lives in derived types passed as arguments; a routine gets only the types it touches.

| Type | File | Holds |
|---|---|---|
| `t_mesh` | `mod_mesh.F90` | connectivity (`elem2D_nodes(4,·)`, `edges`, `edge_tri`, `elem_neighbors`, `nod_in_elem2D`), geometry (`elem_area`, `area`/`areasvol`, `elem_w`, `gradient_sca(8,·)`, `edge_dxdy`, `coriolis`), vertical structure (`nl`, `zbar`, `Z`, `nlevels`, `ulevels`, `nlevels_nod2D`, `ulevels_nod2D`), the ALE thicknesses (`hnode`, `hnode_new`, `helem`, `hbar`, `hbar_old`, `dhe`, `zbar_3d_n`, `Z_3d_n`) and the SSH matrix `ssh_stiff` |
| `t_partit` | `mod_partit.F90` | MPI communicator, `npes`, `mype`; owned and halo sizes (`myDim_*`, `eDim_*`, `eXDim_*`), local-to-global lists `myList_*`, communication structures `com_nod2D`, `com_elem2D`, `com_elem2D_full`, `com_elem2D_shared`; `sync_shared_elem` |
| `t_dyn` | `mod_dyn.F90` | `uv`, `uv_rhs`, `uv_rhsAB`, `uvnode`, `w`/`w_e`/`w_i`, `cfl_z`, `eta_n`, `d_eta`, `ssh_rhs(_old)`, `fer_uv`/`fer_w`; options (`opt_visc`, `momadv_opt`, `use_wsplit`, the SE `se_*` and RK3 `rk3_*` state); `t_dyn_work` (density, pressure, N², shear, PGF, `Kv`, `Av`, KPP/TKE/GM/Redi work arrays, recomputed each step; exception: `work%tke` is prognostic and is a restart store with TKE, `src/types/mod_dyn.F90:91-97`, `src/io/mod_io_restart.F90:428-430`) |
| `t_tracer` | `mod_tracer.F90` | `data(i)%values` (T = 1, S = 2), `valuesAB`, `valuesold`, per-tracer scheme (`tra_adv_hor`, `tra_adv_ver`, `tra_adv_lim`); `t_tracer_work` (FCT and gradient work arrays, `tr_xy`, `tr_z`) |
| `t_ice` | `mod_ice.F90` | `data(1:3)` = a_ice, m_ice, m_snow; `uice`, `vice`; stresses; the surface-ocean copies `srfoce_*`; EVP parameters; `work` (EVP `sigma11/12/22`); `thermo` (thermodynamics parameters) |

**Sizes.** At np > 1, `mesh%nod2D`, `mesh%elem2D` and `mesh%edge2D` hold the **global** counts
(`src/mesh/mod_mesh_read.F90:443-444`), while the arrays are local: owned + halo. Take loop bounds
from `owned_bounds` / `local_dims` (`src/infra/mod_part_bounds.F90`), never from `mesh%nod2D`.

## 4. Build, test, run (Levante)

```bash
# anchor build (Intel, double precision, Release) -> build_intel_dp/bin/
./configure.sh --compiler intel --precision dp --clean --build
# options: --compiler intel|gnu, --precision dp|sp|hp, --debug (-> build_<c>_<p>_debug/), --jobs N,
#          -- <extra cmake args>.   --clean deletes the build folder first.

# out-of-tree build with the same flags (what configure.sh does)
source env.sh intel
cmake -S <src> -B <build> -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_Fortran_COMPILER="$FC" -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX"
cmake --build <build> -j 16      # add -DUSE_SINGLE_PRECISION=ON for sp
```

- `configure.sh` sources `env.sh <compiler>`, which loads the modules (`env/levante.dkrz.de/shell.intel`:
  intel-oneapi-compilers 2022.0.1, openmpi 4.1.2, netcdf-c 4.8.1, netcdf-fortran 4.5.3), sets
  `FC=mpif90 CC=mpicc CXX=mpicxx` and `OMPI_MCA_btl_vader_single_copy_mechanism=none`.
- CMake globs `src/<dir>/*.F90` into `libfesom3` and builds one executable per `src/drivers/*.F90`;
  `fesom_ini` comes from `mesh_part/` (`CMakeLists.txt`). A new library or driver file needs no CMake
  edit (a new test does), but after adding files do a **clean** rebuild (LESSONS L19).
- netCDF-Fortran is required (`nf-config` on `PATH`); liblz4 is optional (`HAVE_LZ4`).
- Heavy builds and runs belong on compute nodes (Slurm, account of your project); the login node is for
  small things.

**Test.**

```bash
# from the repository root
(cd build_intel_dp && ctest --output-on-failure)          # all registered tests
(cd build_intel_dp && ctest -R test_ssh_se --output-on-failure)   # one group by regex
(cd build_intel_dp && ctest -N)                           # list without running
bash tools/run_conserve_pi.sh                             # conservation gate, expect "GATE OK"
```

ctest launches `mpirun` with `FESOM3_MPI_LAUNCH_FLAGS` (shared-memory transport, oversubscribe;
top-level `CMakeLists.txt`). `test/CMakeLists.txt` registers about 222 cases (hand count); 195 of
them need meshes at fixed Levante paths (the pi mesh, the hybrid test meshes). Most of those are
registered **disabled** when the mesh is missing at configure time, but 22 plain pi-mesh tests and
one hybrid test fail instead, so read a red result in that light. Test sources in `test/` are not
globbed: a new test needs an `add_fesom_test` line. Details, counts and the current gate scripts:
[docs/agents/testing.md](docs/agents/testing.md).

**Run** (the production driver). `tools/prod_env.sh` holds the full production physics as `FESOM3_*`
variables; `tools/run_se_screen_core2.sbatch` is a Slurm job of this driver. A short example:

```bash
source env.sh intel
export FESOM3_MESH_DIR=/pool/data/AWICM/FESOM2/MESHES_FESOM2.1/core2   # dist_<NP>/ needed at NP > 1
export FESOM3_FORCING_DIR=/pool/data/AWICM/FESOM2/FORCING/JRA55-do-v1.4.0 FESOM3_FORCING=JRA55
export FESOM3_START_CLOCK="0 1 1958" FESOM3_NSTEPS=48
export FESOM3_WHICH_ALE=zstar FESOM3_MIX_TKE=1 FESOM3_SW_PENE=1        # physics switches
srun -n 128 ./build_intel_dp/bin/fesom_lifecycle_native_mr > run.log 2>&1
```

`FESOM3_FORCING_DIR` is required by this driver (it stops without it). Without `FESOM3_NSTEPS` the run
length is `FESOM3_RUN_LENGTH` × `FESOM3_RUN_UNIT` (default 2 years). Output (`FESOM3_OUTPUT`) and
restarts: [docs/agents/io.md](docs/agents/io.md). **To write checkpoints and resume from them, set
both** `FESOM3_RESTART=<dir>` (turns the restart machinery on; checkpoints go there) and
`FESOM3_RESTART_IN=<dir>` (where a launch looks for them), and run `mkdir -p <dir>` before the cold
start (trap 20). Mesh files, `fesom_ini` and partitions:
[docs/agents/mesh.md](docs/agents/mesh.md).

## 5. Configuration model

- The model drivers are configured by `FESOM3_*` **environment variables** plus values set in the
  driver code. They do not call `read_config` (`src/params/mod_config.F90`) or `read_param_phys`
  (`src/params/mod_param_phys.F90`); physics constants are assigned in the driver's setup
  (e.g. `fesom_lifecycle_native_mr.F90:517-535`, `546-696`).
- The production driver reads its block at `src/drivers/fesom_lifecycle_native_mr.F90:205-321` and
  more further down (forcing, clock, restart, output: lines 722-797, 803-887, 927-949). Library
  modules read their own knobs where they act: SSH solver (`oce_ssh_solve.F90`), split-explicit
  (`oce_ssh_se.F90`), RK3 (`oce_rk3.F90`), `FESOM3_LINFS_CONSERVE` (`oce_ale_tracer.F90`), IC filling
  (`oce_initial_state.F90`), shared sync (`mod_shared_elem.F90`), restart (`mod_io_restart.F90`).
- **Presence-based switches** are on when the variable is set and not empty, **also for `=0`**:
  `FESOM3_FER_GM`, `FESOM3_REDI`, `FESOM3_MIX_KPP`, `FESOM3_MIX_TKE`, `FESOM3_SW_PENE`,
  `FESOM3_SHEAR_SPLINES`, `FESOM3_N2_SPLINES`, `FESOM3_WSPLIT`, `FESOM3_CHL_SWEENEY`,
  `FESOM3_KPP_NONLCL`, `FESOM3_STEP_DIAG`, `FESOM3_MESHDIAG` (driver lines 229-304, 927).
  Unset them to turn them off. `FESOM3_OUTPUT` and `FESOM3_RESTART` take a directory; setting them
  turns the feature on (lines 752-754, 940). `FESOM3_RESTART_IN` only says where a launch looks for
  a checkpoint; it does nothing without `FESOM3_RESTART` (lines 738-747, 762-766).
- **Valued switches** parse a value: `FESOM3_MOMADV_OPT` (1 or 2, else stop), `FESOM3_RVO_UPWIND`
  ([0, 1]), `FESOM3_WSPLIT_MAXCFL/MINCFL`, `FESOM3_ICE_CUTOFF_CONSERVE` (0/1), `FESOM3_WHICHEVP`,
  `FESOM3_STEP_PER_DAY`, `FESOM3_SSH_SE`, `FESOM3_SE_*`, `FESOM3_RK3`, `FESOM3_RK3_*`,
  `FESOM3_SHARED_SYNC`, `FESOM3_SSH_PRECOND`, `FESOM3_LINFS_CONSERVE`, `FESOM3_RESTART_ZSTAR_EXACT`.
  `FESOM3_SALT_ANOMALY`, `FESOM3_TIMING` and `FESOM3_FORCING_PERSIST` are on unless the value is
  exactly `0` (driver line 237, `mod_timer.F90:91`, `mod_forcing_read.F90:382`).
- Not checked: `FESOM3_WHICH_ALE` (any text but `linfs`/`zstar` takes the else branches),
  `FESOM3_FORCING` (anything but `JRA55` is CORE2), and unparsable numbers in `FESOM3_NSTEPS`,
  `FESOM3_START_CLOCK`, `FESOM3_STEP_PER_DAY`, `FESOM3_WHICHEVP` (`read(..., iostat=ios)` without a
  check). A misspelled variable name is ignored without a message.
- Interactions: `FESOM3_REDI` also turns GM on (driver line 546); with both `FESOM3_MIX_KPP` and
  `FESOM3_MIX_TKE` set, TKE wins.
- Fixed in code (no switch): rotation 50/15/−90 and cyclic length 360° (`read_mesh` call, line 342),
  `opt_visc = 7`, MUSCL / QR4C / FCT for both tracers, PP parameters, GM/Redi/KPP/TKE and sea-ice
  parameters, `alpha = theta = 1`.
- The only namelist the model reads at run time is `namelist.io` (output). `fesom_ini` reads its own
  `namelist.config`.

Full table of every variable, its default and which drivers read it:
[docs/agents/config.md](docs/agents/config.md).

## 6. How a step is computed (summary)

Per step the production driver calls (`fesom_lifecycle_native_mr.F90:1073-1217`): `clock` →
`ocean2ice` → native forcing (read, interpolate, bulk fluxes) → `ice_timestep` (EVP/mEVP, FCT,
`cut_off`, thermodynamics) → `oce_fluxes_mom`, `oce_fluxes` → `cal_shortwave_rad` → `step_oce` →
output, restart, diagnostics.

`step_oce` (`src/step/mod_step_oce.F90:85`), AB2: `compute_vel_nodes` → `pressure_bv` (EOS, N²) →
PGF → slopes (KPP/GM/Redi) → `compute_shear2` → mixing (PP/KPP/TKE) + `mo_convect` →
`compute_vel_rhs` → `viscosity_filter` → `impl_vert_visc_ale` → barotropic block (CG:
`compute_ssh_rhs_ale`, `solve_ssh_ale`, `update_vel`, `compute_hbar_ale`, `update_eta_n`; or SE:
`se_bt_forcing`, `se_subcycle`, `se_trim_finish`) → GM bolus → `vert_vel_ale` (w, CFL, w split) →
`solve_tracers_ale` → `update_thickness_ale`. With `FESOM3_RK3=1` the whole step is
`step_oce_rk3` (`src/step/mod_step_oce_rk3.F90`). Call tree with files, lines and halo exchanges:
[docs/agents/step.md](docs/agents/step.md).

## 7. Docs map

| Question | Where |
|---|---|
| build options, run example, the common run variables, meshes in use, output format | README.md §2, §4, §5, §6 |
| design: types, optional `partit`, halo layer, precision, 4-slot meshes, bottom at vertices, I/O, SE, RK3 | IMPLEMENTATION.md §3-§15 |
| validation method, ctest suite, gate catalogue, results, scaling | TESTING.md §4-§11 |
| why something is the way it is; past bugs and their causes (L1 … L85) | docs/LESSONS.md |
| development log, mixed-mesh workflow, file formats, mesh arrays, gate migration | docs/HANDOFF.md ("Hybrid (mixed triangle + quad) meshes", from about line 558) |
| per-feature plans and their findings | docs/plans/, docs/plans/completed/ |
| the split-explicit questions and answers | docs/se_question_packet.md |
| the bottom-at-vertices design note and the agent plan used to implement it | fesom3_bottom_extracted.txt, FESOM3_BOTTOM_CODEX_SYSTEM.md |
| mesh files, `fesom_ini`, geometry, rotation, a new mesh | [docs/agents/mesh.md](docs/agents/mesh.md) |
| every run variable | [docs/agents/config.md](docs/agents/config.md) |
| the step call tree | [docs/agents/step.md](docs/agents/step.md) |
| tests, gates, how to check a change | [docs/agents/testing.md](docs/agents/testing.md) |
| input files, output, mesh-diag store, restart | [docs/agents/io.md](docs/agents/io.md) |
| where the docs disagree with the code; open code problems | [docs/agents/doc-drift.md](docs/agents/doc-drift.md) |
| the idealised channel driver `fesom_channel`: knobs, output, restart, verification | [docs/agents/channel.md](docs/agents/channel.md) |

LESSONS entries are not in numerical order in the file; search for `## L<n> `.

## 8. Top traps

1. **`=0` turns a presence switch on.** `FESOM3_FER_GM=0` enables GM (section 5). Unset the variable.
2. **`mesh%nod2D` is global at np > 1.** Loop over `owned_bounds`/`local_dims` (section 3); they
   return the global counts when `partit` is absent or npes = 1 (`src/infra/mod_part_bounds.F90:36-50,
   62-74`). A routine that sizes its loop from `partit%myDim_*` directly gives empty loops and
   all-zero output, without an error, when it gets a `partit` whose dimensions were never set (a
   1-rank driver that did not call `set_partition`; `read_other_NetCDF`,
   `src/forcing/mod_forcing_other.F90:115-120`). At 1 rank in such a driver, omit `partit`
   (LESSONS L42).
3. **Fortran does not short-circuit.** `if (present(partit) .and. partit%npes > 1)` can touch an
   absent argument, and `if (k > 0 .and. mod(n, k) == 0)` can divide by zero. The code uses nested
   `if`s (`update_vel`, `src/oce/oce_ale.F90:162-178`; `mon_every`, driver lines 1159-1163).
4. **4-slot elements.** A triangle's slot 4 repeats slot 1. Weighted sums (`elem_w(4) = 0`,
   `gradient_sca` slot 4 = 0) and min/max are safe; counts and per-vertex updates over 4 slots are
   not (LESSONS L63). A missing neighbour is the element itself, never 0: on a boundary edge
   `edge_tri(2) == edge_tri(1)` (IMPLEMENTATION.md §7).
5. **Bottom at vertices.** Element levels are derived from vertex levels. `nlevels_nod2D_min` and
   `ulevels_nod2D_max` are 2-ring bounds, not aliases of the vertex column. A mesh that breaks the
   invariant `max over adjacent elements of nlevels(e) == nlevels_nod2D(n)` gives NaN
   (IMPLEMENTATION.md §13).
6. **Shared border elements.** An element belongs to every rank that owns one of its vertices; the
   copies must stay bitwise equal or volume leaks (`update_vel` syncs `uv`; LESSONS L70). Per-element
   arithmetic must not depend on the local element index: under `-no-prec-div` a division by a
   loop invariant rounds differently in the vectorised body and the remainder (LESSONS L71B; also L7).
7. **Two element halo rings.** `exchange_elem` fills the edge-sharing ring (`eDim`),
   `exchange_elem_full` also the node-only ring (`eXDim`). Use the one the consumer reads
   (LESSONS L56). The halo is overwritten by the owner, never summed.
8. **Login-node MPI corrupts large messages** unless `OMPI_MCA_btl_vader_single_copy_mechanism=none`
   (set by `env.sh` and the ctest flags; LESSONS L61). Do not drop it from a launcher.
9. **Clean rebuild after adding module files.** Incremental builds after new files gave ULP drift
   (LESSONS L19). `--debug` builds go to their own folder; never compare a Debug binary with a
   Release reference (LESSONS L14).
10. **Only `opt_visc = 7` exists.** `t_dyn` defaults to `opt_visc = 5` (`src/types/mod_dyn.F90:116`),
    which stops in `viscosity_filter` (`src/oce/oce_dyn_visc.F90:75-82`). A new driver must set 7.
11. **Drivers do not share init code.** Each driver allocates and configures its own state
    (`fesom_conserve.F90` header). A new work array or parameter has to be added in every driver that
    runs the step, or that driver crashes or silently differs.
12. **`dt` is fixed at setup.** `init_stiff_mat_ale` and `ice_setup` take `dt` once
    (driver lines 312-321, 657, 662). In the production driver, change the step with
    `FESOM3_STEP_PER_DAY`, not by editing `dt` later; every other driver has `dt` fixed in code.
13. **Hardcoded geometry.** All drivers that read a mesh file except `fesom_channel` (28 of 29) call
    `read_mesh(..., 50, 15, -90, 360, force_rotation=.true.)`:
    rotated grid with the pole at 50/15/−90 and a 360° cyclic length. A regional or channel mesh needs
    a code change there (see [mesh.md](docs/agents/mesh.md)); `fesom_channel` reads the mesh unrotated
    with the cyclic length `FESOM3_CYCLIC_DEG` ([channel.md](docs/agents/channel.md)).
14. **zstar restarts are bitwise only with `FESOM3_RESTART_ZSTAR_EXACT=1`** on both runs. An SE
    checkpoint read with SE off silently ignores the SE stores. Keep M and χ fixed in an SE restart
    chain (IMPLEMENTATION.md §14).
15. **New options must leave the default bitwise unchanged.** Every recent feature (SE, RK3, w split,
    conserving cut_off) is off by default and gated by "with the switch off the results are
    byte-identical to the build before" (TESTING.md §6c, §6e). Keep that rule.
16. **Flush-to-zero is part of the result.** The drivers force FTZ at start and every step
    (driver lines 333-335, 1075; LESSONS L51).
17. **`set -euo pipefail` in gate scripts** turns harmless non-zero exits (e.g. `ulimit -s`) into
    aborts on compute nodes (LESSONS L48).
18. **Python mesh tools** need `module load python3` (numpy/scipy); the system `python3` has neither
    (README.md §1).
19. **Default mesh paths are Levante paths.** The lifecycle drivers default to CORE2 under
    `/pool/data/AWICM/FESOM2/`; the small dump drivers to a pi mesh in a user home folder. Set
    `FESOM3_MESH_DIR` explicitly.
20. **A resume does not look in `FESOM3_RESTART`.** It looks for `restart.latest` and
    `test1.clock` under `FESOM3_RESTART_IN` (default: the folder of `FESOM_DUMP_FILE`, else `./`;
    driver lines 738-747), and only when `FESOM3_RESTART` is set (lines 752-766). Set only
    `FESOM3_RESTART` and the run cold-starts unless it runs in that folder; set only
    `FESOM3_RESTART_IN` and nothing is read or written. Set both to the same directory, as
    `tools/run_restart_lifecycle.sh:44` does, and create it first: the cold start writes
    `test1.clock` into it with `status='replace'` (lines 783-788) and fails if it does not exist.
21. **Field output does not survive a restart.** The output stores keep no restart state: a resumed
    run re-creates the current period's store and the means start from zero (from the code, not run;
    [io.md](docs/agents/io.md) §2). Use a new `FESOM3_OUTPUT` per segment or end segments on a period
    boundary.
22. **`fesom_ini` exits with status 0 also on errors** and keeps old `edges.out`, `edge_tri.out`,
    `edgenum.out`, `elvls.out`, `nlvls.out`. After changing `nod2d.out` or `elem2d.out`, delete them and
    `dist_*` first; success means `Total time` in its log (LESSONS L69; [mesh.md](docs/agents/mesh.md) §4).

## 9. Adding things

**A new driver.** Copy the closest existing driver (for a production-like run
`fesom_lifecycle_native_mr.F90`; for an unforced test `fesom_conserve.F90`) into `src/drivers/`; CMake
builds every file there as its own program. Keep the setup order: environment → `par_init` →
`set_partition` → `read_mesh` → `compute_geometry` → ALE thickness arrays → `t_dyn` / `t_tracer`
allocation and options (`opt_visc = 7`) → initial state → physics blocks → `init_stiff_mat_ale` →
`ice_setup` (if ice) → `rk3_init`, `se_init` → restart registration → loop calling `step_oce`
→ `par_ex`. `step_oce` stops if `FESOM3_SSH_SE=1` or `FESOM3_RK3=1` is set but `se_init` /
`rk3_init` were not called (`se_step_guard`, `rk3_step_guard`). Add a ctest entry in
`test/CMakeLists.txt` if the driver is a test.

**A new physics option.** The pattern of the w split, SE, RK3 and the conserving cut_off:

1. A field in the type it belongs to (`t_dyn`, `t_tracer`, `t_ice`, …) with a default that means "off"
   (e.g. `use_wsplit = .false.`, `src/types/mod_dyn.F90:135`).
2. The switch read in one place: the driver's environment block, or the module's own `*_read_env` /
   `*_init` (`se_read_env` in `oce_ssh_se.F90:203`, `rk3_read_env` in `oce_rk3.F90:164`). Decide
   presence vs value and stop on an invalid value (`error stop`, as `FESOM3_MOMADV_OPT` does).
3. The kernel takes an optional `partit`, loops over `owned_bounds`, and does the exchanges its
   consumers need.
4. The call in `step_oce` (and `step_oce_rk3`) behind the switch, so the off path runs the old code.
5. Restart: if the option adds prognostic state, register it in `mod_io_restart.F90` (LESSONS L78,
   L79) and decide what a resume without it does.
6. Tests: an exact or invariant unit test in `test/`, a `fesom_conserve` case in
   `test/CMakeLists.txt`, np 1 vs np 2 agreement, restart exactness, and proof that the default is
   bitwise unchanged ([testing.md](docs/agents/testing.md)).
7. Docs: the README table (§4), an IMPLEMENTATION.md section for a scheme, a LESSONS entry for what
   went wrong.

## 10. Doc drift found

34 places where the human docs or code comments disagree with the code, plus five code problems found
while writing this guide, are listed in [docs/agents/doc-drift.md](docs/agents/doc-drift.md).
