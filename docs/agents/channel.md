# The channel driver `fesom_channel` (idealised baroclinic channel)

`src/drivers/fesom_channel.F90` runs the zonally re-entrant baroclinic channel of Danilov and Wang
(2015, Ocean Modelling 93; "DW15"): unforced, ice-free, a meridional temperature gradient held by
relaxation at the two walls, eddies from baroclinic instability. Its purpose is to compare meshes
(uniform reference meshes against meshes with resolution transitions) and the two momentum
advection forms under identical physics. It is a test driver: it builds its own state and changes
no library module except one switch that is off by default (`FESOM3_VISC_CAP`, a cap of the
option-7 viscosity coefficient in `src/oce/oce_dyn_visc.F90`; section 2). Everything below is in the first comment block of the file too.

## Map

| File | Role |
|---|---|
| `src/drivers/fesom_channel.F90` | the driver (setup, analytic IC, relaxation, output, restart, diagnostics) |
| `tools/channel/run_channel.sbatch` | one run on one Levante node: the env block with every knob, restart folder, resume |
| `tools/channel/make_channel_mesh.py`, `add_vertical.py`, `check_channel_mesh.py`, `partition.sh` | channel meshes and partitions (`tools/channel/README.md`) |
| `tools/channel/verify/` | the driver's verification scripts (V3-V9) and their namelists; `zarr_np.py` reads the stores with numpy only |
| `src/oce/oce_pressure_bv.F90`, `src/params/mod_param_phys.F90` | the linear EOS (`eos_linear`, `eos_alpha`, `eos_beta`, `eos_tref`, `eos_sref`), set by this driver |

## 1. What a run does

1. **Mesh.** First, before the mesh is read, every `<mesh>/ini_*/namelist.config` (written by
   `tools/channel/partition.sh` for `fesom_ini`; the partition was computed with its `cyclic_length`)
   must hold `cyclic_length` equal to `FESOM3_CYCLIC_DEG` to 1e-9 deg, and at least one must exist; the
   run stops otherwise (`check_cyclic_namelists`). The geometric checks below cannot catch a period that
   is a little off: 38.6 deg on a 38.5-deg mesh passes them. Accepted risk: this proves
   that the run uses the partition's value, not that the partition used the right one; our partitions
   took the period from each mesh's `meta.txt` (uniform meshes: edge counts as predicted). Then
   `read_mesh(..., 0, 0, 0, FESOM3_CYCLIC_DEG, force_rotation=.false.)`: no rotation, the
   cyclic length from the environment (default 40 deg). Then it checks the mesh and stops with a
   message on: wall-flagged nodes (`nod2d.out` flag 1) whose median latitude per wall is more than
   1e-6 deg from `FESOM3_CHANNEL_LAT_S/_N`, or any of them more than 0.1 deg away; a boundary edge
   between unflagged nodes (the mesh is not periodic in L, or a flag is missing); a node longitude
   outside [0, L); an element wider than L/4 after the cyclic wrap; no element across the seam;
   seam elements more than twice as wide as the widest other element (L larger than the mesh period).
2. **Physics**: linear EOS in T, T and S tracers (S uniform and passive), PP mixing
   with constant background, instabmix, option-7 viscosity, quadratic drag, MUSCL + QR4C + FCT,
   linfs (or zstar), CG SSH solve, AB2. No forcing (all fluxes zero), no ice, no GM/Redi, no
   shortwave penetration.
3. **Initial state** per node from geographic coordinates (owned and halo nodes alike, so every
   partition gets the same field):
   `T = T0 + T0y*y + T0z*z [+ ic_offset] + A sin(2 pi k lon/L) sin(pi (lat - lat_s)/(lat_n - lat_s))`,
   `y = r_earth (lat - lat_mid)`, `z = Z_3d_n` (negative), `S = S0`, u = v = eta = 0.
4. **Wall relaxation**, after every `step_oce`, on all local nodes (owned + halo) and wet levels:
   `T = (T + dt r T_target)/(1 + dt r)`, `r = min(1, max(0, 1 - d/relax_deg))/relax_time`, d = latitude
   distance to the nearer wall, `T_target` = the IC without perturbation and offset. `valuesold` is
   not touched: the next step's `init_tracers_AB` builds `valuesAB` from the relaxed `values`. The
   coefficient and update loops are `!DIR$ NOVECTOR`, so a node gets the same bits on every rank
   (LESSONS L71B); the driver's halo check confirms it.
5. **Vorticity** is recomputed with `relative_vorticity` after `step_oce` for both momentum forms
   (with form 1 the array inside the momentum advection holds the start-of-step value).
6. **Field output**: two `mod_io_means` objects in two folders, because one object cannot hold a
   mean and a snapshot of the same name. Defaults: `<run>/out_means/` yearly float64
   means of `ssh ssh2 temp temp2 w w2 wmid zeta zeta2 twmid u v u2 v2`; `<run>/out_snap/` 5-daily
   float32 snapshots of `ssh temp u v w zeta`. Squares and products are formed by the driver at every
   step. `FESOM3_NAMELIST_IO_MEANS/_SNAP` replace a list by a `namelist.io` (rows
   `'<id>', freq, 'unit', precision, 'mean|snap'`). Extra ids: `salt`, `uv` (u*v), and the check
   fields `chk_c`, `chk_c2`, `chk_a`, `chk_a2` (section 4). `u`, `v` are plain element scalars (the
   mesh is not rotated). Means are written only at the end of their period.
7. **Restart**: `FESOM3_RESTART=<dir>` turns checkpoints on. Unlike the production driver,
   `FESOM3_RESTART_IN` defaults to `FESOM3_RESTART`, and the driver creates the folder: setting
   `FESOM3_RESTART` alone makes a second launch resume. The registered set is the production one
   (`restart_register_state`), with a zero sea-ice state allocated for the ice stores. The checkpoint of
   a step is written after its relaxation, at the cadence `FESOM3_RESTART_LENGTH/_UNIT` (default 1 y)
   and at the last step. A resumed launch keeps the loaded tracer histories and uses the production
   guard (`lfirst` only on a cold start), and the SE/RK3/zstar resume branches of the production
   driver. **A resume checks the clock against the checkpoint** (`check_clock_vs_checkpoint`): the
   `.clock` and the checkpoint named by `restart.latest` are written one after the other, so a launch
   killed between them leaves a new checkpoint with the old clock. The time in the checkpoint's
   `checkpoint.json` (and its folder name `fesom.YYYY.DDD.SSSSS`) must equal the clock in year, day and
   seconds (86400 s of day d = 0 s of day d+1, as `clock_init` normalises), else the run stops, names
   both and prints the repair (section 3, "Repairing a clock"). A selected checkpoint with a cold-start
   clock, or a resume clock without a checkpoint, stops too.
   **The output means and the checkpoints must line up** (`check_means_periods`, see "Segments" below).
8. **Resumed launches write new folders**: field output keeps no restart state, so a launch that
   starts from a checkpoint at clock `YYYY.DDD.SSSSS` writes into `out_means_r<YYYY.DDD.SSSSS>/`,
   `out_snap_r<...>/` and `run_config_r<...>.txt`. Each output folder holds a `segment.txt`; the
   driver stops instead of reusing a folder that has one, and stops if `run_config.txt` (cold start)
   already exists in the run folder.
9. **`run_config.txt`** (key = value): every effective value, the mesh path and wall check results,
   the zbar list, dt, the git commit (`FESOM3_GIT`), the rank count, and the raw values of the
   module-read knobs. Prefixes `run.`, `out.`, `mesh.` may differ between the runs of a comparison;
   `grid.`, `time.`, `phys.`, `eos.`, `ic.`, `relax.`, `env.` must be equal except the knob being varied
   (`grid.cyclic_source`, the sorted list of `ini_*` files that agreed, and `run.cwd`, the launch
   directory, are never compared).
10. **Diagnostics**: every `FESOM3_CHANNEL_DIAG_EVERY` steps (default one day) one line
    `fesom_channel: step N clock YYYY.DDD.SSSSS day X max|uv|= max|eta|= max|w|= Tmin= Tmax= cflz= halo_dT= heat= relax_src= resid= resid/heat=`.
    `heat` = sum of `T hnode areasvol` (owned nodes), `relax_src` = the cumulative relaxation source
    since the launch, `resid = heat - heat0 - relax_src` (linfs: the surface advective leak plus
    roundoff), `halo_dT` = max |T_halo - T_owner| after the relaxation (np > 1). A non-finite value stops
    the run. The line ends with where the maxima sit,
    `where: uv|eta|w|cflz <lon> <lat> k<level> z<depth> g<global id> r<rank>`, and with the largest
    element-to-element velocity jump and the largest option-7 edge number with their places,
    `| du <|du|> <lon> <lat> k<level> e<gid1>/<gid2> r<rank> (D <D there>) | D <D> ... (du <|du| there>)`,
    D = max(gamma0, gamma1 |du|, gamma2 |du|^2) dt / len, len = sqrt(A1 + A2) as in `visc_filt_bidiff`
    (the coefficient before any cap; over interior edges and all levels). These tail fields carry no
    `=`, so the verify scripts' `read_diag` ignores them.

## 2. Environment

Required: `FESOM3_MESH_DIR`, `FESOM3_MOMADV_OPT`. Everything else has the default given in the table.

| Variable | Default | Meaning |
|---|---|---|
| `FESOM3_MESH_DIR` | (required) | mesh folder, `dist_<NP>/` at NP > 1 |
| `FESOM3_MOMADV_OPT` | (required) | 1 vector invariant, 2 flux form |
| `FESOM3_RVO_UPWIND` | 1.0 | vorticity upwind blend in [0, 1] (production value) |
| `FESOM3_CHANNEL_RUN_DIR` | `.` | run folder: run_config, mesh diag, default output folders |
| `FESOM3_CYCLIC_DEG` | 40 | cyclic length L [deg] |
| `FESOM3_CHANNEL_LAT_S`, `_LAT_N` | 29.9151593474, 44.9122610802 | canonical wall latitudes |
| `FESOM3_STEP_PER_DAY` | 144 | dt = 86400 / value; must divide 86400 (whole seconds per step, else the run stops) |
| `FESOM3_START_CLOCK` | `0 1 1` | cold-start clock "sec day year" (noleap calendar) |
| `FESOM3_RUN_LENGTH`, `_RUN_UNIT` | 5, y | run length from the launch's clock (y, m, d, s) |
| `FESOM3_NSTEPS` | | step count of the launch (overrides the run length) |
| `FESOM3_WHICH_ALE` | linfs | linfs or zstar |
| `FESOM3_EOS` | linear | linear or jm |
| `FESOM3_EOS_ALPHA`, `_BETA` | 2.5e-4, 0 | 1/K, 1/psu |
| `FESOM3_EOS_TREF`, `_SREF` | T0, S0 | reference T and S of the linear EOS |
| `FESOM3_CHANNEL_T0`, `_T0Y`, `_T0Z` | 20, -0.5e-5, 8e-3 | initial T [C], dT/dy [K/m], dT/dz [K/m] |
| `FESOM3_CHANNEL_S0` | 35 | salinity |
| `FESOM3_CHANNEL_IC_OFFSET` | 0 | uniform T offset of the IC only (relaxation test) |
| `FESOM3_CHANNEL_PERT_AMP`, `_PERT_K` | 0.05, 10 | perturbation amplitude [K], waves per L |
| `FESOM3_CHANNEL_RELAX` | 1 | 1 on, 0 off |
| `FESOM3_CHANNEL_RELAX_DAYS`, `_RELAX_DEG` | 3, 1.5 | relaxation time at the wall [d], zone width [deg] |
| `FESOM3_CD` | 0.001 | bottom drag |
| `FESOM3_VISC_GAMMA0`, `_GAMMA1`, `_GAMMA2` | 0.003, 0.1, 0.285 | option-7 viscosity |
| `FESOM3_VISC_GAMMA0_H`, `_GAMMA1_H` | 0, 0 | harmonic part |
| `FESOM3_VISC_CAP` | 0 (off) | cap c, 0 <= c < 1: the option-7 coefficient max(γ0, γ1\|Δu\|, γ2\|Δu\|²) is limited to c·len/dt in both passes (`oce_dyn_visc.F90`, module variable `visc_cap_c`). Why: the γ2 term is applied by forward Euler and grows with \|Δu\|², so above coefficient·dt/len ≈ 1/64 (an element checkerboard on a quad mesh) it amplifies the jump cubically instead of damping it. 0 runs the original loops unchanged |
| `FESOM3_MIX_PP`, `FESOM3_A_VER`, `FESOM3_K_VER` | 0.01, 1e-4, 1e-5 | PP coefficient, background viscosity and diffusivity |
| `FESOM3_INSTABMIX_KV` | 0.1 | convective mixing coefficient |
| `FESOM3_CHANNEL_OUT_MEANS`, `_OUT_SNAP` | `<run>/out_means`, `<run>/out_snap` | output folders, `off` disables one |
| `FESOM3_NAMELIST_IO_MEANS`, `_IO_SNAP` | built-in lists | `namelist.io` per object |
| `FESOM3_CHANNEL_MESHDIAG` | 1 | write `<run>/fesom.mesh.diag.zarr` if missing |
| `FESOM3_CHANNEL_DIAG_EVERY` | steps per day | diagnostics cadence [steps] |
| `FESOM3_CHANNEL_DUMP_FROM` | off | "<year> <day>": from that day on, every diagnostics call also writes the columns at the max\|uv\|, max\|w\| and max cflz points to `<run>/dump_columns_r<rank>.txt` |
| `FESOM3_CHANNEL_DUMP_GID` | off | "<node gid> <element gid>" (0 = none; needs `_DUMP_FROM`): dump these fixed points instead: the node column, and the element with its edge neighbours on the top 8 levels with \|Δu\| and D per edge |
| `FESOM3_RESTART` | | checkpoint folder; turns restarts on; created by the driver |
| `FESOM3_RESTART_IN` | `FESOM3_RESTART` | where a launch looks for a checkpoint |
| `FESOM3_RESTART_LENGTH`, `_UNIT` | 1, y | checkpoint cadence (y, m, d, h, s) |
| `FESOM3_GIT` | unknown | code commit recorded in run_config |

Read by library modules as in every driver (recorded raw in run_config `env.*`): `FESOM3_SSH_PRECOND`,
`_SSH_SOLTOL`, `_SSH_MAXITER`, `FESOM3_SSH_SE`, `FESOM3_RK3`, `FESOM3_LINFS_CONSERVE`,
`FESOM3_SHARED_SYNC`, `FESOM3_RESTART_ZSTAR_EXACT`, the output and restart chunking knobs. The
production presence switches (`FESOM3_FER_GM`, `_REDI`, `_MIX_KPP`, `_MIX_TKE`, `_SW_PENE`, `_WSPLIT`,
`_OUTPUT`, `_IC_FILE`, `_FORCING_DIR`, `_N2_SPLINES`) are not read; the driver warns when one is set.
Numbers that do not parse, `FESOM3_WHICH_ALE` other than linfs/zstar and `FESOM3_EOS` other than
linear/jm stop the run.

## 3. Running

### Segments (checkpoints and the output means)

The output means keep no restart state: a launch starts with empty accumulators, and a period that is
still open when a launch ends is never written. So a run made of several launches is exact only if every
launch starts and ends on a means-period boundary. The driver enforces this at setup, before any output
folder is claimed:

- **Periodic checkpoints** (`FESOM3_RESTART_LENGTH` x `_UNIT`) must each end a period of every field
  with `op = mean` (built-in: yearly moments). The driver replays the launch's clock and stops if one
  does not. Make the restart period a whole multiple of every means period (yearly means: restart every
  1, 2, ... years; daily means: any whole number of days or years). Snapshots (`snap`) are free.
- **A resumed launch** must start at the start of a period of every mean field, else it stops.
- **Periods that count from the launch start cannot be resumed:** `s` (steps of the launch) and `y` with
  frequency > 1 (years since the launch's first year). A resumed launch cannot tell where the previous
  launch's period began, so a resume with such a mean stops, and a launch with checkpoints on warns at
  setup. Absolute periods resume: 1 y, `m` (calendar month), `d` (day of the year), `h` (seconds of the
  day). For multi-year averages, write yearly means and average them afterwards.
- **The end-of-run checkpoint** may fall inside a period (a 30-day test with yearly means): the driver
  writes it, prints a WARNING at setup, and a launch that resumes from it stops. To continue a run, end
  each launch on a period boundary (`FESOM3_RUN_LENGTH` in whole means periods, or `FESOM3_NSTEPS` that
  ends on one).
- A cold start that is not at a period start only warns: its first mean covers a partial period.

With the template (yearly moments, 1 y checkpoints, 5 y run length) every launch already ends on a year
boundary.

### Repairing a clock

The driver writes the `.clock` right after every checkpoint, so only a launch killed between the two
writes (or a hand edit of `restart.latest` or the clock) leaves them disagreeing; the resume then stops
(`check_clock_vs_checkpoint`) and prints the repair. It does not recover by itself: which of the two the
user meant is not knowable (an edited `restart.latest` usually means "go back to this checkpoint", a stale
clock means "continue"). To resume from the checkpoint that `restart.latest` names, write
`<restart>/<runid>.clock` as two lines:

```
0 1 <year-1>                       line 1: any time different from line 2 (it only marks a resume)
<seconds> <day> <year>             line 2: the checkpoint's stamp, as in fesom.YYYY.DDD.SSSSS
```

e.g. for `fesom.0001.020.86400` line 2 is `86400 20 1` (clock_init reads it as 0 s of day 21), for the
year-end checkpoint `fesom.0004.001.00000` it is `0 1 4`. Or point `restart.latest` at the checkpoint
whose stamp the clock already holds.

### Commands

```bash
# one run on a compute node (128 ranks; the mesh needs dist_128/)
sbatch tools/channel/run_channel.sbatch q4_m1 /work/ab0995/a270126/projects/fesom3/meshes/uni_q4 1
# the same command again resumes from <run>/restart and writes out_*_r<tag>/
# override any knob by exporting it before sbatch, e.g. FESOM3_STEP_PER_DAY=216
```

The run folder is `/work/ab0995/a270126/projects/fesom3/runs/<experiment>/` (run.log, run_config,
`fesom.mesh.diag.zarr`, `out_means/`, `out_snap/`, `restart/`). The executable is
`builds/intel_dp_drv3/bin/fesom_channel` (the build of the current cd-driver tree; the template's `BIN`
line names it) unless `FESOM3_CHANNEL_BIN` is set.

## 4. Verification scripts (`tools/channel/verify/`, `module load python3`)

| Script | Check |
|---|---|
| `v3_rest.py <run>` | rest state stays at rest (max|uv| from run.log) |
| `v4_zonal.py <run>` | zonal symmetry of every snapshot field; moment path (chk fields, no negative variances) |
| `v6_budget.py <run>...` | heat change = relaxation source + residual, a table every `--every` days (default 5), the step cost from the run's TIMING block; for a linfs run with float64 snapshots, the residual against the heat of the free-surface layer `int(T_top eta area)` |
| `v7_relax.py <run>` | decay of an IC offset at the walls against the discrete and continuous laws; unrelaxed nodes unchanged to 1e-10 K (the roundoff floor after n steps is about n eps T) |
| `v8_mpi.py <np1> <np2> <np16>` | agreement across rank counts (distinct folders and rank counts; run_configs equal except `run.npes`; a field that is exactly 0 in the first run must be exactly 0 in the others); halo equality |
| `v9_restart.py <straight> <split>` | bitwise checkpoint equality, and bitwise snapshot and means equality over all launches of the split run, which must contain a resumed launch; run_configs equal except the segment keys (V9b: means on, split at a year boundary) |
| `v5_instab.py <run>` | the 1/12-deg run: completes, jet > 1 m/s and eddies (eddy RMS of ssh > 0.05 m) within half a year, from run.log and the 5-day snapshots |

The checks that read output need float64 snapshots and means: `namelist.io.snap8_1d`,
`namelist.io.means8_1d` in the same folder.

Common rules of the scripts (`chan_common.py`): store times are decoded into one absolute noleap
timeline (each store counts seconds from 1 January of its own year) and must increase strictly; every
field read is checked for completeness before use (`field_problems`: the record count and times the
launch's clock gives for the field's output frequency, finite values at every wet point, the fill value
at dry points; the wet mask comes from the mesh files `nlvls.out` and `elem2d.out`, not from the data);
every script exits 0 on PASS and 1 on FAIL (2 on bad arguments); `v6_budget.py` without `--tol` judges
only completeness and says COMPLETE / INCOMPLETE. `run_config` records the resolved output lists
(`out.list_means`, `out.list_snap`) that the scripts read. The scripts take every folder they read from
`run_config` (`out.snap`, `out.means`, `run.restart`, `mesh.path`), and a relative value there is
relative to the directory the launch ran in (`run.cwd`; for older runs the run folder minus a relative
`run.dir`), never to the directory the script runs in; folders that resolve to the same directory
(symlinks, `.`) are refused where two runs are compared (V8, V9). `run.cwd` and `grid.cyclic_source`
describe the launch, not the model, and are never compared.

## 5. Traps

- **One output object per folder and per kind.** A name may appear once per object; the moments and
  the snapshots are separate objects.
- **Means are written at the end of a period only.** A run that stops mid-year writes no yearly
  mean for that year; a resumed launch starts its means from zero in a new folder. The driver
  therefore refuses checkpoint cadences and resumes that would cut a means period (section 3,
  "Segments").
- **Precision 8 for moments.** float32 accumulation destroys `<x2> - <x>2` on a 20 C background
  (the `chk_a` field shows it: its variance 5e-7 is below float32 resolution at 400).
- **Relax all local nodes, never exchange afterwards.** The pointwise update keeps halo copies equal
  only because the arithmetic is the same on every rank; a vectorised loop would break that.
- **A launch that dies before its first checkpoint** leaves `run_config.txt` but no
  `restart/restart.latest`: the next launch would cold-start, finds `run_config.txt` and stops.
  Remove the run folder (or use a new experiment name) and start again.
- **Diagnostics and the heat budget restart with each launch.** `day` in the diagnostics line counts
  from the launch, `relax_src` and `resid` from the launch's own heat content; the `clock` stamp is the
  model time.
- **The wall check uses the canonical latitudes.** A mesh with other walls needs
  `FESOM3_CHANNEL_LAT_S/_N`, and runs with different walls are not comparable.
