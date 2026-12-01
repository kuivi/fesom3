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

Required: `FESOM3_MESH_DIR`, `FESOM3_MOMADV_OPT`. Everything else has the default given in the table
(the driver's built-in default). The run template `tools/channel/run_channel.sbatch` sets every knob
explicitly, and two of its values differ from the built-in defaults: `FESOM3_RVO_UPWIND` = 0 (the
vector-invariant form without upwinding) and `FESOM3_VISC_CAP` = 0.0078125 (1/128). A run started with
the template therefore uses the cap and no vorticity upwinding unless the variables are exported
before `sbatch`; `run_config.txt` records both (`phys.rvo_upwind`, `phys.visc_cap`).

| Variable | Default | Meaning |
|---|---|---|
| `FESOM3_MESH_DIR` | (required) | mesh folder, `dist_<NP>/` at NP > 1 |
| `FESOM3_MOMADV_OPT` | (required) | 1 vector invariant, 2 flux form |
| `FESOM3_RVO_UPWIND` | 1.0 | vorticity upwind blend in [0, 1] (production value; the run template sets 0) |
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
| `FESOM3_VISC_CAP` | 0 (off) | (the run template sets 0.0078125 = 1/128) cap c, 0 <= c < 1: the option-7 coefficient max(γ0, γ1\|Δu\|, γ2\|Δu\|²) is limited to c·len/dt in both passes (`oce_dyn_visc.F90`, module variable `visc_cap_c`). Why: the γ2 term is applied by forward Euler and grows with \|Δu\|², so above coefficient·dt/len ≈ 1/64 (an element checkerboard on a quad mesh) it amplifies the jump cubically instead of damping it. 0 runs the original loops unchanged |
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
`fesom.mesh.diag.zarr`, `out_means/`, `out_snap/`, `restart/`); `<experiment>` may name a subfolder
(`set2/q4_m1`). The executable is
`builds/intel_dp_drv4/bin/fesom_channel` (the build of the current cd-driver tree; the template's `BIN`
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

## 6. Analysis (`tools/channel/analysis/`)

Python on Levante: `source tools/channel/analysis/env.sh` (`module load python3` and
`PYTHONNOUSERSITE=1`: a numpy 2.x in `~/.local` breaks the module's xarray, netCDF4 and matplotlib).
Every script exits 0 when done, 1 when it refuses the input (the message says why), 2 on bad arguments.

```bash
T=tools/channel/analysis                          # from the repository root
P=/work/ab0995/a270126/projects/fesom3            # runs/, meshes/, analysis/ of the project
# one run -> <outdir>/<name>_y2-5.nc and <name>_y2-5_maps.png (all launches of the run are read)
python3 $T/analyse_run.py $P/runs/e0_q12_m1 --years 2-5 --outdir $P/analysis/e0
#   --years counts absolute model years (the cold start begins year 1): --years 1 for a one-year run;
#   --allow-partial-window for a shorter one (the covered days are recorded and noted);
#   --no-snapshots / --snap-stride N / --no-maps; --fine-lon A B / --fine-lat A B override meta.txt;
#   --regions-from MESH_DIR: fine / coarse parts and frames from another mesh's meta.txt (the mesh must have
#     the run's walls, and its period when its regions are longitudes; latitude strips of a mesh with another
#     period are accepted with a note);
#   --allow-mixed-git: accept resumed launches built from another commit
# the uniform reference runs measured over the strips of the transition mesh (here the merid frames):
for r in e0_q12_m1 e0_q4_m1; do
  python3 $T/analyse_run.py $P/runs/$r --years 2-5 --outdir $P/analysis/e0/merid --regions-from $P/meshes/ch40_merid_off
done
# several runs: refuses unless runs and analyses differ only as declared, then figures + summary.txt;
# --ref: uniform runs as the reference noise of their scheme (bin by bin when analysed over the same strips);
# --no-figures: summary only
python3 $T/compare_runs.py $P/analysis/e1/e1_off_m1_y2-5.nc $P/analysis/e1/e1_cen_m1_y2-5.nc \
        --ref $P/analysis/e0/merid/e0_q12_m1_y2-5.nc --ref $P/analysis/e0/merid/e0_q4_m1_y2-5.nc \
        --labels off,centroid --outdir $P/analysis/e1/cmp_m1
# the noise metric on analytic smooth fields of a mesh (no run needed) -> baseline_<mesh>.nc + table
python3 $T/noise_baseline.py $P/meshes/uni_q12 $P/meshes/ch40_merid_off --outdir $P/analysis/baseline --plot
# tests (synthetic stores with known answers) and the mutation check
python3 -m pytest -q $T/tests
python3 $T/tests/mutants.py --full --jobs 4
```

**What `analyse_run.py` reads and checks.** `run_config.txt` and every `run_config_r<tag>.txt` (all
launches must share the cold-start config except `run.*`, `out.*`, `time.start_clock`,
`time.nsteps`, `grid.cyclic_source`, and must share `run.git` unless `--allow-mixed-git`; relative
paths in it are taken against the run folder); the 14 moments of
`out_means*/` (float64 only: a float32 moment store is refused), the `w` snapshots of `out_snap*/`,
`fesom.mesh.diag.zarr` (areas, edges, levels as the model computed them) and the mesh's `meta.txt`
(fine part, transition frames). Each launch must hold the records its clock gives; records of a
launch that died after the next launch's start are dropped as superseded (noted); the last launch
may not have written a store yet (noted), an earlier one must have (refused otherwise); a window the
records do not cover is refused. Store lon/lat must match the mesh (element centroids as FESOM3
computes them).

**Window and moments.** Years `--years` (default 2-5) of model time, counted as the model clock
counts them (year 1 = the first year after the cold start); the yearly records in it are
combined with weights = days, first the moments, then `Var = <x^2> - <x>^2`. Negative variances
are clipped at 0 and counted (`negative_variances`; more than 1e-8 of `<x^2>` is noted: not roundoff).

**Profiles.** Bins of 0.25 deg in longitude wrapped into [0, L) with the run's own period
(`grid.cyclic_deg`); area-weighted means over the latitude band without the two relaxation zones
(distance to each wall `grid.lat_s/_n` at least `relax.width_deg`, where the relaxation rate is 0).
Nodes weigh with their nodal area at the level, elements with their area. A std profile is the bin
mean of the point std (as DW15 Fig. 3), not the square root of a binned variance.
A point within 1e-7 bin widths of a bin edge goes into the bin east (north) of the edge: mesh columns
on the 0.25-deg edges (all of uni_q4, every third uni_q12 column, the ORCA025 nodes of the meshom
meshes) are stored with a +-1e-14 roundoff and otherwise fall into either bin at random (without
this rule: 0 to 2 columns per uni_q4 bin, profiles off by up to 6 % (std SSH) and more). The bins stay on
the 0.25-deg grid, so the meshom frame coordinates (5.75, 9.0, 31.0, 34.25) are bin edges; a uni_q4
node profile sits 0.125 deg west of the bin centre (its column is the west edge). The fine / coarse
limits take a 1e-9 deg slack for the same reason.

**Variables of the run netCDF** (dims `lon`, `lat`, `nz1` = layer middles, `nz` = levels; depths
positive down):

| Variable | Meaning |
|---|---|
| `std_ssh` | std of SSH [m] |
| `std_T`, `std_w`, `std_zeta`, `eke` | (depth, lon) sections: std of T [K], w [m/s] (on levels), relative vorticity [1/s]; EKE = 0.5 (Var u + Var v) [m2/s2] on elements |
| `R_eddy` | g rho0 alpha (<T w_mid> - <T><w_mid>) [W/m3]: the eddy correlation only. Not DW15's R |
| `R_ref` | g rho0 alpha (<T w_mid> - Tref <w_mid>): rho relative to the constant reference (DW15 L211-212), the closer match to DW15 Fig. 4 |
| `R_diff` | R_ref - R_eddy = g rho0 alpha (<T> - Tref) <w_mid>: the mean-flow part |
| `*_vint` | vertical integral of R [W/m2] |
| `mean_u` | time-mean zonal velocity (the jet) |
| `<q>_surf`, `<q>_mid` | the sections at the surface (layer 0 at 5 m; for w the level at 10 m: w at 0 m is the free-surface motion in linfs) and at mid-depth (the layer / level nearest half the bottom depth); the depth is in the attribute `depth` |
| `std_ssh_lat`, `<q>_surf_lat`, `<q>_mid_lat`, `R_*_vint_lat` (`lat`) | the same along latitude (bin means over all longitudes of the band, surface and mid-depth only): the profiles across a zonal frame or ladder strip |
| `noise_<f>`, `noise_rel_<f>`, `noise_local_<f>` (`nz`, `lon`), `*_lat` (`nz`, `lat`) | grid-scale noise of f = `wmean` (time-mean w), `wstd` (std(w)), `wsnap` (w in every snapshot of the window, RMS over time): residual r_i = f_i - (area-weighted mean of i's edge neighbours), RMS per bin, divided by the RMS of f in the fine part (`noise`), by the RMS of r there (`noise_rel`, 1 in the fine part), or by the RMS of f in the same bin (`noise_local`: the share of grid-scale content in the local field, comparable between meshes and runs). A divisor of 0 (e.g. w at the bottom level) gives a missing value, never a division |
| `noise_expect_<f>`, `noise_excess_<f>` (and `*_lat`) | the expected `noise_local` without a transition effect: the power law n_f (h/h_f)^p through the run's own fine and coarse plateaus (medians over the fine / coarse bins, h = `h_km`), evaluated at each bin's h; on a mesh without frames the fine plateau; when the fine and coarse parts have nearly the same h (\|log(h_c/h_f)\| < 0.1: a uniform run measured over the strips of a transition mesh) the mean of the two plateaus, p = NaN (`expect_flat` = 1). `noise_excess` = `noise_local` / `noise_expect` (1 = as expected) |
| `noise_geom_<f>`, `noise_excess_geom_<f>` (and `*_lat`) | the stencil-geometry part of the residual: an asymmetric neighbour stencil (the frames: centroid offset 0.10-0.14 grid steps) gives a smooth field a first-order residual -d . grad f (d = offset of the area-weighted neighbour centroid, grad f by least squares over the neighbour differences). `noise_geom` = its RMS / field RMS in the bin (0 on a symmetric stencil); `noise_excess_geom` = `noise_local` / sqrt(`noise_expect`^2 + `noise_geom`^2), the excess above plateaus and geometry. Checked on the meshom meshes with smooth analytic fields: frame excess 1.12-1.77 from the geometry alone, 1.01-1.04 above it |
| `noise_mid` (`noise_field`, `noise_stat`) | at mid-depth along the axis across the frames (`noise_profile_axis`: lat for the zonal mesh): `fine`, `coarse` (plateaus of `noise_local`), `h_fine_km`, `h_coarse_km`, `exponent` (p), `expect_flat` (1: constant expectation, NaN: no coarse part), `frames_max_excess` (largest `noise_excess` in a frame bin), `band_max_excess`, and both above the stencil geometry (`*_geom`) |
| `rms_resid_<f>`, `rms_field_fine_<f>`, `rms_resid_fine_<f>` | the dimensional parts of the noise ratios [m/s] |
| `base_eddy_noise(_rel)`, `base_affx_steps`, `base_affy_steps`, `h_km` (and `*_lat`) | the mesh's analytic baseline (as `noise_baseline.py`, a mesh property, not a threshold): see below; `h_km` = mean distance to the edge neighbours |
| `summary` (`quantity`, `region`) | area means over the band, the fine part, the coarse part and the frames with their margins (meshom meshes, or `--regions-from`) |

Global attributes: `run_dir`, `run_git` (every launch's `run.git`), `run_git_mixed_allowed`,
`segments`, `window_*`, `window_records` (each record and its weight), `snapshots_w`, `snapshots_n`,
`snapshots_stride`, `input_stores` (every store used), `mesh_*`, `regions_from`, `regions_def` (the
fine / coarse definition: equal text = same regions), `strips_lon/_lat` (the transition frames),
`fine_region`, `coarse_region`, `frames_region` (point counts), `noise_profile_axis`, constants (`g`,
`rho0`, `eos_alpha`, `eos_tref`), levels used, `negative_variances`, `notes`, the full cold-start
`run_config`, `analysis_code` (git describe of the analysis code), `created`, `command`.

**Fine part.** Uniform meshes: the whole band. meshom meshes: the fine box of meta.txt
("fine box (ORCA12): 9.000 - 31.000 E", or "fine part (ORCA12) north of ... N; frame (...) a - b N" for a
zonal frame, "fine part (ORCA12) south of ... N; ladder strip a - b N" for a ladder mesh) shrunk by `--fine-margin` (1 deg) away from the frames. Coarse part: outside the frames by the same
margin. Frames: the rest of the band (frames and margins). The zonal mesh's fine part is a latitude
strip (39.8-43.4 N), and statistics of a uniform run differ between that strip and the whole band
(e0_q4: std SSH x1.14, std w x1.15): to compare C1 with a uniform run, analyse the uniform run with
`--regions-from meshes/ch385_zonal_off` (same strips, same normalisation); `compare_runs.py`
refuses analyses with different `regions_def`.

**Baseline (`noise_baseline.py`, also stored with every run): a mesh property, not the threshold.**
It describes the mesh: how far its stencil is from symmetric and how well an eddy-scale field is
resolved. The analytic eddy value scales as h^2 (0.0086 -> 0.076 from q12 to q4, x8.9) while real runs
scale much more weakly (flux form 0.055 -> 0.20, x3.7) and sit 2.6-6.4 times above it, so a frame excess
of 2.4 can stay below the analytic curve. A transition is judged by `noise_excess` (the run's own
plateaus, interpolated by h across the frame) and against uniform runs of the same scheme
(`compare_runs.py --ref`). Fields: `eddy` = the four products cos/sin(2 pi k lon/L) x
cos/sin(2 pi (lat - lat_mid)/lam), k = round(L / 4 deg), lam = (L/k) cos(lat_mid) (isotropic eddies of
the most unstable scale; the four together make the profile independent of the phase), normalised as
the run's metric; `affx`, `affy` = affine fields in x and y: residual / (|grad| h) = the offset of the
area-weighted neighbour centroid from the node in grid steps (0 on a mesh symmetric about every node;
`affx` uses wrapped differences across the seam). On a uniform lon/lat mesh `eddy` = (k h)^2/4
(0.0086 on uni_q12, 0.076 on uni_q4); `affx` is 0 to the coordinate rounding of nod2d.out (1e-10);
`affy` is ~1e-3 (Mercator rows). The meshom frames reach 0.1 (off) and 0.14 (centroid) grid steps
in `affx`.

**`compare_runs.py`.** Refuses (exit 1, every difference listed) unless the analyses share the bin
and relaxation widths, and, unless declared with `--vary <group>`, the window and its covered days
(`window`), `regions_def` (`regions`), the snapshot count and stride (`snapshots`), `eddy_k`
(`eddy`) and `run_git` of every launch (`git`); and the cold-start run_configs differ only in
`run.*`, `out.*`, `mesh.*`, `time.nsteps`, `time.run_length`, `grid.cyclic_source` and the `--vary`
keys (`momadv` = `phys.momadv_opt`, `cyclic` = `grid.cyclic_deg` + `ic.pert_period_deg`, `dt`, `ale`,
any key, or a prefix ending in `.`). `--ref` analyses (uniform meshes, the same check except the
regions) give each scheme's reference. Analysed over the same strips as the run (equal
`regions_def`, same bins): each frame bin against the same bin of the references (`same strips`;
with several references a power law in h bin by bin). Otherwise: the power law through their
(h, fine plateau of `noise_local`) points (`plateau`); references at the same h are averaged.
Figures (runs overlaid, transition frames shaded): `std_ssh`, `eke`, `std_T`, `std_w`, `std_zeta`
(surface and mid-depth), `conversion` (R_ref, R_eddy, R_diff vertical integrals), `mean_u`,
`resolution` (h and the analytic eddy baseline), `noise_<f>` (mid-depth: `noise`; `noise_local`
with the own expectation dotted and the uniform-run reference dash-dot; `noise_excess`; `_lat`
versions when a mesh has a zonal frame), sections `section_R_ref`, `section_std_w`, `section_eke`;
`summary.txt` = the `summary` table of every run with the ratios to the first, and the `noise_mid`
table: with `--ref` the plateaus divided by the uniform runs at the same h, `frames_max/uniform`
(largest frame bin over the reference) and `above_geometry` (the same with the run's `noise_geom`
added to the reference in quadrature), and on every row the null-test limit of its field.

**Reading the noise numbers.** Time means smooth transient grid-scale patterns away: `noise_wsnap`
(snapshots) is the sensitive one. V5 (uni_q12, year 1): at 795 m `noise_wsnap` = 0.45 with vinv,
0.055 with the flux form, from packets of short w stripes in the vinv run; E0 uni_q4 (years 2-5):
0.15 vinv, 0.20 flux, no stripes.

**Reading a transition (null tests on e0_q4 over the merid and C1 strips).**
- The robust reading is `wsnap` against the uniform runs of the same scheme over the same strips
  (`--ref` analysed with `--regions-from` the transition mesh), above the stencil geometry
  (`above_geometry`). Without a transition: 1.01-1.04 (own expectation and plateau reference, 4-year
  windows). Bin by bin over the same strips the scatter is larger: 0.96-1.08, and 1.18 for the
  drifting vinv run (2-year windows: years 2-3 against 4-5).
- The geometry matters for a clean run: the frame stencil adds 0.023-0.033 to a flux-form q12
  `noise_local` of 0.056 (V5), a frame excess of 1.08-1.16 with no transition effect. Read
  `above_geometry` / `frames_max_excess_geom`, not the raw excess.
- `wmean` / `wstd`: 1.4-1.6 in frame bins and 1.6-2.6 at the band edges with no transition. Below
  ~1.6 (~2.6 next to the relaxation zones) they are no signal; use them only to support a clear
  `wsnap` excess and the maps.
- C1: the frames lie along latitude, and a uniform run has h_coarse / h_fine of only 1.12 there.
  Compare each frame bin with the same bin of a uniform run of the same scheme over the same strips
  (`same strips`), not with the own power law. ch385_zonal_off has a period of 38.5 deg, the uniform
  E0 runs 40 deg: `--regions-from` accepts its latitude strips with a note, and `compare_runs.py`
  needs `--vary cyclic` for those references.
- `compare_runs.py` prints these limits next to the numbers.

**Cost.** One q12 year (110k nodes, 73 snapshots): ~25 s and 1.2 GB on a login node; the snapshot
loop dominates and grows with the window (`--snap-stride` thins it). A 5-year run on a 170k-node mesh
is estimated (scaled, not measured) at ~2 min and ~2 GB: run it on a compute node.
