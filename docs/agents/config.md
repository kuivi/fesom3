# Run-time configuration

This page lists all run-time configuration of FESOM3 in one place: every `FESOM3_*` environment
variable that the code reads (106 names in `src/`, none in `mesh_part/`), its default, its accepted
values, how the value is parsed, and where it is read; which drivers read which variables; the physics
choices that are fixed in code and can only be changed by editing it; what `mod_config` and
`namelist.io` do; and which bad values stop a run and which pass silently. Line numbers are from commit
`e47c045`. If they have drifted, search for the variable name: every read is a literal
`get_environment_variable('FESOM3_...')`, a `read_env_int('FESOM3_...')` call or a name in the knob
arrays `SE_KNOBS` / `RK3_KNOBS`.

Human docs: README.md §4 (the run example and the common variables), IMPLEMENTATION.md §8
(configuration), §14 (split-explicit knobs), §15 (RK3), TESTING.md §5 (ctest). Output details:
[io.md](io.md). The time step itself: [step.md](step.md).

## 1. How configuration works

- **No physics namelist is read.** The drivers set the physics in code (the setup section of each
  driver program) and take run-specific choices from `FESOM3_*` environment variables. The only
  namelist read at run time is `namelist.io`, for field output (§5).
- **Two places read variables.** (a) The driver program: the production driver
  `src/drivers/fesom_lifecycle_native_mr.F90` reads 42 `FESOM3_*` variables and `FESOM_DUMP_FILE`
  (lines 205-321 and 722-948). (b) Library modules read their own knobs where they act (SSH solver,
  split-explicit, RK3, IC fill, linfs conservation, shared-element sync, timers, forcing cache, Zarr
  writers, dumps). A library knob acts in every driver that calls that module (§3).
- **Unset and empty are the same.** Every read tests `env_len > 0` or `len_trim(...) > 0`, so
  `export FESOM3_X=` is the same as not setting it.
- **Unknown names are ignored.** Fortran cannot list the environment, so a misspelled `FESOM3_*` name
  is never noticed. Check the startup log: most switches print one line on rank 0 when they are on.

Kinds used in the tables:

| Kind | Meaning |
|---|---|
| **P** | presence switch: on when set to any non-empty value, also `0`, `false`, `no`. Unset or empty = off. Code: `use_x = (ios == 0 .and. env_len > 0)` |
| **P0** | on when set, non-empty and not exactly `0`. Code: `trim(env) /= '0'` |
| **V!** | value; a value outside the accepted set stops the run (`error stop` or `MPI_Abort`) |
| **V~** | value; a bad value is not caught. The `iostat` of the `read` is ignored, so an unparsable number leaves a value the standard calls undefined (in practice usually the default; unverified per compiler), or the code falls back to a default without a message (stated per row) |
| **path** | file or directory; empty = the default; checked only when the file is opened |

## 2. The variables, by group

"P-driver" = the production driver `fesom_lifecycle_native_mr`; `nmr:L` = a line in
`src/drivers/fesom_lifecycle_native_mr.F90`. Default pool paths are Levante paths
(`/pool/data/AWICM/FESOM2/...`).

### 2.1 Mesh and initial state

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_MESH_DIR` | `/pool/data/AWICM/FESOM2/MESHES_FESOM2.1/core2`; the pi gate drivers default to a pi test mesh path on Levante | mesh directory; at np > 1 it must hold `dist_<NP>/` | path | every driver (nmr:205) |
| `FESOM3_IC_FILE` | `/pool/data/AWICM/FESOM2/INITIAL/phc3.0/phc3.0_winter.nc` | initial T/S netCDF (vars `temp` in situ, `salt`; nmr:461-469) | path | nmr:208, conserve, lifecycle drivers, ice/IC dump drivers |
| `FESOM3_IC_EXTRAP_DET` | off | deterministic, partition-independent filling of land-masked IC points (FESOM2 `ic_extrap_det`, PR #979) | P | `ic3d_extrap_from_env`, `src/oce/oce_initial_state.F90:521` |
| `FESOM3_IC_EXTRAP_TOL` | `1e-3` | relaxation tolerance of that fill (used only with `_DET`); real > 0 | V! | `oce_initial_state.F90:523` |
| `FESOM3_SALT_ANOMALY` | off | store salinity as S - 35 (`use_salt_anomaly`, `src/params/mod_param_phys.F90:30-38`); a restart is converted by its maximum (nmr:1041-1059) | P0 | nmr:235 (P-driver only) |

### 2.2 Atmospheric forcing and surface climatologies

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_FORCING_DIR` | none: required by the P-driver (stops, nmr:804-807) | directory of the 8 atmospheric fields | path | nmr:803; `fesom_lifecycle_native.F90:498` (needed there when `FESOM3_ATMFLUX_FILE` is unset); `fesom_forcing_core2` |
| `FESOM3_FORCING` | `CORE2` | `JRA55` (exact text) = JRA55-do file names, gregorian calendar with leap years, start year 1958; anything else = CORE2 NCAR names, noleap, 1948 (nmr:722-728, 776, 818-841) | V~ (silent fallback to CORE2) | nmr:722 |
| `FESOM3_RUNOFF_FILE` | `.../FORCING/JRA55-do-v1.4.0/CORE2_runoff.nc` | runoff climatology (`Foxx_o_roff`) | path | nmr:860, `fesom_lifecycle_native.F90:537` |
| `FESOM3_SSS_FILE` | `.../FORCING/JRA55-do-v1.4.0/PHC2_salx.nc` | SSS restoring climatology (`SALT`, monthly) | path | nmr:863, `fesom_lifecycle_native.F90:540` |
| `FESOM3_CHL_SWEENEY` | off | monthly Sweeney chlorophyll instead of the constant 0.1; no effect without `FESOM3_SW_PENE` (nmr:878) | P | nmr:296 |
| `FESOM3_CHL_FILE` | `/pool/data/AWICM/FESOM2/FORCING/Sweeney/Sweeney_2005.nc` | chlorophyll file (with `_SWEENEY`) | path | nmr:879 |
| `FESOM3_FORCING_PERSIST` | on | `0` = reopen the forcing file at every record crossing (legacy); else a persistent handle with a double buffer | P0 (default on) | `forcing_getcoeffld`, `src/forcing/mod_forcing_read.F90:381` |
| `FESOM3_ATMFLUX_CHECK` | off | FESOM2 atmflux dump file: per-step max\|delta\| of the native atmosphere against it. np 1 only; at np > 1 or if the file does not open it is ignored | path | nmr:907 |
| `FESOM3_ATMFLUX_FILE` | none | prescribed per-step atmosphere from a FESOM2 dump (gate drivers) | path | `fesom_lifecycle_native.F90:143`; required by `fesom_forcing_core2.F90:55` |
| `FESOM3_FLUX_FILE` | none | FESOM2 flux dump: forcing (`fesom_lifecycle`) or a per-step self-check (`fesom_lifecycle_native`) | path | `fesom_lifecycle.F90:396`, `fesom_lifecycle_native.F90:580` |

### 2.3 Clock, run length, time step

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_STEP_PER_DAY` | `48` (dt = 1800 s) | steps per day, integer > 0; dt = 86400/value, fixed at setup (SSH matrix and ice capture it) | V~ (unparsable or <= 0: 48, silent; nmr:316-320) | nmr:316 (P-driver only; all other drivers have a fixed `dt` parameter, §4). `fesom_pressuredump.F90:152` reads it without `iostat` (default 36) |
| `FESOM3_START_CLOCK` | `"0 1 1948"` (CORE2) or `"0 1 1958"` (JRA55) | cold-start clock `"seconds-of-day day year"`, list-directed read; ignored on a restart launch | V~ | nmr:777 |
| `FESOM3_RUN_LENGTH` | `2` | run length in `FESOM3_RUN_UNIT` | V~ | nmr:733 |
| `FESOM3_RUN_UNIT` | `y` | stored in a 1-character variable (`mod_config.F90:22`), so only the first letter counts: `y`, `m`, `d`, `s`; any other letter aborts in `clock_nsteps` (`src/infra/mod_clock.F90:272-275`), even when `FESOM3_NSTEPS` is set | V! | nmr:735 |
| `FESOM3_NSTEPS` | P-driver: steps of `RUN_LENGTH` x `RUN_UNIT` = **2 model years**; conserve and the other lifecycle drivers: `3` | number of steps; in the P-driver it overrides the run length after `clock_nsteps` | V~ | nmr:796, `fesom_conserve.F90:175`, `fesom_lifecycle*.F90`, `fesom_forcing_core2` |
| `FESOM3_RESTART_IN` | the directory of `FESOM_DUMP_FILE`, else `./` | `RestartInPath`: where the `<runid>.clock` file is written on a cold start and read by `clock_init`, and where a checkpoint is looked up (§2.13). It does not turn restarts on: without `FESOM3_RESTART` no checkpoint is read (nmr:762-766). The directory must exist before a cold start | path | nmr:738-746; `fesom_clocktest.F90:41` |

### 2.4 Time stepping: RK3

All read in `src/oce/oce_rk3.F90` (`rk3_env_requested`:141, knob list `RK3_KNOBS`:135, parser
`rk3_parse_knob`:182, called from `rk3_init`:225). The `FESOM3_RK3_*` knobs are read only when
`FESOM3_RK3=1`; otherwise they are not read at all, even if malformed.

| Variable | Default | Values, meaning | Kind |
|---|---|---|---|
| `FESOM3_RK3` | `0` | `0` = AB2 (`step_oce`), `1` = RK3 (`step_oce_rk3`). Needs double precision, linfs or zstar, no cavities, alpha = theta = 1 (`rk3_init` guards, oce_rk3.F90:244-253). Read by `step_oce` in every driver; only the P-driver and `fesom_conserve` call `rk3_init`, any other driver stops on `=1` (`rk3_step_guard`, oce_rk3.F90:279) | V! (exactly `0`/`1`) |
| `FESOM3_RK3_LO_NSUB` | `1` | FCT low-order substeps in stage 3: `1`, `2`, `3` | V! |
| `FESOM3_RK3_CHECK` | `0` | `1` = one `RK3_CHECK` line per step | V! |
| `FESOM3_RK3_CHECK_TOL` | `0` | stop when a trim or etacomp value exceeds it; real >= 0; `0` = report only | V! |

`FESOM3_AB_ORDER` (`1`, `2`, `3`; default 2; anything else silently 2) is read only by the restart test
drivers `fesom_restartstate.F90:56` and `fesom_restartroundtrip.F90:80`.

### 2.5 Vertical coordinate (ALE)

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_WHICH_ALE` | `linfs` (`mod_config.F90:36`) | `linfs` or `zstar`. No check: any other text runs the non-linfs, non-zstar branches (`zlevel`, not ported; README §4). zstar also sets `use_virt_salt = .false.` (nmr:705) and `is_nonlinfs = 1` (nmr:897). RK3 and SE stop on other values (oce_rk3.F90:248, `src/oce/oce_ssh_se.F90:789`) | V~ | nmr:310, `fesom_conserve.F90:179`, `fesom_lifecycle_native.F90:167`, `fesom_lifecycle.F90:115` |
| `FESOM3_LINFS_CONSERVE` | unset (= FESOM2) | `S`, `T` or `TS`: return the tracer that the linear free surface advects out as a uniform surface flux. Stops on another value, with `which_ALE /= linfs` (`linfs_conserve_env`, `src/oce/oce_ale_tracer.F90:330-358`), and at the first tracer step without the FCT limiter (`linfs_corrected_fluxes`, oce_ale_tracer.F90:421) | V! | oce_ale_tracer.F90:342, read at the first `solve_tracers_ale` / `solve_tracers_rk3` call |

### 2.6 Momentum advection and the w split

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_MOMADV_OPT` | `2` | `2` = flux form (`momentum_adv_scalar`), `1` = vector invariant (`src/oce/oce_dyn_vinv.F90`). P-driver stops on any other integer (nmr:258). `fesom_conserve` does not check: another integer runs **no** momentum advection (`compute_vel_rhs`, `src/oce/oce_dyn_velrhs.F90:157-161`) | V! (P-driver), V~ (conserve) | nmr:255, `fesom_conserve.F90:211` |
| `FESOM3_RVO_UPWIND` | `0` (`mod_param_phys.F90:132`) | upwind blend of the face vorticity in [0, 1], acts only with `MOMADV_OPT=1`; outside [0, 1] stops (unparsable text is not caught) | V! / V~ | nmr:262, `fesom_conserve.F90:215` |
| `FESOM3_WSPLIT` | off | Courant-dependent split w = w_e + w_i (`src/oce/oce_wsplit.F90`, `dyn%use_wsplit`) | P | nmr:276, `fesom_conserve.F90:229` |
| `FESOM3_WSPLIT_MAXCFL` | `1.0` | explicit CFL_z cap, real | V! (not a real: stop) | nmr:279, conserve:232 |
| `FESOM3_WSPLIT_MINCFL` | `0.5 x MAXCFL` | onset of the split, real | V! | nmr:285, conserve:238 |

`wsplit_assert_params` (`oce_wsplit.F90:68`) checks maxcfl > 0 and 0 <= mincfl <= maxcfl at nmr:290 and
conserve:243, **also when `FESOM3_WSPLIT` is unset**.

### 2.7 SSH: CG solver

Read in `src/oce/oce_ssh_solve.F90`, in every driver that runs the CG solve (`solve_ssh_ale`).

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_SSH_SOLTOL` | `1e-5` (`src/types/mod_dyn.F90:24`) | relative CG tolerance; real (no range check) | V! (not a real: stop) | `ssh_solve_env_overrides`:121, first solve |
| `FESOM3_SSH_MAXITER` | `2000` (`mod_dyn.F90:19`) | CG iteration cap; integer | V! | :131 |
| `FESOM3_SSH_PRECOND` | `jacobi` | `jacobi` or `ic0` (block-Jacobi incomplete Cholesky, `src/oce/oce_ssh_ic0.F90`) | V! | `ssh_solve_preconditioner`:164 |

### 2.8 SSH: split-explicit (SE)

Read in `src/oce/oce_ssh_se.F90`: `se_env_requested`:179 for `FESOM3_SSH_SE`, the knob list `SE_KNOBS`:172,
`se_read_env`:203, parser `se_parse_knob`:238, `get_knob`:1894. The knobs are read only when
`FESOM3_SSH_SE=1`. Defaults are the `t_dyn` fields (`mod_dyn.F90:146-155`). Switches take exactly `0`
or `1`; integers digits only; reals plain numbers, finite. Details: IMPLEMENTATION.md §14.

| Variable | Default | Values, meaning | Kind |
|---|---|---|---|
| `FESOM3_SSH_SE` | `0` | `1` = split-explicit barotropic substeps. Read by `step_oce` in every driver; only the P-driver and `fesom_conserve` call `se_init`, any other driver stops on `=1` (`se_step_guard`, oce_ssh_se.F90:738). Needs AB2 momentum and no cavities (`se_init`:571) | V! |
| `FESOM3_SE_M` | `50` | substeps per step, integer >= 1; below the CFL-guard minimum printed at startup the run stops | V! |
| `FESOM3_SE_M_FORCE` | `0` | `1` = run below the CFL-guard minimum (warning) | V! |
| `FESOM3_SE_CHI` | `0.1` | dissipation parameter, [0, 0.25] | V! |
| `FESOM3_SE_VISC_AH` | `0.01` | barotropic viscosity A_h = value x edge length [m/s], >= 0; setting it with `VISC_FLOW=1` stops | V! |
| `FESOM3_SE_VISC_FLOW` | `0` | `1` = flow-dependent barotropic viscosity | V! |
| `FESOM3_SE_VISC_GAMMA0` | `10` | its background [m^3/s^2], >= 0; setting it without `VISC_FLOW=1` stops | V! |
| `FESOM3_SE_VISC_GAMMA1` | `2750` | its flow factor [m^2], >= 0; same rule | V! |
| `FESOM3_SE_BOTTDRAG` | `1` | barotropic bottom drag in the substeps | V! |
| `FESOM3_SE_CHECK` | `0` | `1` = one `SE_CHECK` line per step (zstar: also `SE_CHECK_TAIL`) | V! |

`FESOM3_RESTARTRT_SE` (`0`-`3`, default 0, bad values silently 0) is read only by the test driver
`fesom_restartroundtrip.F90:86`.

### 2.9 Vertical mixing and shortwave penetration

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_MIX_KPP` | off (PP mixing, `mix_scheme_nmb = 2`) | KPP (`mix_scheme_nmb = 1`, nmr:588) | P | nmr:238, conserve:198, `fesom_lifecycle_native.F90:155`, `fesom_lifecycle.F90:108` |
| `FESOM3_MIX_TKE` | off | TKE (`mix_scheme_nmb = 5`, nmr:620). With `MIX_KPP` also set, TKE wins silently (its block runs after KPP's) | P | nmr:240 and the same drivers |
| `FESOM3_KPP_NONLCL` | off | KPP nonlocal flux (`use_kpp_nonlclflx`); the flag is set even without KPP | P | nmr:298, `fesom_lifecycle_native.F90:161` |
| `FESOM3_SW_PENE` | off | shortwave penetration (`mod_config` `use_sw_pene`, nmr:634); pair it with TKE (nmr:618 comment) | P | nmr:242, `fesom_lifecycle_native.F90:159` |
| `FESOM3_SHEAR_SPLINES` | off | cubic-spline shear at the interfaces (`src/oce/oce_vert_spline.F90`) | P | nmr:248, conserve:205 |
| `FESOM3_N2_SPLINES` | off | cubic-spline N^2 (`src/oce/oce_pressure_bv.F90`); set both splines | P | nmr:250, conserve:207 |

### 2.10 GM and Redi

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_FER_GM` | off | Gent-McWilliams bolus advection (`Fer_GM`) with the parameters of nmr:547-553 | P | nmr:229, conserve:194, `fesom_lifecycle_native.F90:151`, `fesom_lifecycle.F90:104` |
| `FESOM3_REDI` | off | Redi isopycnal diffusion; **also switches GM on** (`if (use_fer_gm .or. use_redi) Fer_GM = .true.`, nmr:546 and the same in the other three drivers) | P | nmr:231 and the same drivers |

### 2.11 Sea ice

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_WHICHEVP` | `0` | `0` = EVP, `1` = mEVP. Another integer stops at the first ice step (`EVPdynamics_solve`, `src/ice/mod_ice_dyn.F90:461`); unparsable text is not caught | V~ / V! | nmr:212, conserve:251 (with `CONSERVE_ICE`), `fesom_lifecycle_native.F90:149`, ice dump drivers |
| `FESOM3_ICE_CUTOFF_CONSERVE` | `0` | `1` = conserving `cut_off` (deleted ice and snow melt into the ocean), `0` = FESOM2's; exact text, no blanks | V! | nmr:219 (P-driver only) |
| `FESOM3_CONSERVE_ICE` | off | `fesom_conserve` only: seed and run sea-ice dynamics + advection | P | `fesom_conserve.F90:248` |

### 2.12 Field output and mesh diagnostics

All in the P-driver only. Writer details: [io.md](io.md).

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_OUTPUT` | off | output directory; setting it enables field output | path (P) | nmr:940 |
| `FESOM3_OUTPUT_EVERY` | `1` | step cadence of the built-in default field set; used **only when no `namelist.io` is found** | V~ (bad or < 1: 1) | nmr:944 |
| `FESOM3_NAMELIST_IO` | `namelist.io` (working directory) | path of the output namelist (§5); a missing file silently selects the default set | path | nmr:948 |
| `FESOM3_CHUNK_HORIZ` | `500000` | horizontal chunk size (also restart and mesh diag) | V~ (parse error: ignored) | `read_env_int`: `src/io/mod_io_means.F90:256`, `mod_io_restart.F90:209`, `mod_io_meshdiag.F90:76` |
| `FESOM3_N_WRITERS` | `0` (= min(npes, chunks), `src/io/mod_io_decomp.F90:107`) | writer ranks | V~ | means:257, restart:210, meshdiag:77 |
| `FESOM3_CHUNK_TIME` | `1` | time chunk (>1 = read-modify-write); max(1, value) | V~ | means:258 |
| `FESOM3_CHUNK_VERT` | `0` (full depth) | vertical chunk | V~ | means:259, restart:211 |
| `FESOM3_COMPRESSOR` | `none` | `none` or `lz4`; another value stops when the first store is defined (`json_compressor`, `src/io/mod_io_zarr.F90:394`) | V! (late) | means:260, restart:213 |
| `FESOM3_FILESPLIT` | `y` | first letter: `m` = one store per month, anything else = per year | V~ | means:262 |
| `FESOM3_VEC_FRAME` | geographic | `native` = rotated-mesh components, anything else = geographic | V~ | means:239 |
| `FESOM3_MESHDIAG` | off | write the mesh diagnostic store after setup | P | nmr:927 |
| `FESOM3_MESHDIAG_OUT` | `fesom.mesh.diag.zarr` | its path | path | nmr:929, `fesom_meshdiagdump.F90:34` |

Precedence for the writer knobs: built-in default < `namelist.io` `&nml_general` < `FESOM3_*`
(`means_init`, mod_io_means.F90:246-263).

### 2.13 Restart

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_RESTART` | off | checkpoint directory: enables writing (`RestartOutPath`, nmr:752-761). A launch is a restart only if a complete checkpoint resolves under **`FESOM3_RESTART_IN`** (`restart_resolve_latest`, nmr:763-766) | path (P) | nmr:752 |
| `FESOM3_RESTART_LENGTH` | `1` | cadence length, max(1, value) (`restart_due`, nmr:1292) | V~ | nmr:770 |
| `FESOM3_RESTART_UNIT` | `y` | first letter: `y`, `m`, `d`, `h`, `s`, `o`(ff). Any other letter = no periodic writes, silently. The last step always writes (nmr:1311) | V~ | nmr:772 |
| `FESOM3_RESTART_KEEP` | `0` (keep all) | keep the newest N checkpoints (`mod_io_restart.F90:736`) | V~ | `restart_init`, `src/io/mod_io_restart.F90:212` |
| `FESOM3_RESTART_ZSTAR_EXACT` | `0` | `1` = exact zstar resume (adds `ssh_stiff`, `dhe`); exactly `''`, `0` or `1`, else stop. Resuming a checkpoint without those stores with `1` stops (mod_io_restart.F90:1022) | V! | mod_io_restart.F90:216 |
| `FESOM3_GIT` | `unknown` | text written to `checkpoint.json` `fesom_git` | text | `write_checkpoint_json`, mod_io_restart.F90:1270 |

The `.clock` file chain: `clock_finish` writes `RestartOutPath/<runid>.clock` (`mod_clock.F90:205`,
`runid = 'test1'`, `mod_config.F90:16`), and `clock_init` reads `RestartInPath/<runid>.clock`
(`mod_clock.F90:106`). So a resumable chain needs `FESOM3_RESTART_IN` equal to `FESOM3_RESTART`, as the
restart scripts set it (e.g. `tools/run_restart_gate_core2.sh:70`, `tools/run_g0_se.sh:96`).

**What a run must set to write checkpoints and resume:** both `FESOM3_RESTART=<dir>` (turns the restart
machinery on, nmr:752-754; checkpoints are written there) and `FESOM3_RESTART_IN=<dir>` (where the next
launch looks for `restart.latest` and `test1.clock`), the same directory for both, and `mkdir -p <dir>`
before the cold start: the cold start writes `test1.clock` into `RestartInPath` with
`status='replace'` and no `iostat` (nmr:783-788), so a missing directory stops the run at startup.
Setting only `FESOM3_RESTART_IN` does nothing; setting only `FESOM3_RESTART` writes checkpoints but the
next launch cold-starts unless it runs in that directory.

### 2.14 Diagnostics, timing and gate tolerances

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_STEP_DIAG` | off | per-step global diagnostic line (two extra collectives); zstar: also the `salt step` line | P | nmr:303 |
| `FESOM3_TIMING` | on | `0` = do not print the timer report | P0 (default on) | `timer_init`, `src/infra/mod_timer.F90:90`; only the P-driver calls `timer_init` (nmr:1067) |
| `FESOM3_TIMING_EVERY` | `0` | also print a cumulative timer report every N steps; <= 0 = final report only | V~ | nmr:305 |
| `FESOM3_CONSERVE_TOL` | `0` (report only) | `fesom_conserve`: max relative heat/salt (and ice mass) drift before `error stop` | V~ | conserve:182 |
| `FESOM3_DIVSUM_TOL` | `0` (report only) | `fesom_conserve`: divergence-sum ratio and shared-copy spread gate | V! (not a real) | conserve:185 |
| `FESOM3_WSPLIT_EXPECT_SPLIT` | off | `fesom_conserve`: stop unless at least N owned faces split; positive integer | V! | conserve:253 |

`FESOM3_SE_CHECK` and `FESOM3_RK3_CHECK` are in §2.8 and §2.4.

### 2.15 Shared border elements

| Variable | Default | Values, meaning | Kind | Read in |
|---|---|---|---|---|
| `FESOM3_SHARED_SYNC` | `1` | `1` = `update_vel` copies the designated owner's `uv` to the other owners each step; `0` = off (A/B only). Read only at **np > 1** (`read_mesh_local` calls the builder, `src/mesh/mod_mesh_read.F90:573`); at np 1 it is never read | V! (MPI_Abort) | `build_com_elem2D_shared`, `src/infra/mod_shared_elem.F90:58` |

### 2.16 Per-step debug dumps (`FESOM_*`, not `FESOM3_*`)

Read by `dump_init` (`src/infra/mod_dump.F90:80-142`), which the lifecycle drivers and the step-dump
drivers call (not `fesom_conserve`).

| Variable | Default | Meaning |
|---|---|---|
| `FESOM_DUMP_FILE` | off | node dump prefix (`<prefix>.<rank5>`); also the fallback for `FESOM3_RESTART_IN` |
| `FESOM_DUMP_FILE_ELEM` | off | element dump prefix |
| `FESOM_DUMP_MAXSTEPS` | `10` | dump step cap (bad value: 10) |
| `FESOM_DUMP_MINSTEP` | `0` | first dumped step (bad value: 0) |
| `FESOM_DUMP_ALL` | off | P: dump every owned node, not only the probe list |

`FESOM_TKE_DUMP_STEPS` (default 3) is the step count of `fesom_tkereplay.F90:65`.

### 2.17 Variables of the dump and smoke drivers only

Each is read by one gate or smoke driver only (mostly an output path); none acts in a model run.

| Variable | Driver (default) |
|---|---|
| `FESOM3_ADVHOR_OUT` | `fesom_advhordump` (`advhor_f3.bin`), `fesom_advhordump_mr` (`advhor_mr_f3.bin`) |
| `FESOM3_EVP_OUT` | `fesom_evpdump` (`evp_f3.bin`) |
| `FESOM3_FCT_OUT` | `fesom_icefctdump` (`icefct_f3.bin`) |
| `FESOM3_FLUX_OUT` | `fesom_icefluxdump` (`iceflux_f3.bin`) |
| `FESOM3_THERMO_OUT` | `fesom_icethermodump` (`icethermo_f3.bin`) |
| `FESOM3_ICE_OUT` | `fesom_icedump` (`ice_f3.bin`) |
| `FESOM3_FORCING_OUT` | `fesom_forcingdump` (`forcing_f3.bin`) |
| `FESOM3_GEOM_OUT` | `fesom_geomdump` (`geom_f3.bin`) |
| `FESOM3_IC_OUT` | `fesom_icdump` (`ic_f3.bin`); `fesom_icgather` (write the gathered IC; off) |
| `FESOM3_IC_REF`, `FESOM3_IC_EXPECT` | `fesom_icgather`: compare with a reference file; `identical` or `differ` turns the other verdict into a stop |
| `FESOM3_KPP_OUT` | `fesom_kppdump` (`.`) |
| `FESOM3_PRESSURE_OUT`, `FESOM3_PGF_SHCHEP` | `fesom_pressuredump` (`pressure_f3.bin`; P: also the Shchepetkin PGF) |
| `FESOM3_OUTSMOKE_DIR`, `FESOM3_OUTSMOKE_NREC` | `fesom_outputsmoke` (`outsmoke`, 5 records) |
| `FESOM3_RESTARTSMOKE_DIR` | `fesom_restartsmoke` (`restartsmoke`) |
| `FESOM3_RESTARTSTATE_DIR` | `fesom_restartstate` (`restartstate`) |
| `FESOM3_RESTARTRT_DIR` | `fesom_restartroundtrip` (`restartroundtrip`) |
| `FESOM3_RESTARTCRASH_DIR` | `fesom_restartcrash` (`restartcrash`) |
| `FESOM3_TKE_IN_DIR`, `FESOM3_TKE_OUT_DIR` | `fesom_tkereplay` (`.`, `.`) |
| `FESOM3_ZARR_OUT` | `fesom_zarrsmoke` (`.`) |

Also driver-local: `FESOM3_AB_ORDER` (§2.4), `FESOM3_RESTARTRT_SE` (§2.8), `FESOM3_RESTART_IN` in
`fesom_clocktest`.

### 2.18 Test-only names

Not read by `src/`. Set by `test/CMakeLists.txt` for the ctest cases.

| Name | Read in | Meaning |
|---|---|---|
| `FESOM3_TEST_ROTATE` | `test/test_util.F90:45` and other tests | `1` = read the mesh with the 50/15/-90 rotation, else unrotated |
| `FESOM3_TEST_PATCH` | `test_vinv.F90:105`, `test_ivertvisc.F90:75` | `mixed` / `quad`: synthetic patch, np 1 |
| `FESOM3_TEST_MALFORMED` | `test_mesh_read.F90:42` | selects a defective mesh case |
| `FESOM3_TEST_MANY_NEIGHBOURS` | `test_partit.F90:32` | partition-table stress case |
| `FESOM3_TEST_MISSING_COL` | `test_ice_mass.F90:53` | `1` = missing-column case |
| `FESOM3_TEST_RK3_GUARD` | `test_rk3.F90:409` | `alpha` / `cavity`: the run must stop in `rk3_init` |
| `FESOM3_TEST_SE_P4REF` | `test_ssh_se.F90:445` | np-1 reference file for the np > 1 comparison |
| `FESOM3_TEST_SHARED_CORRUPT` | `test_shared_elem.F90:74` | `1` = corrupt the receive lists, the builder must stop |
| `FESOM3_EXPECT_FORMAT` | `test_partit.F90:58` | `1` = `dist_N/` must carry the appended sections |
| `FESOM3_EXPECT_CHECKERBOARD` | `test_ssh_stiff.F90:477` | `1` = expect the all-quad checkerboard case |
| `FESOM3_SE_BOGUS`, `FESOM3_RK3_BOGUS` | `test_ssh_se.F90:279`, `test_rk3.F90:453` | names passed to the knob parsers to test rejection; never in the environment |
| `FESOM3_MPIEXEC`, `FESOM3_MPI_LAUNCH_FLAGS` | `CMakeLists.txt:145-163` | CMake variables (MPI launcher for ctest), not environment variables |

The tests also read `FESOM3_MESH_DIR` and `FESOM3_SHARED_SYNC`.

## 3. Which drivers read which

Columns: **nmr** = `fesom_lifecycle_native_mr` (production, any np), **cons** = `fesom_conserve`
(conservation gate, any np, unforced), **ln** = `fesom_lifecycle_native` (np 1), **lmr** =
`fesom_lifecycle_mr` (unforced, any np), **lc** = `fesom_lifecycle` (np 1), **sf** =
`fesom_stepfull_mr` (one step on pi). `x` = read by the driver; `lib` = read by a library module the
driver calls; `-` = not read.

| Variables | nmr | cons | ln | lmr | lc | sf |
|---|---|---|---|---|---|---|
| `MESH_DIR` | x | x | x | x | x | x |
| `IC_FILE` | x | x | x | x | x | - |
| `IC_EXTRAP_DET`, `_TOL` | lib | lib | - | - | - | - |
| `NSTEPS` | x (override) | x | x | x | x | - |
| `STEP_PER_DAY` | x | - (dt 1800 s) | - (1800 s) | - (1800 s) | - (1800 s) | - (2400 s) |
| `START_CLOCK`, `RUN_LENGTH`, `RUN_UNIT`, `FORCING`, `RESTART_IN` | x | - | - | - | - | - |
| `FORCING_DIR` | x (required) | - | x | - | - | - |
| `RUNOFF_FILE`, `SSS_FILE` | x | - | x | - | - | - |
| `ATMFLUX_FILE` | - | - | x | - | - | - |
| `FLUX_FILE` | - | - | x | - | x | - |
| `CHL_SWEENEY`, `CHL_FILE`, `ATMFLUX_CHECK`, `SALT_ANOMALY`, `ICE_CUTOFF_CONSERVE` | x | - | - | - | - | - |
| `WHICHEVP` | x | x | x | - | - | - |
| `FER_GM`, `REDI`, `MIX_KPP`, `MIX_TKE`, `WHICH_ALE` | x | x | x | - | x | - |
| `SW_PENE`, `KPP_NONLCL` | x | - | x | - | - | - |
| `SHEAR_SPLINES`, `N2_SPLINES`, `MOMADV_OPT`, `RVO_UPWIND`, `WSPLIT*` (not `_EXPECT_SPLIT`) | x | x | - | - | - | - |
| `CONSERVE_TOL`, `DIVSUM_TOL`, `CONSERVE_ICE`, `WSPLIT_EXPECT_SPLIT` | - | x | - | - | - | - |
| `STEP_DIAG`, `TIMING_EVERY`, `TIMING` (lib) | x | - | - | - | - | - |
| `OUTPUT*`, `NAMELIST_IO`, `MESHDIAG*`, `RESTART`, `RESTART_LENGTH`, `RESTART_UNIT` | x | - | - | - | - | - |
| writer knobs (`CHUNK_*`, `N_WRITERS`, `COMPRESSOR`, `FILESPLIT`, `VEC_FRAME`, `RESTART_KEEP`, `RESTART_ZSTAR_EXACT`, `GIT`) | lib (with `OUTPUT` / `RESTART` / `MESHDIAG`) | - | - | - | - | - |
| `SSH_SE`, `SE_*`, `RK3`, `RK3_*` | lib | lib | guard | guard | guard | guard |
| `SSH_SOLTOL`, `SSH_MAXITER`, `SSH_PRECOND`, `LINFS_CONSERVE` | lib | lib | lib | lib | lib | lib |
| `SHARED_SYNC` | lib (np > 1) | lib (np > 1) | - | lib (np > 1) | - | lib (np > 1) |
| `FORCING_PERSIST` | lib | - | lib (with `FORCING_DIR`) | - | - | - |
| `FESOM_DUMP_*` | lib | - | lib | lib | lib | lib |

`guard`: `step_oce` reads `FESOM3_SSH_SE` and `FESOM3_RK3` at its first call (`src/step/mod_step_oce.F90:115-119`)
and stops when either is `1` in a driver that did not run `se_init` / `rk3_init`. In the drivers marked
`lib` the knobs act; `SE_*` and `RK3_*` are read only when the main switch is `1`.

Library modules and the drivers they reach:

| Module (reader) | Variables | Reached from |
|---|---|---|
| `src/oce/oce_ssh_solve.F90` (`ssh_solve_env_overrides`, `ssh_solve_preconditioner`) | `SSH_SOLTOL`, `SSH_MAXITER`, `SSH_PRECOND` | every driver that runs `solve_ssh_ale` (lifecycle drivers, `fesom_stepdump*`, `fesom_pressuredump`) |
| `src/oce/oce_ssh_se.F90`, `src/oce/oce_rk3.F90` | `SSH_SE`, `SE_*`, `RK3`, `RK3_*` | `se_init` / `rk3_init` (nmr:980-981, `fesom_conserve.F90:564-565`); the guards in `step_oce` |
| `src/oce/oce_ale_tracer.F90` (`linfs_conserve_env`) | `LINFS_CONSERVE` | every driver that runs `solve_tracers_ale` |
| `src/oce/oce_initial_state.F90` (`ic3d_extrap_from_env`) | `IC_EXTRAP_DET`, `_TOL` | nmr:470, `fesom_conserve.F90:383`, `fesom_icgather` |
| `src/infra/mod_shared_elem.F90` | `SHARED_SYNC` | `read_mesh` at np > 1 (every multi-rank driver) |
| `src/infra/mod_timer.F90` | `TIMING` | `timer_init`, P-driver only |
| `src/infra/mod_dump.F90` | `FESOM_DUMP_*` | `dump_init` |
| `src/forcing/mod_forcing_read.F90` | `FORCING_PERSIST` | `forcing_getcoeffld` (nmr, `fesom_lifecycle_native`, `fesom_forcing_core2`, `fesom_forcingdump`) |
| `src/io/mod_io_means.F90` | `CHUNK_*`, `N_WRITERS`, `COMPRESSOR`, `FILESPLIT`, `VEC_FRAME` | `means_init` (nmr, `fesom_outputsmoke`) |
| `src/io/mod_io_meshdiag.F90` | `CHUNK_HORIZ`, `N_WRITERS` | `meshdiag_write` (nmr, `fesom_meshdiagdump`) |
| `src/io/mod_io_restart.F90` | `CHUNK_HORIZ`, `N_WRITERS`, `CHUNK_VERT`, `COMPRESSOR`, `RESTART_KEEP`, `RESTART_ZSTAR_EXACT`, `GIT` | `restart_init`, `write_checkpoint_json` (nmr and the restart test drivers) |

The other dump drivers read `FESOM3_MESH_DIR`, often `FESOM3_IC_FILE` and `FESOM3_WHICHEVP`, and their
own output variable (§2.17). `fesom_ncsmoke` and `hello_mpi` read no variable. `fesom_analytic` reads
none: it builds an analytic mesh and state and then calls `model_step` (`src/drivers/fesom_analytic.F90:30-32`),
which only counts steps (`src/step/mod_model.F90:91-97`). The wrapper `model_ocean_step`, which calls
`step_oce` (`mod_model.F90:112`), is not used by this driver, so no `step_oce` guard or solver or tracer
knob acts in it.

## 4. Physics fixed in code

Not configurable at run time; edit the code. The P-driver sets these in its setup section. The other
drivers repeat most of them (they are copies, not a shared init: `fesom_conserve.F90:4-5`); change a
value in every driver that should see it. `nmr:L` = `src/drivers/fesom_lifecycle_native_mr.F90`.

| What | Where | Value |
|---|---|---|
| time step, other drivers | `fesom_conserve.F90:131`, `fesom_lifecycle_mr.F90:44`, `fesom_lifecycle_native.F90:87`, `fesom_stepfull_mr.F90:43` | `dt` parameter 1800 s (sf: 2400 s) |
| mesh rotation, cyclic length | `read_mesh` call, nmr:342 | Euler angles 50, 15, -90 deg; 360 deg; `force_rotation=.true.` (`mod_config` `alphaEuler` etc. are not used) |
| horizontal viscosity | nmr:441-446 | `opt_visc = 7` (the only option, `viscosity_filter`, `src/oce/oce_dyn_visc.F90:73-81`), `visc_gamma0 = 0.003`, `gamma1 = 0.1`, `gamma2 = 0.285`, `gamma0_h = gamma1_h = 0`. The `t_dyn` defaults (`opt_visc = 5`, `gamma0 = 0.03`, `mod_dyn.F90:116-117`) are overwritten |
| AB order | nmr:435 (momentum), nmr:492 (tracers) | 2 |
| AB2 offset | `ab_epsilon`, `src/params/mod_config.F90:77` | 0.1 (used by `compute_vel_rhs`, `init_tracers_AB`, SE, RK3). `epsilon` in `mod_param_phys.F90:101` has no reader |
| implicitness | nmr:517 | `alpha = theta = 1` (RK3 requires it) |
| tracer advection | nmr:493-498 | `tra_adv_hor = 'MUSCL'`, `tra_adv_ver = 'QR4C'`, `tra_adv_lim = 'FCT'`, `tra_adv_ph = 0` (MUSCL fraction of the centred flux, `adv_tra_hor_muscl`, `src/oce/oce_adv_tra_hor.F90:125`), `tra_adv_pv = 1`, `i_vert_diff = .true.`. Accepted: hor `UPW1`/`MUSCL`, ver `UPW1`/`QR4C`, lim `FCT`/other (`src/oce/oce_adv_tra_driver.F90:235-261`) |
| number of tracers | nmr:456 | 2 (T, S) |
| equation of state | `state_equation`, `mod_param_phys.F90:19` | 1 (full JM EOS); `density_0 = 1030`, `g = 9.81` (`src/params/mod_constants.F90`) |
| bottom drag | `C_d`, `mod_param_phys.F90:22` | 0.0025 |
| reference element area | nmr:526 | `scale_area = 5.8e9` (only the ice FCT uses it) |
| PP mixing | nmr:527-535 | `mix_scheme_nmb = 2`, `mix_coeff_PP = 0.01`, `A_ver = 1e-4`, `K_ver = 1e-5`, `Kv0_const`, `use_instabmix` (`instabmix_kv = 0.1`), no momix, no windmix |
| N^2 smoothing | nmr:518 | `N2smth_h = .true.` |
| KPP | nmr:588-591 | `Ricr = 0.3`, `concv = 1.6`, `visc_sh_limit = diff_sh_limit = 5e-3`, `ref_sss = 34`, local |
| TKE | `mod_param_phys.F90:180-193` | `tke_c_k = 0.1`, `c_eps = 0.7`, `alpha = 30`, `cd = 3.75`, `mxl_choice = 2`, ... |
| GM | nmr:547-553 | `K_GM_max = 1000`, `K_GM_min = 2`, `K_GM_bvref = 1`, ramps off, `K_GM_cm = 3`, `cmin = 0.1`, `scaling_resolution`, `scaling_GMzexp` (`zref 500`, `smin 0.6`) |
| Redi | nmr:563-566 | `Redi_Ktaper`, `Redi_Kmax = 0`, `Redi_Kmin = 100`, ODM95 (`Scr 2e-3`, `Sd 1e-3`), `K_hor = 0` |
| chlorophyll fallback | nmr:635 | 0.1 (without `FESOM3_CHL_SWEENEY`) |
| sea-ice dynamics | nmr:663-667; type defaults `src/types/mod_ice.F90:130-147` | `cd_oce_ice = 0.0055`, `delta_min = 1e-11`, `ice_diff = 0`, `ice_gamma_fct = 0.5`; type: `pstar = 30000`, `evp_rheol_steps = 120`, `alpha_evp = beta_evp = 250` |
| sea-ice thermodynamics | nmr:668-687 | `Sice = 4`, `iclasses = 7`, `h_cutoff = 3`, albedos `0.81/0.77/0.7/0.68/0.1`, `con = 2.1656`, `consn = 0.31`, ... |
| air-sea | nmr:700-707 | `Ch_atm_ice = Ce_atm_ice = 0.00175`, `ref_sss = 34`, `surf_relax_S = 1.929e-6`, `use_virt_salt = (which_ALE == 'linfs')` |
| forcing file layout | nmr:818-841 | file prefixes and variable names per set; CORE2 base year 1948, JRA55 1900 |
| clock and cadence defaults | nmr:731-732, 769, 776 | run 2 y, checkpoint every 1 y, start 1948 (CORE2) / 1958 (JRA55) |
| IC reading | nmr:461-469 | `t_insitu = .true.`, cyclic, `dummy = 1e10` |
| flush-to-zero | nmr:333-339, 1075 | denormals flushed (matches FESOM2) |

## 5. `mod_config`, `mod_param_phys`, `namelist.io`

**`mod_config`** (`src/params/mod_config.F90`) holds FESOM2 `g_config` module variables: `runid`
(`test1`), `&timestep` (`step_per_day` 72, `run_length` 1, `run_length_unit` `y`), `&paths` (`MeshPath`,
`ResultPath`, `RestartInPath`, `RestartOutPath`, ...), `&ale_def` (`which_ALE` `linfs`,
`use_partial_cell`, `min_hnode`, `lzstar_lev`, `max_ice_loading`), `&geometry` (`cartesian`, `fplane`,
`cyclic_length` 360, `rotated_grid`, `force_rotation`, Euler angles 50/15/-90), `&calendar`
(`include_fleapyear`, `use_flpyrcheck`), `&configuration` (`use_sw_pene` `.false.`, `use_ice`), plus
`ab_epsilon` (0.1) and the derived `dt` (1200 s). `read_config` reads `namelist.config`, but **no driver
calls it**: the only callers are `test/test_params.F90:41,58,61`. The P-driver writes the module
variables it needs directly: `which_ALE` (env), `use_sw_pene` (nmr:634), `dt` and `step_per_day`
(nmr:729-730), `run_length`, `run_length_unit` (nmr:731-736), `include_fleapyear` (from
`FESOM3_FORCING`, nmr:724-728), `RestartInPath`, `RestartOutPath` (nmr:747, 760). The other defaults stay
as declared; the `&geometry` values are never used.

**`mod_param_phys`** (`src/params/mod_param_phys.F90`) holds FESOM2 `o_PARAM` values and the `&oce_dyn`
group. `read_param_phys` (namelist.oce) is also called only by `test/test_params.F90:49`; the drivers set
the values in code (§4; see the `scale_area` comment at nmr:519-525).

**`namelist.io`** is read by `means_read_namelist` (`src/io/mod_io_means.F90:184`) when `FESOM3_OUTPUT` is
set (nmr:940-950), from `FESOM3_NAMELIST_IO` (default `./namelist.io`). `&nml_general` holds the writer
knobs (`n_writers`, `chunk_time`, `chunk_vert`, `chunk_horiz`, `compressor`, `filesplit_freq`,
`vec_frame`, `io_listsize`); `FESOM3_*` variables override them. `&nml_list` holds `io_list` rows
`'<id>', <freq>, '<unit y|m|d|h|s>', <precision 4|8>, '<mean|snap>'` (type `t_io_entry`, mod_io_means.F90:92).
A missing file selects the built-in default set at `FESOM3_OUTPUT_EVERY`; an unparsable `&nml_list`
stops. Template: `config/namelist.io`. Details: [io.md](io.md).

## 6. Validation: what stops, what passes

**Stops the run on a bad value:**

- `FESOM3_ICE_CUTOFF_CONSERVE` not `0`/`1` (nmr:226); `FESOM3_SHARED_SYNC` not `0`/`1`, np > 1 only
  (mod_shared_elem.F90:59-67); `FESOM3_RESTART_ZSTAR_EXACT` not empty/`0`/`1` (mod_io_restart.F90:217-222).
- `FESOM3_MOMADV_OPT` not 1/2 (P-driver only, nmr:258); `FESOM3_RVO_UPWIND` outside [0, 1] (nmr:264,
  conserve:217).
- `FESOM3_WSPLIT_MAXCFL` / `_MINCFL` not a real, or an inadmissible pair, also without `FESOM3_WSPLIT`
  (nmr:282-290).
- `FESOM3_IC_EXTRAP_TOL` not a real or <= 0 (oce_initial_state.F90:526-527).
- `FESOM3_LINFS_CONSERVE` not `S`/`T`/`TS`, with zstar, or without FCT (oce_ale_tracer.F90:344-354, 421).
- `FESOM3_SSH_SOLTOL` / `_MAXITER` not a number, `FESOM3_SSH_PRECOND` not `jacobi`/`ic0`
  (oce_ssh_solve.F90:124-173).
- `FESOM3_SSH_SE` and `FESOM3_RK3` not exactly `0`/`1`; their knobs out of range; a set SE viscosity knob
  that has no effect (`se_knob_conflict`, oce_ssh_se.F90:226); `FESOM3_SE_M` below the CFL guard; the
  RK3/SE guards (precision, coordinate, cavities, alpha/theta, AB order); either switch `=1` in a driver
  that does not support it.
- `FESOM3_RUN_UNIT` first letter not `y`/`m`/`d`/`s` (mod_clock.F90:272-275).
- `FESOM3_FORCING_DIR` unset in the P-driver (nmr:804-807).
- `FESOM3_WHICHEVP` an integer other than 0/1, at the first ice step (mod_ice_dyn.F90:461).
- `FESOM3_COMPRESSOR` not `none`/`lz4`, when the first store is written (mod_io_zarr.F90:394).
- `fesom_conserve`: `FESOM3_DIVSUM_TOL` not a real (conserve:188), `FESOM3_WSPLIT_EXPECT_SPLIT` not a
  positive integer (conserve:258-259).

**Accepted silently:**

- every **P** switch, whatever the value (`FESOM3_FER_GM=0` turns GM **on**);
- `FESOM3_WHICH_ALE` (any text), `FESOM3_FORCING` (anything but `JRA55` = CORE2);
- `FESOM3_STEP_PER_DAY` (bad or <= 0: 48), `FESOM3_OUTPUT_EVERY` (bad or < 1: 1);
- unparsable numbers in `FESOM3_NSTEPS`, `_RUN_LENGTH`, `_START_CLOCK`, `_TIMING_EVERY`,
  `_RESTART_LENGTH`, `_CONSERVE_TOL`, `_RVO_UPWIND`, `_WHICHEVP` and, in `fesom_conserve`,
  `_MOMADV_OPT` (an integer read of `1.0` fails); the writer knobs `CHUNK_*`, `N_WRITERS`,
  `RESTART_KEEP` (a parse error keeps the previous value, `read_env_int`, mod_io_means.F90:985-995);
- `FESOM3_RESTART_UNIT` with an unknown letter (no periodic checkpoints), `FESOM3_FILESPLIT`,
  `FESOM3_VEC_FRAME`, `FESOM3_TIMING`, `FESOM3_FORCING_PERSIST`, `FESOM3_SALT_ANOMALY` (any value but
  `0` = on);
- `FESOM3_SE_*` without `FESOM3_SSH_SE=1` and `FESOM3_RK3_*` without `FESOM3_RK3=1` (never read);
  `FESOM3_CHL_SWEENEY` without `FESOM3_SW_PENE`; `FESOM3_MIX_KPP` together with `FESOM3_MIX_TKE` (TKE
  runs); `FESOM3_ATMFLUX_CHECK` at np > 1;
- paths, until the file is opened; a missing `namelist.io`.

**Traps worth knowing:**

1. `FESOM3_NSTEPS` unset in the P-driver runs **2 model years** (nmr:731-732, 794-797), not 3 steps.
2. A restart is looked up under `FESOM3_RESTART_IN`, not under `FESOM3_RESTART`, and only when
   `FESOM3_RESTART` is set. Set both to the same directory and create it before the cold start (§2.13).
3. Only the P-driver reads `FESOM3_STEP_PER_DAY`; every other driver has `dt` fixed in code.
4. `FESOM3_REDI` alone also runs GM.
5. A typo in a variable name is ignored without a message.

**Adding a knob.** Follow the existing patterns: a driver-level switch in the env block of the driver
(presence: `use_x = (ios == 0 .and. env_len > 0)`); a knob that acts inside a library module read where it
acts, once, with a strict parser that stops on a bad value (`get_knob` + `se_parse_knob` in
`oce_ssh_se.F90`). Document it in README.md §4 and in this page.
