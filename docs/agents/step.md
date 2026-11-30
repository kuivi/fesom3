# How one time step is computed

This page follows one time step of the production driver `src/drivers/fesom_lifecycle_native_mr.F90`
through the ocean step in `src/step/` and into the kernels in `src/oce/`, `src/ice/` and `src/forcing/`.
It names the subroutine and the file for each part: the AB2 step, the RK3 stages, the CG and
split-explicit (SE) barotropic blocks, the sea ice and the surface fluxes, and the halo exchanges.
Line numbers are from the commit this page was written against. If they have drifted, search for the
subroutine name.

Background: `IMPLEMENTATION.md` §9 (the step), §14 (split-explicit), §15 (RK3). Run-time switches:
[config.md](config.md). Mesh arrays: [mesh.md](mesh.md).

## 1. Grid and time levels in one paragraph

Scalars (T, S, η, w, Kv) live on **vertices** (`nod2D`), horizontal velocity on **elements**
(`elem2D`; triangles, quads or both, 4 vertex slots each). Layers are indexed by level `nz`; a vertex
column has layers `ulevels_nod2D(n) .. nlevels_nod2D(n)-1`, an element `ulevels(e) .. nlevels(e)-1`
(the bottom is at the vertices, see [mesh.md](mesh.md)). AB2 keeps one level of history:
`dyn%uv_rhsAB` (Coriolis + momentum advection of the previous step) and `tracers%data(i)%valuesold`.
The elevation has three copies: `mesh%hbar_old`, `mesh%hbar` (η on half steps) and
`dyn%eta_n = alpha*hbar + (1-alpha)*hbar_old` (`update_eta_n`, `src/oce/oce_ale.F90:328`;
`alpha = theta = 1` in every driver, `fesom_lifecycle_native_mr.F90:517`).

## 2. The run loop of the production driver

Setup, in order (`src/drivers/fesom_lifecycle_native_mr.F90`):

| Lines | What |
|---|---|
| 205-321 | read the `FESOM3_*` environment block; `dt = 86400/FESOM3_STEP_PER_DAY` (default 48 steps per day) |
| 326-340 | `par_init`; flush-to-zero on (`ieee_set_underflow_mode`, LESSONS L51) |
| 341-344 | `set_partition`, `read_mesh(..., 50, 15, -90, 360, force_rotation=.true.)`, `compute_geometry` |
| 374-408 | ALE thickness arrays `hnode`, `helem`, `zbar_3d_n`, `Z_3d_n`, `hbar`, `dhe` (full cells) |
| 412-452 | allocate `t_dyn`; fixed choices: `opt_visc = 7`, `AB_order = 2`, `momadv_opt`, w split |
| 456-513 | two tracers (T = 1, S = 2), `do_ic3d` initial state, MUSCL / QR4C / FCT per tracer, `muscl_adv_init` |
| 517-535 | physics constants in code (PP mixing, `scale_area`, `alpha`, `theta`) |
| 546-654 | optional GM/Redi, KPP, TKE, shortwave penetration blocks (allocate work arrays, set parameters) |
| 657 | `init_stiff_mat_ale(mesh, dt, partit)`: the SSH matrix, built once with this `dt` |
| 662-696 | `ice_setup` and the sea-ice parameters |
| 700-707 | the `t_atmflux` arrays; `use_virt_salt = (which_ALE == 'linfs')` |
| 722-797 | forcing set and calendar, run length, restart detection, `clock_init`, `FESOM3_NSTEPS` |
| 803-891 | forcing grids and bilinear weights, runoff, SSS and chlorophyll climatologies |
| 924-973 | optional mesh-diag store and field output registration |
| 980-981 | `rk3_init`, `se_init` (silent no-ops unless `FESOM3_RK3=1` / `FESOM3_SSH_SE=1`) |
| 1002-1062 | restart: register the state; on a restart launch `restart_read` and the zstar thickness rebuild |

One step (`do n = 1, nsteps`, lines 1073-1217):

| Order | Call | File | What it does |
|---|---|---|---|
| 1 | `clock` | `src/infra/mod_clock.F90` | advance the model clock |
| 2 | `ocean2ice` | `src/ice/mod_ice_dyn.F90:71` | surface ocean state (T, S, u, v, η) to the ice arrays `srfoce_*` |
| 3 | `apply_native_forcing` (contained, line 1491) | driver | `forcing_sbc_do` + `forcing_timeinterp` (`src/forcing/mod_forcing_read.F90:557`, `:523`), `forcing_bulk_ncar`, `forcing_wind_stress`, `forcing_ice_stress` (`src/forcing/mod_forcing_bulk.F90:51`, `:177`, `:204`), monthly SSS / chlorophyll (`roll_monthly_clim`, line 1462) |
| 4 | `ice_timestep` | `src/ice/mod_ice_step.F90:42` | EVP or mEVP (`EVPdynamics_solve`, `mod_ice_dyn.F90:451`), FCT advection (`ice_TG_rhs`, `ice_fct_solve`, `mod_ice_fct.F90:110`, `:177`), `cut_off` and `thermodynamics` (`mod_ice_thermo.F90:111`, `:178`) |
| 5 | `oce_fluxes_mom` | `src/ice/mod_ice_oce_coupling.F90:58` | ice + atmosphere stress to `stress_surf` (elements) and `atm%stress_node_surf` |
| 6 | `oce_fluxes` | `src/ice/mod_ice_oce_coupling.F90:119` | heat, fresh water, virtual salt, SSS restoring into `atm%*` |
| 7 | `cal_shortwave_rad` (if `FESOM3_SW_PENE`) | `src/oce/oce_shortwave_pene.F90:32` | `dyn%work%sw_3d`; puts the visible band back into `heat_flux` |
| 8 | `step_oce` | `src/step/mod_step_oce.F90:85` | the ocean step (section 3) |
| 9 | `means_accumulate` / `means_output` | `src/io/mod_io_means.F90` | output (only with `FESOM3_OUTPUT`) |
| 10 | `restart_write` | `src/io/mod_io_restart.F90` | checkpoint when `restart_due(n)` (line 1288) |
| 11 | step diagnostics | driver lines 1170-1216 | only with `FESOM3_STEP_DIAG` |

`step_oce` gets `lfirst = (n == 1) .and. (cold_ab .or. .not. r_restart)` (line 1102): the first step of
a cold start is forward Euler for momentum; a resumed run continues AB2 from the restored
`uv_rhsAB`.

## 3. The AB2 ocean step: `step_oce`

`step_oce` (`src/step/mod_step_oce.F90:85`) first runs the SE and RK3 guards once (lines 116-120).
With `FESOM3_RK3=1` it hands the whole step to `step_oce_rk3` (line 123, section 4). Otherwise:

| # | Call (line in mod_step_oce.F90) | Kernel file | Output |
|---|---|---|---|
| 1 | `compute_vel_nodes` (133) | `src/oce/oce_ale.F90:61` | `dyn%uvnode`: element velocity averaged to vertices |
| 2 | `pressure_bv` (142-154) | `src/oce/oce_pressure_bv.F90:60` | EOS (`densityJM_components`, :272; or linear, §3.5), `density_m_rho0`, `hpressure`, N² `bvfreq` (smoothed by `smooth_nod`, :327); KPP also gets `dbsfc` |
| 3 | PGF (163-170) | `src/oce/oce_pgf.F90` | linfs: `pressure_force_4_linfs_fullcell` (:49); zstar: `pressure_force_4_zxxxx_shchepetkin` (:87); `pgf_x`, `pgf_y` on elements |
| 4 | `sw_alpha_beta`, `compute_sigma_xy`, `compute_neutral_slope` (181-192) | `oce_pressure_bv.F90:496`, `:559`, `:611` | only for KPP, GM or Redi |
| 5 | `compute_shear2` (209) | `src/oce/oce_vert_spline.F90:157` | `shear2` for all mixing schemes (cubic splines with `FESOM3_SHEAR_SPLINES`) |
| 6 | mixing (210-227) | PP `oce_mixing_pp` (`oce_ale_mixing_pp.F90:65`), KPP `oce_mixing_kpp_driver` (`oce_mixing_kpp.F90:92`), TKE `calc_cvmix_tke` (`oce_mixing_tke.F90:402`); then `mo_convect` (`oce_mo_conv.F90:92`) | `Kv` (vertices, tracers), `Av` (elements, momentum) |
| 7 | `compute_vel_rhs` (234) | `src/oce/oce_dyn_velrhs.F90:69` | `uv_rhs`: AB2 of Coriolis + momentum advection, plus PGF and −g∇η (section 3.1) |
| 8 | `viscosity_filter` (238) | `src/oce/oce_dyn_visc.F90:65` | horizontal viscosity added to `uv_rhs`; only `opt_visc = 7` (`visc_filt_bidiff`, :86) |
| 9 | `impl_vert_visc_ale` (242) | `src/oce/oce_dyn_ivertvisc.F90:103` | implicit vertical viscosity (TDMA) with wind stress at the top, quadratic bottom drag `C_d` at `nlevels(e)-1`, and the implicit part `w_i` of the vertical advection |
| 10 | barotropic block (252-282) | CG or SE, section 3.2 | `d_eta`, new `uv`, `hbar`, `eta_n`, `ssh_rhs_old` |
| 11 | GM (289-302) | `src/oce/oce_fer_gm.F90`: `init_Redi_GM` (:43), `fer_solve_Gamma` (:209), `fer_gamma2vel` (:310) | `fer_K`, `Ki` (Redi), `fer_uv` bolus velocity |
| 12 | `vert_vel_ale` (308) | `src/oce/oce_ale.F90:350` | `w` from the divergence of `uv*h`; zstar: `hnode_new`; then `compute_CFLz` (:533) and `compute_Wvel_split` (:577) |
| 13 | `solve_tracers_ale` (319-327) | `src/oce/oce_ale_tracer.F90:115` | advection, diffusion, surface fluxes, S clamp (section 3.3) |
| 14 | `update_thickness_ale` (333) | `src/oce/oce_ale.F90:664` | commit `hnode = hnode_new`, rebuild `helem`, `zbar_3d_n`, `Z_3d_n` (a no-op under linfs) |
| 15 | `se_check_tail` (340) | `src/oce/oce_ssh_se.F90:1866` | only with SE and `FESOM3_SE_CHECK=1` |

The `dump_node` calls between the steps write gate dumps only when `FESOM_DUMP_FILE` is set
(`src/infra/mod_dump.F90`).

### 3.1 Momentum right-hand side

`compute_vel_rhs` (`src/oce/oce_dyn_velrhs.F90:69`):

- `uv_rhs = ab1*uv_rhsAB` with `ab1 = -(0.5+ab_epsilon)`, `ab2 = 1.5+ab_epsilon`, `ab_epsilon = 0.1`
  (`src/params/mod_config.F90:77`), lines 108-109.
- adds `(−g∇η − pgf)·elem_area`, with ∇ from the Green–Gauss `gradient_sca(1:4 | 5:8, e)`
  (lines 131-145);
- refills `uv_rhsAB` with this step's Coriolis, `f·elem_area·(v, −u)` (lines 144-145);
- adds the momentum advection into `uv_rhsAB` (lines 157-161): `momadv_opt = 2` (default) flux form
  `momentum_adv_scalar` (`oce_dyn_velrhs.F90:178`); `momadv_opt = 1` vector-invariant
  `momentum_adv_vinv` (`src/oce/oce_dyn_vinv.F90:158`, vorticity in `relative_vorticity`, :49,
  upwind blend `FESOM3_RVO_UPWIND`);
- blends: `uv_rhs = dt*(uv_rhs + ff*uv_rhsAB)/elem_area` with `ff = ab2`, or `ff = 1` on the first
  step and in RK3 (lines 165-174).

So `uv_rhsAB` carries Coriolis **and** advection of the previous step. The SE forcing relies on this
(IMPLEMENTATION.md §14).

### 3.2 Barotropic block: CG (default) or split-explicit

**CG** (`dyn%use_ssh_se = .false.`, lines 266-280):

1. zstar only: `update_stiff_mat_ale` (`src/oce/oce_ssh_rhs.F90:224`) adds the lagged `-dhe` to the
   matrix built by `init_stiff_mat_ale` (:87).
2. `compute_ssh_rhs_ale` (`oce_ssh_rhs.F90:343`): divergence of `alpha*(uv+uv_rhs)` integrated over
   depth, scattered over edges; zstar subtracts the fresh water; `exchange_nod(ssh_rhs)`.
3. `solve_ssh_ale` (`src/oce/oce_ssh_solve.F90:86`): preconditioner on the first call
   (`ssh_solve_preconditioner`, :144: Jacobi, or block IC(0) with `FESOM3_SSH_PRECOND=ic0`,
   `src/oce/oce_ssh_ic0.F90`), then `ssh_solve_cg` (:205). Each CG iteration does one
   `exchange_nod` and `allreduce_sum` calls. Then `exchange_nod(d_eta)`. If the global initial
   residual r0·z0 is exactly 0 (the initial guess solves the system, e.g. a rest state with
   `ssh_rhs = 0`), `ssh_solve_cg` returns the initial guess after 0 iterations; before this guard the
   first iteration computed 0/0 and stopped the run under `-fpe0` (found by the channel driver's V3).
4. `update_vel` (`src/oce/oce_ale.F90:118`): `uv += uv_rhs − g·theta·dt·∇d_eta`; at np > 1
   `exchange_elem_shared(uv)` (unless `FESOM3_SHARED_SYNC=0`) then `exchange_elem(uv)`.
5. `compute_hbar_ale` (`oce_ale.F90:182`): `ssh_rhs_old` = divergence of the new transport,
   `hbar_old = hbar`, `hbar += dt*ssh_rhs_old/areasvol`, `dhe` (zstar: weighted by
   `zstar_depth_law`, :301).
6. `update_eta_n` (`oce_ale.F90:328`).

**Split-explicit** (`FESOM3_SSH_SE=1`, lines 253-264), in `src/oce/oce_ssh_se.F90`:
`se_bt_forcing` (:810) forms the barotropic forcing F from the predictor; `se_subcycle` (:1266) runs
M substeps of the 2-D system (AB3–AM4); `se_trim_finish` (:1422) trims `uv` to the mean transport,
syncs shared elements, exchanges `uv`, and sets `hbar_old`, `hbar = eta_n = η^M` and `ssh_rhs_old`.
The step after this block is the same as with CG. SE does not use `d_eta`, `ssh_rhs`, `dhe` or the
stiffness matrix. Setup and the CFL guard: `se_init` (:571).

### 3.3 Tracers: `solve_tracers_ale`

`solve_tracers_ale` (`src/oce/oce_ale_tracer.F90:115`):

1. GM: add `fer_uv` / `fer_w` to `uv` / `w` / `w_e` before the tracer loop and subtract them after it
   (residual-mean advection).
2. Per tracer (`do tr_num`, line 177):
   - `advect_tracer` (:88): `init_tracers_AB` (`src/oce/oce_tracer_mod.F90:47`: AB2 extrapolation
     `valuesAB = -(0.5+eps)*valuesold(1) + (1.5+eps)*values`, history roll, element gradient
     `tr_xy` + `exchange_elem_full`), then `do_oce_adv_tra` (`src/oce/oce_adv_tra_driver.F90:70`).
   - In `do_oce_adv_tra`, for an FCT tracer: low order = horizontal upwind `adv_tra_hor_upw1`
     (line 130) + vertical upwind with `w_e`; with the w split also the implicit `adv_tra_vert_impl`
     with `w_i` (lines 174, 221); `exchange_nod(fct_LO)`. High order: horizontal `MUSCL`
     (`adv_tra_hor_muscl`, `src/oce/oce_adv_tra_hor.F90:123`, line 237) or `UPW1`; vertical `QR4C`
     (`adv_tra_ver_qr4c`, `src/oce/oce_adv_tra_ver.F90:86`, line 254) or `UPW1`. Limiter:
     `oce_tra_adv_fct` (`src/oce/oce_adv_tra_fct.F90:49`, line 266; Zalesak, two `exchange_nod`).
     Non-FCT: `oce_tra_adv_flux2dtracer` (`src/oce/oce_adv_tra_flux.F90:29`).
   - Redi: `tracer_gradient_z` (`src/oce/oce_tracer_grad.F90:24`).
   - `diff_tracers_ale` (:450): horizontal diffusion / Redi `diff_part_hor_redi` (:543), explicit Redi
     vertical part `diff_ver_part_redi_expl` (:695), the ALE thickness reconstruction, and the implicit
     vertical diffusion `diff_ver_part_impl_ale` (:790) with `Kv`, the surface flux from `bc_surface`
     (:1024), the KPP non-local term (`ghats`) and shortwave `sw_3d`.
   - `FESOM3_LINFS_CONSERVE` (linfs only) replaces the surface fluxes by corrected ones
     (`linfs_corrected_fluxes`, :404).
   - `exchange_nod(values)` (line 202).
3. Salinity clamp to [3, 45] psu (lines 224-225; shifted by `S_ref_anomaly` with
   `FESOM3_SALT_ANOMALY`).

The per-tracer scheme is set in the driver: `tra_adv_hor = 'MUSCL'`, `tra_adv_ver = 'QR4C'`,
`tra_adv_lim = 'FCT'` (`fesom_lifecycle_native_mr.F90:493-495`). The MUSCL up/downwind elements are
found once in `muscl_adv_init` (`src/oce/oce_muscl_adv.F90:46`).

### 3.4 Vertical velocity and the w split

`vert_vel_ale` (`src/oce/oce_ale.F90:350`): `w` = cumulative sum from the bottom of the edge-scattered
divergence of `uv*helem`, divided by the area; zstar spreads the surface change over the column
(`hnode_new`, line 496). Then `exchange_nod(w)`, `exchange_nod_h(hnode_new)` (lines 519-520),
`compute_CFLz` (:533) and `compute_Wvel_split` (:577). With `FESOM3_WSPLIT` the split is
`w = w_e + w_i`, with the implicit fraction from `wsplit_implicit_fraction(CFL_z, mincfl, maxcfl)`
(`src/oce/oce_wsplit.F90:40`). Without it `w_e = w`, `w_i = 0` (`wvel_split_off`, :642). Consumers of
`w_i`: `impl_vert_visc_ale` (momentum), `adv_tra_vert_impl` (FCT tracers), `diff_ver_part_impl_ale`
(non-FCT tracers). RK3 calls `vert_vel_ale` with `split=.false.` in stages 1-2.

### 3.5 Equation of state: Jackett–McDougall or linear

`src/oce/oce_pressure_bv.F90` holds the only EOS dispatch. By default (`eos_linear = .false.`,
`src/params/mod_param_phys.F90`) everything runs the Jackett–McDougall split form
(`densityJM_components`) and the McDougall (1987) `sw_alpha_beta_point`. With
`eos_linear = .true.`, `pressure_bv` uses `eos_linear_rho` = rho − density_0 =
density_0·(−`eos_alpha`·(T − `eos_tref`) + `eos_beta`·(S − `eos_sref`)) (no pressure term; S absolute,
+ `S_ref_anomaly`) for the local rho of the hydrostatic integral (hence `hpressure` and the linfs
PGF), `density_m_rho0` (zstar PGF), the two-point N² (hence `bvfreq_raw` for `mo_convect` and the
smoothed `bvfreq` for PP/KPP/TKE/GM/Redi) and KPP's `dbsfc`; `sw_alpha_beta_point` returns
(`eos_alpha`, `eos_beta`), so `sw_alpha_beta` (KPP, `compute_sigma_xy`) and the N² spline path follow.
`state_equation` is not used on the linear path. The defaults are `eos_alpha` = 2.5e-4 1/K,
`eos_beta` = 0, `eos_tref` = 0 °C, `eos_sref` = 35 psu. Nobody reads them from the environment
inside the library: a driver sets them in code (the channel driver from its own `FESOM3_EOS*`
variables, with `density_ref = density_0`); the production and gate drivers do not set them, so
their results are byte-identical to the code before. Test: `test_eos_linear` (analytic patch).

## 4. The RK3 step: `step_oce_rk3`

`FESOM3_RK3=1` (read in `src/oce/oce_rk3.F90`, `rk3_init`, :225). `step_oce_rk3`
(`src/step/mod_step_oce_rk3.F90:85`) requires `partit` (line 106). The stage tracer lives in
`valuesAB`, the stage velocity in `dyn%rk3_us`. `dyn%uv` and `values` keep the step-start values until
stage 3. The file header (lines 7-37) gives the full order. In short:

| Stage | Lines | Calls |
|---|---|---|
| start | 114-122 | `rk3_depth` (H = Σ helem); CG: `rk3_bt_extrap` (ΔŪ for the stage trims) |
| 1 (τ/3) | 126-154 | zstar `rk3_implied_eta`; `vert_vel_ale(split=.false., bolus=.false.)`; `stage_pressure(T^n, pressure only)`; `rk3_viscosity` (viscosity of uⁿ, kept for stage 3); `rk3_momentum_rhs(1)`; SE: `se_bt_forcing_rk3` + `se_subcycle` (once per step); `rk3_tracer_stage(1)` (high order only, no limiter); `rk3_stage_geometry`; `rk3_momentum_update` with the trim coefficient |
| 2 (τ/2) | 158-177 | zstar `rk3_implied_eta`; `vert_vel_ale(uv_in=u*, split=.false., bolus=.false.)`; `stage_pressure(T*)` (before T\* is overwritten); `rk3_momentum_rhs(2)`; `rk3_tracer_stage(2)`; `rk3_stage_geometry`; `rk3_momentum_update` with the trim coefficient. **Not** called here: `rk3_viscosity` and the SE subcycle (once per step, in stage 1 only) |
| 3 (τ) | 181-331 | full `stage_pressure(T**)`; slopes; `compute_vel_nodes` (uⁿ), shear, PP / KPP / TKE, `mo_convect`; `vert_vel_ale` with the split from u\*\*; `compute_vel_rhs(uv_in=rk3_us, no_history=.true.)` + `rk3_visc`; `impl_vert_visc_ale`; barotropic block (CG: the AB2 SSH block, then `rk3_trim` of u\*\* to the new transport; SE: `se_rk3_finish`, `oce_ssh_se.F90:1514`); GM; `vert_vel_ale` with bolus and fresh water; `solve_tracers_rk3` (`oce_ale_tracer.F90:231`); `update_thickness_ale`; zstar + SE: trim uⁿ⁺¹ to U^M |

Stage helpers are in `src/oce/oce_rk3.F90` (`rk3_tracer_stage` :326, `rk3_momentum_rhs` :435,
`rk3_momentum_update` :455, `rk3_trim` :602, `rk3_stage_geometry` :554, `rk3_bt_extrap` :504). FCT
low-order substeps (`FESOM3_RK3_LO_NSUB` > 1): `do_oce_adv_tra_rk3`
(`src/oce/oce_adv_tra_driver.F90:281`). RK3 needs `alpha = theta = 1`, double precision and no
cavities (`rk3_init`). Why stages 1-2 use the full w: LESSONS L80.

## 5. Halo exchanges in a step (np > 1)

All exchanges go through `src/infra/mod_halo.F90` (`exchange_nod`, `exchange_elem`,
`exchange_elem_full`, `exchange_elem_shared`, `exchange_nod_h`, `allreduce_sum`, `allreduce_max`).
They are guarded by `is_multirank(partit)` (`src/infra/mod_part_bounds.F90`) and are no-ops at one rank.
The main ones in the AB2 step:

| Kernel | Exchange |
|---|---|
| `compute_vel_nodes` | `exchange_nod(uvnode)` (`oce_ale.F90:114`) |
| `pressure_bv` / `smooth_nod` | `exchange_nod` of N² per smoothing sweep (`oce_pressure_bv.F90:380`, `:405`) |
| `compute_sigma_xy`, `compute_neutral_slope` | `exchange_nod(sigma_xy)`, slopes (`oce_pressure_bv.F90:606`, `:675-676`) |
| KPP / TKE | `blmc`, `Kv_double`, `ghats`, `viscA` (`oce_mixing_kpp.F90:191-223`); `tke_Kv`, `tke_Av` (`oce_mixing_tke.F90:516-521`) |
| momentum advection | flux form `exchange_nod(UVnode_rhs)` (`oce_dyn_velrhs.F90:350`); vector invariant vorticity, `omega_e`, KE (`oce_dyn_vinv.F90:155`, `:213`, `:248`) |
| viscosity | `exchange_elem(U_c)`, `exchange_elem(V_c)` (`oce_dyn_visc.F90:154-155`) |
| CG | `exchange_nod(ssh_rhs)` (`oce_ssh_rhs.F90:426`); per iteration `exchange_nod(pp)` + `allreduce_sum` (`oce_ssh_solve.F90:241-280`); `exchange_nod(d_eta)` (:100) |
| `update_vel` | `exchange_elem_shared(uv)` + `exchange_elem(uv)` (`oce_ale.F90:174-177`) |
| `compute_hbar_ale` | `exchange_nod(hbar)`; zstar also `ssh_rhs_old` (`oce_ale.F90:263`, `:274`) |
| GM | `fer_c`, `fer_K`, `Ki` (`oce_fer_gm.F90:201-203`), `fer_gamma` (:305), `exchange_elem(fer_uv)` (:336) |
| `vert_vel_ale` | `exchange_nod(w)`, `exchange_nod_h(hnode_new)`, `fer_w` (`oce_ale.F90:519-521`) |
| tracers | `exchange_elem_full(tr_xy)` (`oce_tracer_mod.F90:114`), `exchange_nod(fct_LO)` (`oce_adv_tra_driver.F90:227`), `fct_plus` / `fct_minus` (`oce_adv_tra_fct.F90:214-215`), `exchange_nod(values)` (`oce_ale_tracer.F90:202`) |
| `update_thickness_ale` | `exchange_elem(helem)` (`oce_ale.F90:718`) |
| SE | `exchange_elem_shared` of F and the drag rate once per step (`oce_ssh_se.F90:904-905`); per substep `exchange_nod(η)` and, with viscosity, `exchange_elem(Ū)`; `uv` after the trim (`:1479-1482`) |

Sea ice: `ocean2ice` exchanges `u_w`, `v_w` (`mod_ice_dyn.F90:128-129`), EVP exchanges `u_ice`,
`v_ice` per subcycle (`:441-442`, mEVP `:679-680`), the ice FCT exchanges its intermediates
(`mod_ice_fct.F90:247-562`).

Rule from the code: owned loops compute, then one exchange fills the halo for the next consumer. The
halo is overwritten by the owner's value, never summed (`mod_halo.F90` header). Element fields use the
edge-sharing ring (`exchange_elem`, `eDim`) unless a kernel reads the node-only ring
(`exchange_elem_full`, `eXDim`): LESSONS L56.

## 6. Where to change what

| To change | Look at |
|---|---|
| order of the ocean step | `src/step/mod_step_oce.F90` (AB2), `src/step/mod_step_oce_rk3.F90` (RK3) |
| coupled order (ice, fluxes, forcing) | the run loop of `src/drivers/fesom_lifecycle_native_mr.F90` (lines 1073-1217) |
| momentum terms | `oce_dyn_velrhs.F90`, `oce_dyn_vinv.F90`, `oce_dyn_visc.F90`, `oce_dyn_ivertvisc.F90` |
| free surface | `oce_ssh_rhs.F90`, `oce_ssh_solve.F90`, `oce_ssh_ic0.F90`, `oce_ssh_se.F90`, `oce_ale.F90` |
| tracer advection | `oce_adv_tra_driver.F90` (dispatch), `oce_adv_tra_hor.F90`, `oce_adv_tra_ver.F90`, `oce_adv_tra_fct.F90`, `oce_muscl_adv.F90` |
| tracer diffusion, surface fluxes | `oce_ale_tracer.F90` (`diff_tracers_ale`, `bc_surface`) |
| vertical mixing | `oce_ale_mixing_pp.F90`, `oce_mixing_kpp.F90`, `oce_mixing_tke.F90`, `oce_mo_conv.F90`, `oce_vert_spline.F90` |
| EOS, pressure, N², slopes | `oce_pressure_bv.F90`, `oce_pgf.F90` |
| GM / Redi | `oce_fer_gm.F90`, Redi terms in `oce_ale_tracer.F90` |
| w split | `oce_wsplit.F90`, `compute_Wvel_split` in `oce_ale.F90` |
| sea ice | `src/ice/` (`mod_ice_step.F90` is the ice step) |
| surface fluxes | `src/ice/mod_ice_oce_coupling.F90`, `src/forcing/` |

A new term usually needs: the kernel with an optional `partit` and `owned_bounds`
(`src/infra/mod_part_bounds.F90`), the exchange its consumer needs, a call in `step_oce` (and in
`step_oce_rk3` if it should work with RK3), work arrays allocated in **every** driver that runs the
step (drivers do not share an init helper; `fesom_conserve.F90` header), and a switch that leaves the
default path bitwise unchanged. See [testing.md](testing.md).
