program fesom_channel
    ! IDEALISED BAROCLINIC CHANNEL ("channel dwarf"): the Danilov and Wang (2015, Ocean Modelling
    ! 93, 75-83; DW15) zonally re-entrant channel, unforced and ice-free, on any periodic channel
    ! mesh (uniform reference meshes and meshom's transition meshes). Agent guide:
    ! docs/agents/channel.md. Base: fesom_conserve (MPI, zero fluxes, step_oce loop) plus the
    ! clock, flush-to-zero, field output and restart wiring of fesom_lifecycle_native_mr.
    !
    ! What the driver does, in order:
    !   1. FESOM3_CYCLIC_DEG must equal the cyclic_length of every <mesh>/ini_*/namelist.config (the
    !      partitions were made with it; at least one must exist). Mesh read WITHOUT rotation (Euler
    !      angles 0, force_rotation off) and with the cyclic length FESOM3_CYCLIC_DEG (default 40).
    !      Checks the mesh against the canonical walls
    !      (FESOM3_CHANNEL_LAT_S/_N): the median latitude of the wall-flagged nodes (nod2d.out
    !      flag 1) of each wall within 1e-6 deg of the parameter, every flagged node within 0.1 deg;
    !      boundary edges only between flagged nodes; node longitudes in [0, L); no element wider
    !      than L/4; seam elements no wider than 2x the widest non-seam element (a wrong L).
    !   2. Physics (linear EOS in T, PP, option-7 viscosity, quadratic drag),
    !      every knob an FESOM3_* variable (table below and in docs/agents/channel.md).
    !   3. Analytic initial state per node from geographic coordinates (all local nodes, so every
    !      partition gives the same field):
    !          T = T0 + T0y*y + T0z*z [+ ic_offset] + A*sin(2*pi*k*lon/L)*sin(pi*(lat-lat_s)/(lat_n-lat_s))
    !      y = r_earth*(lat - lat_mid) (lat_mid = (lat_s+lat_n)/2), z = Z_3d_n (< 0), S = S0.
    !   4. Wall relaxation of T to the initial T without perturbation and offset, all depths,
    !      operator-split AFTER each step_oce on ALL local nodes (owned + halo; T is exchanged at
    !      the end of the tracer solve, so the pointwise update keeps the halo equal to the owners):
    !          T = (T + dt*r*T_target)/(1 + dt*r),  r = min(1, max(0, 1 - d/relax_deg))/relax_time,
    !      d = latitude distance (deg) to the nearer canonical wall. valuesold is NOT touched: the
    !      next step's init_tracers_AB builds valuesAB from the relaxed values.
    !      The per-node coefficients and the update run in non-vectorised loops (!DIR$ NOVECTOR):
    !      the same node gets the same bits on every rank and at every local index (LESSONS L71B).
    !   5. Relative vorticity recomputed after step_oce for BOTH momentum forms (with form 1 the
    !      value inside the momentum advection is the start-of-step one).
    !   6. Field output in two objects and two directories: moments (default yearly means,
    !      precision 8) in <run>/out_means, snapshots (default every 5 days, precision 4) in
    !      <run>/out_snap. Squares and products are formed here every step. A resumed launch writes
    !      into new directories <dir>_r<YYYY>.<DDD>.<SSSSS> (field output keeps no restart state).
    !      So the means and the checkpoints must line up: every periodic checkpoint must end a period
    !      of every mean field and a resumed launch must start at one, else the run stops at setup
    !      (check_means_periods); an end-of-run checkpoint inside a period only warns. Means whose
    !      period counts from the launch start ('s', 'y' with freq > 1) cannot be resumed at all.
    !   7. Restart as the production driver (FESOM3_RESTART + FESOM3_RESTART_IN; the channel
    !      driver defaults FESOM3_RESTART_IN to FESOM3_RESTART and creates the directory): the
    !      full production store set (restart_register_state) with a zero sea-ice state; the
    !      checkpoint is written after the relaxation; a resumed launch keeps the loaded tracer
    !      histories and uses the production resumed-step guard (lfirst only on a cold start).
    !      A resume stops unless the .clock equals the selected checkpoint's own time stamp
    !      (check_clock_vs_checkpoint: the two files are written one after the other); the stop
    !      message gives the repair. FESOM3_STEP_PER_DAY must divide 86400 (whole-second steps).
    !   8. <run>/run_config.txt (key = value; a resumed launch writes run_config_r<tag>.txt): every
    !      effective value, mesh path, zbar, walls, dt, git commit (FESOM3_GIT), rank count, and the
    !      launch directory (run.cwd) against which its relative paths resolve.
    !      Key prefixes: run./out./mesh. may differ between the runs of a comparison; grid., time.,
    !      phys., eos., ic., relax., env. must not, except the knob a comparison varies.
    !   9. Every FESOM3_CHANNEL_DIAG_EVERY steps (default 1 day) a diagnostics line: max|uv|,
    !      max|eta|, max|w|, T range, max CFL_z, heat content, cumulative relaxation source and the
    !      residual heat change (linfs surface leak + roundoff), and (np > 1) the halo check
    !      max|T_halo - T_owner| after the relaxation. Stops on a non-finite value. The line ends
    !      with where the maxima of |u|,|v| (element), |eta|, |w| and CFL_z (node) sit: lon, lat,
    !      level index, nominal depth, global element/node id, rank (read-only), and with the largest
    !      element-to-element velocity jump |du| and the largest option-7 edge number
    !      D = max(gamma0, gamma1|du|, gamma2|du|^2)*dt/len over interior edges and levels, with where
    !      each sits (edge_jumps). The explicit gamma2 term overshoots once D passes about 1/64.
    !
    ! Environment (all optional unless marked):
    !   FESOM3_MESH_DIR           mesh folder (REQUIRED); dist_<NP>/ at NP > 1
    !   FESOM3_MOMADV_OPT         1 = vector invariant, 2 = flux form (REQUIRED: the comparison knob)
    !   FESOM3_RVO_UPWIND         face-vorticity upwind blend, [0,1]           default 1.0
    !   FESOM3_CHANNEL_RUN_DIR    run folder (run_config, mesh diag, outputs)  default .
    !   FESOM3_CYCLIC_DEG         cyclic length L [deg]                        default 40
    !   FESOM3_CHANNEL_LAT_S/_N   canonical wall latitudes [deg]               default 29.9151593474 / 44.9122610802
    !   FESOM3_STEP_PER_DAY       steps per day                                default 144 (600 s)
    !   FESOM3_START_CLOCK        cold-start clock "t d y"                     default "0 1 1"
    !   FESOM3_RUN_LENGTH/_UNIT   run length                                   default 5 y
    !   FESOM3_NSTEPS             step count override
    !   FESOM3_WHICH_ALE          linfs | zstar                                default linfs
    !   FESOM3_EOS                linear | jm                                  default linear
    !   FESOM3_EOS_ALPHA/_BETA    1/K, 1/psu                                   default 2.5e-4 / 0
    !   FESOM3_EOS_TREF/_SREF     C, psu                                       default T0 / S0
    !   FESOM3_CHANNEL_T0/_T0Y/_T0Z  initial T: C, K/m, K/m                     default 20 / -0.5e-5 / 8e-3
    !   FESOM3_CHANNEL_S0         uniform salinity                             default 35
    !   FESOM3_CHANNEL_IC_OFFSET  uniform T offset of the IC only (test knob)  default 0
    !   FESOM3_CHANNEL_PERT_AMP/_K   perturbation amplitude [K], waves per L   default 0.05 / 10
    !   FESOM3_CHANNEL_RELAX      1 = wall relaxation on, 0 = off              default 1
    !   FESOM3_CHANNEL_RELAX_DAYS relaxation time at the wall [days]           default 3
    !   FESOM3_CHANNEL_RELAX_DEG  buffer-zone width [deg]                      default 1.5
    !   FESOM3_CD                 quadratic bottom drag                        default 0.001
    !   FESOM3_VISC_GAMMA0/1/2    option-7 coefficients [m/s, -, s/m]          default 0.003 / 0.1 / 0.285
    !   FESOM3_VISC_GAMMA0_H/1_H  harmonic part                                default 0 / 0
    !   FESOM3_VISC_CAP           cap c of the option-7 coefficient at c*len/dt (stability test,
    !                             a stability limit; 0 <= c < 1)               default 0 = off
    !   FESOM3_MIX_PP             PP coefficient                               default 0.01
    !   FESOM3_A_VER / _K_VER     background viscosity / diffusivity [m2/s]    default 1e-4 / 1e-5
    !   FESOM3_INSTABMIX_KV       convective mixing coefficient [m2/s]         default 0.1
    !   FESOM3_CHANNEL_OUT_MEANS  moments folder, or 'off'                     default <run>/out_means
    !   FESOM3_CHANNEL_OUT_SNAP   snapshot folder, or 'off'                    default <run>/out_snap
    !   FESOM3_NAMELIST_IO_MEANS  namelist.io for the moments (else the built-in list)
    !   FESOM3_NAMELIST_IO_SNAP   namelist.io for the snapshots (else the built-in list)
    !   FESOM3_CHANNEL_MESHDIAG   1 = write <run>/fesom.mesh.diag.zarr on a cold start, 0 = no   default 1
    !   FESOM3_CHANNEL_DIAG_EVERY diagnostics cadence [steps]                  default steps per day
    !   FESOM3_CHANNEL_DUMP_FROM  "<year> <day>": from that model day on, every diagnostics call
    !                             also writes the columns at the max|uv|, max|w| and max cflz
    !                             points to <run>/dump_columns_r<rank>.txt (debugging) default off
    !   FESOM3_CHANNEL_DUMP_GID   "<node gid> <element gid>" (0 = none): the dump writes these fixed
    !                             points instead (node column; element and its edge neighbours,
    !                             top 8 levels, with |du| and D per edge)             default off
    !   FESOM3_RESTART            checkpoint folder (turns restarts on)
    !   FESOM3_RESTART_IN         where a launch looks for a checkpoint        default FESOM3_RESTART
    !   FESOM3_RESTART_LENGTH/_UNIT  checkpoint cadence                        default 1 y
    !   FESOM3_GIT                code commit recorded in run_config and checkpoints
    ! Module-read knobs act as in every driver (FESOM3_SSH_PRECOND/_SOLTOL/_MAXITER, FESOM3_SSH_SE,
    ! FESOM3_RK3, FESOM3_LINFS_CONSERVE, FESOM3_SHARED_SYNC, FESOM3_CHUNK_*, FESOM3_N_WRITERS,
    ! FESOM3_COMPRESSOR, FESOM3_RESTART_KEEP, FESOM3_TIMING); their raw values go to run_config.
    !
    ! Output ids (namelist.io rows '<id>', freq, 'unit', precision, 'mean|snap'):
    !   node 2-D      ssh, ssh2
    !   node layers   temp, temp2, salt, wmid (= (w_k + w_k+1)/2), twmid (= temp*wmid), zeta, zeta2
    !   node levels   w, w2
    !   element       u, v, u2, v2, uv (layers; plain scalars: the mesh is not rotated)
    !   check fields  chk_c, chk_c2 (constant c = T0 and c^2), chk_a, chk_a2 (a = c + 1e-3*sin(2*pi*t/day)
    !                 and a^2): the moment-path check (mean c, variance 5e-7 over whole days)
    use mpi
    use mod_timer
    use, intrinsic :: ieee_arithmetic
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use mod_precision,      only: WP, MP, MPI_WP, WP_full, MPI_WP_FULL
    use mod_constants,      only: density_0, pi, rad, r_earth
    use mod_param_phys,     only: N2smth_h, alpha, theta, shear_splines, N2_splines, rvo_upwind, &
                                  mix_coeff_PP, A_ver, K_ver, Kv0_const, mix_scheme_nmb, &
                                  use_instabmix, instabmix_kv, use_momix, use_windmix, C_d, &
                                  Fer_GM, Redi, state_equation
    use mod_param_phys,     only: eos_linear, eos_alpha, eos_beta, eos_tref, eos_sref
    use mod_config,         only: use_sw_pene, which_ALE, cfg_dt => dt, step_per_day, run_length, &
                                  run_length_unit, runid, RestartInPath, RestartOutPath, include_fleapyear
    use mod_clock,          only: clock, clock_init, clock_nsteps, clock_finish, r_restart, &
                                  yearnew, yearold, daynew, timenew, month, &
                                  yearstart, ndpyr, day_in_month, fleapyear, num_day_in_month
    use mod_mesh,           only: t_mesh
    use mod_partit,         only: t_partit
    use mod_partitioning,   only: par_init, par_ex, set_partition
    use mod_part_bounds,    only: local_dims
    use mod_mesh_read,      only: read_mesh
    use mod_mesh_areas,     only: compute_geometry
    use mod_mesh_rotate,    only: trim_cyclic
    use mod_dyn,            only: t_dyn
    use mod_tracer,         only: t_tracer
    use mod_ice,            only: t_ice
    use oce_muscl_adv,      only: muscl_adv_init
    use oce_ssh_rhs,        only: init_stiff_mat_ale, stiff_full_seed
    use oce_ale_tracer,     only: tracer_carry_alloc
    use oce_ssh_solve,      only: ssh_solve_preconditioner
    use mod_step_oce,       only: step_oce
    use oce_ssh_se,         only: se_init, se_cold_resume
    use oce_rk3,            only: rk3_init, rk3_cold_ab_start
    use oce_dyn_vinv,       only: relative_vorticity
    use oce_ale,            only: update_thickness_ale
    use mod_halo,           only: exchange_nod
    use oce_dyn_visc,       only: visc_cap_c
    use mod_io_zarr,        only: zarr_mkdir
    use mod_io_meshdiag,    only: meshdiag_write
    use mod_io_means,       only: t_io_means, t_io_config, t_io_entry, t_means_clock, MEANS_MAXF, &
                                  means_init, means_read_namelist, means_define_node2d, &
                                  means_define_node3d, means_define_elem3d, means_accumulate, &
                                  means_has, means_output, means_finalize
    use mod_io_restart,     only: t_restart, restart_init, restart_register_state, restart_write, &
                                  restart_read, restart_finalize, restart_resolve_latest, restart_time_scheme, &
                                  read_checkpoint_json
    use mod_io_posix,       only: posix_listdir
    implicit none

    character(len=*), parameter :: ME = 'fesom_channel'
    real(kind=WP),    parameter :: CHK_AMP = 1.0e-3_WP     ! amplitude of the chk_a check field [K]

    ! ---- model objects (target: the restart registry keeps live pointers into them) ----
    type(t_partit)          :: partit
    type(t_mesh),    target :: mesh
    type(t_dyn),     target :: dyn
    type(t_tracer),  target :: tracers
    type(t_ice),     target :: ice          ! zero sea-ice state: only for restart_register_state

    integer :: n, nz, nl, nzmin, nzmax, e, tr_num, nsteps, ios, nsw, ierr
    integer :: nNodO, nNodL, nEdgeO, nEdgeL, nElemO, nElemL, nElemF
    real(kind=MP) :: zbar_srf, zbar_bot
    real(kind=WP), allocatable :: Ki(:,:), heat_flux(:), water_flux(:), virtual_salt(:)
    real(kind=WP), allocatable :: relax_salt(:), real_salt_flux(:), stress_surf(:,:)
    real(kind=WP) :: is_nonlinfs
    logical       :: ftz_supported

    ! ---- run configuration (env) ----
    character(len=4096) :: mesh_dir, run_dir, out_means_base, out_snap_base, out_means_dir, out_snap_dir
    character(len=4096) :: nml_means, nml_snap, restart_dir, restart_in, cfg_path, git_rev
    character(len=512)  :: start_clock
    character(len=16)   :: eos_mode, ale_mode
    integer       :: spd, momadv_env, pert_k, diag_every, clk_d0, clk_y0, clk_unit
    character(len=64) :: dump_from = ''                ! FESOM3_CHANNEL_DUMP_FROM ("<year> <day>")
    integer       :: dump_y = -1, dump_d = -1, dump_unit = 0
    logical       :: dump_open = .false.               ! newunit= gives NEGATIVE unit numbers: keep a flag
    character(len=64) :: dump_gid = ''                 ! FESOM3_CHANNEL_DUMP_GID ("<node gid> <element gid>")
    integer       :: dump_gnode = 0, dump_gelem = 0
    real(kind=WP) :: visc_cap = 0.0_WP                 ! FESOM3_VISC_CAP (0 = off)
    real(kind=WP) :: dt, clk_t0
    real(kind=WP) :: cyclic_deg, lat_s, lat_n, lat_mid
    real(kind=WP) :: visc_g0, visc_g1, visc_g2, visc_g0h, visc_g1h
    real(kind=WP) :: eos_alpha_v, eos_beta_v, eos_tref_v, eos_sref_v
    real(kind=WP) :: ic_t0, ic_t0y, ic_t0z, ic_s0, ic_offset, pert_amp
    real(kind=WP) :: relax_days, relax_deg
    logical       :: relax_on, do_meshdiag

    ! ---- measured mesh facts ----
    real(kind=WP) :: wall_med(2), wall_dev(2), depth_minmax(2)
    character(len=1024) :: cyc_source = ''              ! the ini_*/namelist.config files that agreed
    integer       :: n_wall(2)

    ! ---- analytic fields ----
    real(kind=WP), allocatable :: t_target(:,:), relax_r(:), relax_c1(:), relax_c2(:)
    integer,       allocatable :: relax_nodes(:)
    integer :: n_relax

    ! ---- restart ----
    type(t_restart)     :: rst
    logical             :: do_restart, restart_mode, rl_ok, wrote_final
    logical             :: cold_ab = .false., se_cold = .false.
    character(len=:), allocatable :: rl_folder
    integer             :: restart_length, cp_year, cp_day
    character(len=8)    :: restart_length_unit, ckpt_scheme
    real(kind=real64)   :: cp_tsec

    ! ---- output ----
    type(t_io_means)    :: oio_m, oio_s
    type(t_means_clock) :: oclk
    logical             :: do_means, do_snap, need_zeta
    type(t_io_config)   :: cfg_m, cfg_s                    ! the two output lists (namelist or built-in)
    type(t_io_entry)    :: list_m(MEANS_MAXF), list_s(MEANS_MAXF)
    integer             :: nlist_m = 0, nlist_s = 0
    character(len=32)   :: seg_tag
    real(kind=WP), allocatable :: wk_n2(:), wk_n3(:,:), wk_l3(:,:), wk_e3(:,:)

    ! ---- diagnostics / budget ----
    real(kind=WP_full) :: heat0, src_loc       ! launch-start heat content; owned relaxation source summed
    real(kind=WP), allocatable :: halo_tmp(:,:)

    !===========================================================================
    ! 0. MPI + flush-to-zero (as the production driver: denormals -> 0, re-asserted every step)
    call par_init(partit)
    ftz_supported = ieee_support_underflow_control(1.0_WP)
    if (ftz_supported) call ieee_set_underflow_mode(gradual=.false.)

    !===========================================================================
    ! 1. environment
    call read_environment()
    call check_cyclic_namelists()

    !===========================================================================
    ! 2. mesh: no rotation, cyclic length L, geometry, the channel checks
    call set_partition(partit, trim(mesh_dir))
    call read_mesh(mesh, partit, trim(mesh_dir), 0.0_WP, 0.0_WP, 0.0_WP, cyclic_deg, &
                   force_rotation=.false., n_cw_swaps=nsw)
    call compute_geometry(mesh, partit, cartesian=.false.)
    nl = mesh%nl
    call local_dims(mesh, partit, nNodO, nNodL, nEdgeO, nEdgeL, nElemO, nElemL, nElemF)
    if (partit%mype == 0) write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') ME//': nod2D=', mesh%nod2D, &
        ' elem2D=', mesh%elem2D, ' edge2D=', mesh%edge2D, ' nl=', nl, ' CW swaps=', nsw, ' npes=', partit%npes
    call check_channel_mesh()

    !===========================================================================
    ! 3. ALE thickness state (full cells; as fesom_conserve / the production driver)
    allocate(mesh%hnode(nl-1, nNodL)); mesh%hnode = 0.0_MP
    do n = 1, nNodL
        if (mesh%nlevels_nod2D(n) <= 0) cycle
        do nz = mesh%ulevels_nod2D(n), mesh%nlevels_nod2D(n)-1
            mesh%hnode(nz, n) = mesh%zbar(nz) - mesh%zbar(nz+1)
        end do
    end do
    allocate(mesh%helem(nl-1, nElemF)); mesh%helem = 0.0_MP
    allocate(mesh%zbar_e_bot(nElemF)); mesh%zbar_e_bot = 0.0_MP
    do e = 1, nElemF
        if (mesh%nlevels(e) <= 0) cycle
        do nz = mesh%ulevels(e), mesh%nlevels(e)-1
            mesh%helem(nz, e) = mesh%zbar(nz) - mesh%zbar(nz+1)
        end do
        mesh%zbar_e_bot(e) = mesh%zbar(mesh%nlevels(e))
    end do
    allocate(mesh%zbar_3d_n(nl, nNodL), mesh%Z_3d_n(nl-1, nNodL))
    mesh%zbar_3d_n = 0.0_MP; mesh%Z_3d_n = 0.0_MP
    do n = 1, nNodL
        if (mesh%nlevels_nod2D(n) <= 0) cycle
        nzmin = mesh%ulevels_nod2D(n); nzmax = mesh%nlevels_nod2D(n)
        zbar_srf = mesh%zbar(nzmin); zbar_bot = mesh%zbar(nzmax)
        mesh%zbar_3d_n(1:nzmin-1, n)       = mesh%zbar(1:nzmin-1)
        mesh%zbar_3d_n(nzmin, n)           = zbar_srf
        mesh%zbar_3d_n(nzmin+1:nzmax-1, n) = mesh%zbar(nzmin+1:nzmax-1)
        mesh%zbar_3d_n(nzmax, n)           = zbar_bot
        mesh%Z_3d_n(1:nzmin-1, n)          = mesh%Z(1:nzmin-1)
        mesh%Z_3d_n(nzmin, n)              = mesh%zbar_3d_n(nzmin,n)   + (mesh%zbar_3d_n(nzmin+1,n)-zbar_srf)/2
        mesh%Z_3d_n(nzmin+1:nzmax-2, n)    = mesh%Z(nzmin+1:nzmax-2)
        mesh%Z_3d_n(nzmax-1, n)            = mesh%zbar_3d_n(nzmax-1,n) + (zbar_bot-mesh%zbar_3d_n(nzmax-1,n))/2
    end do
    allocate(mesh%hbar(nNodL), mesh%hbar_old(nNodL), mesh%dhe(nElemF))
    allocate(mesh%hnode_new(nl-1, nNodL))
    mesh%hbar = 0.0_MP; mesh%hbar_old = 0.0_MP; mesh%dhe = 0.0_MP
    mesh%hnode_new = mesh%hnode

    !===========================================================================
    ! 4. dynamics state, cold start (vorticity allocated unconditionally: recomputed for output)
    allocate(dyn%uv(2, nl-1, nElemF), dyn%uv_rhs(2, nl-1, nElemF))
    allocate(dyn%uv_rhsAB(1, 2, nl-1, nElemF))
    allocate(dyn%uvnode(2, nl-1, nNodL))
    allocate(dyn%eta_n(nNodL), dyn%d_eta(nNodL))
    allocate(dyn%ssh_rhs(nNodL), dyn%ssh_rhs_old(nNodL))
    allocate(dyn%w(nl, nNodL), dyn%w_e(nl, nNodL), dyn%w_i(nl, nNodL))
    allocate(dyn%cfl_z(nl, nNodL))
    allocate(dyn%work%density_ref(nl-1, nNodL), dyn%work%density_m_rho0(nl-1, nNodL))
    allocate(dyn%work%hpressure(nl, nNodL), dyn%work%bvfreq(nl, nNodL), dyn%work%bvfreq_raw(nl, nNodL))
    allocate(dyn%work%shear2(nl, nNodL))
    allocate(dyn%work%pgf_x(nl-1, nElemF), dyn%work%pgf_y(nl-1, nElemF))
    allocate(dyn%work%u_c(nl-1, nElemF), dyn%work%v_c(nl-1, nElemF))
    allocate(dyn%work%uvnode_rhs(2, nl-1, nNodL))
    allocate(dyn%work%vorticity(nl-1, nNodL))
    allocate(dyn%work%Kv(nl, nNodL), dyn%work%Av(nl, nElemF))
    dyn%uv = 0.0_WP; dyn%uv_rhs = 0.0_WP; dyn%uv_rhsAB = 0.0_WP; dyn%uvnode = 0.0_WP
    dyn%eta_n = 0.0_WP; dyn%d_eta = 0.0_WP; dyn%ssh_rhs = 0.0_WP; dyn%ssh_rhs_old = 0.0_WP
    dyn%w = 0.0_WP; dyn%w_e = 0.0_WP; dyn%w_i = 0.0_WP; dyn%cfl_z = 0.0_WP
    dyn%work%density_m_rho0 = 0.0_WP; dyn%work%hpressure = 0.0_WP; dyn%work%bvfreq = 0.0_WP
    dyn%work%bvfreq_raw = 0.0_WP; dyn%work%shear2 = 0.0_WP
    dyn%work%pgf_x = 0.0_WP; dyn%work%pgf_y = 0.0_WP
    dyn%work%u_c = 0.0_WP; dyn%work%v_c = 0.0_WP; dyn%work%uvnode_rhs = 0.0_WP
    dyn%work%vorticity = 0.0_WP
    dyn%work%Kv = 0.0_WP; dyn%work%Av = 0.0_WP
    dyn%work%density_ref = density_0              ! use_density_ref=.false. (as fesom_conserve)
    dyn%AB_order      = 2
    dyn%momadv_opt    = momadv_env
    dyn%opt_visc      = 7
    dyn%visc_gamma0   = visc_g0
    dyn%visc_gamma1   = visc_g1
    dyn%visc_gamma2   = visc_g2
    dyn%visc_gamma0_h = visc_g0h
    dyn%visc_gamma1_h = visc_g1h
    visc_cap_c        = visc_cap                       ! 0 = off: visc_filt_bidiff unchanged
    dyn%use_wsplit    = .false.

    !===========================================================================
    ! 5. tracers (T = 1, S = 2), analytic initial state, advection machinery
    tracers%num_tracers = 2
    allocate(tracers%data(2))
    allocate(tracers%data(1)%values(nl-1, nNodL), tracers%data(2)%values(nl-1, nNodL))
    tracers%data(1)%values = 0.0_WP;  tracers%data(1)%ID = 1
    tracers%data(2)%values = 0.0_WP;  tracers%data(2)%ID = 2
    call set_analytic_fields()
    do tr_num = 1, 2
        allocate(tracers%data(tr_num)%valuesAB(nl-1, nNodL))
        allocate(tracers%data(tr_num)%valuesold(2, nl-1, nNodL))
        tracers%data(tr_num)%AB_order    = 2
        tracers%data(tr_num)%tra_adv_hor = 'MUSCL'
        tracers%data(tr_num)%tra_adv_ver = 'QR4C'
        tracers%data(tr_num)%tra_adv_lim = 'FCT'
        tracers%data(tr_num)%tra_adv_ph  = 0.0_WP
        tracers%data(tr_num)%tra_adv_pv  = 1.0_WP
        tracers%data(tr_num)%i_vert_diff = .true.
        tracers%data(tr_num)%valuesAB        = 0.0_WP
        tracers%data(tr_num)%valuesold(1,:,:) = tracers%data(tr_num)%values   ! cold start
        tracers%data(tr_num)%valuesold(2,:,:) = tracers%data(tr_num)%values
    end do
    allocate(tracers%work%fct_LO          (nl-1, nNodL))
    allocate(tracers%work%adv_flux_hor    (nl-1, nEdgeO))
    allocate(tracers%work%adv_flux_ver    (nl,   nNodL))
    allocate(tracers%work%fct_ttf_max     (nl-1, nNodL))
    allocate(tracers%work%fct_ttf_min     (nl-1, nNodL))
    allocate(tracers%work%fct_plus        (nl-1, nNodL))
    allocate(tracers%work%fct_minus       (nl-1, nNodL))
    allocate(tracers%work%del_ttf         (nl-1, nNodL))
    allocate(tracers%work%del_ttf_advhoriz(nl-1, nNodL))
    allocate(tracers%work%del_ttf_advvert (nl-1, nNodL))
    call muscl_adv_init(tracers%work, mesh, partit)

    !===========================================================================
    ! 6. physics configuration
    alpha = 1.0_WP; theta = 1.0_WP
    N2smth_h       = .true.
    shear_splines  = .false.; N2_splines = .false.
    mix_scheme_nmb = 2                  ! PP
    Kv0_const      = .true.
    use_instabmix  = .true.
    use_momix      = .false.
    use_windmix    = .false.
    Fer_GM         = .false.; Redi = .false.
    use_sw_pene    = .false.
    ! mix_coeff_PP, A_ver, K_ver, instabmix_kv, C_d, rvo_upwind: set in read_environment
    eos_linear = (trim(eos_mode) == 'linear')
    eos_alpha  = eos_alpha_v
    eos_beta   = eos_beta_v
    eos_tref   = eos_tref_v
    eos_sref   = eos_sref_v

    !===========================================================================
    ! 7. surface forcing: none (all zero)
    is_nonlinfs = merge(1.0_WP, 0.0_WP, trim(which_ALE) /= 'linfs')
    allocate(Ki(nl-1, nNodL), heat_flux(nNodL), water_flux(nNodL))
    allocate(virtual_salt(nNodL), relax_salt(nNodL), real_salt_flux(nNodL))
    allocate(stress_surf(2, nElemF))
    Ki = 0.0_WP; heat_flux = 0.0_WP; water_flux = 0.0_WP; virtual_salt = 0.0_WP
    relax_salt = 0.0_WP; real_salt_flux = 0.0_WP; stress_surf = 0.0_WP

    !===========================================================================
    ! 8. SSH stiffness (dt fixed here)
    call init_stiff_mat_ale(mesh, dt, partit)

    !===========================================================================
    ! 9. clock and restart mode (production logic; noleap calendar)
    call setup_clock()

    !===========================================================================
    ! 10. RK3 / split-explicit (silent no-ops unless FESOM3_RK3 / FESOM3_SSH_SE)
    call rk3_init(dyn, mesh, partit)
    call se_init(dyn, mesh, partit, dt)

    !===========================================================================
    ! 11. restart: register the production store set (zero ice state), read on a resume
    if (do_restart) call setup_restart()

    !===========================================================================
    ! 12. run_config, mesh diagnostics, output objects
    call setup_outputs()

    !===========================================================================
    ! 13. time loop
    allocate(halo_tmp(nl-1, nNodL))
    heat0   = heat_content()
    src_loc = 0.0_WP_full
    call timer_init()
    wrote_final = .false.
    if (partit%mype == 0) write(*,'(a,i0,a,l1,a,es24.16)') ME//': starting ', nsteps, &
        ' steps; resumed=', r_restart, '; heat content=', heat0
    call diagnostics(0)
    do n = 1, nsteps
        call clock
        if (ftz_supported) call ieee_set_underflow_mode(gradual=.false.)
        ! production resumed-step guard: Euler first step only on a cold start (or a cold AB start)
        call timer_start(TMR_STEP_OCE)
        call step_oce(n, dt, (n == 1) .and. (cold_ab .or. .not. r_restart), dyn, tracers, mesh, Ki, &
                      heat_flux, water_flux, virtual_salt, relax_salt, &
                      real_salt_flux, is_nonlinfs, stress_surf, partit)
        call timer_stop(TMR_STEP_OCE)
        if (relax_on) call apply_relaxation()
        if (need_zeta) call relative_vorticity(dyn, mesh, partit)
        if (do_means .or. do_snap) then
            oclk%year = yearnew; oclk%yearstart = yearstart; oclk%daynew = daynew; oclk%ndpyr = ndpyr
            oclk%month = month;  oclk%day_in_month = day_in_month
            oclk%ndim_month = num_day_in_month(fleapyear, month); oclk%timenew = real(timenew, real64)
            if (do_means) then
                call accumulate_object(oio_m)
                call means_output(oio_m, n, oclk)
            end if
            if (do_snap) then
                call accumulate_object(oio_s)
                call means_output(oio_s, n, oclk)
            end if
        end if
        ! checkpoint of the end-of-step state, AFTER the relaxation (production cadence + naming)
        if (do_restart) then
            if (restart_due(n)) then
                cp_year = yearnew; cp_day = daynew; cp_tsec = real(timenew, real64)
                if (daynew == ndpyr .and. timenew == 86400._WP) then
                    cp_tsec = 0.0_real64; cp_day = 1; cp_year = yearold + 1
                end if
                call restart_write(rst, trim(restart_dir), cp_year, cp_day, cp_tsec, globalstep=n)
                if (partit%mype == 0) call clock_finish()
                if (n == nsteps) wrote_final = .true.
                if (partit%mype == 0) write(*,'(a,i0,a,i4.4,a,i3.3,a,i5.5)') &
                    'restart: checkpoint written at step ', n, ' -> fesom.', cp_year, '.', cp_day, &
                    '.', int(cp_tsec)
            end if
        end if
        if (mod(n, diag_every) == 0 .or. n == nsteps) call diagnostics(n)
    end do
    if (do_restart .and. .not. wrote_final) then
        cp_year = yearnew; cp_day = daynew; cp_tsec = real(timenew, real64)
        if (daynew == ndpyr .and. timenew == 86400._WP) then
            cp_tsec = 0.0_real64; cp_day = 1; cp_year = yearold + 1
        end if
        call restart_write(rst, trim(restart_dir), cp_year, cp_day, cp_tsec, globalstep=nsteps)
        if (partit%mype == 0) call clock_finish()
        if (partit%mype == 0) write(*,'(a)') 'restart: end-of-run final checkpoint written'
    end if
    if (do_restart) call restart_finalize(rst)
    if (do_means) call means_finalize(oio_m)
    if (do_snap)  call means_finalize(oio_s)
    call timer_report(partit%MPI_COMM_FESOM, partit%mype, partit%npes, nsteps, 'FINAL')
    if (partit%mype == 0) write(*,'(a,i0,a)') ME//': done (', nsteps, ' steps).'
    call par_ex(partit%MPI_COMM_FESOM, partit%mype)

contains

    !===========================================================================
    ! errors and environment helpers
    !===========================================================================
    subroutine die(msg)
        ! Stop the whole run. Called with the same decision on every rank (environment errors,
        ! globally reduced checks), so rank 0 prints the reason.
        character(len=*), intent(in) :: msg
        integer :: ierr2
        if (partit%mype == 0) then
            write(*,'(a)') ME//': ERROR: '//trim(msg)
            flush(output_unit)
        end if
        call MPI_Barrier(partit%MPI_COMM_FESOM, ierr2)
        call MPI_Abort(MPI_COMM_WORLD, 1, ierr2)
        error stop 1
    end subroutine die

    logical function env_set(name, val)
        character(len=*), intent(in)  :: name
        character(len=*), intent(out) :: val
        integer :: l, st
        val = ''
        call get_environment_variable(name, val, length=l, status=st)
        env_set = (st == 0 .and. l > 0)
        if (st > 0 .and. l > 0) call die(name//': value too long or unreadable')
    end function env_set

    subroutine env_real(name, val)
        ! val holds the default; an unparsable value stops the run
        character(len=*), intent(in)    :: name
        real(kind=WP),    intent(inout) :: val
        character(len=256) :: buf
        integer :: io
        if (env_set(name, buf)) then
            read(buf, *, iostat=io) val
            if (io /= 0) call die(name//': not a number: "'//trim(buf)//'"')
        end if
    end subroutine env_real

    subroutine env_int(name, val)
        character(len=*), intent(in)    :: name
        integer,          intent(inout) :: val
        character(len=256) :: buf
        integer :: io
        if (env_set(name, buf)) then
            read(buf, *, iostat=io) val
            if (io /= 0) call die(name//': not an integer: "'//trim(buf)//'"')
        end if
    end subroutine env_int

    subroutine env_str(name, val)
        character(len=*), intent(in)    :: name
        character(len=*), intent(inout) :: val
        character(len=4096) :: buf
        if (env_set(name, buf)) val = trim(buf)
    end subroutine env_str

    subroutine env_01(name, val)
        ! a 0/1 switch: '1' on, '0' off, anything else stops
        character(len=*), intent(in)    :: name
        logical,          intent(inout) :: val
        character(len=64) :: buf
        if (env_set(name, buf)) then
            select case (trim(buf))
            case ('1'); val = .true.
            case ('0'); val = .false.
            case default
                call die(name//' must be 0 or 1, not "'//trim(buf)//'"')
            end select
        end if
    end subroutine env_01

    function rstr(x) result(s)
        real(kind=WP), intent(in) :: x
        character(len=:), allocatable :: s
        character(len=40) :: b
        write(b, '(es24.16)') x
        s = trim(adjustl(b))
    end function rstr

    function istr(i) result(s)
        integer, intent(in) :: i
        character(len=:), allocatable :: s
        character(len=24) :: b
        write(b, '(i0)') i
        s = trim(b)
    end function istr

    function lstr(l) result(s)
        logical, intent(in) :: l
        character(len=:), allocatable :: s
        if (l) then; s = 'true'; else; s = 'false'; end if
    end function lstr

    function envraw(name) result(s)
        ! raw value of a module-read knob for run_config ('unset' when not set)
        character(len=*), intent(in) :: name
        character(len=:), allocatable :: s
        character(len=4096) :: buf
        if (env_set(name, buf)) then; s = trim(buf); else; s = 'unset'; end if
    end function envraw

    function pick(cond, a, b) result(s)
        ! trim(a) if cond else trim(b) (merge() needs equal lengths)
        logical,          intent(in) :: cond
        character(len=*), intent(in) :: a, b
        character(len=:), allocatable :: s
        if (cond) then; s = trim(a); else; s = trim(b); end if
    end function pick

    function list_str(list, nlist) result(s)
        ! an output list as "id freq unit op precision" entries separated by "; " (run_config; the
        ! verification scripts read it)
        type(t_io_entry), intent(in) :: list(:)
        integer,          intent(in) :: nlist
        character(len=:), allocatable :: s
        integer :: i
        s = ''
        do i = 1, nlist
            if (i > 1) s = s//'; '
            s = s//trim(list(i)%id)//' '//istr(list(i)%freq)//' '//list(i)%unit//' '//trim(list(i)%op)// &
                ' '//istr(list(i)%precision)
        end do
    end function list_str

    function strip_slash(p) result(s)
        character(len=*), intent(in) :: p
        character(len=:), allocatable :: s
        s = trim(p)
        do while (len(s) > 1)
            if (s(len(s):len(s)) /= '/') exit
            s = s(1:len(s)-1)
        end do
    end function strip_slash

    !===========================================================================
    ! 1. environment
    !===========================================================================
    subroutine read_environment()
        character(len=4096) :: buf
        character(len=32), parameter :: ignored(10) = [character(len=32) :: &
            'FESOM3_FER_GM', 'FESOM3_REDI', 'FESOM3_MIX_KPP', 'FESOM3_MIX_TKE', 'FESOM3_SW_PENE', &
            'FESOM3_WSPLIT', 'FESOM3_OUTPUT', 'FESOM3_IC_FILE', 'FESOM3_FORCING_DIR', 'FESOM3_N2_SPLINES']
        integer :: i, ios

        if (.not. env_set('FESOM3_MESH_DIR', mesh_dir)) call die('FESOM3_MESH_DIR is required')
        mesh_dir = strip_slash(mesh_dir)
        run_dir = '.'
        call env_str('FESOM3_CHANNEL_RUN_DIR', run_dir)
        run_dir = strip_slash(run_dir)

        ! momentum advection: required (the knob comparisons vary), then the vinv blend
        if (.not. env_set('FESOM3_MOMADV_OPT', buf)) &
            call die('FESOM3_MOMADV_OPT is required (1 = vector invariant, 2 = flux form)')
        momadv_env = 0
        call env_int('FESOM3_MOMADV_OPT', momadv_env)
        if (momadv_env /= 1 .and. momadv_env /= 2) call die('FESOM3_MOMADV_OPT must be 1 or 2')
        rvo_upwind = 1.0_WP                      ! production value (tools/prod_env.sh)
        call env_real('FESOM3_RVO_UPWIND', rvo_upwind)
        if (rvo_upwind < 0.0_WP .or. rvo_upwind > 1.0_WP) call die('FESOM3_RVO_UPWIND must be in [0,1]')

        ! geometry
        cyclic_deg = 40.0_WP
        call env_real('FESOM3_CYCLIC_DEG', cyclic_deg)
        if (cyclic_deg <= 0.0_WP .or. cyclic_deg > 360.0_WP) call die('FESOM3_CYCLIC_DEG must be in (0, 360]')
        lat_s = 29.9151593474_WP
        lat_n = 44.9122610802_WP
        call env_real('FESOM3_CHANNEL_LAT_S', lat_s)
        call env_real('FESOM3_CHANNEL_LAT_N', lat_n)
        if (.not. (lat_n > lat_s)) call die('FESOM3_CHANNEL_LAT_N must exceed FESOM3_CHANNEL_LAT_S')
        lat_mid = 0.5_WP*(lat_s + lat_n)

        ! time step, ALE
        spd = 144
        call env_int('FESOM3_STEP_PER_DAY', spd)
        if (spd <= 0) call die('FESOM3_STEP_PER_DAY must be positive')
        ! a whole number of seconds per step: the clock, the output and checkpoint events (t == 86400,
        ! mod(t, 3600 f)) and the checkpoint names fesom.YYYY.DDD.SSSSS all count whole seconds
        if (mod(86400, spd) /= 0) call die('FESOM3_STEP_PER_DAY = '//istr(spd)//' does not divide 86400: '// &
            'the time step must be a whole number of seconds (clock events and checkpoint names count whole '// &
            'seconds)')
        dt = 86400.0_WP / real(spd, WP)
        ale_mode = 'linfs'
        call env_str('FESOM3_WHICH_ALE', ale_mode)
        if (trim(ale_mode) /= 'linfs' .and. trim(ale_mode) /= 'zstar') &
            call die('FESOM3_WHICH_ALE must be linfs or zstar')
        which_ALE = trim(ale_mode)

        ! EOS
        eos_mode = 'linear'
        call env_str('FESOM3_EOS', eos_mode)
        if (trim(eos_mode) /= 'linear' .and. trim(eos_mode) /= 'jm') call die('FESOM3_EOS must be linear or jm')

        ! initial state, perturbation, relaxation
        ic_t0  = 20.0_WP;  ic_t0y = -0.5e-5_WP;  ic_t0z = 8.0e-3_WP;  ic_s0 = 35.0_WP
        ic_offset = 0.0_WP
        call env_real('FESOM3_CHANNEL_T0',  ic_t0)
        call env_real('FESOM3_CHANNEL_T0Y', ic_t0y)
        call env_real('FESOM3_CHANNEL_T0Z', ic_t0z)
        call env_real('FESOM3_CHANNEL_S0',  ic_s0)
        call env_real('FESOM3_CHANNEL_IC_OFFSET', ic_offset)
        pert_amp = 0.05_WP; pert_k = 10
        call env_real('FESOM3_CHANNEL_PERT_AMP', pert_amp)
        call env_int('FESOM3_CHANNEL_PERT_K', pert_k)
        relax_on = .true.; relax_days = 3.0_WP; relax_deg = 1.5_WP
        call env_01('FESOM3_CHANNEL_RELAX', relax_on)
        call env_real('FESOM3_CHANNEL_RELAX_DAYS', relax_days)
        call env_real('FESOM3_CHANNEL_RELAX_DEG', relax_deg)
        if (relax_on .and. (relax_days <= 0.0_WP .or. relax_deg <= 0.0_WP)) &
            call die('FESOM3_CHANNEL_RELAX_DAYS and _DEG must be positive')

        eos_alpha_v = 2.5e-4_WP; eos_beta_v = 0.0_WP; eos_tref_v = ic_t0; eos_sref_v = ic_s0
        call env_real('FESOM3_EOS_ALPHA', eos_alpha_v)
        call env_real('FESOM3_EOS_BETA',  eos_beta_v)
        call env_real('FESOM3_EOS_TREF',  eos_tref_v)
        call env_real('FESOM3_EOS_SREF',  eos_sref_v)

        ! dissipation, drag, vertical mixing
        visc_g0 = 0.003_WP; visc_g1 = 0.1_WP; visc_g2 = 0.285_WP; visc_g0h = 0.0_WP; visc_g1h = 0.0_WP
        call env_real('FESOM3_VISC_GAMMA0', visc_g0)
        call env_real('FESOM3_VISC_GAMMA1', visc_g1)
        call env_real('FESOM3_VISC_GAMMA2', visc_g2)
        call env_real('FESOM3_VISC_GAMMA0_H', visc_g0h)
        call env_real('FESOM3_VISC_GAMMA1_H', visc_g1h)
        visc_cap = 0.0_WP
        call env_real('FESOM3_VISC_CAP', visc_cap)
        if (visc_cap < 0.0_WP .or. visc_cap >= 1.0_WP) call die('FESOM3_VISC_CAP must be in [0, 1)')
        C_d = 0.001_WP
        call env_real('FESOM3_CD', C_d)
        mix_coeff_PP = 0.01_WP; A_ver = 1.0e-4_WP; K_ver = 1.0e-5_WP; instabmix_kv = 0.1_WP
        call env_real('FESOM3_MIX_PP', mix_coeff_PP)
        call env_real('FESOM3_A_VER', A_ver)
        call env_real('FESOM3_K_VER', K_ver)
        call env_real('FESOM3_INSTABMIX_KV', instabmix_kv)

        ! output
        out_means_base = trim(run_dir)//'/out_means'
        out_snap_base  = trim(run_dir)//'/out_snap'
        call env_str('FESOM3_CHANNEL_OUT_MEANS', out_means_base)
        call env_str('FESOM3_CHANNEL_OUT_SNAP',  out_snap_base)
        out_means_base = strip_slash(out_means_base); out_snap_base = strip_slash(out_snap_base)
        do_means = (trim(out_means_base) /= 'off')
        do_snap  = (trim(out_snap_base)  /= 'off')
        nml_means = ''; nml_snap = ''
        call env_str('FESOM3_NAMELIST_IO_MEANS', nml_means)
        call env_str('FESOM3_NAMELIST_IO_SNAP',  nml_snap)
        do_meshdiag = .true.
        call env_01('FESOM3_CHANNEL_MESHDIAG', do_meshdiag)
        diag_every = spd
        call env_int('FESOM3_CHANNEL_DIAG_EVERY', diag_every)
        if (diag_every < 1) call die('FESOM3_CHANNEL_DIAG_EVERY must be >= 1')
        dump_from = ''
        call env_str('FESOM3_CHANNEL_DUMP_FROM', dump_from)
        if (len_trim(dump_from) > 0) then
            read(dump_from, *, iostat=ios) dump_y, dump_d
            if (ios /= 0) call die('FESOM3_CHANNEL_DUMP_FROM: "<year> <day>" expected, got "'//trim(dump_from)//'"')
        end if
        dump_gid = ''
        call env_str('FESOM3_CHANNEL_DUMP_GID', dump_gid)
        if (len_trim(dump_gid) > 0) then
            read(dump_gid, *, iostat=ios) dump_gnode, dump_gelem
            if (ios /= 0 .or. dump_gnode < 0 .or. dump_gelem < 0) &
                call die('FESOM3_CHANNEL_DUMP_GID: "<node gid> <element gid>" expected, got "'//trim(dump_gid)//'"')
            if (dump_y < 0) call die('FESOM3_CHANNEL_DUMP_GID needs FESOM3_CHANNEL_DUMP_FROM')
        end if

        git_rev = 'unknown'
        call env_str('FESOM3_GIT', git_rev)

        ! production-driver switches this driver does not read: say so, do not act on them
        do i = 1, size(ignored)
            if (env_set(trim(ignored(i)), buf) .and. partit%mype == 0) write(*,'(a)') &
                ME//': WARNING '//trim(ignored(i))//' is set but not read by this driver (ignored)'
        end do
    end subroutine read_environment

    !===========================================================================
    ! 2. mesh checks: canonical walls, boundary edges, periodicity
    !===========================================================================
    subroutine check_channel_mesh()
        integer :: i, k, j, ed, nloc, ntot, side, nbad(4), el(4)
        integer, allocatable :: counts(:), displs(:)
        real(kind=WP), allocatable :: lat_loc(:), lat_all(:), ls(:), ln(:)
        real(kind=WP) :: lond, Lrad, d, dmin, dmax, rmin, rmax, lon1, ext, rawext
        real(kind=WP) :: red(6), dev_loc(2), bc(5)

        Lrad = cyclic_deg*rad
        ! ---- wall-flagged owned nodes: latitudes to rank 0 ----
        nloc = count(mesh%bc_index_nod2D(1:nNodO) == 1)
        allocate(lat_loc(max(1, nloc)))
        k = 0
        do i = 1, nNodO
            if (mesh%bc_index_nod2D(i) /= 1) cycle
            k = k + 1
            lat_loc(k) = real(mesh%geo_coord_nod2D(2, i), WP)/rad
        end do
        allocate(counts(partit%npes), displs(partit%npes))
        call MPI_Gather(nloc, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierr)
        ntot = 0
        if (partit%mype == 0) then
            displs(1) = 0
            do i = 2, partit%npes
                displs(i) = displs(i-1) + counts(i-1)
            end do
            ntot = sum(counts)
        end if
        allocate(lat_all(max(1, ntot)))
        call MPI_Gatherv(lat_loc, nloc, MPI_WP, lat_all, counts, displs, MPI_WP, 0, &
                         partit%MPI_COMM_FESOM, ierr)
        red = 0.0_WP
        if (partit%mype == 0) then
            allocate(ls(ntot), ln(ntot))
            n_wall = 0
            do i = 1, ntot
                if (lat_all(i) < lat_mid) then
                    n_wall(1) = n_wall(1) + 1; ls(n_wall(1)) = lat_all(i)
                else
                    n_wall(2) = n_wall(2) + 1; ln(n_wall(2)) = lat_all(i)
                end if
            end do
            red(1) = median(ls(1:n_wall(1)))
            red(2) = median(ln(1:n_wall(2)))
            red(3) = real(n_wall(1), WP); red(4) = real(n_wall(2), WP)
        end if
        call MPI_Bcast(red, 6, MPI_WP, 0, partit%MPI_COMM_FESOM, ierr)
        wall_med = red(1:2); n_wall = nint(red(3:4))
        ! ---- every flagged node near its wall (owned nodes, global max) ----
        dev_loc = 0.0_WP
        do i = 1, nloc
            if (lat_loc(i) < lat_mid) then
                dev_loc(1) = max(dev_loc(1), abs(lat_loc(i) - lat_s))
            else
                dev_loc(2) = max(dev_loc(2), abs(lat_loc(i) - lat_n))
            end if
        end do
        call MPI_Allreduce(dev_loc, wall_dev, 2, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, ierr)

        ! ---- boundary edges (owned): both nodes flagged; node longitudes in [0, L) ----
        nbad = 0
        do ed = 1, nEdgeO
            if (mesh%edge_tri(2, ed) /= mesh%edge_tri(1, ed)) cycle
            if (mesh%bc_index_nod2D(mesh%edges(1, ed)) /= 1 .or. &
                mesh%bc_index_nod2D(mesh%edges(2, ed)) /= 1) nbad(1) = nbad(1) + 1
        end do
        do i = 1, nNodO
            lond = real(mesh%geo_coord_nod2D(1, i), WP)/rad
            if (lond < -1.0e-6_WP .or. lond > cyclic_deg - 1.0e-6_WP) nbad(2) = nbad(2) + 1
        end do
        ! ---- element zonal extents after the cyclic wrap ----
        bc = 0.0_WP          ! (1) max extent, (2) max seam extent, (3) max non-seam extent, (4) #seam
        do e = 1, nElemO
            el = mesh%elem2D_nodes(:, e)
            lon1 = real(mesh%coord_nod2D(1, el(1)), WP)
            dmin = 0.0_WP; dmax = 0.0_WP; rmin = lon1; rmax = lon1
            do j = 2, 4
                d = real(mesh%coord_nod2D(1, el(j)), WP) - lon1
                rmin = min(rmin, real(mesh%coord_nod2D(1, el(j)), WP))
                rmax = max(rmax, real(mesh%coord_nod2D(1, el(j)), WP))
                call trim_cyclic(d)
                dmin = min(dmin, d); dmax = max(dmax, d)
            end do
            ext = (dmax - dmin)/rad
            rawext = (rmax - rmin)
            bc(1) = max(bc(1), ext)
            if (rawext > 0.5_WP*Lrad) then
                bc(2) = max(bc(2), ext); bc(4) = bc(4) + 1.0_WP
            else
                bc(3) = max(bc(3), ext)
            end if
        end do
        call MPI_Allreduce(MPI_IN_PLACE, nbad, 4, MPI_INTEGER, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
        call MPI_Allreduce(MPI_IN_PLACE, bc(1:3), 3, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, ierr)
        call MPI_Allreduce(MPI_IN_PLACE, bc(4), 1, MPI_WP, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
        ! ---- flat bottom: min/max node depth (positive) ----
        red(1) = -huge(1.0_WP); red(2) = -huge(1.0_WP)
        do i = 1, nNodO
            red(1) = max(red(1), -real(mesh%zbar(mesh%nlevels_nod2D(i)), WP))   ! deepest
            red(2) = max(red(2),  real(mesh%zbar(mesh%nlevels_nod2D(i)), WP))   ! -(shallowest)
        end do
        call MPI_Allreduce(MPI_IN_PLACE, red(1:2), 2, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, ierr)
        depth_minmax = [-red(2), red(1)]      ! (shallowest, deepest) positive depths

        if (partit%mype == 0) then
            write(*,'(a,2(a,i0),a,2f16.10,a,2es10.2)') ME//': mesh walls', ' n_s=', n_wall(1), ' n_n=', n_wall(2), &
                ' median lat=', wall_med, ' max dev=', wall_dev
            write(*,'(a,es10.3,a,es10.3,a,es10.3,a,i0,a,2f9.2)') ME//': element zonal extent max=', bc(1), &
                ' deg, seam max=', bc(2), ' non-seam max=', bc(3), ' seam elements=', nint(bc(4)), &
                '; bottom depth range=', depth_minmax
        end if
        do side = 1, 2
            if (n_wall(side) < 1) call die('no wall-flagged nodes (nod2d.out flag 1) at the '// &
                trim(merge('south', 'north', side == 1))//' wall')
        end do
        if (abs(wall_med(1) - lat_s) > 1.0e-6_WP) call die('south wall: median latitude of the flagged '// &
            'nodes '//rstr(wall_med(1))//' differs from FESOM3_CHANNEL_LAT_S '//rstr(lat_s)//' by more than 1e-6 deg')
        if (abs(wall_med(2) - lat_n) > 1.0e-6_WP) call die('north wall: median latitude of the flagged '// &
            'nodes '//rstr(wall_med(2))//' differs from FESOM3_CHANNEL_LAT_N '//rstr(lat_n)//' by more than 1e-6 deg')
        if (any(wall_dev > 0.1_WP)) call die('a wall-flagged node lies more than 0.1 deg from its wall '// &
            '(max dev '//rstr(maxval(wall_dev))//')')
        if (nbad(1) > 0) call die(istr(nbad(1))//' boundary edges join nodes that are not wall-flagged: '// &
            'the mesh is not periodic in the cyclic length, or a wall flag is missing')
        if (nbad(2) > 0) call die(istr(nbad(2))//' nodes have a longitude outside [0, FESOM3_CYCLIC_DEG): '// &
            'cyclic length smaller than the mesh period, or seam nodes duplicated')
        if (nint(bc(4)) == 0) call die('no element crosses the seam: the mesh is not periodic in FESOM3_CYCLIC_DEG')
        if (bc(1) > 0.25_WP*cyclic_deg) call die('an element spans '//rstr(bc(1))//' deg after the cyclic wrap '// &
            '(> L/4): wrong FESOM3_CYCLIC_DEG')
        if (bc(2) > 2.0_WP*bc(3)) call die('seam elements are '//rstr(bc(2))//' deg wide, non-seam ones at most '// &
            rstr(bc(3))//' deg: FESOM3_CYCLIC_DEG larger than the mesh period')
    end subroutine check_channel_mesh

    !===========================================================================
    ! the cyclic length the partitions were made with
    !===========================================================================
    subroutine check_cyclic_namelists()
        ! Every <mesh>/ini_*/namelist.config (written by tools/channel/partition.sh for fesom_ini) holds
        ! the cyclic_length the partition was computed with. All of them must equal FESOM3_CYCLIC_DEG to
        ! 1e-9 deg, and at least one must exist: the geometric checks in check_channel_mesh cannot tell
        ! a period a little off (38.6 on a 38.5-deg mesh passes them).
        character(len=256) :: names(512), acc(512), tmp
        character(len=4096) :: f, msg
        integer :: nn, i, j, nfile, stat
        real(kind=WP) :: cl
        logical :: ok, ex
        stat = 0; msg = ''; nfile = 0
        if (partit%mype == 0) then
            call posix_listdir(trim(mesh_dir), names, nn, ok)
            if (.not. ok) then
                stat = 1; msg = 'cannot list the mesh folder '//trim(mesh_dir)
            else
                do i = 1, nn
                    if (len_trim(names(i)) < 5) cycle
                    if (names(i)(1:4) /= 'ini_') cycle
                    f = trim(mesh_dir)//'/'//trim(names(i))//'/namelist.config'
                    inquire(file=trim(f), exist=ex)
                    if (.not. ex) cycle
                    call read_cyclic_length(trim(f), cl, ok)
                    if (.not. ok) then
                        stat = 1; msg = trim(f)//' has no readable cyclic_length'
                        exit
                    end if
                    if (abs(cl - cyclic_deg) > 1.0e-9_WP) then
                        stat = 1
                        msg = trim(f)//': cyclic_length = '//rstr(cl)//' (the partition was made with it), '// &
                              'FESOM3_CYCLIC_DEG = '//rstr(cyclic_deg)//': they must agree to 1e-9 deg'
                        exit
                    end if
                    nfile = nfile + 1
                    acc(nfile) = names(i)
                end do
                ! sorted (readdir order is arbitrary): run_config stays the same for the same mesh
                do i = 2, nfile
                    tmp = acc(i); j = i - 1
                    do while (j >= 1)
                        if (llt(acc(j), tmp)) exit
                        acc(j+1) = acc(j); j = j - 1
                    end do
                    acc(j+1) = tmp
                end do
                do i = 1, nfile
                    if (len_trim(cyc_source) + len_trim(acc(i)) + 2 < len(cyc_source)) &
                        cyc_source = trim(cyc_source)//' '//trim(acc(i))
                end do
                if (stat == 0 .and. nfile == 0) then
                    stat = 1
                    msg = 'no '//trim(mesh_dir)//'/ini_*/namelist.config: the cyclic length of the mesh is '// &
                          'unknown (partition the mesh with tools/channel/partition.sh)'
                end if
            end if
        end if
        call MPI_Bcast(stat, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierr)
        if (stat /= 0) call die(trim(msg))
        if (partit%mype == 0) then
            cyc_source = istr(nfile)//' file(s):'//trim(cyc_source)
            write(*,'(a)') ME//': cyclic length '//rstr(cyclic_deg)//' deg agrees with ini_*/namelist.config, '// &
                trim(cyc_source)
        end if
    end subroutine check_cyclic_namelists

    subroutine read_cyclic_length(path, cl, ok)
        ! the value of "cyclic_length = <x>" in a namelist file (first occurrence; case-insensitive)
        character(len=*), intent(in)  :: path
        real(kind=WP),    intent(out) :: cl
        logical,          intent(out) :: ok
        character(len=1024) :: line, low
        integer :: u, ios, k, j
        ok = .false.; cl = 0.0_WP
        open(newunit=u, file=path, status='old', action='read', iostat=ios)
        if (ios /= 0) return
        do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            low = adjustl(line)
            do j = 1, len_trim(low)
                if (low(j:j) >= 'A' .and. low(j:j) <= 'Z') low(j:j) = achar(iachar(low(j:j)) + 32)
            end do
            if (index(low, 'cyclic_length') /= 1) cycle
            k = index(low, '=')
            if (k == 0) cycle
            low = low(k+1:)
            k = index(low, ',')
            if (k > 0) low = low(1:k-1)
            k = index(low, '!')
            if (k > 0) low = low(1:k-1)
            read(low, *, iostat=ios) cl
            ok = (ios == 0)
            exit
        end do
        close(u)
    end subroutine read_cyclic_length

    real(kind=WP) function median(a)
        ! median of a (sorted in place, Shell sort)
        real(kind=WP), intent(inout) :: a(:)
        integer :: i, j, gap, m
        real(kind=WP) :: t
        m = size(a)
        median = 0.0_WP
        if (m == 0) return
        gap = m/2
        do while (gap > 0)
            do i = gap+1, m
                t = a(i); j = i
                do while (j > gap)
                    if (a(j-gap) <= t) exit
                    a(j) = a(j-gap); j = j - gap
                end do
                a(j) = t
            end do
            gap = gap/2
        end do
        if (mod(m, 2) == 1) then
            median = a(m/2+1)
        else
            median = 0.5_WP*(a(m/2) + a(m/2+1))
        end if
    end function median

    !===========================================================================
    ! 5. analytic initial state, relaxation target and coefficients
    !===========================================================================
    subroutine set_analytic_fields()
        ! Pointwise in the geographic coordinates of each local node (owned + halo): every rank and
        ! every partition compute the same values for the same node. Non-vectorised so that the
        ! bits do not depend on where a node sits in the local arrays (vector body vs remainder).
        integer :: i, k, nr
        real(kind=WP) :: lon, latd, y, d, r, pert, tt, rinv
        allocate(t_target(nl-1, nNodL), relax_r(nNodL), relax_c1(nNodL), relax_c2(nNodL))
        t_target = 0.0_WP; relax_r = 0.0_WP; relax_c1 = 1.0_WP; relax_c2 = 0.0_WP
        rinv = 0.0_WP
        if (relax_on) rinv = 1.0_WP/(relax_days*86400.0_WP)
        !DIR$ NOVECTOR
        do i = 1, nNodL
            lon  = real(mesh%geo_coord_nod2D(1, i), WP)
            latd = real(mesh%geo_coord_nod2D(2, i), WP)/rad
            y    = real(r_earth, WP)*(latd - lat_mid)*rad
            d    = min(latd - lat_s, lat_n - latd)
            r    = rinv*min(1.0_WP, max(0.0_WP, 1.0_WP - d/relax_deg))
            pert = pert_amp*sin(2.0_WP*pi*real(pert_k, WP)*lon/(cyclic_deg*rad)) &
                           *sin(pi*(latd - lat_s)/(lat_n - lat_s))
            relax_r(i)  = r
            relax_c1(i) = 1.0_WP/(1.0_WP + dt*r)
            relax_c2(i) = dt*r*relax_c1(i)
            if (mesh%nlevels_nod2D(i) <= 0) cycle
            do k = mesh%ulevels_nod2D(i), mesh%nlevels_nod2D(i)-1
                tt = ic_t0 + ic_t0y*y + ic_t0z*real(mesh%Z_3d_n(k, i), WP)
                t_target(k, i) = tt
                tracers%data(1)%values(k, i) = tt + ic_offset + pert
                tracers%data(2)%values(k, i) = ic_s0
            end do
        end do
        ! nodes that are relaxed (r > 0): the per-step update runs over these only
        nr = count(relax_r(1:nNodL) > 0.0_WP)
        allocate(relax_nodes(max(1, nr)))
        n_relax = 0
        do i = 1, nNodL
            if (relax_r(i) > 0.0_WP) then
                n_relax = n_relax + 1; relax_nodes(n_relax) = i
            end if
        end do
        if (partit%mype == 0) write(*,'(a,2es12.4,a,i0,a)') ME//': IC (rank 0 owned) T range=', &
            minval(tracers%data(1)%values(:,1:nNodO)), maxval(tracers%data(1)%values(:,1:nNodO)), &
            '; ', n_relax, ' local nodes relaxed on rank 0'
    end subroutine set_analytic_fields

    subroutine apply_relaxation()
        ! T = (T + dt*r*T_target)/(1 + dt*r) = c1*T + c2*T_target on all local nodes with r > 0,
        ! every wet level. Accumulates the owned heat source sum(dT*hnode*areasvol) into src_loc.
        integer :: i, k, nd
        real(kind=WP) :: told, s
        real(kind=WP), pointer :: T(:,:)
        T => tracers%data(1)%values
        do i = 1, n_relax
            nd = relax_nodes(i)
            s = 0.0_WP
            !DIR$ NOVECTOR
            do k = mesh%ulevels_nod2D(nd), mesh%nlevels_nod2D(nd)-1
                told = T(k, nd)
                T(k, nd) = relax_c1(nd)*told + relax_c2(nd)*t_target(k, nd)
                s = s + (T(k, nd) - told)*real(mesh%hnode(k, nd), WP)
            end do
            if (nd <= nNodO) src_loc = src_loc + real(s, WP_full)*real(mesh%areasvol(nd), WP_full)
        end do
    end subroutine apply_relaxation

    real(kind=WP_full) function heat_content()
        ! sum over owned nodes and wet layers of T*hnode*areasvol (global; collective)
        integer :: i, k
        real(kind=WP_full) :: acc
        acc = 0.0_WP_full
        do i = 1, nNodO
            if (mesh%nlevels_nod2D(i) <= 0) cycle
            do k = mesh%ulevels_nod2D(i), mesh%nlevels_nod2D(i)-1
                acc = acc + real(tracers%data(1)%values(k, i), WP_full)*real(mesh%hnode(k, i), WP_full) &
                          *real(mesh%areasvol(i), WP_full)
            end do
        end do
        call MPI_Allreduce(MPI_IN_PLACE, acc, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
        heat_content = acc
    end function heat_content

    !===========================================================================
    ! 9. clock and restart mode
    !===========================================================================
    subroutine setup_clock()
        character(len=4096) :: buf
        include_fleapyear = .false.          ! noleap: every model year has 365 days
        step_per_day      = spd
        cfg_dt            = dt
        run_length        = 5
        run_length_unit   = 'y'
        call env_int('FESOM3_RUN_LENGTH', run_length)
        buf = 'y'
        call env_str('FESOM3_RUN_UNIT', buf)
        run_length_unit = buf(1:1)
        if (index('ymds', run_length_unit) == 0) call die('FESOM3_RUN_UNIT must be y, m, d or s')
        ! restart: FESOM3_RESTART turns it on; FESOM3_RESTART_IN defaults to it here
        restart_dir = ''
        do_restart = env_set('FESOM3_RESTART', restart_dir)
        if (do_restart) then
            restart_dir = strip_slash(restart_dir)
            RestartOutPath = trim(restart_dir)//'/'
            restart_in = restart_dir
            call env_str('FESOM3_RESTART_IN', restart_in)
            RestartInPath = strip_slash(restart_in)//'/'
            if (partit%mype == 0) then
                call zarr_mkdir(trim(restart_dir))
                call zarr_mkdir(strip_slash(restart_in))
            end if
        else
            restart_in = run_dir
            RestartInPath = trim(run_dir)//'/'
            if (partit%mype == 0) call zarr_mkdir(trim(run_dir))
        end if
        call MPI_Barrier(partit%MPI_COMM_FESOM, ierr)
        restart_mode = .false.
        if (do_restart) then
            call restart_resolve_latest(trim(RestartInPath), rl_folder, rl_ok)
            restart_mode = rl_ok
        end if
        restart_length = 1; restart_length_unit = 'y'
        call env_int('FESOM3_RESTART_LENGTH', restart_length)
        call env_str('FESOM3_RESTART_UNIT', restart_length_unit)
        clk_t0 = 0.0_WP; clk_d0 = 1; clk_y0 = 1
        start_clock = '0 1 1'
        call env_str('FESOM3_START_CLOCK', start_clock)
        read(start_clock, *, iostat=ios) clk_t0, clk_d0, clk_y0
        if (ios /= 0) call die('FESOM3_START_CLOCK must be "<sec> <day> <year>"')
        if (.not. restart_mode .and. partit%mype == 0) then
            open(newunit=clk_unit, file=trim(RestartInPath)//trim(runid)//'.clock', &
                 status='replace', action='write')
            write(clk_unit,*) clk_t0, clk_d0, clk_y0
            write(clk_unit,*) clk_t0, clk_d0, clk_y0
            close(clk_unit)
        end if
        call MPI_Barrier(partit%MPI_COMM_FESOM, ierr)
        if (restart_mode .and. partit%mype == 0) write(*,'(a)') &
            ME//': RESTART MODE, checkpoint found under '//trim(RestartInPath)
        call clock_init(partit)
        if (restart_mode .or. r_restart) call check_clock_vs_checkpoint()
        nsteps = clock_nsteps(partit)
        call env_int('FESOM3_NSTEPS', nsteps)
        if (nsteps < 1) call die('the run has no steps (FESOM3_NSTEPS / FESOM3_RUN_LENGTH)')
        ! the segment tag: the clock at the start of this launch
        write(seg_tag, '(i4.4,a,i3.3,a,i5.5)') yearnew, '.', daynew, '.', int(timenew)
    end subroutine setup_clock

    subroutine check_clock_vs_checkpoint()
        ! A resume reads the clock (<restart_in>/<runid>.clock) and the state (the checkpoint named by
        ! restart.latest) from two files written one after the other. A launch stopped between
        ! restart_write and clock_finish leaves a new checkpoint with the previous clock
        ! (restart_read compares only the seconds of the day). The checkpoint's own time
        ! (checkpoint.json, and its folder name fesom.YYYY.DDD.SSSSS) must equal the clock in year, day
        ! and seconds, after the same normalisation clock_init applies (86400 s -> 0 s of the next day).
        integer :: jy, jd, fy, fd, fs, stat, k
        real(kind=real64) :: jt
        logical :: have
        character(len=1024) :: msg, base
        character(len=96) :: cstr, jstr
        stat = 0; msg = ''
        if (partit%mype == 0) then
            write(cstr, '(a,i0,a,i0,a,f0.3)') 'year ', yearnew, ' day ', daynew, ' time ', timenew
            if (restart_mode .and. .not. r_restart) then
                stat = 1
                msg = 'checkpoint '//rl_folder//' is selected (restart.latest) but '//trim(RestartInPath)// &
                      trim(runid)//'.clock is a cold-start clock (both lines equal, '//trim(cstr)//')'
            else if (r_restart .and. .not. restart_mode) then
                stat = 1
                msg = trim(RestartInPath)//trim(runid)//'.clock is a resume clock ('//trim(cstr)// &
                      ') but no complete checkpoint is selected (restart.latest missing or its folder has '// &
                      'no checkpoint.json)'
            else
                call read_checkpoint_json(rl_folder//'/checkpoint.json', jy, jd, jt, have)
                if (.not. have) then
                    stat = 1; msg = 'cannot read '//rl_folder//'/checkpoint.json'
                else
                    write(jstr, '(a,i0,a,i0,a,f0.3)') 'year ', jy, ' day ', jd, ' time ', jt
                    ! the folder name must carry the same stamp
                    k = index(rl_folder, '/', back=.true.)
                    base = rl_folder(k+1:)
                    if (len_trim(base) == 20 .and. base(1:6) == 'fesom.') then
                        read(base(7:10), *, iostat=ios) fy
                        if (ios == 0) read(base(12:14), *, iostat=ios) fd
                        if (ios == 0) read(base(16:20), *, iostat=ios) fs
                        if (ios /= 0) then           ! fd, fs are read only when the name parsed
                            stat = 1
                        else if (fy /= jy .or. fd /= jd .or. real(fs, real64) /= jt) then
                            stat = 1
                        end if
                        if (stat /= 0) msg = 'checkpoint folder '//trim(base)//' and its checkpoint.json ('// &
                            trim(jstr)//') disagree'
                    end if
                    if (stat == 0) then
                        fy = jy; fd = jd; fs = nint(jt)  ! the stamp as written, for the repair recipe
                        if (jt == 86400.0_real64) then   ! clock_init: 86400 s of day d = 0 s of day d+1
                            jt = 0.0_real64; jd = jd + 1
                        end if
                        if (jy /= yearnew .or. jd /= daynew .or. jt /= real(timenew, real64)) then
                            stat = 1
                            write(jstr, '(i0,1x,i0,1x,i0)') fs, fd, fy
                            msg = 'the clock '//trim(RestartInPath)//trim(runid)//'.clock ('//trim(cstr)// &
                                  ' after normalisation) does not match the selected checkpoint '//rl_folder// &
                                  ' (checkpoint.json: '//trim(jstr)//' = seconds day year): the launch that '// &
                                  'wrote them stopped between the checkpoint and the clock, or one of them was '// &
                                  'edited. To resume from this checkpoint, write the clock as two lines: line 1 '// &
                                  'any other time (it only marks a resume, e.g. "0 1 '//istr(fy-1)//'"), line 2 "'// &
                                  trim(jstr)//'"; or point restart.latest at the checkpoint whose stamp is the clock '// &
                                  '(docs/agents/channel.md, "Segments")'
                        end if
                    end if
                end if
            end if
        end if
        call MPI_Bcast(stat, 1, MPI_INTEGER, 0, partit%MPI_COMM_FESOM, ierr)
        if (stat /= 0) call die(trim(msg))
        if (partit%mype == 0) write(*,'(a)') ME//': resume clock ('//trim(cstr)//') matches checkpoint '//rl_folder
    end subroutine check_clock_vs_checkpoint

    logical function restart_due(istep)
        ! the production cadence predicate (fesom_lifecycle_native_mr); the last step is always due
        integer, intent(in) :: istep
        restart_due = cal_event(restart_length_unit(1:1), restart_length, istep, yearnew, yearstart, &
                                daynew, real(timenew, real64), month, day_in_month, &
                                num_day_in_month(fleapyear, month))
        if (istep == nsteps) restart_due = .true.
    end function restart_due

    logical function cal_event(unit, freq, istep, y, ystart, d, t, mon, dim, ndim)
        ! FESOM2's event predicate (gen_events.F90; mod_io_means event_due, restart_due): is a cadence
        ! (unit, freq) due at the end of the step that leaves the clock at year y, day d, time t
        ! (t in (0, 86400]), month mon, day of month dim (ndim days in that month)? istep counts the
        ! steps of the launch ('s').
        character(len=1),  intent(in) :: unit
        integer,           intent(in) :: freq, istep, y, ystart, d, mon, dim, ndim
        real(kind=real64), intent(in) :: t
        integer :: fr
        fr = max(1, freq)
        select case (unit)
        case ('y')
            cal_event = (mod(y - ystart + 1, fr) == 0 .and. d == ndpyr .and. t == 86400.0_real64)
        case ('m')
            cal_event = (mod(mon, fr) == 0 .and. dim == ndim .and. t == 86400.0_real64)
        case ('d')
            cal_event = (mod(d, fr) == 0 .and. t == 86400.0_real64)
        case ('h')
            cal_event = (mod(t, 3600.0_real64*real(fr, real64)) == 0.0_real64)
        case ('s')
            cal_event = (mod(istep, fr) == 0)
        case default
            cal_event = .false.
        end select
    end function cal_event

    subroutine month_of(d, mon, dim, ndim)
        ! month, day of month and the month's length of day-of-year d (the clock's lookup)
        integer, intent(in)  :: d
        integer, intent(out) :: mon, dim, ndim
        integer :: i, a1, a2
        a1 = 0; mon = 12; dim = d; ndim = num_day_in_month(fleapyear, 12)
        do i = 1, 12
            a2 = a1 + num_day_in_month(fleapyear, i)
            if (d > a1 .and. d <= a2) then
                mon = i; dim = d - a1; ndim = num_day_in_month(fleapyear, i)
                exit
            end if
            a1 = a2
        end do
    end subroutine month_of

    function clkstr(y, d, t) result(str)
        integer,           intent(in) :: y, d
        real(kind=real64), intent(in) :: t
        character(len=:), allocatable :: str
        character(len=32) :: b
        write(b, '(i4.4,a,i3.3,a,i5.5)') y, '.', d, '.', nint(t)
        str = trim(b)
    end function clkstr

    function launch_cwd() result(str)
        ! the directory this launch runs in (libc getcwd); run_config records it as run.cwd, so that the
        ! relative paths it holds (run.dir '.' when FESOM3_CHANNEL_RUN_DIR is unset, a relative mesh or
        ! restart path) can be resolved later from any directory
        use iso_c_binding, only: c_char, c_null_char, c_ptr, c_size_t, c_associated
        interface
            function c_getcwd(buf, size) bind(C, name='getcwd') result(p)
                import :: c_char, c_ptr, c_size_t
                character(kind=c_char), intent(out) :: buf(*)
                integer(c_size_t), value :: size
                type(c_ptr) :: p
            end function c_getcwd
        end interface
        character(len=:), allocatable :: str
        character(kind=c_char) :: buf(4096)
        integer :: k, i
        if (.not. c_associated(c_getcwd(buf, int(size(buf), c_size_t)))) then
            str = 'unknown'
            return
        end if
        k = 0
        do while (k < size(buf))
            if (buf(k+1) == c_null_char) exit
            k = k + 1
        end do
        allocate(character(len=k) :: str)
        do i = 1, k
            str(i:i) = buf(i)
        end do
    end function launch_cwd

    subroutine check_means_periods()
        ! The output means keep no restart state: a launch starts with empty accumulators, and a
        ! period still open at the end of a launch is never written. So
        !  (a) a resumed launch must start at the start of a period of every mean field;
        !  (b) every periodic checkpoint (FESOM3_RESTART_LENGTH/_UNIT) must end a period of every mean
        !      field (restart period a whole multiple of each means period), else the run stops here;
        !  (c) the end-of-run checkpoint may fall inside a period (a short test run with yearly means):
        !      a warning says that a resume from it will stop at (a).
        ! (b) and (c) replay this launch's clock (the arithmetic of mod_clock::clock) without the model.
        ! Snapshots ('snap') hold no accumulator and are free.
        ! Periods that count from the start of each launch: 's' (steps of
        ! the launch) and 'y' with freq > 1 (years since the launch's yearstart). A resumed launch cannot
        ! tell where the previous launch's period began, and (a) cannot see it (the instant before a
        ! launch always ends an 's' period, and a 'y' period when the launch starts on 1 January), so
        ! a resume with such a mean stops here, and a launch that writes checkpoints warns at setup.
        ! A cold start in mid-year still gets the partial-period warning of (a) for 'y' means.
        ! Absolute periods: 1 y, m (calendar month), d (day of the year), h (seconds of the day).
        integer :: k, i, nm, n, y, d, mon, dim, ndim, mf(2*MEANS_MAXF)
        real(kind=real64) :: t
        character(len=1)  :: mu(2*MEANS_MAXF)
        character(len=64) :: mid(2*MEANS_MAXF)
        logical :: ckpt, warned, rel(2*MEANS_MAXF)
        nm = 0
        do k = 1, nlist_m
            if (trim(list_m(k)%op) /= 'mean') cycle
            nm = nm + 1; mu(nm) = list_m(k)%unit(1:1); mf(nm) = max(1, list_m(k)%freq); mid(nm) = list_m(k)%id
        end do
        do k = 1, nlist_s
            if (trim(list_s(k)%op) /= 'mean') cycle
            nm = nm + 1; mu(nm) = list_s(k)%unit(1:1); mf(nm) = max(1, list_s(k)%freq); mid(nm) = list_s(k)%id
        end do
        if (nm == 0) return
        do i = 1, nm
            rel(i) = mu(i) == 's' .or. (mu(i) == 'y' .and. mf(i) > 1)
        end do
        ! ---- launch-relative periods: no resume; a warning when this launch writes checkpoints ----
        do i = 1, nm
            if (.not. rel(i)) cycle
            if (r_restart) call die('this launch resumes at '//clkstr(yearnew, daynew, real(timenew, real64))// &
                ' with the mean "'//trim(mid(i))//'" every '//istr(mf(i))//' '//mu(i)//': that period counts '// &
                'from the start of each launch, so the resumed launch cannot continue the period of the launch '// &
                'before it (the means keep no restart state). Resume only with absolute periods (1 y, m, d, h; '// &
                'docs/agents/channel.md, "Segments")')
            if (do_restart .and. partit%mype == 0) write(*,'(a)') ME//': WARNING: the mean "'//trim(mid(i))// &
                '" every '//istr(mf(i))//' '//mu(i)//' counts its period from the start of this launch: a launch '// &
                'resuming from a checkpoint of this run will stop'
            exit
        end do
        ! ---- (a) the instant before the first step of this launch must end a period of every mean ----
        t = real(timenew, real64); d = daynew; y = yearnew
        if (t == 0.0_real64) then
            t = 86400.0_real64; d = d - 1
            if (d == 0) then
                d = ndpyr; y = y - 1
            end if
        end if
        call month_of(d, mon, dim, ndim)
        do i = 1, nm
            if (mu(i) == 's') cycle             ! steps of this launch: always a period start
            if (cal_event(mu(i), mf(i), 0, y, yearstart, d, t, mon, dim, ndim)) cycle
            if (r_restart) call die('this launch resumes at '//clkstr(yearnew, daynew, real(timenew, real64))// &
                ', which is not the start of a '//istr(mf(i))//' '//mu(i)//' period of the mean "'//trim(mid(i))// &
                '": its accumulator would miss the part before the checkpoint. Resume only from a checkpoint '// &
                'on a means-period boundary (docs/agents/channel.md, "Segments")')
            if (partit%mype == 0) write(*,'(a)') ME//': WARNING: the cold start at '// &
                clkstr(yearnew, daynew, real(timenew, real64))//' is not the start of a '//istr(mf(i))//' '// &
                mu(i)//' period: the first output of the mean "'//trim(mid(i))//'" covers a partial period'
            exit
        end do
        ! ---- (b), (c) the checkpoints of this launch ----
        if (.not. do_restart) return
        t = real(timenew, real64); d = daynew; y = yearnew
        warned = .false.
        do n = 1, nsteps
            t = t + real(dt, real64)
            if (t > 86400.0_real64) then
                d = d + 1; t = t - 86400.0_real64
            end if
            if (d > ndpyr) then
                d = 1; y = y + 1
            end if
            call month_of(d, mon, dim, ndim)
            ckpt = cal_event(restart_length_unit(1:1), restart_length, n, y, yearstart, d, t, mon, dim, ndim)
            if (.not. ckpt .and. n /= nsteps) cycle
            do i = 1, nm
                if (cal_event(mu(i), mf(i), n, y, yearstart, d, t, mon, dim, ndim)) cycle
                if (.not. ckpt .and. rel(i)) cycle  ! end of run: warned above that no resume works
                if (ckpt) call die('the checkpoint at '//clkstr(y, d, t)//' (step '//istr(n)// &
                    '; FESOM3_RESTART_LENGTH='//istr(restart_length)//' '//trim(restart_length_unit)// &
                    ') falls inside a '//istr(mf(i))//' '//mu(i)//' period of the mean "'//trim(mid(i))// &
                    '": the means keep no restart state, so a resume from it would write a partial period. '// &
                    'Make the restart period a whole multiple of every means period, or turn the means off')
                if (.not. warned .and. partit%mype == 0) write(*,'(a)') ME//': WARNING: the end-of-run '// &
                    'checkpoint at '//clkstr(y, d, t)//' falls inside a '//istr(mf(i))//' '//mu(i)// &
                    ' period of the mean "'//trim(mid(i))//'": a launch resuming from it will stop. End the run '// &
                    'on a period boundary to continue it'
                warned = .true.
                exit
            end do
        end do
    end subroutine check_means_periods

    !===========================================================================
    ! 11. restart registration and read
    !===========================================================================
    subroutine setup_restart()
        ! The production store set (restart_register_state) needs an ice state: a zero one covering
        ! every ice array it registers (ice tracers, uice/vice, thermo%t_skin, EVP sigma11/12/22).
        integer :: j
        ice%num_itracers = 3
        allocate(ice%data(3))
        do j = 1, 3
            allocate(ice%data(j)%values(nNodL)); ice%data(j)%values = 0.0_WP
        end do
        allocate(ice%uice(nNodL), ice%vice(nNodL), ice%thermo%t_skin(nNodL))
        ice%uice = 0.0_WP; ice%vice = 0.0_WP; ice%thermo%t_skin = 0.0_WP
        allocate(ice%work%sigma11(nElemL), ice%work%sigma12(nElemL), ice%work%sigma22(nElemL))
        ice%work%sigma11 = 0.0_WP; ice%work%sigma12 = 0.0_WP; ice%work%sigma22 = 0.0_WP

        call restart_init(rst, mesh, partit)
        call tracer_carry_alloc(tracers)
        if (rst%zstar_exact .and. trim(which_ALE) == 'zstar') call stiff_full_seed(mesh)
        call restart_register_state(rst, dyn, tracers, ice, mesh, mix_scheme=mix_scheme_nmb, partit=partit)
        if (partit%mype == 0) write(*,'(a,i0,a)') 'restart: registered ', rst%nf, &
            ' fields -> '//trim(RestartOutPath)
        if (.not. r_restart) return
        ! ---- resume: the production sequence ----
        if (rst%zstar_exact) call ssh_solve_preconditioner(dyn, mesh, partit)
        call restart_read(rst, trim(RestartInPath), mesh, partit, &
                          clock_year=yearnew, clock_day=daynew, clock_time_sec=real(timenew, real64), &
                          se_cold=se_cold)
        if (trim(which_ALE) == 'zstar') then
            mesh%hnode_new(:, 1:nNodL) = mesh%hnode(:, 1:nNodL)
            call update_thickness_ale(mesh, partit)
        end if
        if (se_cold) then
            call se_cold_resume(dyn, mesh, partit)
            if (.not. dyn%use_rk3) cold_ab = .true.
        end if
        if (.not. dyn%use_rk3) then
            call restart_time_scheme(trim(RestartInPath), ckpt_scheme)
            if (trim(ckpt_scheme) == 'rk3') then
                call rk3_cold_ab_start(dyn, tracers, partit)
                cold_ab = .true.
            end if
        end if
        if (partit%mype == 0) write(*,'(a,f9.1,a,i0,a,i0,a)') 'restart: state restored at clock time=', &
            timenew, ' day=', daynew, ' year=', yearnew, ' (tracer histories kept; AB2 continues)'
    end subroutine setup_restart

    !===========================================================================
    ! 12. run_config, mesh diagnostics, output objects
    !===========================================================================
    subroutine setup_outputs()
        logical :: ex
        integer :: u
        ! output folders: a resumed launch writes into new ones (field output has no restart state)
        out_means_dir = out_means_base; out_snap_dir = out_snap_base
        if (r_restart) then
            out_means_dir = trim(out_means_base)//'_r'//trim(seg_tag)
            out_snap_dir  = trim(out_snap_base)//'_r'//trim(seg_tag)
        end if
        ! the output lists first: the means-period checks need them before any folder is claimed
        if (do_means) call get_list(nml_means, 'means', cfg_m, list_m, nlist_m)
        if (do_snap)  call get_list(nml_snap,  'snap',  cfg_s, list_s, nlist_s)
        call check_means_periods()
        ! the run_config path (segment.txt names it, so it is set before claim_dir)
        if (r_restart) then
            cfg_path = trim(run_dir)//'/run_config_r'//trim(seg_tag)//'.txt'
        else
            cfg_path = trim(run_dir)//'/run_config.txt'
        end if
        if (do_means) call claim_dir(out_means_dir)
        if (do_snap)  call claim_dir(out_snap_dir)

        ! run_config (rank 0): file + echo to stdout
        if (partit%mype == 0) then
            inquire(file=trim(cfg_path), exist=ex)
            if (ex) then
                write(*,'(a)') ME//': ERROR: '//trim(cfg_path)//' exists: this run folder was used already'
                flush(output_unit)
                call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
            end if
            open(newunit=u, file=trim(cfg_path), status='new', action='write')
            call emit_config(u)
            close(u)
            write(*,'(a)') ME//': ---- run configuration (also in '//trim(cfg_path)//') ----'
            call emit_config(output_unit)
            write(*,'(a)') ME//': ---- end of run configuration ----'
        end if
        call MPI_Barrier(partit%MPI_COMM_FESOM, ierr)

        ! mesh diagnostics store (cold start, or when missing)
        if (do_meshdiag) then
            ex = .false.
            if (partit%mype == 0) inquire(file=trim(run_dir)//'/fesom.mesh.diag.zarr/.zgroup', exist=ex)
            call MPI_Bcast(ex, 1, MPI_LOGICAL, 0, partit%MPI_COMM_FESOM, ierr)
            if (.not. ex) then
                call meshdiag_write(trim(run_dir)//'/fesom.mesh.diag.zarr', mesh, partit)
                if (partit%mype == 0) write(*,'(a)') ME//': wrote '//trim(run_dir)//'/fesom.mesh.diag.zarr'
            end if
        end if

        ! output objects
        if (do_means) call setup_object(oio_m, out_means_dir, cfg_m, list_m, nlist_m, nml_means, 'means')
        if (do_snap)  call setup_object(oio_s, out_snap_dir,  cfg_s, list_s, nlist_s, nml_snap,  'snap')
        need_zeta = .false.
        if (do_means) need_zeta = need_zeta .or. means_has(oio_m, 'zeta') .or. means_has(oio_m, 'zeta2')
        if (do_snap)  need_zeta = need_zeta .or. means_has(oio_s, 'zeta') .or. means_has(oio_s, 'zeta2')
        allocate(wk_n2(max(1, nNodO)), wk_n3(nl-1, max(1, nNodO)), wk_l3(nl, max(1, nNodO)), &
                 wk_e3(nl-1, max(1, nElemO)))
        wk_n2 = 0.0_WP; wk_n3 = 0.0_WP; wk_l3 = 0.0_WP; wk_e3 = 0.0_WP
    end subroutine setup_outputs

    subroutine claim_dir(dir)
        ! create an output folder and mark it used; a folder that holds a marker stops the run
        ! (its stores would be overwritten from record 0)
        character(len=*), intent(in) :: dir
        logical :: ex
        integer :: u
        ex = .false.
        if (partit%mype == 0) inquire(file=trim(dir)//'/segment.txt', exist=ex)
        call MPI_Bcast(ex, 1, MPI_LOGICAL, 0, partit%MPI_COMM_FESOM, ierr)
        if (ex) call die('output folder '//trim(dir)//' was used already (segment.txt exists)')
        if (partit%mype == 0) then
            call zarr_mkdir(trim(dir))
            open(newunit=u, file=trim(dir)//'/segment.txt', status='new', action='write')
            write(u,'(a)') 'driver = '//ME
            write(u,'(a)') 'segment_start = '//trim(seg_tag)
            write(u,'(a)') 'resumed = '//lstr(r_restart)
            write(u,'(a)') 'nsteps = '//istr(nsteps)
            write(u,'(a)') 'run_config = '//trim(cfg_path)
            close(u)
        end if
        call MPI_Barrier(partit%MPI_COMM_FESOM, ierr)
    end subroutine claim_dir

    subroutine get_list(nml, kind, cfg, list, nlist)
        ! an output object's field list: its namelist.io, or the built-in list
        character(len=*),  intent(in)  :: nml, kind
        type(t_io_config), intent(out) :: cfg
        type(t_io_entry),  intent(out) :: list(:)
        integer,           intent(out) :: nlist
        logical :: ok
        integer :: i
        if (len_trim(nml) > 0) then
            call means_read_namelist(trim(nml), cfg, list, nlist, ok)
            if (.not. ok) call die('cannot open the '//kind//' namelist '//trim(nml))
        else
            call default_list(kind, list, nlist)
        end if
        if (nlist < 1) call die('the '//kind//' output list is empty')
        do i = 1, nlist     ! checked here too: check_means_periods reads op, unit and freq first
            if (trim(list(i)%op) /= 'mean' .and. trim(list(i)%op) /= 'snap') &
                call die('output '//trim(list(i)%id)//': op must be mean or snap')
            if (index('ymdhs', list(i)%unit) == 0) &
                call die('output '//trim(list(i)%id)//': unit must be y, m, d, h or s')
        end do
    end subroutine get_list

    subroutine setup_object(io, dir, cfg, list, nlist, nml, kind)
        type(t_io_means),  intent(inout) :: io
        character(len=*),  intent(in)    :: dir, nml, kind
        type(t_io_config), intent(in)    :: cfg
        type(t_io_entry),  intent(in)    :: list(:)
        integer,           intent(in)    :: nlist
        integer :: i
        call means_init(io, trim(dir), mesh, partit, calendar='noleap', &
                        chunk_horiz=cfg%chunk_horiz, n_writers=cfg%n_writers, &
                        chunk_time=cfg%chunk_time, chunk_vert=cfg%chunk_vert, &
                        compressor=trim(cfg%compressor), filesplit_freq=cfg%filesplit_freq, &
                        vec_frame=trim(cfg%vec_frame))
        do i = 1, nlist
            call register_channel_var(io, list(i))
        end do
        if (partit%mype == 0) write(*,'(a,i0,a)') ME//': '//kind//' output -> '//trim(dir)//' (', &
            nlist, ' fields; '//pick(len_trim(nml) > 0, 'namelist '//trim(nml), 'built-in list')//')'
    end subroutine setup_object

    subroutine default_list(kind, list, nlist)
        ! built-in lists: yearly float64 moments; float32 snapshots every 5 days
        character(len=*), intent(in)  :: kind
        type(t_io_entry), intent(out) :: list(:)
        integer,          intent(out) :: nlist
        character(len=8), parameter :: mids(14) = [character(len=8) :: 'ssh', 'ssh2', 'temp', 'temp2', &
            'w', 'w2', 'wmid', 'zeta', 'zeta2', 'twmid', 'u', 'v', 'u2', 'v2']
        character(len=8), parameter :: sids(6) = [character(len=8) :: 'ssh', 'temp', 'u', 'v', 'w', 'zeta']
        integer :: i
        if (kind == 'means') then
            nlist = size(mids)
            do i = 1, nlist
                list(i)%id = mids(i); list(i)%freq = 1; list(i)%unit = 'y'
                list(i)%precision = 8; list(i)%op = 'mean'
            end do
        else
            nlist = size(sids)
            do i = 1, nlist
                list(i)%id = sids(i); list(i)%freq = 5; list(i)%unit = 'd'
                list(i)%precision = 4; list(i)%op = 'snap'
            end do
        end if
    end subroutine default_list

    subroutine register_channel_var(io, ent)
        type(t_io_means), intent(inout) :: io
        type(t_io_entry), intent(in)    :: ent
        character(len=8) :: prec
        logical          :: ismean
        integer          :: fr
        character(len=1) :: un
        if (ent%precision /= 4 .and. ent%precision /= 8) call die('output '//trim(ent%id)//': precision must be 4 or 8')
        if (trim(ent%op) /= 'mean' .and. trim(ent%op) /= 'snap') call die('output '//trim(ent%id)//': op must be mean or snap')
        if (index('ymdhs', ent%unit) == 0) call die('output '//trim(ent%id)//': unit must be y, m, d, h or s')
        if (means_has(io, trim(ent%id))) call die('output '//trim(ent%id)//' listed twice in one object')
        prec = '<f4'; if (ent%precision == 8) prec = '<f8'
        ismean = (trim(ent%op) == 'mean')
        fr = ent%freq; un = ent%unit
        select case (trim(ent%id))
        case ('ssh')
            call means_define_node2d(io, 'ssh', 'sea surface elevation', 'm', &
                 std='sea_surface_height_above_geoid', precision=prec, mean=ismean, freq=fr, unit=un)
        case ('ssh2')
            call means_define_node2d(io, 'ssh2', 'square of sea surface elevation', 'm2', &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('temp')
            call means_define_node3d(io, 'temp', 'sea water potential temperature', 'C', on_full_levels=.false., &
                 std='sea_water_potential_temperature', precision=prec, mean=ismean, freq=fr, unit=un)
        case ('temp2')
            call means_define_node3d(io, 'temp2', 'square of temperature', 'C2', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('salt')
            call means_define_node3d(io, 'salt', 'sea water salinity', 'psu', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('w')
            call means_define_node3d(io, 'w', 'vertical velocity', 'm/s', on_full_levels=.true., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('w2')
            call means_define_node3d(io, 'w2', 'square of vertical velocity', 'm2/s2', on_full_levels=.true., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('wmid')
            call means_define_node3d(io, 'wmid', 'vertical velocity at layer middles (w_k+w_k+1)/2', 'm/s', &
                 on_full_levels=.false., precision=prec, mean=ismean, freq=fr, unit=un)
        case ('twmid')
            call means_define_node3d(io, 'twmid', 'temperature times wmid', 'C m/s', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('zeta')
            call means_define_node3d(io, 'zeta', 'relative vorticity', '1/s', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('zeta2')
            call means_define_node3d(io, 'zeta2', 'square of relative vorticity', '1/s2', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('u')
            call means_define_elem3d(io, 'u', 'zonal velocity at elements', 'm/s', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('v')
            call means_define_elem3d(io, 'v', 'meridional velocity at elements', 'm/s', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('u2')
            call means_define_elem3d(io, 'u2', 'square of zonal velocity', 'm2/s2', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('v2')
            call means_define_elem3d(io, 'v2', 'square of meridional velocity', 'm2/s2', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('uv')
            call means_define_elem3d(io, 'uv', 'zonal times meridional velocity', 'm2/s2', on_full_levels=.false., &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('chk_c')
            call means_define_node2d(io, 'chk_c', 'check field: constant T0', 'C', &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('chk_c2')
            call means_define_node2d(io, 'chk_c2', 'check field: square of chk_c', 'C2', &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('chk_a')
            call means_define_node2d(io, 'chk_a', 'check field: T0 + 1e-3*sin(2*pi*t/day)', 'C', &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case ('chk_a2')
            call means_define_node2d(io, 'chk_a2', 'check field: square of chk_a', 'C2', &
                 precision=prec, mean=ismean, freq=fr, unit=un)
        case default
            call die('unknown output id "'//trim(ent%id)//'" (see the driver header for the list)')
        end select
    end subroutine register_channel_var

    subroutine accumulate_object(io)
        ! every registered field of one object, from the end-of-step state (after the relaxation
        ! and the vorticity recompute); squares and products formed here
        type(t_io_means), intent(inout) :: io
        integer :: i, k
        real(kind=WP) :: a
        if (means_has(io, 'ssh')) call means_accumulate(io, 'ssh', dyn%eta_n(1:nNodO))
        if (means_has(io, 'ssh2')) then
            wk_n2(1:nNodO) = dyn%eta_n(1:nNodO)**2
            call means_accumulate(io, 'ssh2', wk_n2(1:nNodO))
        end if
        if (means_has(io, 'temp')) call means_accumulate(io, 'temp', tracers%data(1)%values(1:nl-1, 1:nNodO))
        if (means_has(io, 'temp2')) then
            wk_n3(:, 1:nNodO) = tracers%data(1)%values(1:nl-1, 1:nNodO)**2
            call means_accumulate(io, 'temp2', wk_n3(:, 1:nNodO))
        end if
        if (means_has(io, 'salt')) call means_accumulate(io, 'salt', tracers%data(2)%values(1:nl-1, 1:nNodO))
        if (means_has(io, 'w')) call means_accumulate(io, 'w', dyn%w(1:nl, 1:nNodO))
        if (means_has(io, 'w2')) then
            wk_l3(:, 1:nNodO) = dyn%w(1:nl, 1:nNodO)**2
            call means_accumulate(io, 'w2', wk_l3(:, 1:nNodO))
        end if
        if (means_has(io, 'wmid') .or. means_has(io, 'twmid')) then
            do i = 1, nNodO
                do k = 1, nl-1
                    wk_n3(k, i) = 0.5_WP*(dyn%w(k, i) + dyn%w(k+1, i))
                end do
            end do
            if (means_has(io, 'wmid')) call means_accumulate(io, 'wmid', wk_n3(:, 1:nNodO))
            if (means_has(io, 'twmid')) then
                wk_n3(:, 1:nNodO) = wk_n3(:, 1:nNodO)*tracers%data(1)%values(1:nl-1, 1:nNodO)
                call means_accumulate(io, 'twmid', wk_n3(:, 1:nNodO))
            end if
        end if
        if (means_has(io, 'zeta')) call means_accumulate(io, 'zeta', dyn%work%vorticity(1:nl-1, 1:nNodO))
        if (means_has(io, 'zeta2')) then
            wk_n3(:, 1:nNodO) = dyn%work%vorticity(1:nl-1, 1:nNodO)**2
            call means_accumulate(io, 'zeta2', wk_n3(:, 1:nNodO))
        end if
        if (means_has(io, 'u')) call means_accumulate(io, 'u', dyn%uv(1, 1:nl-1, 1:nElemO))
        if (means_has(io, 'v')) call means_accumulate(io, 'v', dyn%uv(2, 1:nl-1, 1:nElemO))
        if (means_has(io, 'u2')) then
            wk_e3(:, 1:nElemO) = dyn%uv(1, 1:nl-1, 1:nElemO)**2
            call means_accumulate(io, 'u2', wk_e3(:, 1:nElemO))
        end if
        if (means_has(io, 'v2')) then
            wk_e3(:, 1:nElemO) = dyn%uv(2, 1:nl-1, 1:nElemO)**2
            call means_accumulate(io, 'v2', wk_e3(:, 1:nElemO))
        end if
        if (means_has(io, 'uv')) then
            wk_e3(:, 1:nElemO) = dyn%uv(1, 1:nl-1, 1:nElemO)*dyn%uv(2, 1:nl-1, 1:nElemO)
            call means_accumulate(io, 'uv', wk_e3(:, 1:nElemO))
        end if
        ! moment-path check fields: c = T0; a = c + CHK_AMP*sin(2*pi*timenew/86400)
        if (means_has(io, 'chk_c')) then
            wk_n2(1:nNodO) = ic_t0
            call means_accumulate(io, 'chk_c', wk_n2(1:nNodO))
        end if
        if (means_has(io, 'chk_c2')) then
            wk_n2(1:nNodO) = ic_t0**2
            call means_accumulate(io, 'chk_c2', wk_n2(1:nNodO))
        end if
        a = ic_t0 + CHK_AMP*sin(2.0_WP*pi*real(timenew, WP)/86400.0_WP)
        if (means_has(io, 'chk_a')) then
            wk_n2(1:nNodO) = a
            call means_accumulate(io, 'chk_a', wk_n2(1:nNodO))
        end if
        if (means_has(io, 'chk_a2')) then
            wk_n2(1:nNodO) = a**2
            call means_accumulate(io, 'chk_a2', wk_n2(1:nNodO))
        end if
    end subroutine accumulate_object

    subroutine emit_config(u)
        ! every effective value, key = value (prefixes: see the header)
        integer, intent(in) :: u
        integer :: k
        character(len=:), allocatable :: zl
        write(u,'(a)') 'run.driver = '//ME
        write(u,'(a)') 'run.git = '//trim(git_rev)
        write(u,'(a)') 'run.npes = '//istr(partit%npes)
        write(u,'(a)') 'run.dir = '//trim(run_dir)
        write(u,'(a)') 'run.cwd = '//launch_cwd()
        write(u,'(a)') 'run.resumed = '//lstr(r_restart)
        write(u,'(a)') 'run.segment_start = '//trim(seg_tag)
        write(u,'(a)') 'run.restart = '//pick(do_restart, restart_dir, 'off')
        write(u,'(a)') 'run.restart_in = '//trim(restart_in)
        write(u,'(a)') 'run.restart_cadence = '//istr(restart_length)//' '//trim(restart_length_unit)
        write(u,'(a)') 'run.diag_every = '//istr(diag_every)
        write(u,'(a)') 'run.dump_from = '//pick(len_trim(dump_from) > 0, trim(dump_from), 'off')
        write(u,'(a)') 'run.dump_gid = '//pick(len_trim(dump_gid) > 0, trim(dump_gid), 'off')
        write(u,'(a)') 'out.means = '//pick(do_means, out_means_dir, 'off')
        write(u,'(a)') 'out.snap = '//pick(do_snap, out_snap_dir, 'off')
        write(u,'(a)') 'out.namelist_means = '//pick(len_trim(nml_means) > 0, nml_means, 'built-in')
        write(u,'(a)') 'out.namelist_snap = '//pick(len_trim(nml_snap) > 0, nml_snap, 'built-in')
        write(u,'(a)') 'out.list_means = '//pick(do_means, list_str(list_m, nlist_m), 'off')
        write(u,'(a)') 'out.list_snap = '//pick(do_snap, list_str(list_s, nlist_s), 'off')
        write(u,'(a)') 'mesh.path = '//trim(mesh_dir)
        write(u,'(a)') 'mesh.nod2D = '//istr(mesh%nod2D)
        write(u,'(a)') 'mesh.elem2D = '//istr(mesh%elem2D)
        write(u,'(a)') 'mesh.edge2D = '//istr(mesh%edge2D)
        write(u,'(a)') 'mesh.wall_nodes_s = '//istr(n_wall(1))
        write(u,'(a)') 'mesh.wall_nodes_n = '//istr(n_wall(2))
        write(u,'(a)') 'mesh.wall_median_s = '//rstr(wall_med(1))
        write(u,'(a)') 'mesh.wall_median_n = '//rstr(wall_med(2))
        write(u,'(a)') 'mesh.wall_maxdev_s = '//rstr(wall_dev(1))
        write(u,'(a)') 'mesh.wall_maxdev_n = '//rstr(wall_dev(2))
        write(u,'(a)') 'grid.cyclic_deg = '//rstr(cyclic_deg)
        write(u,'(a)') 'grid.cyclic_source = '//trim(cyc_source)
        write(u,'(a)') 'grid.rotation = 0 0 0 (force_rotation false)'
        write(u,'(a)') 'grid.lat_s = '//rstr(lat_s)
        write(u,'(a)') 'grid.lat_n = '//rstr(lat_n)
        write(u,'(a)') 'grid.lat_mid = '//rstr(lat_mid)
        write(u,'(a)') 'grid.nl = '//istr(nl)
        zl = ''
        do k = 1, nl
            zl = zl//rstr(real(mesh%zbar(k), WP))
            if (k < nl) zl = zl//', '
        end do
        write(u,'(a)') 'grid.zbar = '//zl
        write(u,'(a)') 'grid.bottom_depth_min = '//rstr(depth_minmax(1))
        write(u,'(a)') 'grid.bottom_depth_max = '//rstr(depth_minmax(2))
        write(u,'(a)') 'time.dt = '//rstr(dt)
        write(u,'(a)') 'time.step_per_day = '//istr(spd)
        write(u,'(a)') 'time.calendar = noleap'
        write(u,'(a)') 'time.start_clock = '//trim(start_clock)
        write(u,'(a)') 'time.run_length = '//istr(run_length)//' '//run_length_unit
        write(u,'(a)') 'time.nsteps = '//istr(nsteps)
        write(u,'(a)') 'time.scheme = AB2 (rk3 from FESOM3_RK3: '//envraw('FESOM3_RK3')//')'
        write(u,'(a)') 'phys.which_ale = '//trim(which_ALE)
        write(u,'(a)') 'phys.momadv_opt = '//istr(momadv_env)
        write(u,'(a)') 'phys.rvo_upwind = '//rstr(rvo_upwind)
        write(u,'(a)') 'phys.opt_visc = 7'
        write(u,'(a)') 'phys.visc_gamma0 = '//rstr(visc_g0)
        write(u,'(a)') 'phys.visc_gamma1 = '//rstr(visc_g1)
        write(u,'(a)') 'phys.visc_gamma2 = '//rstr(visc_g2)
        write(u,'(a)') 'phys.visc_gamma0_h = '//rstr(visc_g0h)
        write(u,'(a)') 'phys.visc_gamma1_h = '//rstr(visc_g1h)
        write(u,'(a)') 'phys.visc_cap = '//pick(visc_cap > 0.0_WP, rstr(visc_cap)//' (coefficient <= c*len/dt)', 'off')
        write(u,'(a)') 'phys.C_d = '//rstr(C_d)
        write(u,'(a)') 'phys.mix_scheme = PP (Kv0_const true)'
        write(u,'(a)') 'phys.mix_coeff_PP = '//rstr(mix_coeff_PP)
        write(u,'(a)') 'phys.A_ver = '//rstr(A_ver)
        write(u,'(a)') 'phys.K_ver = '//rstr(K_ver)
        write(u,'(a)') 'phys.instabmix = true'
        write(u,'(a)') 'phys.instabmix_kv = '//rstr(instabmix_kv)
        write(u,'(a)') 'phys.momix = false; windmix = false; GM = false; Redi = false; sw_pene = false'
        write(u,'(a)') 'phys.N2smth_h = true; shear_splines = false; N2_splines = false; wsplit = false'
        write(u,'(a)') 'phys.tracer_adv = MUSCL (ph 0) + QR4C (pv 1) + FCT, implicit vertical diffusion'
        write(u,'(a)') 'phys.alpha_theta = 1 1'
        write(u,'(a)') 'phys.forcing = none (all surface fluxes 0); sea ice off'
        write(u,'(a)') 'eos.mode = '//trim(eos_mode)
        write(u,'(a)') 'eos.alpha = '//rstr(eos_alpha_v)
        write(u,'(a)') 'eos.beta = '//rstr(eos_beta_v)
        write(u,'(a)') 'eos.tref = '//rstr(eos_tref_v)
        write(u,'(a)') 'eos.sref = '//rstr(eos_sref_v)
        write(u,'(a)') 'eos.density_0 = '//rstr(density_0)
        write(u,'(a)') 'eos.state_equation = '//istr(state_equation)
        write(u,'(a)') 'ic.T0 = '//rstr(ic_t0)
        write(u,'(a)') 'ic.T0y = '//rstr(ic_t0y)
        write(u,'(a)') 'ic.T0z = '//rstr(ic_t0z)
        write(u,'(a)') 'ic.S0 = '//rstr(ic_s0)
        write(u,'(a)') 'ic.offset = '//rstr(ic_offset)
        write(u,'(a)') 'ic.pert_amp = '//rstr(pert_amp)
        write(u,'(a)') 'ic.pert_k = '//istr(pert_k)
        write(u,'(a)') 'ic.pert_period_deg = '//rstr(cyclic_deg)
        write(u,'(a)') 'ic.r_earth = '//rstr(real(r_earth, WP))
        write(u,'(a)') 'relax.on = '//lstr(relax_on)
        write(u,'(a)') 'relax.days = '//rstr(relax_days)
        write(u,'(a)') 'relax.width_deg = '//rstr(relax_deg)
        write(u,'(a)') 'relax.target = initial T without perturbation and offset; all depths; post-step, all local nodes'
        write(u,'(a)') 'env.FESOM3_SSH_PRECOND = '//envraw('FESOM3_SSH_PRECOND')
        write(u,'(a)') 'env.FESOM3_SSH_SOLTOL = '//envraw('FESOM3_SSH_SOLTOL')
        write(u,'(a)') 'env.FESOM3_SSH_MAXITER = '//envraw('FESOM3_SSH_MAXITER')
        write(u,'(a)') 'env.FESOM3_SSH_SE = '//envraw('FESOM3_SSH_SE')
        write(u,'(a)') 'env.FESOM3_RK3 = '//envraw('FESOM3_RK3')
        write(u,'(a)') 'env.FESOM3_LINFS_CONSERVE = '//envraw('FESOM3_LINFS_CONSERVE')
        write(u,'(a)') 'env.FESOM3_SHARED_SYNC = '//envraw('FESOM3_SHARED_SYNC')
        write(u,'(a)') 'env.FESOM3_RESTART_ZSTAR_EXACT = '//envraw('FESOM3_RESTART_ZSTAR_EXACT')
    end subroutine emit_config

    !===========================================================================
    ! diagnostics
    !===========================================================================
    subroutine diagnostics(step)
        ! collective: maxima, T range, heat budget, halo check (np > 1); rank 0 prints one line
        integer, intent(in) :: step
        real(kind=WP)      :: v(8)
        real(kind=WP_full) :: heat, srcg, resid
        integer :: i, k, win(4)
        real(kind=real64)  :: wq(6, 4)
        character(len=512) :: wstr, jstr
        v = 0.0_WP
        v(1) = maxval(abs(dyn%uv(:, :, 1:nElemO)))
        v(2) = maxval(abs(dyn%eta_n(1:nNodO)))
        v(3) = maxval(abs(dyn%w(:, 1:nNodO)))
        v(4) = -huge(1.0_WP); v(5) = -huge(1.0_WP)
        do i = 1, nNodO
            do k = mesh%ulevels_nod2D(i), mesh%nlevels_nod2D(i)-1
                v(4) = max(v(4),  tracers%data(1)%values(k, i))     ! Tmax
                v(5) = max(v(5), -tracers%data(1)%values(k, i))     ! -Tmin
            end do
        end do
        v(6) = maxval(dyn%cfl_z(:, 1:nNodO))
        if (partit%npes > 1) then
            halo_tmp = tracers%data(1)%values
            call exchange_nod(halo_tmp, partit)
            if (nNodL > nNodO) v(7) = maxval(abs(halo_tmp(:, nNodO+1:nNodL) - tracers%data(1)%values(:, nNodO+1:nNodL)))
        end if
        if (any(.not. ieee_is_finite(v))) v(8) = 1.0_WP
        call MPI_Allreduce(MPI_IN_PLACE, v, 8, MPI_WP, MPI_MAX, partit%MPI_COMM_FESOM, ierr)
        heat = heat_content()
        srcg = src_loc
        call MPI_Allreduce(MPI_IN_PLACE, srcg, 1, MPI_WP_FULL, MPI_SUM, partit%MPI_COMM_FESOM, ierr)
        resid = (heat - heat0) - srcg
        call max_locations(wstr, win, wq)
        call edge_jumps(jstr)
        if (dump_y >= 0) then
            if (yearnew > dump_y .or. (yearnew == dump_y .and. daynew >= dump_d)) then
                if (dump_gnode > 0 .or. dump_gelem > 0) then
                    call dump_fixed(step)
                else
                    call dump_columns(step, win, wq)
                end if
            end if
        end if
        if (partit%mype == 0) then
            write(*,'(a,i0,a,i4.4,a,i3.3,a,i5.5,a,f10.4,7(a,es11.4),a,es24.16,a,es13.6,a,es13.6,a,es10.3,a)') &
                ME//': step ', step, ' clock ', yearnew, '.', daynew, '.', int(timenew), &
                ' day ', real(step, WP)/real(spd, WP), '  max|uv|=', v(1), '  max|eta|=', v(2), '  max|w|=', v(3), &
                '  Tmin=', -v(5), '  Tmax=', v(4), '  cflz=', v(6), '  halo_dT=', v(7), &
                '  heat=', heat, '  relax_src=', srcg, '  resid=', resid, '  resid/heat=', &
                resid/max(abs(heat0), tiny(1.0_WP_full)), trim(wstr)//trim(jstr)
            flush(output_unit)
        end if
        if (v(8) > 0.0_WP .or. .not. ieee_is_finite(real(heat, WP))) &
            call die('non-finite state at step '//istr(step))
    end subroutine diagnostics

    subroutine max_locations(wstr, win, wq)
        ! where the maxima of the diagnostics line sit (read-only on the state). Per rank
        ! the maxloc over the owned points, gathered to every rank; the global winner is the largest
        ! value, ties to the lowest rank. q = 1 |u|,|v| (element), 2 |eta|, 3 |w|, 4 cfl_z (node).
        ! wstr: the text rank 0 appends to the line; win(q): the winning rank; wq(:,q): the winner's
        ! (value, lon, lat, level, depth, global id).
        character(len=*),  intent(out) :: wstr
        integer,           intent(out) :: win(4)
        real(kind=real64), intent(out) :: wq(6, 4)
        real(kind=real64) :: loc(6, 4), allloc(6, 4, partit%npes), lo, la
        integer :: i3(3), i2(2), q, kk, ee, nn, ier
        character(len=4), parameter :: qname(4) = ['uv  ', 'eta ', 'w   ', 'cflz']
        character(len=96) :: b
        loc = -1.0_real64
        i3 = maxloc(abs(dyn%uv(:, :, 1:nElemO)))                 ! (component, level, element)
        kk = i3(2); ee = i3(3)
        call elem_lonlat(ee, lo, la)
        loc(:, 1) = [real(abs(dyn%uv(i3(1), kk, ee)), real64), lo, la, real(kk, real64), &
                     real(mesh%Z(kk), real64), real(partit%myList_elem2D(ee), real64)]
        nn = maxloc(abs(dyn%eta_n(1:nNodO)), 1)
        loc(:, 2) = [real(abs(dyn%eta_n(nn)), real64), real(mesh%coord_nod2D(1, nn), real64)/rad, &
                     real(mesh%coord_nod2D(2, nn), real64)/rad, 0.0_real64, 0.0_real64, &
                     real(partit%myList_nod2D(nn), real64)]
        i2 = maxloc(abs(dyn%w(:, 1:nNodO)))                      ! (interface, node)
        kk = i2(1); nn = i2(2)
        loc(:, 3) = [real(abs(dyn%w(kk, nn)), real64), real(mesh%coord_nod2D(1, nn), real64)/rad, &
                     real(mesh%coord_nod2D(2, nn), real64)/rad, real(kk, real64), &
                     real(mesh%zbar(kk), real64), real(partit%myList_nod2D(nn), real64)]
        i2 = maxloc(dyn%cfl_z(:, 1:nNodO))
        kk = i2(1); nn = i2(2)
        loc(:, 4) = [real(dyn%cfl_z(kk, nn), real64), real(mesh%coord_nod2D(1, nn), real64)/rad, &
                     real(mesh%coord_nod2D(2, nn), real64)/rad, real(kk, real64), &
                     real(mesh%zbar(kk), real64), real(partit%myList_nod2D(nn), real64)]
        if (partit%npes > 1) then
            call MPI_Allgather(loc, 24, MPI_DOUBLE_PRECISION, allloc, 24, MPI_DOUBLE_PRECISION, &
                               partit%MPI_COMM_FESOM, ier)
        else
            allloc(:, :, 1) = loc
        end if
        wstr = '  where:'
        do q = 1, 4
            win(q) = maxloc(allloc(1, q, :), 1) - 1
            wq(:, q) = allloc(:, q, win(q) + 1)
            write(b, '(1x,a,1x,f8.3,1x,f7.3,a,i0,a,f0.1,a,i0,a,i0)') trim(qname(q)), wq(2, q), wq(3, q), &
                ' k', nint(wq(4, q)), ' z', wq(5, q), ' g', nint(wq(6, q)), ' r', win(q)
            wstr = trim(wstr)//' '//trim(b)//merge(' |', '  ', q < 4)
        end do
    end subroutine max_locations

    subroutine elem_lonlat(ee, lo, la)
        ! element centre in degrees: vertex mean with the longitudes unwrapped at the cyclic seam
        integer,           intent(in)  :: ee
        real(kind=real64), intent(out) :: lo, la
        real(kind=WP) :: d, l1
        integer :: j, nv
        nv = mesh%elem2D_nnodes(ee)
        l1 = real(mesh%coord_nod2D(1, mesh%elem2D_nodes(1, ee)), WP)
        lo = 0.0_real64; la = 0.0_real64
        do j = 1, nv
            d = real(mesh%coord_nod2D(1, mesh%elem2D_nodes(j, ee)), WP) - l1
            call trim_cyclic(d)
            lo = lo + real(l1 + d, real64)
            la = la + real(mesh%coord_nod2D(2, mesh%elem2D_nodes(j, ee)), real64)
        end do
        lo = lo/real(nv, real64)/rad; la = la/real(nv, real64)/rad
        if (lo < 0.0_real64) lo = lo + real(cyclic_deg, real64)
        if (lo >= real(cyclic_deg, real64)) lo = lo - real(cyclic_deg, real64)
    end subroutine elem_lonlat

    subroutine dump_columns(step, win, wq)
        ! FESOM3_CHANNEL_DUMP_FROM: the rank that holds a maximum writes that point's column to
        ! <run>/dump_columns_r<rank>.txt: for |u|,|v| the element (u, v, helem per level and eta at
        ! its vertices), for |w| and cfl_z the node (w, cfl_z, N^2 on interfaces; T, hnode, uvnode on
        ! layers; eta). Debugging aid; reads the state only.
        integer,           intent(in) :: step, win(4)
        real(kind=real64), intent(in) :: wq(6, 4)
        integer :: q, ee, nn, kk, j, gid
        character(len=4), parameter :: qname(4) = ['uv  ', 'eta ', 'w   ', 'cflz']
        do q = 1, 4
            if (q == 2 .or. win(q) /= partit%mype) cycle
            gid = nint(wq(6, q))
            call open_dump()
            write(dump_unit, '(a,i0,a,i4.4,a,i3.3,a,i5.5,a,a,a,es12.5,a,f8.3,1x,f7.3,a,i0,a,i0)') &
                '# step ', step, ' clock ', yearnew, '.', daynew, '.', int(timenew), '  max ', trim(qname(q)), &
                ' = ', wq(1, q), '  at ', wq(2, q), wq(3, q), '  level ', nint(wq(4, q)), '  global id ', gid
            if (q == 1) then
                ee = findloc(partit%myList_elem2D(1:nElemO), gid, 1)
                write(dump_unit, '(a,4(1x,i0))') '# vertices (global):', &
                    (partit%myList_nod2D(mesh%elem2D_nodes(j, ee)), j = 1, mesh%elem2D_nnodes(ee))
                write(dump_unit, '(a,4(1x,es12.5))') '# eta at the vertices:', &
                    (dyn%eta_n(mesh%elem2D_nodes(j, ee)), j = 1, mesh%elem2D_nnodes(ee))
                write(dump_unit, '(a)') '#  k        Z            u            v        helem'
                do kk = mesh%ulevels(ee), mesh%nlevels(ee) - 1
                    write(dump_unit, '(i4,4(1x,es12.5))') kk, mesh%Z(kk), dyn%uv(1, kk, ee), dyn%uv(2, kk, ee), &
                        mesh%helem(kk, ee)
                end do
            else
                nn = findloc(partit%myList_nod2D(1:nNodO), gid, 1)
                write(dump_unit, '(a,es12.5,a,i0,a,i0)') '# eta ', dyn%eta_n(nn), '  levels ', &
                    mesh%ulevels_nod2D(nn), '..', mesh%nlevels_nod2D(nn)
                write(dump_unit, '(a)') '#  k     zbar         w        cfl_z         N2            T        hnode' // &
                    '      uvnode_u     uvnode_v'
                do kk = mesh%ulevels_nod2D(nn), mesh%nlevels_nod2D(nn) - 1
                    write(dump_unit, '(i4,8(1x,es12.5))') kk, mesh%zbar(kk), dyn%w(kk, nn), dyn%cfl_z(kk, nn), &
                        dyn%work%bvfreq(kk, nn), tracers%data(1)%values(kk, nn), mesh%hnode(kk, nn), &
                        dyn%uvnode(1, kk, nn), dyn%uvnode(2, kk, nn)
                end do
                kk = mesh%nlevels_nod2D(nn)
                write(dump_unit, '(i4,4(1x,es12.5))') kk, mesh%zbar(kk), dyn%w(kk, nn), dyn%cfl_z(kk, nn), &
                    dyn%work%bvfreq(kk, nn)
            end if
            flush(dump_unit)
        end do
    end subroutine dump_columns

    subroutine open_dump()
        ! the per-rank dump file, opened once per launch (status replace)
        if (.not. dump_open) then
            open(newunit=dump_unit, file=trim(run_dir)//'/dump_columns_r'//istr(partit%mype)//'.txt', &
                 status='replace', action='write')
            dump_open = .true.
        end if
    end subroutine open_dump

    subroutine edge_jumps(jstr)
        ! The largest element-to-element velocity jump |du| across an interior edge and the
        ! largest edge number of the option-7 coefficient, D = max(gamma0, gamma1|du|, gamma2|du|^2)*dt/len
        ! (len = sqrt(A1 + A2) as in visc_filt_bidiff; the coefficient BEFORE any FESOM3_VISC_CAP), with
        ! where each sits: edge midpoint lon lat, level, the two elements' global ids, rank. Edges as
        ! visc_filt_bidiff loops them (owned + halo, interior only); ties go to the lowest rank.
        ! jstr: text rank 0 appends to the diagnostics line (no '=', so read_diag ignores it).
        character(len=*), intent(out) :: jstr
        integer :: nNO, nNL, nEO, nEL, nLO, nLL, nLF, ed, el(2), nz, q, w, ier, n1, n2, eq(2)
        real(kind=WP) :: u1, v1, du, len, dd, d
        real(kind=real64) :: loc(7, 2), allloc(7, 2, partit%npes), lo, la
        character(len=160) :: b
        character(len=2), parameter :: qn(2) = ['du', 'D ']
        call local_dims(mesh, partit, nNO, nNL, nEO, nEL, nLO, nLL, nLF)
        loc = -1.0_real64
        eq = 0
        do ed = 1, nEL
            if (partit%npes > 1) then
                if (partit%myList_edge2D(ed) > mesh%edge2D_in) cycle
            else
                if (ed > mesh%edge2D_in) cycle
            end if
            el  = mesh%edge_tri(:, ed)
            len = sqrt(mesh%elem_area(el(1)) + mesh%elem_area(el(2)))
            do nz = maxval(mesh%ulevels(el)), minval(mesh%nlevels(el)) - 1
                u1 = dyn%uv(1, nz, el(1)) - dyn%uv(1, nz, el(2))
                v1 = dyn%uv(2, nz, el(1)) - dyn%uv(2, nz, el(2))
                du = sqrt(u1*u1 + v1*v1)
                dd = max(dyn%visc_gamma0, max(dyn%visc_gamma1*du, dyn%visc_gamma2*du*du))*dt/len
                if (du > loc(1, 1)) then
                    loc(1, 1) = du; loc(4, 1) = nz; loc(7, 1) = dd; eq(1) = ed
                end if
                if (dd > loc(1, 2)) then
                    loc(1, 2) = dd; loc(4, 2) = nz; loc(7, 2) = du; eq(2) = ed
                end if
            end do
        end do
        do q = 1, 2
            if (eq(q) == 0) cycle
            ed = eq(q); el = mesh%edge_tri(:, ed)
            n1 = mesh%edges(1, ed); n2 = mesh%edges(2, ed)
            d = real(mesh%coord_nod2D(1, n2) - mesh%coord_nod2D(1, n1), WP)
            call trim_cyclic(d)
            lo = (real(mesh%coord_nod2D(1, n1), real64) + 0.5_real64*real(d, real64))/rad
            la = 0.5_real64*real(mesh%coord_nod2D(2, n1) + mesh%coord_nod2D(2, n2), real64)/rad
            if (lo < 0.0_real64) lo = lo + real(cyclic_deg, real64)
            if (lo >= real(cyclic_deg, real64)) lo = lo - real(cyclic_deg, real64)
            loc(2, q) = lo; loc(3, q) = la
            loc(5, q) = real(partit%myList_elem2D(el(1)), real64)
            loc(6, q) = real(partit%myList_elem2D(el(2)), real64)
        end do
        if (partit%npes > 1) then
            call MPI_Allgather(loc, 14, MPI_DOUBLE_PRECISION, allloc, 14, MPI_DOUBLE_PRECISION, &
                               partit%MPI_COMM_FESOM, ier)
        else
            allloc(:, :, 1) = loc
        end if
        jstr = ''
        do q = 1, 2
            w = maxloc(allloc(1, q, :), 1)
            write(b, '(a,a,1x,es11.4,1x,f8.3,1x,f7.3,a,i0,a,i0,a,i0,a,i0,a,a,1x,es10.3)') '  | ', trim(qn(q)), &
                allloc(1, q, w), allloc(2, q, w), allloc(3, q, w), ' k', nint(allloc(4, q, w)), &
                ' e', nint(allloc(5, q, w)), '/', nint(allloc(6, q, w)), ' r', w - 1, '  (', &
                trim(merge('D ', 'du', q == 1)), allloc(7, q, w)
            jstr = trim(jstr)//trim(b)//')'
        end do
    end subroutine edge_jumps

    subroutine dump_fixed(step)
        ! FESOM3_CHANNEL_DUMP_GID: every diagnostics call from FESOM3_CHANNEL_DUMP_FROM on, the rank
        ! that owns node <node gid> writes its column (as dump_columns), and every rank that owns
        ! element <element gid> writes u, v of the element and of its edge neighbours on the top 8
        ! levels, with |du| and D (edge_jumps) per edge. Reads the state only.
        integer, intent(in) :: step
        integer :: nn, ee, kk, j, nv, nb(4)
        real(kind=WP) :: u1, v1, du, dd, len
        if (dump_gnode > 0) then
            nn = findloc(partit%myList_nod2D(1:nNodO), dump_gnode, 1)
            if (nn > 0) then
                call open_dump()
                write(dump_unit, '(a,i0,a,i4.4,a,i3.3,a,i5.5,a,i0,a,f8.3,1x,f7.3,a,es12.5)') '# step ', step, &
                    ' clock ', yearnew, '.', daynew, '.', int(timenew), '  node g', dump_gnode, '  at ', &
                    real(mesh%coord_nod2D(1, nn), real64)/rad, real(mesh%coord_nod2D(2, nn), real64)/rad, &
                    '  eta ', dyn%eta_n(nn)
                write(dump_unit, '(a)') '#  k     zbar         w        cfl_z         N2            T        hnode' // &
                    '      uvnode_u     uvnode_v'
                do kk = mesh%ulevels_nod2D(nn), mesh%nlevels_nod2D(nn) - 1
                    write(dump_unit, '(i4,8(1x,es12.5))') kk, mesh%zbar(kk), dyn%w(kk, nn), dyn%cfl_z(kk, nn), &
                        dyn%work%bvfreq(kk, nn), tracers%data(1)%values(kk, nn), mesh%hnode(kk, nn), &
                        dyn%uvnode(1, kk, nn), dyn%uvnode(2, kk, nn)
                end do
                flush(dump_unit)
            end if
        end if
        if (dump_gelem > 0) then
            ee = findloc(partit%myList_elem2D(1:nElemO), dump_gelem, 1)
            if (ee > 0) then
                call open_dump()
                nv = mesh%elem2D_nnodes(ee)
                nb = ee
                nb(1:nv) = mesh%elem_neighbors(1:nv, ee)
                write(dump_unit, '(a,i0,a,i4.4,a,i3.3,a,i5.5,a,i0,a)', advance='no') '# step ', step, ' clock ', &
                    yearnew, '.', daynew, '.', int(timenew), '  element g', dump_gelem, '  neighbours'
                do j = 1, nv
                    if (nb(j) == ee .or. nb(j) < 1 .or. nb(j) > size(dyn%uv, 3)) then
                        write(dump_unit, '(a)', advance='no') ' none'
                    else
                        write(dump_unit, '(1x,i0)', advance='no') partit%myList_elem2D(nb(j))
                    end if
                end do
                write(dump_unit, '(a)') ''
                write(dump_unit, '(a)') '#  k    u_e          v_e         | per neighbour: u  v  |du|  D'
                do kk = mesh%ulevels(ee), min(mesh%nlevels(ee) - 1, mesh%ulevels(ee) + 7)
                    write(dump_unit, '(i4,2(1x,es12.5))', advance='no') kk, dyn%uv(1, kk, ee), dyn%uv(2, kk, ee)
                    do j = 1, nv
                        if (nb(j) == ee .or. nb(j) < 1 .or. nb(j) > size(dyn%uv, 3)) cycle
                        if (kk >= mesh%nlevels(nb(j)) .or. kk < mesh%ulevels(nb(j))) cycle
                        len = sqrt(mesh%elem_area(ee) + mesh%elem_area(nb(j)))
                        u1 = dyn%uv(1, kk, ee) - dyn%uv(1, kk, nb(j))
                        v1 = dyn%uv(2, kk, ee) - dyn%uv(2, kk, nb(j))
                        du = sqrt(u1*u1 + v1*v1)
                        dd = max(dyn%visc_gamma0, max(dyn%visc_gamma1*du, dyn%visc_gamma2*du*du))*dt/len
                        write(dump_unit, '(a,4(1x,es11.4))', advance='no') ' |', dyn%uv(1, kk, nb(j)), &
                            dyn%uv(2, kk, nb(j)), du, dd
                    end do
                    write(dump_unit, '(a)') ''
                end do
                flush(dump_unit)
            end if
        end if
    end subroutine dump_fixed

end program fesom_channel
