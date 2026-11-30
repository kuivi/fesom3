program test_eos_linear
    ! The linear equation of state (mod_param_phys eos_linear, eos_alpha, eos_beta, eos_tref,
    ! eos_sref; the dispatch in oce_pressure_bv):
    !     rho - density_0 = density_0*(-eos_alpha*(T - eos_tref) + eos_beta*(S - eos_sref))
    ! On the analytic mixed patch (generate_mixed_patch: jittered quads + triangle pairs,
    ! cartesian geometry, its own 1-rank partition) with stretched flat levels, linfs, full
    ! cells. Expected values come from the formula above written out here, not from the module.
    !   E1 column, T (and S) linear in z, horizontally uniform; beta = 0 and beta /= 0, N^2
    !      splines off and on: density_m_rho0 (= the local rho the hydrostatic integral uses),
    !      hpressure (the half-layer sum of the analytic rho), N^2 raw and smoothed
    !      (= g*(alpha*dT/dz - beta*dS/dz)) and the KPP dbsfc, to roundoff
    !   E2 beta = 0: a different, non-uniform S changes no output bit (splines off and on)
    !   E3 unstable column (T increasing downward): N^2 = g*alpha*dT/dz < 0 at every level,
    !      raw and smoothed, splines off and on
    !   E4 T, S linear in (x, y) (+ z): the linfs full-cell PGF from hpressure equals
    !      -g*Z*(-alpha*dT/dx + beta*dS/dx) (and y), beta = 0 and beta /= 0
    !   E5 sw_alpha_beta (every node and level) and sw_alpha_beta_point return exactly
    !      (eos_alpha, eos_beta)
    !   E6 curved column (T, and S with beta /= 0, quadratic in z): splines off -> the two-point
    !      N^2 (closed form), splines on -> the natural cubic spline N^2 at the interfaces,
    !      computed here with the second-derivative form of the spline (the module uses the
    !      knot-slope form). The two differ by a printed margin, so a bypassed spline overwrite
    !      (or a spline that ignores N2_splines) fails. Precondition: the module's monotonicity
    !      limiter is inactive on this profile (checked from the test's own knot slopes).
    !   E7 horizontally varying stratification (dT/dz differs per column): bvfreq_raw = the
    !      unsmoothed analytic N^2 of each column (splines off and on); the smoothed bvfreq
    !      differs from it by a printed margin and stays inside the range of the raw values (a
    !      positive-weight average). A raw copy taken after the smoother, or no smoothing, fails.
    ! Teeth: every check runs once more with eos_linear = .false. (the Jackett-McDougall path,
    ! the code before the linear branch) and must fail there by a wide margin.
    use test_util,         only: check, finish
    use mod_precision,     only: WP, MP
    use mod_constants,     only: r_earth, g, density_0
    use mod_mesh,          only: t_mesh
    use mod_partit,        only: t_partit
    use mod_partitioning,  only: par_init
    use mod_param_phys,    only: eos_linear, eos_alpha, eos_beta, eos_tref, eos_sref, &
                                 N2_splines, N2smth_h
    use mod_mesh_analytic, only: generate_mixed_patch
    use oce_pgf,           only: pressure_force_4_linfs_fullcell
    use oce_pressure_bv,   only: pressure_bv, sw_alpha_beta, sw_alpha_beta_point
    implicit none

    ! EOS parameters of the test (not the module defaults, so a branch that ignores them fails)
    real(kind=WP), parameter :: A_T = 1.7e-4_WP, B_T = 7.6e-4_WP     ! 1/K, 1/psu
    real(kind=WP), parameter :: TREF_T = 10.0_WP, SREF_T = 34.0_WP    ! C, psu
    ! column profiles
    real(kind=WP), parameter :: T0 = 20.0_WP, TZ = 8.0e-3_WP          ! stable: T falls downward
    real(kind=WP), parameter :: TZ_UNST = -4.0e-3_WP                  ! unstable: T rises downward
    real(kind=WP), parameter :: S0 = 35.0_WP, SZ = -1.0e-3_WP         ! S rises downward (stable)
    ! E4 horizontal gradients [K/m, psu/m]
    real(kind=WP), parameter :: TX = 2.0e-5_WP, TY = -1.0e-5_WP, SX = -1.0e-5_WP, SY = 3.0e-5_WP
    real(kind=WP), parameter :: TOL = 1.0e-12_WP      ! relative, to roundoff (measured <= 7.4e-14)
    ! E4: the PGF is the horizontal difference of hpressure across one element, ~500x smaller
    ! than hpressure itself on this patch, so its roundoff relative to the PGF is that much
    ! larger (measured 4.8e-13 with Intel -O3); 1e-10 keeps the margin on other compilers and
    ! is still 5e8 below the JM-path error.
    real(kind=WP), parameter :: TOL_PGF = 1.0e-10_WP
    real(kind=WP), parameter :: TEETH = 1.0e-3_WP     ! relative error the JM path must exceed
    ! E6 curvature [K/m^2, psu/m^2]: dT/dz = TZ + 2*TZZ*z stays > 0 (3.5e-3 at the bottom), dS/dz < 0
    real(kind=WP), parameter :: TZZ = 3.0e-6_WP, SZZ = -3.0e-7_WP
    ! E6/E7: the margin the compared paths must differ by (relative to max |N^2|)
    real(kind=WP), parameter :: MARGIN_MIN = 1.0e-4_WP

    integer, parameter :: NL = 13                      ! 12 layers, 10 m at the top, x1.3 per layer
    type(t_partit) :: partit, p
    type(t_mesh)   :: m
    integer        :: mype, nod, k
    real(kind=WP), allocatable :: x(:), y(:), rref(:,:)
    real(kind=WP), allocatable :: rho(:,:), hp(:,:), bv(:,:), bvr(:,:), db(:,:)
    real(kind=WP) :: dz(NL-1), depth, err, bet, e_off, e_on, margin
    logical :: sp, lim_ok, in_range

    call par_init(partit)
    mype = partit%mype
    if (partit%npes /= 1) then
        if (mype == 0) write(*,'(a)') 'test_eos_linear: runs at 1 rank only'
        call check(.false., 'test_eos_linear needs np = 1', mype)
        call finish(partit, 'test_eos_linear')
    end if

    ! the patch, then stretched flat levels (bottom at nl everywhere) and the linfs ALE arrays
    depth = 0.0_WP
    do k = 1, NL-1
        dz(k) = 10.0_WP*1.3_WP**(k-1)
        depth = depth + dz(k)
    end do
    call generate_mixed_patch(m, p, nx=13, ny=11, nl=NL, Lx=12000.0_WP, Ly=10000.0_WP, max_depth=depth)
    m%zbar(1) = 0.0_MP
    do k = 1, NL-1
        m%zbar(k+1) = m%zbar(k) - real(dz(k), MP)
    end do
    m%Z = 0.5_MP*(m%zbar(1:NL-1) + m%zbar(2:NL))
    allocate(m%hnode(NL-1, m%nod2D), m%zbar_3d_n(NL, m%nod2D), m%Z_3d_n(NL-1, m%nod2D))
    do nod = 1, m%nod2D
        m%hnode(:, nod)     = m%zbar(1:NL-1) - m%zbar(2:NL)
        m%zbar_3d_n(:, nod) = m%zbar
        m%Z_3d_n(:, nod)    = m%Z
    end do
    allocate(x(m%nod2D), y(m%nod2D))
    do nod = 1, m%nod2D
        x(nod) = real(m%coord_nod2D(1, nod) - m%coord_nod2D(1, 1), WP)*r_earth
        y(nod) = real(m%coord_nod2D(2, nod) - m%coord_nod2D(2, 1), WP)*r_earth
    end do
    allocate(rref(NL-1, m%nod2D)); rref = density_0
    allocate(rho(NL-1, m%nod2D), hp(NL, m%nod2D), bv(NL, m%nod2D), bvr(NL, m%nod2D), db(NL, m%nod2D))
    N2smth_h = .true.

    !--- the linear EOS ---
    do k = 0, 1
        sp = (k == 1)
        err = e1_column(0.0_WP, sp)
        call check(err <= TOL, 'E1 column, beta = 0, splines '//onoff(sp)//': rho, hpressure, N^2, dbsfc', mype)
        err = e1_column(B_T, sp)
        call check(err <= TOL, 'E1 column, beta /= 0, splines '//onoff(sp)//': rho, hpressure, N^2, dbsfc', mype)
        err = e2_salt_independence(sp)
        call check(err == 0.0_WP, 'E2 beta = 0, splines '//onoff(sp)//': S changes no output bit', mype)
        err = e3_unstable(sp)
        call check(err <= TOL, 'E3 unstable column, splines '//onoff(sp)//': N^2 = g*alpha*dT/dz < 0', mype)
    end do
    err = e4_pgf(0.0_WP)
    call check(err <= TOL_PGF, 'E4 horizontal PGF from hpressure, beta = 0', mype)
    err = e4_pgf(B_T)
    call check(err <= TOL_PGF, 'E4 horizontal PGF from hpressure, beta /= 0', mype)
    err = e5_alpha_beta()
    call check(err == 0.0_WP, 'E5 sw_alpha_beta and sw_alpha_beta_point return (eos_alpha, eos_beta)', mype)
    do k = 0, 1
        bet = merge(B_T, 0.0_WP, k == 1)
        call e6_curved(bet, e_off, e_on, margin, lim_ok)
        call check(lim_ok, 'E6 precondition '//betatag(bet)//': the spline limiter is inactive on the profile', mype)
        call check(e_off <= TOL, 'E6 curved column '//betatag(bet)//', splines off: two-point N^2, raw and smoothed', mype)
        call check(e_on <= TOL, 'E6 curved column '//betatag(bet)//', splines on: spline N^2, raw and smoothed', mype)
        call check(margin > MARGIN_MIN, 'E6 '//betatag(bet)//': spline and two-point N^2 differ (non-vacuous)', mype)
    end do
    do k = 0, 1
        sp = (k == 1)
        call e7_smoothing(sp, e_off, margin, in_range)
        call check(e_off <= TOL, 'E7 varying N^2, splines '//onoff(sp)//': bvfreq_raw = unsmoothed analytic', mype)
        call check(margin > MARGIN_MIN, 'E7 varying N^2, splines '//onoff(sp)//': smoothing changes bvfreq', mype)
        call check(in_range, 'E7 varying N^2, splines '//onoff(sp)//': smoothed bvfreq inside the raw range', mype)
    end do

    !--- teeth: the same checks on the Jackett-McDougall path must fail ---
    if (mype == 0) write(*,'(a)') 'test_eos_linear: teeth (eos_linear = .false.)'
    do k = 0, 1
        sp = (k == 1)
        call check(e1_column(0.0_WP, sp, jm=.true.) > TEETH, 'E1 teeth, beta = 0, splines '//onoff(sp), mype)
        call check(e1_column(B_T, sp, jm=.true.) > TEETH, 'E1 teeth, beta /= 0, splines '//onoff(sp), mype)
        call check(e2_salt_independence(sp, jm=.true.) > TEETH, 'E2 teeth, splines '//onoff(sp), mype)
        call check(e3_unstable(sp, jm=.true.) > TEETH, 'E3 teeth, splines '//onoff(sp), mype)
    end do
    call check(e4_pgf(0.0_WP, jm=.true.) > TEETH, 'E4 teeth, beta = 0', mype)
    call check(e4_pgf(B_T, jm=.true.) > TEETH, 'E4 teeth, beta /= 0', mype)
    call check(e5_alpha_beta(jm=.true.) > TEETH, 'E5 teeth', mype)
    do k = 0, 1
        bet = merge(B_T, 0.0_WP, k == 1)
        call e6_curved(bet, e_off, e_on, margin, lim_ok, jm=.true.)
        call check(e_off > TEETH .and. e_on > TEETH, 'E6 teeth '//betatag(bet), mype)
    end do
    do k = 0, 1
        sp = (k == 1)
        call e7_smoothing(sp, e_off, margin, in_range, jm=.true.)
        call check(e_off > TEETH, 'E7 teeth, splines '//onoff(sp), mype)
    end do

    call finish(partit, 'test_eos_linear')

contains

    character(len=3) function onoff(b)
        logical, intent(in) :: b
        onoff = merge('on ', 'off', b)
    end function onoff

    subroutine set_eos(beta, jm)
        ! the test's linear EOS with this beta; jm = .true. -> eos_linear off (JM path)
        real(kind=WP),     intent(in) :: beta
        logical, optional, intent(in) :: jm
        eos_linear = .true.
        if (present(jm)) eos_linear = .not. jm
        eos_alpha = A_T; eos_beta = beta; eos_tref = TREF_T; eos_sref = SREF_T
    end subroutine set_eos

    real(kind=WP) function rho_ex(t, s, beta)
        ! the analytic linear density anomaly rho - density_0
        real(kind=WP), intent(in) :: t, s, beta
        rho_ex = density_0*(-A_T*(t - TREF_T) + beta*(s - SREF_T))
    end function rho_ex

    subroutine run_pbv(T, S, splines)
        real(kind=WP), intent(in) :: T(:,:), S(:,:)
        logical,       intent(in) :: splines
        N2_splines = splines
        rho = 0.0_WP; hp = 0.0_WP; bv = 0.0_WP; bvr = 0.0_WP; db = 0.0_WP
        call pressure_bv(T, S, rref, m, rho, hp, bv, p, dbsfc=db, bvfreq_raw=bvr)
        N2_splines = .false.
    end subroutine run_pbv

    subroutine column(T, S, tz_, sz_)
        ! horizontally uniform T = T0 + tz_*Z, S = S0 + sz_*Z at the layer centres
        real(kind=WP), allocatable, intent(out) :: T(:,:), S(:,:)
        real(kind=WP), intent(in) :: tz_, sz_
        integer :: n, nz
        allocate(T(NL-1, m%nod2D), S(NL-1, m%nod2D))
        do n = 1, m%nod2D
            do nz = 1, NL-1
                T(nz, n) = T0 + tz_*real(m%Z(nz), WP)
                S(nz, n) = S0 + sz_*real(m%Z(nz), WP)
            end do
        end do
    end subroutine column

    real(kind=WP) function relmax(a, scale)
        real(kind=WP), intent(in) :: a(:,:), scale
        relmax = maxval(abs(a))/scale
    end function relmax

    !===========================================================================
    real(kind=WP) function e1_column(beta, splines, jm) result(emax)
        real(kind=WP),     intent(in) :: beta
        logical,           intent(in) :: splines
        logical, optional, intent(in) :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:)
        real(kind=WP) :: r(NL-1), p_ex(NL-1), n2, d_ex(NL), e(5)
        integer :: nz, n
        call set_eos(beta, jm)
        call column(T, S, TZ, SZ)
        call run_pbv(T, S, splines)
        do nz = 1, NL-1
            r(nz) = rho_ex(T(nz, 1), S(nz, 1), beta)
        end do
        ! hpressure: -Z(1)*rho(1)*g, then half of each adjacent layer (oce_pressure_bv linfs)
        p_ex(1) = -real(m%Z(1), WP)*r(1)*g
        do nz = 2, NL-1
            p_ex(nz) = p_ex(nz-1) + 0.5_WP*g*(r(nz-1)*real(m%hnode(nz-1, 1), WP) + r(nz)*real(m%hnode(nz, 1), WP))
        end do
        ! N^2 = -g/rho0*drho/dz = g*(alpha*dT/dz - beta*dS/dz) at every level (1 and nl copy 2 and nl-1)
        n2 = g*(A_T*TZ - beta*SZ)
        ! KPP: the surface water at depth (no pressure term) minus the local density
        d_ex(1) = 0.0_WP
        do nz = 2, NL-1
            d_ex(nz) = -g*(r(1) - r(nz))/(density_0 + r(nz))
        end do
        d_ex(NL) = d_ex(NL-1)
        e = 0.0_WP
        do n = 1, m%nod2D
            e(1) = max(e(1), maxval(abs(rho(:, n) - r))/maxval(abs(r)))
            e(2) = max(e(2), maxval(abs(hp(1:NL-1, n) - p_ex))/maxval(abs(p_ex)))
            e(3) = max(e(3), maxval(abs(bvr(:, n) - n2))/abs(n2))
            e(4) = max(e(4), maxval(abs(bv(:, n) - n2))/abs(n2))
            e(5) = max(e(5), maxval(abs(db(:, n) - d_ex))/maxval(abs(d_ex)))
        end do
        emax = maxval(e)
        if (mype == 0) write(*,'(a,a,a,a,a,5es10.2)') 'test_eos_linear: E1 beta ', merge('/= 0', '=  0', beta /= 0.0_WP), &
            ' splines ', onoff(splines), ' rel err rho/hp/N2raw/N2/dbsfc', e
    end function e1_column

    !===========================================================================
    real(kind=WP) function e2_salt_independence(splines, jm) result(emax)
        logical,           intent(in) :: splines
        logical, optional, intent(in) :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:), S2(:,:)
        real(kind=WP), allocatable :: rho1(:,:), hp1(:,:), bv1(:,:), bvr1(:,:), db1(:,:)
        integer :: n, nz
        call set_eos(0.0_WP, jm)
        call column(T, S, TZ, 0.0_WP)
        allocate(S2(NL-1, m%nod2D))
        do n = 1, m%nod2D
            do nz = 1, NL-1
                S2(nz, n) = 35.0_WP + 3.0_WP*sin(1.7_WP*real(n, WP) + 0.9_WP*real(nz, WP))
            end do
        end do
        call run_pbv(T, S, splines)
        rho1 = rho; hp1 = hp; bv1 = bv; bvr1 = bvr; db1 = db
        call run_pbv(T, S2, splines)
        emax = max(relmax(rho - rho1, maxval(abs(rho1))), relmax(hp - hp1, maxval(abs(hp1))), &
                   relmax(bv - bv1, maxval(abs(bv1))), relmax(bvr - bvr1, maxval(abs(bvr1))), &
                   relmax(db - db1, maxval(abs(db1))))
        if (mype == 0) write(*,'(a,a,a,es10.2)') 'test_eos_linear: E2 splines ', onoff(splines), &
            ' max rel change of any output', emax
    end function e2_salt_independence

    !===========================================================================
    real(kind=WP) function e3_unstable(splines, jm) result(emax)
        logical,           intent(in) :: splines
        logical, optional, intent(in) :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:)
        real(kind=WP) :: n2
        call set_eos(0.0_WP, jm)
        call column(T, S, TZ_UNST, 0.0_WP)
        call run_pbv(T, S, splines)
        n2 = g*A_T*TZ_UNST
        emax = max(relmax(bvr - n2, abs(n2)), relmax(bv - n2, abs(n2)))
        ! the sign at every level, raw and smoothed (a vacuous pass is impossible: n2 < 0)
        if (.not. (all(bvr < 0.0_WP) .and. all(bv < 0.0_WP))) emax = max(emax, 1.0_WP)
        if (mype == 0) write(*,'(a,a,a,es10.2,a,es12.4)') 'test_eos_linear: E3 splines ', onoff(splines), &
            ' rel err N2raw/N2', emax, '  expected N^2', n2
    end function e3_unstable

    !===========================================================================
    real(kind=WP) function e4_pgf(beta, jm) result(emax)
        real(kind=WP),     intent(in) :: beta
        logical, optional, intent(in) :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:), pgx(:,:), pgy(:,:)
        real(kind=WP) :: ex, ey, scale, e
        integer :: n, nz, el
        call set_eos(beta, jm)
        allocate(T(NL-1, m%nod2D), S(NL-1, m%nod2D))
        do n = 1, m%nod2D
            do nz = 1, NL-1
                T(nz, n) = T0 + TX*x(n) + TY*y(n) + TZ*real(m%Z(nz), WP)
                S(nz, n) = S0 + SX*x(n) + SY*y(n)
            end do
        end do
        call run_pbv(T, S, .false.)
        allocate(pgx(NL-1, m%elem2D), pgy(NL-1, m%elem2D))
        pgx = 0.0_WP; pgy = 0.0_WP
        call pressure_force_4_linfs_fullcell(hp, m, pgx, pgy, p)
        scale = g*abs(real(m%Z(NL-1), WP))*max(abs(-A_T*TX + beta*SX), abs(-A_T*TY + beta*SY))
        e = 0.0_WP
        do el = 1, m%elem2D
            do nz = m%ulevels(el), m%nlevels(el)-1
                ex = -g*real(m%Z(nz), WP)*(-A_T*TX + beta*SX)
                ey = -g*real(m%Z(nz), WP)*(-A_T*TY + beta*SY)
                e  = max(e, abs(pgx(nz, el) - ex), abs(pgy(nz, el) - ey))
            end do
        end do
        emax = e/scale
        if (mype == 0) write(*,'(a,a,a,es10.2)') 'test_eos_linear: E4 beta ', merge('/= 0', '=  0', beta /= 0.0_WP), &
            ' rel err pgf', emax
    end function e4_pgf

    !===========================================================================
    real(kind=WP) function e5_alpha_beta(jm) result(emax)
        logical, optional, intent(in) :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:), swa(:,:), swb(:,:)
        real(kind=WP) :: a, b, tp(3), spt(3), pp(3)
        integer :: i
        call set_eos(B_T, jm)
        call column(T, S, TZ, SZ)
        allocate(swa(NL-1, m%nod2D), swb(NL-1, m%nod2D))
        swa = -1.0_WP; swb = -1.0_WP
        call sw_alpha_beta(T, S, m, swa, swb, p)
        emax = max(relmax(swa - A_T, A_T), relmax(swb - B_T, B_T))
        tp = [20.0_WP, -1.5_WP, 28.0_WP]; spt = [35.0_WP, 30.0_WP, 37.0_WP]; pp = [0.0_WP, 1000.0_WP, 4000.0_WP]
        do i = 1, 3
            call sw_alpha_beta_point(tp(i), spt(i), pp(i), a, b)
            emax = max(emax, abs(a - A_T)/A_T, abs(b - B_T)/B_T)
        end do
        if (mype == 0) write(*,'(a,es10.2)') 'test_eos_linear: E5 max rel deviation of alpha/beta', emax
    end function e5_alpha_beta

    character(len=9) function betatag(b)
        real(kind=WP), intent(in) :: b
        betatag = merge('beta /= 0', 'beta =  0', b /= 0.0_WP)
    end function betatag

    !===========================================================================
    subroutine natural_spline_slope(n, x, q, xi, d, gk)
        ! Natural cubic spline through (x(k), q(k)), k = 1..n, in the second-derivative form:
        !   h(k-1) c2(k-1) + 2 (h(k-1)+h(k)) c2(k) + h(k) c2(k+1) = 6 (delta(k) - delta(k-1)),
        !   c2(1) = c2(n) = 0, solved by Gaussian elimination; then the derivative at xi(k) in
        !   [x(k), x(k+1)] and at the knots (gk). Independent of oce_vert_spline (knot-slope form).
        integer,       intent(in)  :: n
        real(kind=WP), intent(in)  :: x(n), q(n), xi(n-1)
        real(kind=WP), intent(out) :: d(n-1), gk(n)
        real(kind=WP) :: h(n-1), del(n-1), c2(n), a(n,n), r(n), f
        integer :: k, i
        do k = 1, n-1
            h(k) = x(k+1) - x(k); del(k) = (q(k+1) - q(k))/h(k)
        end do
        a = 0.0_WP; r = 0.0_WP
        a(1,1) = 1.0_WP; a(n,n) = 1.0_WP
        do k = 2, n-1
            a(k,k-1) = h(k-1); a(k,k) = 2.0_WP*(h(k-1) + h(k)); a(k,k+1) = h(k)
            r(k) = 6.0_WP*(del(k) - del(k-1))
        end do
        do k = 1, n-1                       ! elimination (no pivoting: diagonally dominant)
            do i = k+1, n
                f = a(i,k)/a(k,k)
                a(i,k:n) = a(i,k:n) - f*a(k,k:n); r(i) = r(i) - f*r(k)
            end do
        end do
        do k = n, 1, -1
            c2(k) = (r(k) - sum(a(k,k+1:n)*c2(k+1:n)))/a(k,k)
        end do
        do k = 1, n-1
            d(k) = -c2(k)*(x(k+1) - xi(k))**2/(2.0_WP*h(k)) + c2(k+1)*(xi(k) - x(k))**2/(2.0_WP*h(k)) &
                   + del(k) - h(k)*(c2(k+1) - c2(k))/6.0_WP
            gk(k) = del(k) - h(k)*(2.0_WP*c2(k) + c2(k+1))/6.0_WP
        end do
        gk(n) = del(n-1) + h(n-1)*(c2(n-1) + 2.0_WP*c2(n))/6.0_WP
    end subroutine natural_spline_slope

    logical function limiter_inactive(n, x, q, gk)
        ! oce_vert_spline's Fritsch-Carlson/Hyman clamp leaves the knot slope gk(k) alone iff
        ! the adjacent secants have one sign, gk has it too, and |gk| <= 3*min |secant|
        integer,       intent(in) :: n
        real(kind=WP), intent(in) :: x(n), q(n), gk(n)
        real(kind=WP) :: dl, dr
        integer :: k
        limiter_inactive = .true.
        do k = 1, n
            dl = (q(max(k,2)) - q(max(k,2)-1))/(x(max(k,2)) - x(max(k,2)-1))
            dr = (q(min(k,n-1)+1) - q(min(k,n-1)))/(x(min(k,n-1)+1) - x(min(k,n-1)))
            if (dl*dr <= 0.0_WP .or. gk(k)*dr <= 0.0_WP .or. &
                abs(gk(k)) > 3.0_WP*min(abs(dl), abs(dr))) limiter_inactive = .false.
        end do
    end function limiter_inactive

    !===========================================================================
    subroutine e6_curved(beta, e_off, e_on, margin, limiter_ok, jm)
        ! quadratic T (and S) in z, horizontally uniform: two-point vs spline N^2
        real(kind=WP),     intent(in)  :: beta
        real(kind=WP),     intent(out) :: e_off, e_on, margin
        logical,           intent(out) :: limiter_ok
        logical, optional, intent(in)  :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:)
        real(kind=WP) :: tp(NL), sp_(NL), xc(NL-1), xi(NL-2), tc(NL-1), sc(NL-1)
        real(kind=WP) :: dtd(NL-2), dsd(NL-2), gt(NL-1), gs(NL-1), z1, z2, scale
        integer :: n, nz
        call set_eos(beta, jm)
        allocate(T(NL-1, m%nod2D), S(NL-1, m%nod2D))
        do nz = 1, NL-1
            z1 = real(m%Z(nz), WP)
            tc(nz) = T0 + TZ*z1 + TZZ*z1**2
            sc(nz) = S0 + SZ*z1 + SZZ*z1**2
            xc(nz) = -z1
        end do
        do n = 1, m%nod2D
            T(:, n) = tc; S(:, n) = sc
        end do
        ! two-point N^2 (closed form of the centre-to-centre difference), levels 2..NL-1
        do nz = 2, NL-1
            z1 = real(m%Z(nz-1), WP); z2 = real(m%Z(nz), WP)
            tp(nz) = g*(A_T*(TZ + TZZ*(z1 + z2)) - beta*(SZ + SZZ*(z1 + z2)))
        end do
        tp(1) = tp(2); tp(NL) = tp(NL-1)
        ! spline N^2 at the interfaces zbar(2..NL-1): g*(beta*dS/dx - alpha*dT/dx), x = depth
        do nz = 1, NL-2
            xi(nz) = -real(m%zbar(nz+1), WP)
        end do
        call natural_spline_slope(NL-1, xc, tc, xi, dtd, gt)
        call natural_spline_slope(NL-1, xc, sc, xi, dsd, gs)
        limiter_ok = limiter_inactive(NL-1, xc, tc, gt)
        if (beta /= 0.0_WP) limiter_ok = limiter_ok .and. limiter_inactive(NL-1, xc, sc, gs)
        do nz = 2, NL-1
            sp_(nz) = g*(beta*dsd(nz-1) - A_T*dtd(nz-1))
        end do
        sp_(1) = sp_(2); sp_(NL) = sp_(NL-1)
        scale = maxval(abs(tp))
        margin = maxval(abs(sp_ - tp))/scale
        call run_pbv(T, S, .false.)
        e_off = 0.0_WP
        do n = 1, m%nod2D
            e_off = max(e_off, maxval(abs(bvr(:, n) - tp)), maxval(abs(bv(:, n) - tp)))
        end do
        e_off = e_off/scale
        call run_pbv(T, S, .true.)
        e_on = 0.0_WP
        do n = 1, m%nod2D
            e_on = max(e_on, maxval(abs(bvr(:, n) - sp_)), maxval(abs(bv(:, n) - sp_)))
        end do
        e_on = e_on/scale
        if (mype == 0) write(*,'(a,a,a,2es10.2,a,es10.2,a,l1)') 'test_eos_linear: E6 ', betatag(beta), &
            ' rel err N2 splines off/on', e_off, e_on, '  margin spline vs two-point', margin, &
            '  limiter inactive ', limiter_ok
    end subroutine e6_curved

    !===========================================================================
    subroutine e7_smoothing(splines, e_raw, margin, in_range, jm)
        ! dT/dz varies from column to column: raw N^2 = g*alpha*dT/dz per column; the smoother
        ! mixes neighbouring columns
        logical,           intent(in)  :: splines
        real(kind=WP),     intent(out) :: e_raw, margin
        logical,           intent(out) :: in_range
        logical, optional, intent(in)  :: jm
        real(kind=WP), allocatable :: T(:,:), S(:,:), n2(:)
        real(kind=WP) :: lo, hi, scale
        integer :: n, nz
        call set_eos(0.0_WP, jm)
        allocate(T(NL-1, m%nod2D), S(NL-1, m%nod2D), n2(m%nod2D))
        do n = 1, m%nod2D
            n2(n) = TZ*(1.0_WP + 0.5_WP*sin(1.7_WP*real(n, WP) + 0.3_WP))   ! dT/dz in [0.5, 1.5]*TZ
            do nz = 1, NL-1
                T(nz, n) = T0 + n2(n)*real(m%Z(nz), WP)
                S(nz, n) = S0
            end do
            n2(n) = g*A_T*n2(n)
        end do
        call run_pbv(T, S, splines)
        scale = maxval(abs(n2))
        e_raw = 0.0_WP; margin = 0.0_WP
        do n = 1, m%nod2D
            e_raw  = max(e_raw, maxval(abs(bvr(:, n) - n2(n))))
            margin = max(margin, maxval(abs(bv(:, n) - bvr(:, n))))
        end do
        e_raw = e_raw/scale; margin = margin/scale
        lo = minval(n2); hi = maxval(n2)
        in_range = all(bv >= lo - TOL*scale) .and. all(bv <= hi + TOL*scale)
        if (mype == 0) write(*,'(a,a,a,es10.2,a,es10.2,a,l1)') 'test_eos_linear: E7 splines ', onoff(splines), &
            ' rel err bvfreq_raw', e_raw, '  margin smoothed vs raw', margin, '  smoothed in raw range ', in_range
    end subroutine e7_smoothing

end program test_eos_linear
