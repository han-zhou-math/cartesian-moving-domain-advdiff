module geometry_mod
  use parameters, only: dp, pi, tupi, hg, zero, one, two, half, nx, ny, npts, xshift, yshift, xmin, ymin, mu, cpi, scc, vco, ylength, ymid
  use grid_types
  use simulation_utils, only: velocityFCN
  use small_solver_mod
  implicit none
  private
  public :: update_geometry_wrapper, getCorrection, compute_correction_on_grid, valatIBpt, evalCx, evalmpoly, apply_fresh_cleared_correction, apply_full_correction

contains

  ! Wrapper to be called by LagrangianGrid%update_geometry or directly
  subroutine update_geometry_wrapper(lag_grid, eul_grid, dt, isel)
    type(LagrangianGrid), intent(inout) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: dt
    integer, intent(in) :: isel
    
    ! 1. Compute periodic cubic geometry
    call compute_boundary_poly(lag_grid)
    
    ! 2. Tagging
    call tag_grid(lag_grid, eul_grid, isel)
    

    
  end subroutine update_geometry_wrapper

  subroutine compute_boundary_poly(lag_grid)
    type(LagrangianGrid), intent(inout) :: lag_grid
    integer :: n, k, km, kp, component, base
    real(dp) :: h, speed, factor(2)
    real(dp), dimension(lag_grid%npts,2) :: points, second
    real(dp), dimension(lag_grid%npts,3) :: rhs
    real(dp), dimension(lag_grid%npts) :: diagonal
    n = lag_grid%npts
    h = tupi/n
    points(:,1) = lag_grid%x
    points(:,2) = lag_grid%y

    ! Periodic cubic interpolation on uniform material labels. Split the
    ! cyclic second-derivative system into a tridiagonal solve + rank-one update.
    do k = 1,n
      km = 1 + modulo(k-2,n)
      kp = 1 + modulo(k,n)
      rhs(k,1:2) = 6*(points(km,:)-2*points(k,:)+points(kp,:))/h**2
    enddo
    rhs(:,3) = 0
    rhs(1,3) = -4
    rhs(n,3) = 1
    diagonal = 4
    diagonal(1) = 8
    diagonal(n) = 4.25_dp
    do k = 2,n
      rhs(k,:) = rhs(k,:) - rhs(k-1,:)/diagonal(k-1)
      diagonal(k) = diagonal(k) - 1/diagonal(k-1)
    enddo
    rhs(n,:) = rhs(n,:)/diagonal(n)
    do k = n-1,1,-1
      rhs(k,:) = (rhs(k,:)-rhs(k+1,:))/diagonal(k)
    enddo
    factor = (rhs(1,1:2)-rhs(n,1:2)/4)/(1+rhs(1,3)-rhs(n,3)/4)
    do k = 1,n
      second(k,:) = rhs(k,1:2) - rhs(k,3)*factor
    enddo
    do k = 1,n
      kp = 1 + modulo(k,n)
      lag_grid%mk(1,k) = (k-1)*h
      do component = 1,2
        base = 2 + 4*(component-1)
        lag_grid%mk(base:base+3,k) = [points(k,component), &
            (points(kp,component)-points(k,component))/h - h*(2*second(k,component)+second(kp,component))/6, &
            second(k,component)/2, (second(kp,component)-second(k,component))/(6*h)]
      enddo
      speed = hypot(lag_grid%mk(3,k),lag_grid%mk(7,k))
      if (speed <= tiny(speed)) error stop "Degenerate spline tangent"
      lag_grid%tangent(k,:) = lag_grid%mk([3,7],k)/speed
      lag_grid%normal(k,:) = [lag_grid%tangent(k,2),-lag_grid%tangent(k,1)]
    enddo
  end subroutine compute_boundary_poly

  subroutine tag_grid(lag_grid, eul_grid, isel)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    integer, intent(in) :: isel
    integer :: i, j, k, kp, nc, nearest, side
    real(dp) :: x, y, a, b, crossings(lag_grid%npts)
    if (isel /= -1) then
      eul_grid%kaio = eul_grid%kaic
      eul_grid%dmapo = eul_grid%dmapc
      eul_grid%chkero = eul_grid%chkerc
      eul_grid%oid = eul_grid%qid
    endif
    eul_grid%idf = -1
    eul_grid%id = 0
    eul_grid%kaic = -1
    eul_grid%dmapc = 0
    do j = 1,eul_grid%ny_grid
      y = eul_grid%y_min + (j-yshift)*eul_grid%dy
      nc = 0
      do k = 1,lag_grid%npts
        kp = 1+modulo(k,lag_grid%npts)
        a = lag_grid%y(k)
        b = lag_grid%y(kp)
        ! Half-open ray rule counts a shared vertex once, skips horizontal edges.
        if ((a > y) .neqv. (b > y)) then
          nc = nc+1
          crossings(nc) = lag_grid%x(k)+(y-a)*(lag_grid%x(kp)-lag_grid%x(k))/(b-a)
        endif
      enddo
      do i = 1,eul_grid%nx_grid
        x = eul_grid%x_min + (i-xshift)*eul_grid%dx
        if (mod(count(crossings(1:nc)>x),2)==1) eul_grid%idf(i,j) = 1
      enddo
    enddo
    do j = 1,eul_grid%ny_grid
      y = eul_grid%y_min + (j-yshift)*eul_grid%dy
      do i = 1,eul_grid%nx_grid
        side = eul_grid%idf(i,j)
        if (all(eul_grid%idf(i-1:i+1,j)==side) .and. all(eul_grid%idf(i,j-1:j+1)==side)) cycle
        if (i==1.or.i==eul_grid%nx_grid.or.j==1.or.j==eul_grid%ny_grid) error stop "Jump stencil touches box boundary"
        x = eul_grid%x_min + (i-xshift)*eul_grid%dx
        nearest = minloc((lag_grid%x-x)**2+(lag_grid%y-y)**2,dim=1)
        eul_grid%id(i,j) = side
        eul_grid%kaic(i,j) = nearest
        eul_grid%dmapc(i,j) = hypot(lag_grid%x(nearest)-x,lag_grid%y(nearest)-y)
      enddo
    enddo
    eul_grid%chkerc = eul_grid%idf
    eul_grid%qid = eul_grid%id
    if (isel == -1) then
      eul_grid%chkero = eul_grid%chkerc
      eul_grid%oid = eul_grid%qid
      eul_grid%kaio = eul_grid%kaic
      eul_grid%dmapo = eul_grid%dmapc
    endif
    eul_grid%idn = eul_grid%chkerc-eul_grid%chkero
    do j = 1,eul_grid%ny_grid
      do i = 1,eul_grid%nx_grid
        if (eul_grid%idn(i,j)==0.or.eul_grid%kaio(i,j)>0) cycle
        x = eul_grid%x_min + (i-xshift)*eul_grid%dx
        y = eul_grid%y_min + (j-yshift)*eul_grid%dy
        eul_grid%kaio(i,j) = minloc((lag_grid%x_old-x)**2+(lag_grid%y_old-y)**2,dim=1)
      enddo
    enddo
  end subroutine tag_grid



  !-----------------------------------------------------------------------------
  ! Ported Routines for Correction Function
  !-----------------------------------------------------------------------------

  function evalmpoly(s, n, mk, idir, icase, info) result(val)
    integer, intent(in) :: n, idir, icase
    real(dp), intent(in) :: s, mk(9,n)
    integer, intent(out) :: info
    integer :: k, base
    real(dp) :: val, u, z, a(4)
    u = modulo(s,tupi)
    k = min(n,1+int(u/(tupi/n)))
    z = u - mk(1,k)
    base = 2 + 4*idir
    a = mk(base:base+3,k)
    info = 0
    select case(icase)
    case(0)
      val = a(1)+z*(a(2)+z*(a(3)+z*a(4)))
    case(1)
      val = a(2)+z*(2*a(3)+3*z*a(4))
    case(2)
      val = 2*a(3)+6*z*a(4)
    case default
      info = 1
      val = 0
    end select
  end function evalmpoly

  function evalCx(cxcoef, i, x0, center) result(val)
     real(dp), dimension(npts,6), intent(in) :: cxcoef
     integer, intent(in) :: i
     real(dp), dimension(2), intent(in) :: x0, center
     real(dp) :: val
     
     real(dp) :: dx, dy, coe(6)
     
     coe = cxcoef(i, :)
     dx = (x0(1) - center(1))
     dy = (x0(2) - center(2))
     
     ! C(x) = r1 + r2*dx + r3*dy + r4*0.5*dx^2 + r5*0.5*dy^2 + r6*dx*dy
     val = coe(1) + coe(2)*dx + coe(3)*dy + 0.5_dp*dx*dx*coe(4) + &
           0.5_dp*dy*dy*coe(5) + dx*dy*coe(6)
  end function evalCx

  subroutine solve2DCauchy(coef, bdy1, phi_bdy1, bdy2, bdy2_nv, psi_bdy2, bdy_pde, rs_pde, xpos, cxn, dt, time, kappa, vx_pde, vy_pde, steady_state)
      real(dp), dimension(6), intent(out) :: coef
      real(dp), dimension(3,2), intent(in) :: bdy1
      real(dp), dimension(2,2), intent(in) :: bdy2, bdy2_nv
      real(dp), dimension(2), intent(in) :: bdy_pde, psi_bdy2, xpos
      real(dp), dimension(3), intent(in) :: phi_bdy1
      real(dp), intent(in) :: rs_pde, cxn, dt, time, kappa
      real(dp), intent(in) :: vx_pde, vy_pde
      logical, intent(in), optional :: steady_state
      
      real(dp) :: mA(6,6), AF(6,6), rA(6), mR(6), mC(6), xx(6), rcond, &
              ferr(1), berr(1), work(24), dx, dy, vx, vy, nx_val, ny_val, h2
      integer :: iwork(6), ipiv(6), info, i, m
      character(1) :: equed
      
      h2 = hg*hg
      
      ! Setup Matrix mA and RHS rA
      ! Rows 1-3: Value at bdy1 points
      do m = 1, 3
        i = m
        dx = (bdy1(i,1)-xpos(1))/hg
        dy = (bdy1(i,2)-xpos(2))/hg
        mA(i,1) = one
        mA(i,2) = dx
        mA(i,3) = dy
        mA(i,4) = half*dx*dx
        mA(i,5) = half*dy*dy
        mA(i,6) = dx*dy
        rA(i) = phi_bdy1(i) ! Correction matches jump [u] on interface
      enddo
      
      ! Rows 4-5: Normal derivative at bdy2 points
      do m = 1,2
        i = m+3
        dx = (bdy2(m,1) - xpos(1))/hg
        dy = (bdy2(m,2) - xpos(2))/hg
        nx_val = bdy2_nv(m,1)
        ny_val = bdy2_nv(m,2)
        mA(i,1) = zero
        mA(i,2) = nx_val
        mA(i,3) = ny_val
        mA(i,4) = dx*nx_val
        mA(i,5) = dy*ny_val
        mA(i,6) = dy*nx_val+dx*ny_val
        rA(i) = psi_bdy2(m)*hg
      enddo
      
      ! Row 6: PDE at bdy_pde -\Delta u + v.grad u + kappa u = f
      i = 6
      vx = vx_pde
      vy = vy_pde
      dx = (bdy_pde(1)-xpos(1))/hg
      dy = (bdy_pde(2)-xpos(2))/hg
      
! now solve for PDE \partial C/\partial t -Lap u + v.grad u + kappa u = f

      if (.not. present(steady_state) .or. .not. steady_state) then
          mA(i,1) = (kappa+1.0_dp/dt)*h2
          mA(i,2) = vx*hg + (kappa+1.0_dp/dt)*h2*dx
          mA(i,3) = vy*hg + (kappa+1.0_dp/dt)*h2*dy
          mA(i,4) = vx*hg*dx + (kappa+1.0_dp/dt)*0.5_dp*h2*dx*dx - one
          mA(i,5) = vy*hg*dy + (kappa+1.0_dp/dt)*0.5_dp*h2*dy*dy - one
          mA(i,6) = vx*hg*dy + vy*hg*dx + (kappa+1.0_dp/dt)*dx*dy*h2
      else
          mA(i,1) = h2 * kappa ! no h2/dt the time dependent term is on the RHS, this is stationary case
          mA(i,2) = vx*hg + h2*kappa*dx ! stationary
          mA(i,3) = vy*hg + h2*kappa*dy ! stationary
          mA(i,4) = -one + vx*hg*dx + h2*kappa*0.5_dp*dx*dx ! stationary
          mA(i,5) = -one + vy*hg*dy + h2*kappa*0.5_dp*dy*dy ! stationary
          mA(i,6) = vx*hg*dy + vy*hg*dx + h2*kappa*dx*dy
          ! RHS for PDE: F + Cxn/dt for dynamic case
          ! rs_pde passed in is fjmp(i) which is F_jump.
          ! cxn is passed.
      endif
      
      if (present(steady_state) .and. steady_state) then
          rA(i) = rs_pde*h2
      else
          ! Time-dependent case: add C^n/dt term to RHS
          ! cxn is the previous correction evaluated at current point
          rA(i) = rs_pde*h2 + cxn*h2/dt
      endif
      
      ! Solve
      call solve_linear_system(6, mA, rA, xx, rcond, info)
                  
      if (info /= 0) then
          stop
      endif
      
      if (rcond < 1.0e-12_dp) then
          print *, 'Warning: solve2DCauchy matrix ill-conditioned. rcond=', rcond
      endif
      
      coef = xx
      coef(2:3) = coef(2:3)/hg
      coef(4:6) = coef(4:6)/h2
      
  end subroutine solve2DCauchy

  subroutine getCorrection(lag_grid, phi, psi, fjmp, dt, time, Cxcoef, Cxcoefo, kappa, pde_velocity_zero, steady_state)
    type(LagrangianGrid), intent(in) :: lag_grid
    real(dp), intent(in) :: phi(lag_grid%npts), psi(lag_grid%npts), fjmp(lag_grid%npts)
    real(dp), intent(in) :: dt, time, kappa
    real(dp), intent(out) :: Cxcoef(lag_grid%npts,6) ! (npts, 6)
    real(dp), intent(in), optional :: Cxcoefo(lag_grid%npts,6) ! (npts, 6)
    logical, intent(in), optional :: pde_velocity_zero
    logical, intent(in), optional :: steady_state
    
    integer :: i, im, ip, info
    real(dp) :: sm, sp, so, sm1, sp1, ds, spar, tmp
    real(dp) :: mA(3,3), pA(3,3), AF(3,3), rA(3), xx(3), mR(3), mC(3), &
            rcond, ferr(1), berr(1), work(12)
    real(dp) :: bdy1_pt(3,2), bdy2_pt(2,2), bdy2_nv(2,2), bdy_pde(2)
    real(dp) :: phi_val(3), psi_val(2), cxn, xt(2), t1, t2
    real(dp) :: vx_pde, vy_pde
    integer :: ipiv(3), iwork(3)
    character(1) :: equed
    
    ds = tupi / real(lag_grid%npts, dp)
    spar = 0.10_dp
    
    do i = 1, lag_grid%npts
        so = scc(i)
        
        ! Determine neighbors and s-values
        if (i == 1) then
            im = lag_grid%npts
            ip = 2
            sm = scc(im)-tupi
            sp = scc(ip)
        elseif (i == lag_grid%npts) then
            im = lag_grid%npts - 1
            ip = 1
            sm = scc(im)
            sp = tupi
        else
            im = i - 1
            ip = i + 1
            sm = scc(im)
            sp = scc(ip)
        endif
        
        ! Collocation points for correction value (bdy1)
        sm1 = so - spar*ds
        sp1 = so + spar*ds
        
        bdy1_pt(1,1) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(1,2) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        bdy1_pt(2,1) = evalmpoly(so, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(2,2) = evalmpoly(so, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        bdy1_pt(3,1) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy1_pt(3,2) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        
        ! Collocation points for normal derivative (bdy2)
        sm1 = so - spar*ds
        sp1 = so + spar*ds
        
        bdy2_pt(1,1) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy2_pt(1,2) = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        t1 = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 0, 1, info) ! x'
        t2 = evalmpoly(sm1, lag_grid%npts, lag_grid%mk, 1, 1, info) ! y'
        ! Convert to Normal (y', -x') normalized
        tmp = sqrt(t1**2._dp + t2**2._dp)
        if (tmp < 1.0e-14_dp) then
            print *, 'Warning: Zero tangent at correction point i=', i, ' sm1=', sm1
            tmp = 1.0_dp  ! Fallback to avoid crash
            stop 'Degenerate geometry in getCorrection'
        endif
        bdy2_nv(1,1) = t2 / tmp
        bdy2_nv(1,2) = -t1 / tmp
        
        bdy2_pt(2,1) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 0, info)
        bdy2_pt(2,2) = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 0, info)
        t1 = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 0, 1, info) ! x'
        t2 = evalmpoly(sp1, lag_grid%npts, lag_grid%mk, 1, 1, info) ! y'
        ! Convert to Normal (y', -x') normalized
        tmp = sqrt(t1**2._dp + t2**2._dp)
        if (tmp < 1.0e-14_dp) then
            print *, 'Warning: Zero tangent at correction point i=', i, ' sp1=', sp1
            tmp = 1.0_dp  ! Fallback to avoid crash
            stop 'Degenerate geometry in getCorrection'
        endif
        bdy2_nv(2,1) = t2 / tmp
        bdy2_nv(2,2) =-t1 / tmp
        
        ! Interpolate psi
        mA(:,1) = one
        mA(1,2) = sm; mA(1,3) = sm*sm
        mA(2,2) = so; mA(2,3) = so*so
        mA(3,2) = sp; mA(3,3) = sp*sp
        
        rA(1) = psi(im); rA(2) = psi(i); rA(3) = psi(ip)
        pA = mA
        
        call solve_linear_system(3, pA, rA, xx, rcond, info)
            
        if (info /= 0) then
            print *, ' getCorrection failed (psi) at i=', i
            stop
        endif
        
        psi_val(1) = xx(1) + xx(2)*sm1 + xx(3)*sm1*sm1
        psi_val(2) = xx(1) + xx(2)*sp1 + xx(3)*sp1*sp1
        
        ! Interpolate phi
        rA(1) = phi(im); rA(2) = phi(i); rA(3) = phi(ip)
        pA = mA
        
        call solve_linear_system(3, pA, rA, xx, rcond, info)
            
        if (info /= 0) then
            print *, ' getCorrection failed (phi) at i=', i
            stop
        endif
        
        phi_val(1) = xx(1) + xx(2)*sm1 + xx(3)*sm1*sm1
        phi_val(2) = xx(1) + xx(2)*so  + xx(3)*so*so
        phi_val(3) = xx(1) + xx(2)*sp1 + xx(3)*sp1*sp1
        
        ! Setup bdy_pde and cxn
        bdy_pde(1) = bdy1_pt(2,1)
        bdy_pde(2) = bdy1_pt(2,2)
        
        cxn = 0.0_dp
        if (present(Cxcoefo)) then
             xt(1) = lag_grid%x_old(i) ! Using old x
             xt(2) = lag_grid%y_old(i)
             ! Evaluate previous correction at current location
             ! Note: evalCx expects coefficients, index, target point, and center
             ! Here center is xt (lag_grid%x(i), lag_grid%y(i))
             ! bdy_pde is the target point
             cxn = evalCx(Cxcoefo, i, bdy_pde, xt)
        endif
        
        if (present(pde_velocity_zero) .and. pde_velocity_zero) then
            vx_pde = 0.0_dp
            vy_pde = 0.0_dp
        else
            call velocityFCN(vx_pde, bdy_pde(1), bdy_pde(2), time, 0, vco, ylength, ymid)
            call velocityFCN(vy_pde, bdy_pde(1), bdy_pde(2), time, 1, vco, ylength, ymid)
        endif

        call solve2DCauchy(Cxcoef(i,:), bdy1_pt, phi_val, bdy2_pt, bdy2_nv, psi_val, bdy_pde, &
                fjmp(i), bdy_pde, cxn, dt, time, kappa, vx_pde, vy_pde, steady_state)
        
        ! DEBUG: Print info for point 400 (top of circle, y nonzero)
!        if (i == 400) then
!            print '(1x, A)', "  DEBUG getCorrection (i=1):"
!            print '(1x, A, 3F10.4)', "    phi_val(1:3)=", phi_val
!            print '(1x, A, 2F10.4)', "    psi_val(1:2)=", psi_val
!            print '(1x, A, F10.4)', "    fjmp=", fjmp(i)
!            print '(1x, A, 6F10.4)', "    Cxcoef=", Cxcoef(i,:)
!            print '(1x, A, 2F10.4)', "    center (x,y)=", bdy_pde(1), bdy_pde(2)
!        endif
                
    enddo
    return
  end subroutine getCorrection

  subroutine compute_correction_on_grid(lag_grid, eul_grid, Cxcoef)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: Cxcoef(lag_grid%npts,6)
    
    integer :: i, j, k
    real(dp) :: x, y, xt(2), center(2)
    
    eul_grid%crc = 0.0_dp
    
    ! Loop over Eulerian grid
    do j = 1, eul_grid%ny_grid
        do i = 1, eul_grid%nx_grid
            ! Only compute correction for irregular cells: id = +1 (interior irregular) or id = -1 (exterior irregular)
            if (eul_grid%id(i,j) == 1 .or. eul_grid%id(i,j) == -1) then
                k = eul_grid%kaic(i, j)
                if (k > 0 .and. k <= lag_grid%npts) then
                    xt(1) = eul_grid%x_min + (real(i, dp) - xshift) * eul_grid%dx
                    xt(2) = eul_grid%y_min + (real(j, dp) - yshift) * eul_grid%dy
                    center(1) = lag_grid%x(k)
                    center(2) = lag_grid%y(k)
                    eul_grid%crc(i, j) = evalCx(Cxcoef, k, xt, center)
                else 
                    print *, 'Warning: Invalid kaic at i=', i, ' j=', j, ' kaic=', eul_grid%kaic(i, j)
                    stop
                endif
            endif
        enddo
    enddo
  end subroutine compute_correction_on_grid

  subroutine apply_fresh_cleared_correction(lag_grid, eul_grid, Cxcoefo, field, iside, steady_state, dt)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    real(dp), intent(in) :: Cxcoefo(lag_grid%npts,6), dt
    real(dp), intent(inout) :: field(eul_grid%nx_grid,eul_grid%ny_grid)
    integer, intent(in) :: iside
    logical, intent(in) :: steady_state
    integer :: i, j, k
    real(dp) :: point(2), center(2)
    if (steady_state) return
    do j = 1,eul_grid%ny_grid
      do i = 1,eul_grid%nx_grid
        if (eul_grid%idn(i,j)==0) cycle
        k = eul_grid%kaio(i,j)
        point = [eul_grid%x_min+(i-xshift)*eul_grid%dx,eul_grid%y_min+(j-yshift)*eul_grid%dy]
        center = [lag_grid%x_old(k),lag_grid%y_old(k)]
        ! Convert the previous value at this fixed center to the current branch.
        field(i,j) = field(i,j) + (eul_grid%idn(i,j)/2)*evalCx(Cxcoefo,k,point,center)/dt
      enddo
    enddo
  end subroutine apply_fresh_cleared_correction

  subroutine apply_full_correction(lag_grid, eul_grid, Cxcoef, Cxcoefo, iside, steady_state, dt)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(inout) :: eul_grid
    real(dp), intent(in) :: Cxcoef(lag_grid%npts, 6)
    real(dp), intent(in), optional :: Cxcoefo(lag_grid%npts, 6)
    integer, intent(in), optional :: iside
    logical, intent(in), optional :: steady_state
    real(dp), intent(in), optional :: dt
    
    integer :: iside_val
    logical :: steady_val
    real(dp) :: dt_val

    if (present(iside)) then
       iside_val = iside
    else
       iside_val = -1 ! Default standard
    endif

    if (present(steady_state)) then
        steady_val = steady_state
    else
        steady_val = .true.
    endif
    
    if (present(dt)) then
        dt_val = dt
    else
        dt_val = 1.0_dp
    endif
    
    ! 1. Compute correction at irregular points (current geometry)
    !    This populates eul_grid%crc
    call compute_correction_on_grid(lag_grid, eul_grid, Cxcoef)
    
    ! NOTE: Freshly cleared correction is NOT applied here.
    ! It should be applied to f_grid (RHS) in compute_H, not to crc.
    
  end subroutine apply_full_correction

  subroutine valatIBpt(avec, ib, cxcoef, lag_grid, eul_grid, cfield, iside)
    type(LagrangianGrid), intent(in) :: lag_grid
    type(EulerianGrid), intent(in) :: eul_grid
    integer, intent(in) :: ib, iside
    real(dp), intent(in) :: cxcoef(lag_grid%npts,6), cfield(-1:,-1:)
    real(dp), intent(out) :: avec(6)
    integer :: i, j, sx, sy, m, ii(6), jj(6)
    real(dp) :: x, y, dx, dy, h, v(6), gx, gy, gxx, gyy, gxy, point(2)
    h = eul_grid%dx
    x = lag_grid%x(ib)
    y = lag_grid%y(ib)
    i = nint((x-eul_grid%x_min)/h+xshift)
    j = nint((y-eul_grid%y_min)/h+yshift)
    if (i<2.or.i>=eul_grid%nx_grid.or.j<2.or.j>=eul_grid%ny_grid) error stop "Trace stencil outside box"
    dx = x-(eul_grid%x_min+(i-xshift)*h)
    dy = y-(eul_grid%y_min+(j-yshift)*h)
    sx = int(sign(1.0_dp,dx))
    sy = int(sign(1.0_dp,dy))
    ! The four axial neighbors, center and one diagonal are unisolvent for P2.
    ii = [i,i+1,i-1,i,i,i+sx]
    jj = [j,j,j,j+1,j-1,j+sy]
    do m = 1,6
      v(m) = cfield(ii(m),jj(m))
      if (eul_grid%idf(ii(m),jj(m)) == iside) cycle
      point = [eul_grid%x_min+(ii(m)-xshift)*h,eul_grid%y_min+(jj(m)-yshift)*h]
      v(m) = v(m) + iside*evalCx(cxcoef,ib,point,[x,y])
    enddo
    gx  = (v(2)-v(3))/(2*h)
    gy  = (v(4)-v(5))/(2*h)
    gxx = (v(2)-2*v(1)+v(3))/h**2
    gyy = (v(4)-2*v(1)+v(5))/h**2
    gxy = (v(6)-merge(v(2),v(3),sx>0)-merge(v(4),v(5),sy>0)+v(1))/(sx*sy*h**2)
    avec = [v(1)+gx*dx+gy*dy+(gxx*dx**2+gyy*dy**2)/2+gxy*dx*dy, &
            gx+gxx*dx+gxy*dy, gy+gyy*dy+gxy*dx, gxx, gyy, gxy]
  end subroutine valatIBpt

end module geometry_mod
