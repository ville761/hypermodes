!Copyright (C) 2012 Ville Uski and Alexander Strohmaier

    !This program is free software: you can redistribute it and/or modify
    !it under the terms of the GNU General Public License as published by
    !the Free Software Foundation, either version 3 of the License, or
    !(at your option) any later version.

    !This program is distributed in the hope that it will be useful,
    !but WITHOUT ANY WARRANTY; without even the implied warranty of
    !MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    !GNU General Public License for more details.

    !You should have received a copy of the GNU General Public License
    !along with this program.  If not, see <http://www.gnu.org/licenses/>.


module basis
  ! Module for generating the basis functions.
  ! These are given as functions of r and t, where r = sinh(rho).  (rho,t) are
  ! the Fermi coordinates of a point z on the hyperbolic plane.
  use params
  implicit none

  private
  public :: fz, fz_both, fz_both_real, rfun1, rfun_both_sorted

  contains

  subroutine fz(iflag,ell,lam,N,r,t,rtol,atol,f,dfr,dft,dfrt)
    ! calculate the basis functions and their derivatives
    ! lambda = lam, m = -N,...,N at points z = (r,t) given
    ! in fermi coordinates (r = sinh(rho)) on the hyperbolic plane
    ! iflag sets the boundary conditions for
    ! the r variable at r = 0.
    ! ell is the length of the 'bottom' of the cylinder, i.e., the
    ! length of one of the boundaries of the Y-piece.
    use util, only : sort
    integer, intent(in) :: iflag
    real(WP), intent(in) :: lam,ell,rtol,atol
    integer, intent(in) :: N
    real(WP), dimension(:), intent(in) :: r,t
    complex(WP), dimension(:,:), intent(out) :: f,dfr,dft
    complex(WP), dimension(:,:), intent(out), optional :: dfrt ! the cross-derivative optional

    real(WP), dimension(:), allocatable :: rs,theta,p0,dp0,p1,dp1,p,dp
    integer, dimension(:), allocatable :: ix
    logical, dimension(:), allocatable :: is_neg
    complex(WP), dimension(:), allocatable :: em
    real(WP) :: freq
    integer :: m,nz,i,ierr_any,ierr_loc
    logical :: want_dfrt

    if(N < 0 .or. ell <= zero .or. rtol <= zero .or. atol < zero) then
      call fatal_error('Error in fz: Invalid input parameters.')
    end if
    nz = size(r)
    if(size(t) /= nz .or. &
      size(f,1) /= nz .or. size(dfr,1) /= nz .or. size(dft,1) /= nz .or. &
      size(f,2) /= 2*N+1 .or. size(dfr,2) /= 2*N+1 .or. &
      size(dft,2) /= 2*N+1) then
      call fatal_error('Error in fz: Wrong dimensions.')
    end if
    want_dfrt = present(dfrt)
    if(want_dfrt) then
      if(size(dfrt,1) /= nz .or. size(dfrt,2) /= 2*N+1) then
        call fatal_error('Error in fz: Wrong dimensions.')
      end if
    end if

    allocate(rs(nz),ix(nz),theta(nz),is_neg(nz))
    call sort(abs(r),rs,ix)
    theta = twopi*t/ell
    is_neg = (r < zero)
    ierr_any = 0

!$omp parallel do default(shared) private(m,i,p0,dp0,p1,dp1,p,dp,em,freq,ierr_loc) reduction(max:ierr_any) schedule(dynamic,1)
    do m = 0,N
      allocate(p0(nz),dp0(nz),p1(nz),dp1(nz),p(nz),dp(nz),em(nz))
      call rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr_loc)
      if(ierr_loc /= 0) then
        ierr_any = max(ierr_any, ierr_loc)
      else
        if(iflag == 0) then
          p = p0
          dp = dp0
          do i = 1,nz
            if(is_neg(i)) p(i) = -p(i)
          end do
        else
          p = p1
          dp = dp1
          do i = 1,nz
            if(is_neg(i)) dp(i) = -dp(i)
          end do
        end if

        if(m == 0) then
          f(:,N+1) = p
          dfr(:,N+1) = dp
          dft(:,N+1) = zero
          if(want_dfrt) dfrt(:,N+1) = zero
        else
          freq = twopi*real(m,wp)/ell
          em = cmplx(cos(real(m,wp)*theta),sin(real(m,wp)*theta),wp)
          f(:,m+N+1) = p*em
          dfr(:,m+N+1) = dp*em
          dft(:,m+N+1) = iu*freq*f(:,m+N+1)
          f(:,-m+N+1) = p*conjg(em)
          dfr(:,-m+N+1) = dp*conjg(em)
          dft(:,-m+N+1) = -iu*freq*f(:,-m+N+1)
          if(want_dfrt) then
            dfrt(:,m+N+1) = iu*freq*dfr(:,m+N+1)
            dfrt(:,-m+N+1) = -iu*freq*dfr(:,-m+N+1)
          end if
        end if
      end if
      deallocate(p0,dp0,p1,dp1,p,dp,em)
    end do
!$omp end parallel do

    deallocate(rs,ix,theta,is_neg)
    if(ierr_any /= 0) then
      call fatal_error('Error in fz: Radial ODE integration failed.')
    end if
    return
  end subroutine fz


  subroutine fz_both(ell,lam,N,r,t,rtol,atol,f,dfr,dft,dfrt)
    ! Calculate both antisymmetric (columns 1:2*N+1) and symmetric
    ! (columns 2*N+2:4*N+2) basis functions and derivatives in a single pass.
    use util, only : sort
    real(WP), intent(in) :: lam,ell,rtol,atol
    integer, intent(in) :: N
    real(WP), dimension(:), intent(in) :: r,t
    complex(WP), dimension(:,:), intent(out) :: f,dfr,dft
    complex(WP), dimension(:,:), intent(out), optional :: dfrt

    real(WP), dimension(:), allocatable :: rs,theta,p0,dp0,p1,dp1
    integer, dimension(:), allocatable :: ix
    logical, dimension(:), allocatable :: is_neg
    complex(WP), dimension(:), allocatable :: em,em_c
    real(WP) :: freq
    integer :: m,nz,i,c0,c1,ierr_any,ierr_loc
    logical :: want_dfrt

    if(N < 0 .or. ell <= zero .or. rtol <= zero .or. atol < zero) then
      call fatal_error('Error in fz_both: Invalid input parameters.')
    end if
    nz = size(r)
    if(size(t) /= nz .or. &
      size(f,1) /= nz .or. size(dfr,1) /= nz .or. size(dft,1) /= nz .or. &
      size(f,2) /= 2*(2*N+1) .or. size(dfr,2) /= 2*(2*N+1) .or. &
      size(dft,2) /= 2*(2*N+1)) then
      call fatal_error('Error in fz_both: Wrong dimensions.')
    end if
    want_dfrt = present(dfrt)
    if(want_dfrt) then
      if(size(dfrt,1) /= nz .or. size(dfrt,2) /= 2*(2*N+1)) then
        call fatal_error('Error in fz_both: Wrong dimensions.')
      end if
    end if

    allocate(rs(nz),ix(nz),theta(nz),is_neg(nz))
    call sort(abs(r),rs,ix)
    theta = twopi*t/ell
    is_neg = (r < zero)
    c0 = N + 1
    c1 = 3*N + 2
    ierr_any = 0

!$omp parallel do default(shared) private(m,i,p0,dp0,p1,dp1,em,em_c,freq,ierr_loc) reduction(max:ierr_any) schedule(dynamic,1)
    do m = 0,N
      allocate(p0(nz),dp0(nz),p1(nz),dp1(nz),em(nz),em_c(nz))
      call rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr_loc)
      if(ierr_loc /= 0) then
        ierr_any = max(ierr_any, ierr_loc)
      else
        do i = 1,nz
          if(is_neg(i)) then
            p0(i) = -p0(i)
            dp1(i) = -dp1(i)
          end if
        end do

        if(m == 0) then
          f(:,c0) = p0
          dfr(:,c0) = dp0
          dft(:,c0) = zero
          f(:,c1) = p1
          dfr(:,c1) = dp1
          dft(:,c1) = zero
          if(want_dfrt) then
            dfrt(:,c0) = zero
            dfrt(:,c1) = zero
          end if
        else
          freq = twopi*real(m,wp)/ell
          em = cmplx(cos(real(m,wp)*theta),sin(real(m,wp)*theta),wp)
          em_c = conjg(em)

          f(:,c0+m) = p0*em
          dfr(:,c0+m) = dp0*em
          dft(:,c0+m) = iu*freq*f(:,c0+m)
          f(:,c0-m) = p0*em_c
          dfr(:,c0-m) = dp0*em_c
          dft(:,c0-m) = -iu*freq*f(:,c0-m)

          f(:,c1+m) = p1*em
          dfr(:,c1+m) = dp1*em
          dft(:,c1+m) = iu*freq*f(:,c1+m)
          f(:,c1-m) = p1*em_c
          dfr(:,c1-m) = dp1*em_c
          dft(:,c1-m) = -iu*freq*f(:,c1-m)

          if(want_dfrt) then
            dfrt(:,c0+m) = iu*freq*dfr(:,c0+m)
            dfrt(:,c0-m) = -iu*freq*dfr(:,c0-m)
            dfrt(:,c1+m) = iu*freq*dfr(:,c1+m)
            dfrt(:,c1-m) = -iu*freq*dfr(:,c1-m)
          end if
        end if
      end if
      deallocate(p0,dp0,p1,dp1,em,em_c)
    end do
!$omp end parallel do

    deallocate(rs,ix,theta,is_neg)
    if(ierr_any /= 0) then
      call fatal_error('Error in fz_both: Radial ODE integration failed.')
    end if
    return
  end subroutine fz_both


  subroutine fz_both_real(ell,lam,N,r,t,rtol,atol,f,dfr,dft)
    ! Calculate both antisymmetric (columns 1:2*N+1) and symmetric
    ! (columns 2*N+2:4*N+2) basis functions and derivatives directly in the
    ! real cos/sin basis matching surface::toreal.
    use util, only : sort
    real(WP), intent(in) :: lam,ell,rtol,atol
    integer, intent(in) :: N
    real(WP), dimension(:), intent(in) :: r,t
    real(WP), dimension(:,:), intent(out) :: f,dfr,dft

    real(WP), dimension(:), allocatable :: rs,theta,p0,dp0,p1,dp1,cm,sm
    integer, dimension(:), allocatable :: ix
    logical, dimension(:), allocatable :: is_neg
    real(WP) :: freq
    integer :: m,nz,i,c0,c1,ierr_any,ierr_loc

    if(N < 0 .or. ell <= zero .or. rtol <= zero .or. atol < zero) then
      call fatal_error('Error in fz_both_real: Invalid input parameters.')
    end if
    nz = size(r)
    if(size(t) /= nz .or. &
      size(f,1) /= nz .or. size(dfr,1) /= nz .or. size(dft,1) /= nz .or. &
      size(f,2) /= 2*(2*N+1) .or. size(dfr,2) /= 2*(2*N+1) .or. &
      size(dft,2) /= 2*(2*N+1)) then
      call fatal_error('Error in fz_both_real: Wrong dimensions.')
    end if

    allocate(rs(nz),ix(nz),theta(nz),is_neg(nz))
    call sort(abs(r),rs,ix)
    theta = twopi*t/ell
    is_neg = (r < zero)
    c0 = N + 1
    c1 = 3*N + 2
    ierr_any = 0

!$omp parallel do default(shared) private(m,i,p0,dp0,p1,dp1,cm,sm,freq,ierr_loc) reduction(max:ierr_any) schedule(dynamic,1)
    do m = 0,N
      allocate(p0(nz),dp0(nz),p1(nz),dp1(nz),cm(nz),sm(nz))
      call rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr_loc)
      if(ierr_loc /= 0) then
        ierr_any = max(ierr_any, ierr_loc)
      else
        do i = 1,nz
          if(is_neg(i)) then
            p0(i) = -p0(i)
            dp1(i) = -dp1(i)
          end if
        end do

        if(m == 0) then
          f(:,c0) = p0
          dfr(:,c0) = dp0
          dft(:,c0) = zero
          f(:,c1) = p1
          dfr(:,c1) = dp1
          dft(:,c1) = zero
        else
          freq = twopi*real(m,wp)/ell
          cm = roottwo*cos(real(m,wp)*theta)
          sm = roottwo*sin(real(m,wp)*theta)

          f(:,c0+m)   = p0*cm
          dfr(:,c0+m) = dp0*cm
          f(:,c0-m)   = p0*sm
          dfr(:,c0-m) = dp0*sm
          dft(:,c0+m) = -freq*f(:,c0-m)
          dft(:,c0-m) =  freq*f(:,c0+m)

          f(:,c1+m)   = p1*cm
          dfr(:,c1+m) = dp1*cm
          f(:,c1-m)   = p1*sm
          dfr(:,c1-m) = dp1*sm
          dft(:,c1+m) = -freq*f(:,c1-m)
          dft(:,c1-m) =  freq*f(:,c1+m)
        end if
      end if
      deallocate(p0,dp0,p1,dp1,cm,sm)
    end do
!$omp end parallel do

    deallocate(rs,ix,theta,is_neg)
    if(ierr_any /= 0) then
      call fatal_error('Error in fz_both_real: Radial ODE integration failed.')
    end if
    return
  end subroutine fz_both_real


  subroutine rfun_both_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr)
    ! Public wrapper around rfun_taylor_sorted for pre-sorted nonnegative radii.
    integer, intent(in) :: m
    real(WP), intent(in) :: ell,lam,rtol,atol
    real(WP), dimension(:), intent(in) :: rs
    integer, dimension(:), intent(in) :: ix
    real(WP), dimension(:), intent(out) :: p0,dp0,p1,dp1
    integer, intent(out), optional :: ierr
    call rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr)
  end subroutine rfun_both_sorted


  subroutine rfun1(iflag,m,ell,lam,r,rtol,atol,p,dp)
    ! Radial part of the basis functions, solving
    ! -D[(1 + r^2) F'[r], r] + 4 Pi^2 m^2/ell^2/(1 + r^2) F[r] - lam F[r] == 0
    !
    ! Input:
    !   iflag == 0 -> Dirichlet at r=0 (F(0)=0, F'(0)=1; antisymmetric)
    !   iflag /= 0 -> Neumann at r=0   (F(0)=1, F'(0)=0; symmetric)
    !   r must be nonnegative.
    use util, only : sort
    integer, intent(in) :: iflag,m
    real(WP), intent(in) :: ell,lam,rtol,atol
    real(WP), dimension(:), intent(in) :: r
    real(WP), dimension(:), intent(out) :: p,dp

    integer :: nr
    integer, dimension(:), allocatable :: ix
    real(WP), dimension(:), allocatable :: rs,p0,dp0,p1,dp1

    nr = size(r)
    if(ell <= zero .or. rtol <= zero .or. atol < zero) then
      call fatal_error('Error in rfun1: Invalid input parameters.')
    end if
    if(size(p) < nr .or. size(dp) < nr) then
      call fatal_error('Error in rfun1: Wrong dimensions.')
    end if
    if(any(r < 0.0_wp)) then
      call fatal_error('Error in rfun1: All r should be nonnegative.')
    end if
    if(nr == 0) return

    allocate(ix(nr),rs(nr),p0(nr),dp0(nr),p1(nr),dp1(nr))
    call sort(r,rs,ix)
    call rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1)
    if(iflag == 0) then
      p(1:nr) = p0
      dp(1:nr) = dp0
    else
      p(1:nr) = p1
      dp(1:nr) = dp1
    end if
    deallocate(ix,rs,p0,dp0,p1,dp1)
    return
  end subroutine rfun1


  subroutine rfun_taylor_sorted(m,ell,lam,rs,ix,rtol,atol,p0,dp0,p1,dp1,ierr)
    ! Thread-safe adaptive Taylor series integrator for the polynomial-coefficient ODE:
    !   (1+r^2)^2 F'' + 2r(1+r^2) F' + (lam*(1+r^2) - mu^2) F = 0
    ! Integrates both Dirichlet (0,1) and Neumann (1,0) solutions simultaneously
    ! over sorted nonnegative radii rs(1:nr), storing results at indices ix(1:nr).
    integer, intent(in) :: m
    real(WP), intent(in) :: ell,lam,rtol,atol
    real(WP), dimension(:), intent(in) :: rs
    integer, dimension(:), intent(in) :: ix
    real(WP), dimension(:), intent(out) :: p0,dp0,p1,dp1
    integer, intent(out), optional :: ierr

    integer, parameter :: P = merge(36, 24, prec > 20)
    integer, parameter :: max_steps = 100000
    integer :: nr,k,n,ip,nstep
    real(WP) :: mu,mu2,rcur,rmax,h,hmax,wr,tol,abs_floor
    real(WP) :: y0,yp0,y1,yp1,ny0,nyp0,ny1,nyp1
    real(WP) :: A,B,c0,c1,c2,c3,c4,d0,d1,d2,d3,e0,e1,e2,inv_c0
    real(WP) :: h2,h3,h4,sc1,sc2,sc3,sc4,sd0,sd1,sd2,sd3,se0,se1,se2
    real(WP) :: b0(0:P),b1(0:P),s0,s1,u,err,err0,err1,scale0,scale1,maxb0,maxb1
    real(WP) :: val0,dval0,val1,dval1,fac
    logical :: is_last

    if(present(ierr)) ierr = 0
    if(ell <= zero .or. rtol <= zero .or. atol < zero) then
      if(present(ierr)) then
        ierr = 1
        return
      else
        call fatal_error('Error in rfun_taylor_sorted: Invalid input parameters.')
      end if
    end if

    nr = size(rs)
    if(nr == 0) return

    mu = twopi*real(m,wp)/ell
    mu2 = mu*mu
    tol = max(rtol, 10.0_wp*eps)
    abs_floor = max(atol, beta)/tol

    ! Initial values at r = 0
    y0 = zero; yp0 = one   ! iflag = 0 (Dirichlet / antisymmetric)
    y1 = one;  yp1 = zero  ! iflag = 1 (Neumann / symmetric)

    ip = 1
    do while(ip <= nr)
      if(rs(ip) > eps) exit
      p0(ix(ip)) = y0
      dp0(ix(ip)) = yp0
      p1(ix(ip)) = y1
      dp1(ix(ip)) = yp1
      ip = ip + 1
    end do

    rcur = zero
    rmax = rs(nr)
    nstep = 0

    do while(ip <= nr .and. rcur < rmax)
      nstep = nstep + 1
      if(nstep > max_steps) then
        if(present(ierr)) then
          ierr = 2
          return
        else
          call fatal_error('Error in rfun_taylor_sorted: Exceeded maximum integration steps.')
        end if
      end if
      A = one + rcur*rcur
      wr = sqrt(abs(lam - mu2/A)/A)
      ! Analyticity radius in C is sqrt(1+rcur^2); limit phase advance per step
      hmax = min(rmax - rcur, 0.4_wp*sqrt(A))
      if(lam > mu2/A) then
        h = min(hmax, 2.5_wp/max(one, wr))
      else
        h = min(hmax, 5.5_wp/max(one, wr))
      end if

      B = two*rcur
      c0 = A*A
      c1 = two*A*B
      c2 = B*B + two*A
      c3 = two*B
      c4 = one
      d0 = two*rcur*A
      d1 = two*(A + rcur*B)
      d2 = two*(B + rcur)
      d3 = two
      e0 = lam*A - mu2
      e1 = two*lam*rcur
      e2 = lam
      inv_c0 = one/c0

      do
        h2 = h*h; h3 = h2*h; h4 = h2*h2
        sc1 = c1*h;  sc2 = c2*h2; sc3 = c3*h3; sc4 = c4*h4
        sd0 = d0*h;  sd1 = d1*h2; sd2 = d2*h3; sd3 = d3*h4
        se0 = e0*h2; se1 = e1*h3; se2 = e2*h4

        b0(0) = y0; b0(1) = yp0*h
        b1(0) = y1; b1(1) = yp1*h

        do n = 0, P-2
          s0 = sd0*real(n+1,wp)*b0(n+1) + se0*b0(n)
          s1 = sd0*real(n+1,wp)*b1(n+1) + se0*b1(n)
          if(n >= 1) then
            s0 = s0 + sc1*real((n+1)*n,wp)*b0(n+1) + sd1*real(n,wp)*b0(n) + se1*b0(n-1)
            s1 = s1 + sc1*real((n+1)*n,wp)*b1(n+1) + sd1*real(n,wp)*b1(n) + se1*b1(n-1)
          end if
          if(n >= 2) then
            s0 = s0 + sc2*real(n*(n-1),wp)*b0(n) + sd2*real(n-1,wp)*b0(n-1) + se2*b0(n-2)
            s1 = s1 + sc2*real(n*(n-1),wp)*b1(n) + sd2*real(n-1,wp)*b1(n-1) + se2*b1(n-2)
          end if
          if(n >= 3) then
            s0 = s0 + sc3*real((n-1)*(n-2),wp)*b0(n-1) + sd3*real(n-2,wp)*b0(n-2)
            s1 = s1 + sc3*real((n-1)*(n-2),wp)*b1(n-1) + sd3*real(n-2,wp)*b1(n-2)
          end if
          if(n >= 4) then
            s0 = s0 + sc4*real((n-2)*(n-3),wp)*b0(n-2)
            s1 = s1 + sc4*real((n-2)*(n-3),wp)*b1(n-2)
          end if
          fac = -inv_c0/real((n+2)*(n+1),wp)
          b0(n+2) = s0*fac
          b1(n+2) = s1*fac
        end do

        ny0 = zero; nyp0 = zero; maxb0 = abs(b0(0))
        ny1 = zero; nyp1 = zero; maxb1 = abs(b1(0))
        do k = P, 1, -1
          ny0 = ny0 + b0(k)
          nyp0 = nyp0 + real(k,wp)*b0(k)
          ny1 = ny1 + b1(k)
          nyp1 = nyp1 + real(k,wp)*b1(k)
          if(abs(b0(k)) > maxb0) maxb0 = abs(b0(k))
          if(abs(b1(k)) > maxb1) maxb1 = abs(b1(k))
        end do
        ny0 = ny0 + b0(0); nyp0 = nyp0/h
        ny1 = ny1 + b1(0); nyp1 = nyp1/h

        scale0 = max(abs_floor, abs(ny0), abs(nyp0)*h, abs(y0), abs(yp0)*h)
        scale1 = max(abs_floor, abs(ny1), abs(nyp1)*h, abs(y1), abs(yp1)*h)
        err0 = max(abs(b0(P)) + abs(b0(P-1)), &
                   real(P,wp)*abs(b0(P)) + real(P-1,wp)*abs(b0(P-1)))/scale0
        err1 = max(abs(b1(P)) + abs(b1(P-1)), &
                   real(P,wp)*abs(b1(P)) + real(P-1,wp)*abs(b1(P-1)))/scale1
        err = max(err0, err1)

        if(err <= tol .and. maxb0 <= 16.0_wp*scale0 .and. maxb1 <= 16.0_wp*scale1) exit
        if(h <= 1.0e-13_wp) then
          if(.not. (err <= tol)) then
            if(present(ierr)) then
              ierr = 2
              return
            else
              call fatal_error('Error in rfun_taylor_sorted: Step size fell below floor without converging.')
            end if
          end if
          exit
        end if

        if(err > tol) then
          h = h*max(0.25_wp, min(0.75_wp, 0.85_wp*(tol/err)**(one/real(P-1,wp))))
        else if(.not. (err <= tol)) then
          h = 0.25_wp*h
        else
          h = h*0.5_wp
        end if
      end do

      is_last = (rcur + h >= rmax - 10.0_wp*eps*rmax)

      ! Dense Horner evaluation for all sorted points in [rcur, rcur + h]
      do while(ip <= nr)
        if(.not. is_last .and. rs(ip) > rcur + h) exit
        u = min(one, max(zero, (rs(ip) - rcur)/h))
        val0 = b0(P); dval0 = zero
        val1 = b1(P); dval1 = zero
        do k = P-1, 0, -1
          dval0 = dval0*u + val0
          val0  = val0 *u + b0(k)
          dval1 = dval1*u + val1
          val1  = val1 *u + b1(k)
        end do
        p0(ix(ip)) = val0
        dp0(ix(ip)) = dval0/h
        p1(ix(ip)) = val1
        dp1(ix(ip)) = dval1/h
        ip = ip + 1
      end do

      rcur = rcur + h
      y0 = ny0; yp0 = nyp0
      y1 = ny1; yp1 = nyp1
    end do

    return
  end subroutine rfun_taylor_sorted

end module basis
