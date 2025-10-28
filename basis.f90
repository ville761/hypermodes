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
  public :: fz,rfun1

  ! auxiliary parameters used internally
  integer :: msav,isav,nsav
  real(WP) :: ellsav,lamsav,alpha
  real(WP), dimension(:,:), allocatable :: ysav
  real(WP), dimension(:), allocatable :: rsav

  contains

  subroutine fz(iflag,ell,lam,N,r,t,rtol,atol,f,dfr,dft,dfrt)
    ! calculate the basis functions and their derivatives 
    ! lambda = lam, m = -N,...,N at points z = (r,t) given
    ! in fermi coordinates (r = sinh(rho)) on the hyperbolic plane
    ! iflag sets the boundary conditions for 
    ! the r variable at r = 0.
    ! ell is the length of the 'bottom' of the cylinder, i.e., the
    ! length of one of the boundaries of the Y-piece.
    integer :: iflag
    real(WP), intent(in) :: lam,ell,rtol,atol
    integer, intent(in) :: N
    real(WP), dimension(:), intent(in) :: r,t
    complex(WP), dimension(:,:), intent(out) :: f,dfr,dft
    complex(WP), dimension(:,:), intent(out), optional :: dfrt ! the cross-derivative optional
    real(WP), dimension(:),allocatable :: p,dp,rp
    integer :: m,nz,m2,i
    ! check dimensions
    nz = size(r)
    if(size(t) /= nz .or. &
      size(f,1) /= nz .or. size(dfr,1) /= nz .or. size(dft,1) /= nz .or. &
      size(f,2) /= 2*N+1 .or. size(dfr,2) /= 2*N+1 .or. &
      size(dft,2) /= 2*N+1) then
      write(*,*) 'Error in fz: Wrong dimensions.'
      stop
    end if
    if(present(dfrt)) then
      if(size(dfrt,1) /= nz .or. size(dfrt,2) /= 2*N+1) then
        write(*,*) 'Error in fz: Wrong dimensions.'
        stop
      end if
    end if
    allocate(p(nz),dp(nz),rp(nz))
    rp = abs(r)
    do m = 0,N
      call rfun1(iflag,m,ell,lam,rp,rtol,atol,p,dp)
      ! check the sign of r and change the signs
      do i = 1,nz
        if(r(i) < zero) then
          if(iflag==0) then ! antisymmetric functions
            p(i) = -p(i)
          else              ! symmetric functions
            dp(i) = -dp(i)
          end if
        end if
      end do
      if(m == 0) then
        f(:,N+1) = p
        dfr(:,N+1) = dp
        dft(:,N+1) = 0.0_wp
        if(present(dfrt)) then
          dfrt(:,N+1) = 0.0_wp
        end if
      else
        f(:,m+N+1) = p*exp(twopi*iu*m*t/ell)
        dfr(:,m+N+1) = dp*exp(twopi*iu*m*t/ell)
        dft(:,m+N+1) = twopi*iu*m/ell*f(:,m+N+1)
        if(present(dfrt)) then
          dfrt(:,m+N+1) = twopi*iu*m/ell*dp*exp(twopi*iu*m*t/ell)
        end if
        m2 = -m
        f(:,m2+N+1) = p*exp(twopi*iu*m2*t/ell)
        dfr(:,m2+N+1) = dp*exp(twopi*iu*m2*t/ell)
        dft(:,m2+N+1) = twopi*iu*m2/ell*f(:,m2+N+1)
        if(present(dfrt)) then
          dfrt(:,m2+N+1) = twopi*iu*m2/ell*dp*exp(twopi*iu*m2*t/ell)
        end if
      end if
    end do
    deallocate(p,dp,rp)
    return
  end subroutine fz

 
  subroutine rfun1(iflag,m,ell,lam,r,rtol,atol,p,dp)
    ! This is the r-part of the basis functions.
    ! This version uses the ODEPACK to solve the DY.
    ! The DY is
    ! -D[(1 + r^2) F'[r], r] + 4 Pi^2 m^2/ell^2/(1 + r^2) F[r] - lam F[r] == 0
    ! 
    ! Input:
    ! If iflag == 0, the function satisfying the Dirichlet boundary
    ! conditions at r = 0 is returned (function is antisymmetric), 
    ! otherwise it will satisfy
    ! the Neumann boundary conditions (function is symmetric).
    ! ell is the length of one of the boundary segments of the pair
    ! of pants.
    ! lam is the eigenvalue of the Laplacian
    ! m   is the mode to be calculated
    ! r   array of r-values where the function is to be evaluated
    !     Here all r should be nonnegative
    ! rtol relative tolerance
    ! atol absolute tolerance
    ! Output:
    ! p, dp, the function and its derivative at the points given in array r
    use util, only : sort
    integer, intent(in) :: iflag,m
    real(WP), intent(in) :: ell,lam,rtol,atol
    real(WP), dimension(:), intent(in) :: r
    real(WP), dimension(:), intent(out) :: p,dp
    real(WP) :: y(2), t, tout, d
    integer :: nr, i, istate, mf, lrw, liw, jt, ok, MXSTEP
    integer, dimension(:), allocatable :: ix, iwork
    real(WP), dimension(:), allocatable :: rwork
    real(WP), parameter :: large = 10.0_wp**(prec/2)
    nr = size(r)
    if(size(p) < nr .or. size(dp) < nr) then
      write(*,*) 'Error in rfun1: Wrong dimensions.'
      stop
    end if
    if(any(r < 0.0_wp)) then
      write(*,*) 'Error in rfun1: All r should be nonnegative.'
      write(*,*) minval(r),maxval(r)
      stop
    end if
    ! store the arguments into module variables
    msav = m
    lamsav = lam
    ellsav = ell
    if(nsav /= nr .or. .not.allocated(ysav)) then
      nsav = nr
      if(allocated(ysav)) deallocate(ysav)
      if(allocated(rsav)) deallocate(rsav)
      allocate(ysav(nr,2))
      allocate(rsav(nr))
    end if
    allocate(ix(nr),stat=ok)
    if(ok /= 0) then
      write(*,*) 'Error in rfun1. Allocation of ix failed! ok = ',ok
      stop
    end if
    call sort(r,rsav,ix)
    alpha = sqrt(abs(4.0_wp*pi**2*real(m**2,wp)/ell**2-lam))
    ! ---------------------------------
    ! solve the differential equation
    ! ---------------------------------
    mf = 10 ! nonstiff (Adams) method will be used, if we use the DLSODE solver
    jt = 1  ! for DLSODA
    MXSTEP = 4000 ! optional input. Default value: 500
    !lrw = 52
    lrw = 54
    !liw = 20
    liw = 22
    allocate(rwork(lrw),iwork(liw),stat=ok) ! workspace arrays
    if(ok /= 0) then
      write(*,*) 'Error in rfun1. Allocation of work arrays failed! ok = ',ok
      stop
    end if
    ! initial values
    if(iflag == 0) then
      y(1) = 0.0_wp
      y(2) = 1.0_wp
    else
      y(1) = 1.0_wp
      y(2) = 0.0_wp
    end if
    istate = 1
    t = 0.0_wp
    ! set optional inputs
    iwork(5:10) = 0
    rwork(5:10) = zero
    iwork(6) = MXSTEP
    do i = 1,nr
      tout =  rsav(i)
      if(abs(tout-t) > eps) then
        !call DLSODE (fcn4, 2, y, t, tout, 1, rtol, atol, 1, &
        !  istate, 1, rwork, lrw, iwork, liw, jac, mf)
        ! adaptive solver
        call DLSODA (fcn4, 2, y, t, tout, 1, rtol, atol, 1, &
          istate, 1, rwork, lrw, iwork, liw, jac, jt)
        select case(istate)
          case(:-1)
            !write(*,*) 'Error in rfun1. DLSODE returns istate = ',istate
            write(*,*) 'Error in rfun1. DLSODA returns istate = ',istate
            stop
          case default
            continue
        end select
      end if
      ysav(i,:) = y
      t = tout
    end do
    do i = 1,nr
      p(ix(i)) = ysav(i,1)
      dp(ix(i)) = ysav(i,2)
    end do
    deallocate(ix,rwork,iwork)
    return
  end subroutine rfun1

  subroutine fcn4(neq,t,y,ydot)
    ! an auxiliary routine used by rfun1
    integer, intent(in) :: neq
    real(WP), intent(in) :: t,y(2)
    real(WP), intent(out) :: ydot(2)
    real(WP) :: cr
    cr = t**2+1.0_wp
    ydot(1) = y(2)
    ydot(2) = (-2.0_wp*t*y(2)+4.0_wp*pi**2*msav**2/ellsav**2/cr*y(1)-lamsav*y(1))/cr
    return
  end subroutine fcn4

  subroutine jac(neq,t,y,ml,mu,pd,nrowpd)
    ! calculation of the Jacobian, used by DLSODE or DLSODA if mf = 21
    ! or jt = 1. If mf = 10 or jt = 2, this routine will not be used. 
    integer, intent(in) :: neq,ml,mu,nrowpd
    real(WP), intent(in) :: t,y(2)
    real(WP), intent(out) :: pd(2,2)
    real(WP) :: cr
    cr = t**2+1.0_wp
    pd(1,1) = 0.0_wp
    pd(1,2) = 1.0_wp
    pd(2,1) = (4.0_wp*pi**2*msav**2/ellsav**2/cr-lamsav)/cr
    pd(2,2) = (-2.0_wp*t)/cr
    return
  end subroutine jac
  
  

end module basis
