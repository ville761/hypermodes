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

module util
  use params
  implicit none
  public

  contains

  function interpolate1(x1,x2,x1a,x2a,ya) result(y)
    ! simple 2D interpolation routine, which calculates a complex function
    ! y(x1,x2), given arrays x1a,x2a and ya, which tabulate the function y such that
    ! y(x1a(i),x2a(j)) = ya(i,j) for all i,j. These should form a Cartesian
    ! grid. No checks are done.
    real(WP), intent(in) :: x1,x2
    real(WP), dimension(:), intent(in) :: x1a,x2a
    complex(WP), dimension(:,:), intent(in) :: ya
    complex(WP) :: y
    real(WP) :: t,u
    integer :: j,k
    complex(WP) :: y1,y2,y3,y4
    ! find the grid square
    j = 1
    do while(j < size(x1a))
      if(x1 >= x1a(j) .and. x1 <= x1a(j+1)) exit
      j = j+1
    end do
    k = 1
    do while(k < size(x2a))
      if(x2 >= x2a(k) .and. x2 <= x2a(k+1)) exit
      k = k+1
    end do
    !
    y1 = ya(j,k)
    y2 = ya(j+1,k)
    y3 = ya(j+1,k+1)
    y4 = ya(j,k+1)
    ! bilinear interpolation (this is not very accurate)
    t = (x1-x1a(j))/(x1a(j+1)-x1a(j))
    u = (x2-x2a(k))/(x2a(k+1)-x2a(k))
    y = (one-t)*(one-u)*y1+t*(one-u)*y2+t*u*y3+(one-t)*u*y4
    return
  end function interpolate1

  
  function channel()
    ! return an unopened channel number
    integer :: channel
    integer :: ich
    logical :: avattu
    do ich = 10,99
      inquire(ich,opened=avattu)
      if(.not. avattu) then
        channel = ich
        exit
      end if
    end do
    return
  end function channel
  
  function linspace(a,b,n) result(x)
    ! Matlab's linspace function
    real(WP), intent(in) :: a,b
    integer, intent(in) :: n
    real(WP), dimension(n) :: x
    real(WP) :: dx
    integer :: i
    if(n < 2) then
      call fatal_error('Error in linspace: n should be > 1.')
    end if
    dx = (b-a)/real(n-1,wp)
    x(1) = a
    do i = 2,n
      x(i) = x(i-1)+dx
    end do
    return
  end function linspace
  
  function cumsum(x) result(s)
    ! Matlab's cumulative sum function
    real(WP), dimension(:), intent(in) :: x
    real(WP), dimension(size(x)) :: s
    integer :: n,i
    n = size(x)
    s(1) = x(1)
    do i = 2,n
      s(i) = s(i-1)+x(i)
    end do
    return
  end function cumsum
 
  function angle(z) result(t)
    ! phase angle of a complex number z
    complex(WP), intent(in) :: z
    real(WP) :: t
    t = atan2(aimag(z),real(z))
    return
  end function angle

  function cross_product(a,b) result(c)
    ! vector product of two 3-vectors a and b
    real(wp), dimension(3), intent(in) :: a,b
    real(wp), dimension(3) :: c
    c(1) = a(2)*b(3)-a(3)*b(2)
    c(2) = -a(1)*b(3)+a(3)*b(1)
    c(3) = a(1)*b(2)-a(2)*b(1)
    return
  end function cross_product

  subroutine sort(x,y,ix,dir)
    ! Sorts an array x into ascending order (by default), using Shell's method.
    ! Gives the sorted list in an array y and the index table in an array ix.
    ! The optional argument dir determines whether sorting in ascending (1,
    ! default) or descending (-1) order is required.
    real(WP), dimension(:), intent(in) :: x
    real(WP), dimension(:), intent(out) :: y
    integer, dimension(:), intent(out) :: ix
    integer, intent(in), optional :: dir
    integer :: i,j,k,inc,n
    real(WP) :: v,order
    n = size(x)
    if(size(y) /= n .or. size(ix) /= n) then
      call fatal_error('Error in sort: Wrong dimensions.')
    end if
    ix = [(i,i=1,n)]
    y = x
    order = 1.0_wp
    if(present(dir)) then
      if(dir == -1) then
        order = -1.0_wp
      end if
    end if
    ! determine the starting increment
    inc = 1
    do while(inc <= n)
      inc = 3*inc+1
    end do
    ! loop over partial sorts
    do while(inc > 1)
      inc = inc/3
      ! outer loop of straight insertion
      do i = inc+1,n
        v = y(i)
        k = ix(i)
        j = i
        ! inner loop of straight insertion
        do while(j > inc .and. order*y(j-inc) > order*v)
          y(j) = y(j-inc)
          ix(j) = ix(j-inc)
          j = j-inc
        end do
        y(j) = v
        ix(j) = k
      end do
    end do
    return
  end subroutine sort

  subroutine shuffle(x,y,ix)
    ! Suffle an array x into random order by Knuth algorithm.
    ! Gives the shuffled list in an array y and the index table in an array ix.
    real(WP), dimension(:), intent(in) :: x
    real(WP), dimension(:), intent(out) :: y
    integer, dimension(:), intent(out) :: ix
    integer :: i,n2,k,n
    real(WP) :: v,r
    n = size(x)
    if(size(y) /= n .or. size(ix) /= n) then
      call fatal_error('Error in shuffle: Wrong dimensions.')
    end if
    ix = [(i,i=1,n)]
    y = x
    do n2 = n,2,-1
      call random_number(r)
      k = ceiling(r*real(n2,wp))
      v = y(k)
      i = ix(k)
      y(k) = y(n2)
      y(n2) = v
      ix(k) = ix(n2)
      ix(n2) = i
    end do
    return
  end subroutine shuffle
  
  function cart2sph(v) result(w)
    ! conversion from cartesian to spherical coordinates
    use linalg, only : norm
    real(WP), dimension(3), intent(in) :: v
    real(WP), dimension(3) :: w
    w(1) = norm(v)
    if(w(1) > 0.0_wp) then
      w(2) = atan2(v(1),v(2))
      w(3) = acos(v(3)/w(1))
    else
      w(2) = 0.0_wp
      w(3) = 0.0_wp
    end if
    return
  end function cart2sph

  function sph2cart(v) result(w)
    ! conversion from spherical to cartesian coordinates
    real(WP), dimension(3), intent(in) :: v
    real(WP), dimension(3) :: w
    w(1) = v(1)*cos(v(2))*sin(v(3))
    w(2) = v(1)*sin(v(2))*sin(v(3))
    w(3) = v(1)*cos(v(3))
    return
  end function sph2cart

 
  function polyval(p,x) result(y)
    ! like Matlab's polyval
    real(WP), dimension(:), intent(in) :: p
    real(WP), intent(in) :: x
    real(WP) :: y
    integer :: n,j
    n = size(p)-1
    if(abs(x) < 1e-20_wp) then
      y = p(n+1)
    else
      y = sum(p*[(x**(n-j),j=0,n)])
    end if
    return
  end function polyval

  function polyfit(x,y,n) result(p)
    ! like Matlab's polyfit
    use linalg, only : qr0
    real(WP), dimension(:), intent(in) :: x,y
    integer, intent(in) :: n
    real(WP), dimension(n+1) :: p
    integer :: m,j
    real(WP), dimension(size(x),n+1) :: V,Q
    real(WP), dimension(n+1,n+1) :: R
    real(WP), dimension(n+1) :: z
    m = size(x)
    if(size(y) /= m) then
      call fatal_error('Error in polyfit: Dimension mismatch.')
    end if
    ! Construct Vandermonde matrix.
    V(:,n+1) = one
    do j = n,1,-1
     V(:,j) = x*V(:,j+1)
    end do
    ! Solve least squares problem.
    call qr0(V,Q,R)
    z = matmul(transpose(Q),y)
    p(n+1) = z(n+1)/R(n+1,n+1)
    do j = n,1,-1
      p(j) = (z(j)-sum(R(j,j+1:n+1)*p(j+1:n+1)))/R(j,j)
    end do
    return
  end function polyfit

  function acosh(x) result(y)
    ! inverse hyperbolic cosine function
    real(WP), intent(in) :: x
    real(WP) :: y
    y = log(x+sqrt(x**2-1.0_wp))
  end function acosh

  function asinh(x) result(y)
    ! inverse hyperbolic sine function
    real(WP), intent(in) :: x
    real(WP) :: y
    y = log(x+sqrt(x**2+1.0_wp))
  end function asinh

subroutine box_random(z,x0,x1,y0,y1)
  ! generate a random point z inside a rectangle on the hyperbolic plane, such
  ! that it is uniformally distributed in the hyperbolic metric. 
  complex(WP), intent(out) :: z
  real(WP), intent(in) :: x0,x1,y0,y1
  real(WP) :: zri(2),x,y
  complex(WP), save :: z0
  ! draw two random numbers from U(0,1)
  call random_number(zri)
  ! real part of z
  x = zri(1)*(x1-x0)+x0
  ! imaginary part of z
  y = y0*y1/(y1-(y1-y0)*zri(2))
  z = cmplx(x,y)
  return
end subroutine box_random

subroutine init_random_seed()
  ! initialize the random number generator based on the system time
  ! source: gnu.org
  integer :: i, n, clock
  integer, dimension(:), allocatable :: seed
          
  call random_seed(size = n)
  allocate(seed(n))
          
  call system_clock(count=clock)
          
  seed = clock + 37 * (/ (i - 1, i = 1, n) /)
  call random_seed(put = seed)
          
  deallocate(seed)
end subroutine

subroutine free_memory()
  ! this subroutine can be called to avoid memory leakage after using MKL
  ! library functions
  ! If MKL is not used, comment out the following line:
!  call mkl_free_buffers
  return
end subroutine free_memory

function fact(n) result(f)
  ! factorial function for an integer n
  integer, intent(in) :: n
  integer :: f,j
  f = 1
  do j = 2,n
    f = j*f
  end do
  return
end function fact

! Copyright (C) 2002-2005 J. K. Dewhurst, S. Sharma and C.
! Ambrosch-Draxl.  
! This subroutine is originally part of the EXCITING FP-LAPW code
! (exciting.sourceforge.net)

!BOP
! !ROUTINE: fderiv
! !INTERFACE:
subroutine fderiv(m,n,x,f,g,cf)
! !INPUT/OUTPUT PARAMETERS:
!   m  : order of derivative (in,integer)
!   n  : number of points (in,integer)
!   x  : abscissa array (in,real(n))
!   f  : function array (in,real(n))
!   g  : (anti-)derivative of f (out,real(n))
!   cf : spline coefficients (out,real(3,n))
!
! !REVISION HISTORY:
!   Created May 2002 (JKD)
!   Minor changes March 2009 (VU)
!   Changed automatic arrays into assumed-size arrays March 2010 (VU)
!EOP
!BOC
! arguments
integer, intent(in) :: m
integer, intent(in) :: n
real(WP), dimension(:), intent(in) :: x,f
real(WP), dimension(:), intent(out) :: g
real(WP), dimension(:,:), intent(out) :: cf
! local variables
integer i
real(WP) dx
if (n.le.0) then
  call fatal_error('Error(fderiv): invalid number of points.')
end if
if(size(x) /= n .or. size(f) /= n .or. size(g) /= n .or. size(cf,1) /= 3 .or. &
  size(cf,2) /= n) then
  call fatal_error('Error(fderiv): Wrong array dimensions.')
end if
if (m.eq.0) then
  g(:)=f(:)
  return
end if
if (m.ge.4) then
  g(:)=0.0_wp
  return
end if
! high accuracy (anti-)derivatives from a clamped spline fit to the data
call spline(n,x,f,cf)
select case(m)
case(:-1)
  g(1)=0.0_wp
  do i=1,n-1
    dx=x(i+1)-x(i)
    g(i+1)=g(i)+(((0.25_wp*cf(3,i)*dx+0.3333333333333333333_wp*cf(2,i))*dx &
     +0.5_wp*cf(1,i))*dx+f(i))*dx
  end do
case(1)
  g(:)=cf(1,:)
case(2)
  g(:)=2.0_wp*cf(2,:)
case(3)
  g(:)=6.0_wp*cf(3,:)
end select
return
end subroutine
!EOC

! Copyright (C) 2002-2005 J. K. Dewhurst, S. Sharma and C.
! Ambrosch-Draxl.  
! This subroutine is originally part of the EXCITING FP-LAPW code
! (exciting.sourceforge.net)

!BOP
! !ROUTINE: spline
! !INTERFACE:
subroutine spline(n,x,f,cf)
! !INPUT/OUTPUT PARAMETERS:
!   n  : number of points (in,integer)
!   x  : abscissa array (in,real(n))
!   f  : input data array (in,real(ld,n))
!   cf : cubic spline coefficients (out,real(3,n))
!
! !REVISION HISTORY:
!   Created October 2004 (JKD)
!   Improved speed and accuracy, April 2006 (JKD)
!   Optimisations and improved end-point coefficients,
!   February 2008 (JKD)
!   Minor changes March 2009 (VU)
!   Changed automatic arrays into assumed-size and dynamic arrays March 2010 (VU)
!EOP
!BOC
! arguments
integer, intent(in) :: n
real(WP), dimension(:), intent(in) :: x
real(WP), dimension(:), intent(in) :: f
real(WP), dimension(:,:), intent(out) :: cf
! local variables
integer i
real(WP) t1,t2,t3,t4
! dynamic arrays
real(WP), dimension(:), allocatable :: w
if(size(x) /= n .or. size(f) /= n .or. size(cf,1) /= 3 .or. &
  size(cf,2) /= n) then
  call fatal_error('Error(spline): Wrong array dimensions.')
end if
allocate(w(n))
do i=1,n-1
  w(i)=1.0_wp/(x(i+1)-x(i))
  cf(1,i)=w(i)*(f(i+1)-f(i))
end do
cf(2,1)=1.0_wp
! estimate second derivative at the first point
cf(3,1)=(cf(1,2)-cf(1,1))/(x(3)-x(1))
! use Gaussian elimination to solve tridiagonal system
t1=(x(2)-x(1))*w(2)
t2=t1*cf(2,1)
t3=1.0_wp/(2.0_wp*(t1+1.0_wp))
cf(2,2)=t3
t4=3.0_wp*(cf(1,2)-cf(1,1))*w(2)-t2*cf(3,1)
cf(3,2)=t4
do i=3,n-1
  t1=(x(i)-x(i-1))*w(i)
  t2=t1*t3
  t3=1.0_wp/(2.0_wp*t1+2.0_wp-t2)
  cf(2,i)=t3
  t4=3.0_wp*(cf(1,i)-cf(1,i-1))*w(i)-t2*t4
  cf(3,i)=t4
end do
cf(2,n)=1.0_wp
! estimate second derivative at the last point
t1=(cf(1,n-1)-cf(1,n-2))/(x(n)-x(n-2))
cf(3,n)=t1
do i=n-1,2,-1
  t1=cf(3,i)-t1*cf(2,i+1)
  cf(3,i)=t1
end do
! compute coefficients
do i=1,n
  cf(2,i)=cf(2,i)*cf(3,i)
end do
do i=1,n-1
  t1=0.33333333333333333330_wp*(cf(2,i+1)-cf(2,i))*w(i)
  cf(3,i)=t1
  t2=x(i+1)-x(i)
  cf(1,i)=cf(1,i)-(cf(2,i)+t1*t2)*t2
end do
! determine end-point coefficients
t1=x(n)-x(n-1)
cf(1,n)=cf(1,n-1)+(2.0_wp*cf(2,n-1)+3.0_wp*cf(3,n-1)*t1)*t1
cf(3,n)=cf(3,n-1)
deallocate(w)
return
end subroutine spline
!EOC

subroutine gauss_legendre(n, x, w)
  ! Compute n-point Gauss-Legendre nodes x(1:n) in (-1, 1) (ascending order)
  ! and quadrature weights w(1:n) via Newton-Raphson on P_n(x).
  integer, intent(in) :: n
  real(WP), dimension(:), intent(out) :: x, w
  integer :: m, i, j, iter
  real(WP) :: z, z1, p1, p2, p3, pp, tol
  logical :: converged

  if(n < 1) then
    call fatal_error('Error in gauss_legendre: n must be >= 1.')
  end if
  if(size(x) < n .or. size(w) < n) then
    call fatal_error('Error in gauss_legendre: Output array too small.')
  end if
  if(n == 1) then
    x(1) = zero
    w(1) = two
    return
  end if

  tol = 4.0_wp * eps
  m = (n + 1) / 2
  do i = 1, m
    z = cos(pi * (real(i, wp) - 0.25_wp) / (real(n, wp) + 0.5_wp))
    converged = .false.
    do iter = 1, 50
      p1 = one
      p2 = zero
      do j = 1, n
        p3 = p2
        p2 = p1
        p1 = ((two * real(j, wp) - one) * z * p2 - (real(j, wp) - one) * p3) / real(j, wp)
      end do
      pp = real(n, wp) * (z * p1 - p2) / (z * z - one)
      z1 = z
      z = z1 - p1 / pp
      if(abs(z - z1) <= tol) then
        converged = .true.
        exit
      end if
    end do
    if(.not. converged) then
      call fatal_error('Error in gauss_legendre: Newton iteration failed to converge.')
    end if
    x(i) = -z
    x(n + 1 - i) = z
    w(i) = two / ((one - z * z) * pp * pp)
    w(n + 1 - i) = w(i)
  end do
  return
end subroutine gauss_legendre

subroutine brent_min_step(a, b, x, fx, w, fw, v, fv, d_step, e_step, tol1, u, converged)
  ! Perform one safeguarded Brent (1973) parabolic/golden-section minimization step
  ! within [a, b] given best point (x, fx) and prior points (w, fw), (v, fv).
  real(WP), intent(in) :: a, b, x, fx, w, fw, v, fv, tol1
  real(WP), intent(inout) :: d_step, e_step
  real(WP), intent(out) :: u
  logical, intent(out) :: converged
  real(WP), parameter :: cgold = 0.5_wp * (3.0_wp - sqrt(5.0_wp))
  real(WP) :: xm, tol2, r, q, p, etemp

  xm = half * (a + b)
  tol2 = two * tol1
  if(abs(x - xm) <= tol2 - half * (b - a) .or. (b - a) <= tol2) then
    u = x
    converged = .true.
    return
  end if
  converged = .false.

  if(abs(e_step) > tol1) then
    r = (x - w) * (fx - fv)
    q = (x - v) * (fx - fw)
    p = (x - v) * q - (x - w) * r
    q = two * (q - r)
    if(q > zero) p = -p
    q = abs(q)
    etemp = e_step
    e_step = d_step
    if(abs(p) >= abs(half * q * etemp) .or. p <= q * (a - x) .or. p >= q * (b - x)) then
      if(x >= xm) then
        e_step = a - x
      else
        e_step = b - x
      end if
      d_step = cgold * e_step
    else
      d_step = p / q
      u = x + d_step
      if((u - a) < tol2 .or. (b - u) < tol2) d_step = sign(tol1, xm - x)
    end if
  else
    if(x >= xm) then
      e_step = a - x
    else
      e_step = b - x
    end if
    d_step = cgold * e_step
  end if

  if(abs(d_step) >= tol1) then
    u = x + d_step
  else
    u = x + sign(tol1, d_step)
  end if
  if(u <= a .or. u >= b) then
    u = x
    converged = .true.
  end if
  return
end subroutine brent_min_step

end module util


