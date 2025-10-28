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


module fermi
  ! utilities useful in the context of Fermi coordinates
  use params
  implicit none

  private
  public :: rect2fermi,dderiv,dist,vect2fermi,dderiv2,motion,fermi2rect, &
    move,project,unproject

  interface rect2fermi
    module procedure rect2fermi_x,rect2fermi_v,rect2fermi_x_generalized
  end interface

  contains

  function project(z,x0,r0,x1,r1) result(z2)
    ! projects a point z onto a geodesic line, defined by the centre x0 and
    ! radius r0
    ! the optional output argument x1 and r1 define the unique geodesic
    ! perpendicular to the first geodesic and going through z (not working)
    use linalg, only : inv2x2
    complex(WP), intent(in) :: z
    real(WP), intent(in) :: x0,r0 ! centre and radius of the geodesic
    real(WP), intent(out), optional :: x1,r1 ! centre and radius of the projecting geodesic
    complex(WP) :: z2
    complex(WP) :: z3
    real(WP) :: t,g1(2,2),g2(2,2),g(2,2),x2,r2
    ! method here: find a group element g such that the geodesic is mapped into
    ! the imaginary axis
    g1 = reshape((/one,zero,-x0,one/),(/2,2/))
    t = one/sqrt(2.0_wp)
    g2 = reshape((/t,-t/r0,r0*t,t/),(/2,2/))
    g = matmul(g2,g1)
    z3 = act(g,z)
    z3 = iu*abs(z3)
    z2 = act(inv2x2(g),z3)
    ! these are not right
    if(present(x1)) then
      r2 = abs(z3)
      x1 = 0.5_wp*(act(inv2x2(g),r2+iu*zero)+act(inv2x2(g),r2+iu*zero))
    end if
    if(present(r1)) then
      r2 = abs(z3)
      x2 = 0.5_wp*(act(inv2x2(g),r2+iu*zero)+act(inv2x2(g),r2+iu*zero))
      r1 = abs(z2-x2)
    end if
    return
  end function project

  function unproject(z,x0,r0,d) result(z2)
    ! reverse of the projection. Here z should be on the geodesic defined by the
    ! centre x0 and radius r0 (not checked). d is the (signed) distance from
    ! that geodesic. The calculated point z2 will be away by that distance.
    use linalg, only : inv2x2
    complex(WP), intent(in) :: z
    real(WP), intent(in) :: x0,r0 ! centre and radius of the geodesic
    real(WP), intent(in) :: d
    complex(WP) :: z2
    complex(WP) :: z3
    real(WP) :: t,g1(2,2),g2(2,2),g(2,2)
    g1 = reshape((/one,zero,-x0,one/),(/2,2/))
    t = one/sqrt(2.0_wp)
    g2 = reshape((/t,-t/r0,r0*t,t/),(/2,2/))
    g = matmul(g2,g1)
    z3 = act(g,z)
    z3 = abs(z3)/cosh(d)*(sinh(abs(d))+iu)
    if(d < zero) then
      z3 = -conjg(z3)
    end if
    z2 = act(inv2x2(g),z3)
    return
  end function unproject

  subroutine fermi2rect(r,t,z)
    ! converts a single point (r,t) given in fermi coordinates (r=sinh(rho))
    ! into a complex number z in the Poincare half-plane.
    use util, only : asinh
    real(WP), intent(in) :: r,t
    complex(WP), intent(out) :: z
    real(WP) :: rho,x,y
    rho = asinh(abs(r))
    y = exp(t)/cosh(rho)
    !x = sign(sqrt(exp(2.0_wp*t)-y**2),r)
    x = r*exp(t)/cosh(rho)
    z = x+iu*y
    return
  end subroutine fermi2rect
 
  subroutine rect2fermi_x(z,r,t)
    ! Converts a single point z given as a complex number into Fermi
    ! coordinates. Here the origin in the point z = i and the reference
    ! geodesic is the y-axis. Here r = sinh(rho), where rho is the
    ! distance from the geodesic and positive when re(z) > 0 and t is
    ! the distance along the geodesic from i to the projection of z to
    ! the geodesic. t is positive when abs(z) > 1.
    complex(WP), intent(in) :: z
    real(WP), intent(out) :: r,t
    real(WP) :: rho
    !t = sign(dist(iu,iu*abs(z)),1.0_wp-abs(z))
    t = log(abs(z))
    !rho = sign(dist(iu*abs(z),z),real(z))
    !r = sinh(rho)
    r = real(z)/aimag(z)
    return
  end subroutine rect2fermi_x

  subroutine rect2fermi_x_generalized(z,x0,r0,r,t)
    ! Fermi coordinates wrt a geodesic line
    complex(WP), intent(in) :: z
    real(WP), intent(in) :: x0,r0 ! centre and radius of the geodesic
    real(WP), intent(out) :: r,t
    complex(WP) :: z2
    real(WP) :: g(2,2),a,b,c
    ! move z using a transformation which converts the geodesic 
    ! line into the imaginary axis
    g = reshape((/one,zero,-x0,one/),(/2,2/))
    if(r0 < 10.0e4_wp) then ! not a vertical line
      a = one/sqrt(r0)
      b = sqrt(r0)
      c = one/sqrt(two)
      g = matmul(reshape((/a,zero,zero,b/),(/2,2/)),g) ! shrinking/zooming
      g = matmul(reshape((/c,-c,c,c/),(/2,2/)),g) ! rotation
    end if
    z2 = act(g,z)
    !
    call rect2fermi_x(z2,r,t)
    return
  end subroutine rect2fermi_x_generalized

  subroutine rect2fermi_v(z,r,t)
    ! The vector version of rect2fermi_x
    complex(WP), dimension(:), intent(in) :: z
    real(WP), dimension(:), intent(out) :: r,t
    integer :: n,i
    n = size(z)
    if(n /= size(r) .or. n /= size(t)) then
      write(*,*) 'Error in rect2fermi_v: Wrong dimensions.'
      stop
    end if
    do i = 1,n
      call rect2fermi_x(z(i),r(i),t(i))
    end do
    return
  end subroutine rect2fermi_v

  function dist(z,w) result(r)
    ! hyperbolic distance of two points z and w, given as complex numbers
    complex(WP), intent(in) :: z,w
    real(WP) :: r
    r = log((abs(z-conjg(w))+abs(z-w))/(abs(z-conjg(w))-abs(z-w)))
    return
  end function dist

  function dist2(z,x0,r) result(rho)
    ! a signed distance of point z from a geodesic line. This is the Fermi rho
    ! coordinate w.r.t. that line. If r > 5000 the geodesic is assumed to be a
    ! vertical line. rho is negative, if z is on the left-hand side of the
    ! geodesic, otherwise it's positive.
    complex(WP), intent(in) :: z
    real(WP), intent(in) :: x0,r
    real(WP) :: rho,g(2,2),a,b,c
    complex(WP) :: z2
    ! mobius transform the geodesic into the imaginary axis
    ! this is done by first shifting the geodesic so that x0 -> 0,
    ! then shrinking/expanding it into the unit circle, and finally,
    ! rotating it.
    a = one/sqrt(r)
    b = sqrt(r)
    c = one/sqrt(two)
    g = reshape((/one,zero,-x0,one/),(/2,2/)) ! shifting
    if(r < 5000.0_wp) then
      g = matmul(reshape((/a,zero,zero,b/),(/2,2/)),g) ! shrinking
      g = matmul(reshape((/c,-c,c,c/),(/2,2/)),g)  ! rotation
    end if
    z2 = (g(1,1)*z+g(1,2))/(g(2,1)*z+g(2,2))
    rho = sign(dist(iu*abs(z2),z2),real(z2))
    return
  end function dist2

  function act(g,z) result(z2)
    ! Möbius transformation
    real(WP), intent(in) :: g(2,2)
    complex(WP), intent(in) :: z
    complex(WP) :: z2
    z2 = (g(1,1)*z+g(1,2))/(g(2,1)*z+g(2,2))
    return
  end function act

  function move(z1,d,x0,r) result(z2)
    ! moves a point z1 along a geodesic line a (signed) distance d
    ! here, x0 is the centre of the geodesic and r is it radius
    complex(WP), intent(in) :: z1
    real(WP), intent(in) :: d,x0,r
    complex(WP) :: z2
    real(WP), dimension(2,2) :: g
    g = motion(d,x0,r)
    z2 = (g(1,1)*z1+g(1,2))/(g(2,1)*z1+g(2,2))
    return
  end function move

  function motion(dis,x0,r) result(g)
    ! returns a Mobius transformation which moves a point along a geodesic line
    ! by a distance abs(dis). If dis < 0, the motion is counterclockwise (or downwards, if
    ! the geodesic is a vertical line). Otherwise the motion is
    ! clockwise. If the radius r is larger than 10^3, the geodesic is
    ! assumed to be a vertical line. Otherwise, it's a semicircle centred on the
    ! real axis at (x0,0).
    real(WP), intent(in) :: dis,x0,r
    real(WP), dimension(2,2) :: g
    real(WP), dimension(7,2,2) :: gs
    real(WP) :: a,b,c,d,e
    integer :: i
    a = one/sqrt(r)
    b = sqrt(r)
    c = one/sqrt(two)
    d = exp(dis/two)
    e = exp(-dis/two)
    if(r < 1000.0_wp) then
      gs(1,:,:) = reshape( (/one,zero,-x0,one/),(/2,2/))
      gs(2,:,:) = reshape( (/a,zero,zero,b/),   (/2,2/))
      gs(3,:,:) = reshape( (/c,-c,c,c/),        (/2,2/)) 
      gs(4,:,:) = reshape( (/d,zero,zero,e/),   (/2,2/))
      gs(5,:,:) = reshape( (/c,c,-c,c/),        (/2,2/))
      gs(6,:,:) = reshape( (/b,zero,zero,a/),   (/2,2/))
      gs(7,:,:) = reshape( (/one,zero,x0,one/), (/2,2/))
      g = reshape((/one,zero,zero,one/),(/2,2/)) 
      do i = 1,7
        g = matmul(gs(i,:,:),g)
      end do
    else
      g = reshape( (/d,zero,zero,e/),(/2,2/) )
    end if
    return
  end function motion

  function vect2fermi(z,v1) result(v2)
    ! a vector v1 given in rectangular coordinates is changed to fermi
    ! coordinates (r, t) (not (rho,t)), i.e., to a linear combination of the
    ! unit vectors corresponding to them. These depend on the coordinate z.
    ! This version makes use of the Jacobian.
    complex(WP), intent(in) :: z
    real(WP), dimension(2), intent(in) :: v1
    real(WP), dimension(2) :: v2
    real(WP) :: jac(2,2)
    jac = jacobi(z)
    v2 = matmul(jac,v1)
    return
  end function vect2fermi

  function dderiv(z,fr,ft,v) result(d)
    ! given a point z and the r- and t-derivatives of a function f
    ! at that point, and a vector v, return the directional derivative
    ! of f
    complex(WP), intent(in) :: z,fr,ft
    real(WP), dimension(2), intent(in) :: v
    complex(WP) :: d
    complex(WP) :: jac(2,2),n2(2,1),fv(1,2),r(1,1)
    n2(:,1) = v
    fv(1,1) = fr
    fv(1,2) = ft
    jac = jacobi(z)
    r = matmul(fv,matmul(jac,n2))
    d = r(1,1)
    return
  end function dderiv

  function dderiv2(fr,ft,v) result(d)
    ! given the r- and t-derivatives of a function f at some point and a
    ! vector v, return the directional derivative of f
    ! here the vector is given in the unit vector of (r,t)-coordinates
    complex(WP), intent(in) :: fr,ft
    real(WP), dimension(2), intent(in) :: v
    complex(WP) :: d
    d = fr*v(1)+ft*v(2)
    return
  end function dderiv2

  function jacobi(z) result(jac)
    ! calculate the Jacobian matrix ((dr/dx dr/dy) (dt/dx dt/dy))
    ! where (r,t) are the Fermi coordinates (r = sinh(rho)) and 
    ! (x,y) are the rectangular coordinates of point z.
    complex(WP), intent(in) :: z
    real(WP), dimension(2,2) :: jac
    real(WP) :: d,x,y
    x = real(z)
    y = aimag(z)
    d = x**2+y**2
    jac(1,1) = 1.0_wp/y ! dr/dx
    jac(1,2) = -x/y**2 ! dr/dy
    jac(2,1) = x/d ! dt/dx
    jac(2,2) = y/d ! dt/dy
    return
  end function jacobi

  
end module fermi
