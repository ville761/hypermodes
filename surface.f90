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


module surface

  ! A module related to the structure of the Riemann surface of
  ! signature (2,0).  Here the surface is represented as two
  ! right-angled octagons, and each octagon is composed of two hexagons
  ! which are reflections of each other on the hyperbolic plane. Each
  ! octagon represents a Y-piece (pair of pants), with 3 boundary
  ! segments of lengths ell1, ell2, ell3.                                   

  ! References: 
  !
  ! [1] A. Strohmaier and V. Uski, "A Rigorous Algorithm for the Computation of 
  ! Eigenvalues, Spectral Zeta Functions and Zeta-Determinants on Hyperbolic Surfaces", 
  ! arXiv:1110.2150
  !
  ! [2] P. Buser, Geometry and Spectra of Compact Riemann Surfaces,
  ! Birkhaeuser (Boston, 1992).

  use params
  implicit none

  private
  public :: init,getrelsingval,writeevec,writeerror, plot

  !----------------------------!
  ! Fenchel-Nielsen parameters !
  !----------------------------!

  ! length parameters
  real(WP) :: ell1,ell2,ell3
  ! twisting parameters
  real(WP) :: tw1,tw2,tw3

  !-------------------------------!
  ! Data used in the calculations !
  !-------------------------------!


  ! method to solve the ODE
  integer :: ode_method

  ! Boundary points on the right- and left-hand side
  complex(WP), dimension(:), allocatable :: zb_r,zb_l

  ! Fermi coordinates for the points
  real(WP), dimension(:), allocatable :: rb_r,tb_r,rb_l,tb_l

  ! normal vectors on the boundary points on the right-hand side
  real(WP), dimension(:,:), allocatable :: normals_r

  ! the same on the left-hand side
  real(WP), dimension(:,:), allocatable :: normals_l

  ! tangent vectors
  real(WP), dimension(:,:), allocatable :: tangents_r,tangents_l

  ! indices of boundary points on different boundary segments of each
  ! Y-piece. These are the segments with lengths ell2 and ell3. The
  ! indices are the same for left- and right-hand sides.
  integer, dimension(:), allocatable :: izb2,izb3

  ! indices of boundary points which are to be identified with their reflections
  integer, dimension(:), allocatable :: izbi,izbir

  ! number of these points
  integer :: nzb2,nzb3,nzbi

  ! symplectic relation between boundary points in the tangent bundle
  integer, dimension(:), allocatable :: sympl, dsympl

  !half the dimension of the symplectic matrix (see above)
  integer :: sympldim

  ! lengths of these segments
  real(WP) :: lb2,lb3,lbi ! here, lb2 = ell2, lb3 = ell3

  ! Number of boundary points on the shortest side of the hexagon
  integer :: nb1

  ! Total number of boundary points on each side
  integer :: nb

  ! number of points used in the calculation of the overlap matrix
  integer :: nr

  ! the minimal distance between non-adjacient sides of the boundary
  ! of the fundamental domain
  real :: LL

  ! Fermi coordinates for the internal points
  real(WP), dimension(:), allocatable :: ri,ti

  ! Fermi coordinates for the internal points (new version)
  real(WP), dimension(:), allocatable :: ri1,ti1,ri2,ti2

  ! logical arrays telling which points are on the left-hand side
  logical, dimension(:), allocatable :: li1,li2

  ! Fermi coordinates of the points used in the calculation of the
  ! overlap matrix
  real(WP), dimension(:), allocatable :: rp,tp

  ! accuracy parameter N, i.e. Fourier modes on the cylinder go from -N to +N
  integer :: N

  ! number of basis functions = 2*(2*N+1) which includes both symmetric
  ! and antisymmetric basis functions
  integer :: nm 

  ! number of boundary conditions
  integer :: nbc

  ! the matrix of differences used in the method
  complex(WP), dimension(:,:), allocatable :: Amat

  ! the matrix of all boundary data
  complex(WP), dimension(:,:), allocatable :: Bmat

  ! and its real counterparts
  real(WP), dimension(:,:), allocatable :: Amatr

  ! and its real counterparts
  real(WP), dimension(:,:), allocatable :: Bmatr

  ! normalization constant for the basis function
  ! this will be the L^2 Norm over a cylinder inscribed in the surface
  real(WP), dimension(:), allocatable :: nrms

 
  ! dimensions of Amat
  integer :: n1,n2

  ! parameter giving the length of the cylinder which defines the
  ! overlap matrix
  real(WP) :: rc

  ! relative and absolute tolerances used in the calculation of the basis functions
  real(WP) :: rtol,atol

  ! whether to impose the continuity of the tangential derivatives
  logical :: tans

  ! Volume of the cylinder of length rc and width ell1
  real(WP) :: Vol
  ! distance between adjacent point on each boundary segment
  real(WP) :: h2,h3,hi

  ! weights used in the quadrature formula, see getAmat2
  real(WP), dimension(:), allocatable :: wi,w2,w3

  ! prefactors of the error formulae for each boundary segment
  real(WP) :: werr2,werr3,werri

  ! auxiliary arrays
  real(WP), dimension(:), allocatable :: fr,gr
  real(WP), dimension(:,:), allocatable :: cf
  
  ! size of standard cell for plotting
  real(WP) :: dl
  
  ! indeces of the points inside the grid
  integer, dimension(:), allocatable :: igrid
  
  ! a rectangular grid of points inside the surface
  ! (rgrid/tgrid are the points in fermi coordinates, zgrid in
  ! rectangular ones).
  real(WP), dimension(:), allocatable :: rgrid,tgrid
  complex(WP), dimension(:), allocatable :: zgrid
  ! an alternative formulation of the grid
  real(WP), dimension(:), allocatable :: rvals, tvals
  complex(WP), dimension(:), allocatable :: xvals, yvals
  ! index array for the alternative grid definitions
  integer, dimension(:,:), allocatable :: ijgrid
  ! number of grid points
  integer :: ngrid
  ! number of grid points inside the polygon defining the surface
  integer :: nin
  
  contains

  subroutine init(ell1_,ell2_,ell3_,t1_,t2_,t3_,n_,nb1_,nr_,rc_, &
    rtol_,atol_,tans_,lam1_,ode_method_)
    ! subroutine which initializes the module data
    real(WP), intent(in) :: ell1_,ell2_,ell3_,rc_,t1_,t2_,t3_,rtol_,atol_
    integer, intent(in) :: n_,nb1_,nr_
    logical, intent(in) :: tans_
    real(WP), intent(in), optional :: lam1_
    integer, intent(in), optional :: ode_method_
  
    integer :: Nnew, nb1new

    ell1 = ell1_
    ell2 = ell2_
    ell3 = ell3_
    tw1 = t1_
    tw2 = t2_
    tw3 = t3_
    N = n_
    nb1 = nb1_
    ! if rc_ < 0, this will be reset to a default value in the subroutine
    ! genpoints()
    rc = rc_
    nr = nr_
    rtol = rtol_
    atol = atol_
    tans = tans_
    if(nr < 4) then
      write(*,*) 'Error in the input parameters. nr should be >= 4.'
      stop
    end if
    

    ! generate the boundary and internal points
    call genpoints()

    write(*,*) nb,'boundary points'


    ! number of basis functions to be used
    nm = 2*(2*N+1)
    allocate(nrms(nm))

    !-------------------------------------------------
    ! Predict the total number of boundary conditions.
    !-------------------------------------------------
    !
    ! Number of glueing conditions for the boundary segments of each Y-piece.
    ! These impose the continuity of the eigenfunctions and their
    ! normal derivatives.

    nbc = 2*(nzb2+nzb3)

    ! Add the number of conditions for the other two sides which are to
    ! be identified.

    nbc = nbc+4*nzbi

    ! if requested, also the continuity of the tangential derivatives is imposed
    if(tans) then
      nbc = nbc+nzb2+nzb3+2*nzbi
    end if

    ! dimensions of matrix Amat, used in the method
    n1 = nbc   
    n2 = nm
    allocate(Amat(n1,n2))
    allocate(Bmat(2*n1,n2))
    allocate(Amatr(n1,n2))
    allocate(Bmatr(2*n1,n2))
    ! volume of the cylinder
    Vol = 2.0_wp*ell1*rc

    return
  end subroutine init

  subroutine genpoints()
    
    ! Generate the boundary points of the octagons. These are in
    ! counterclockwise order. The first point is the lower corner point
    ! along the y-axis.
    !
    ! Method: First a right-angled hexagon with non-adjacent sides a,b,c
    ! is generated.  This is then reflected along the side a such that
    ! an octagon is obtained. Here a,b,c are defined in the same manner
    ! as in [2].  Finally, the fundamental domain is obtained by
    ! reflecting the octagon over the imaginary axis.
    !
    ! Additionally, np points to integrate the square moduli of the
    ! basis functions are generated


    use util, only : acosh,asinh,angle,box_random,init_random_seed
    use fermi, only : rect2fermi,vect2fermi,project,dist,unproject,fermi2rect

    real(WP) :: a,b,c,short
    complex(WP), dimension(6) :: corners
    real(WP) :: centres(5), radii(5),s,t3,ds,sides(6),ss,s1,s2
    real(WP) :: centres2(12), radii2(12), sides2(12)
    complex(WP), dimension(12,2) :: corners2
    integer :: ib,i,nb0,ii,itwist2,itwist3,j0,j,j1,j2
    real(WP) :: v(2),x0,x1,y0,y1,r,t,t0,t1,t2,dr,y2,r0,rmin,r1,x2,r2,rmin2,dt
    real(WP) :: r1c,r2c,t1c,t2c
    complex(WP) :: z,z1c,z2c,z1,z2,z3,z4,cor1,cor2
    logical :: lr1,lr2
    logical, dimension(:), allocatable :: lc

    ! Three sides of the hexagon are given by ell1/2, ell2/2 and ell3/2.
    ! Calculate the other sides a, b and c of the hexagon. See theorem 2.4.1 in
    ! P.  Buser's book.
    c = acosh((cosh(ell3/2.0_wp)+cosh(ell1/2.0_wp)*cosh(ell2/2.0_wp))/ &
      (sinh(ell1/2.0_wp)*sinh(ell2/2.0_wp)))
    a = asinh((sinh(c)/sinh(ell3/2.0_wp))*sinh(ell2/2.0_wp))
    b = asinh((sinh(c)/sinh(ell3/2.0_wp))*sinh(ell1/2.0_wp))

    

    ! Generate the right-angled hexagon, which is given by the centres and radii
    ! of the half-circles which are the geodesic boundaries of the hexagon.
    call gethexagon(a,b,c,centres,corners,radii,sides)

    !write the hexagon data into a file
    open(89,file='hexagon.out',status='unknown')
    do i = 1,5
      write(89,'(4G20.10)') centres(i),radii(i),corners(i+1)
    end do
    close(89)

    ! Get the specifications of the geodesics defining the whole fundamental
    ! domain.  Here the index i refers to the sides of the 12-gon. i=1 refers to
    ! the 'bottom' side, which has radius 1 and centre 0. The other sides are
    ! counted anticlockwise.
    radii2(4:7) = radii(2:5)
    sides2(4:7) = sides(2:5)
    centres2(4:7) = centres(2:5)
    corners2(5:7,1) = corners(3:5)
    corners2(4:7,2) = corners(3:6)
    ! sides 1-3 are obtained by reflections over the unit circle
    do i = 1,3
      radii2(i) = radii2(8-i)/abs(centres2(8-i)**2-radii2(8-i)**2)
      sides2(i) = sides2(8-i)
      centres2(i) = centres2(8-i)/(centres2(8-i)**2-radii2(8-i)**2)
      corners2(i,2) = 1.0_wp/conjg(corners2(7-i,2))
      corners2(i+1,1) = 1.0_wp/conjg(corners2(8-i,1))
    end do
    corners2(1,1) = -conjg(corners2(1,2))
    corners2(7,2) = -conjg(corners2(7,1))
    ! sides 8-12 are on the left-hand side of the imaginary axis
    do i = 8,12
      radii2(i) = radii2(14-i)
      sides2(i) = sides2(14-i)
      centres2(i) = -centres2(14-i)
      corners2(i,1:2) = -conjg(corners2(14-i,2:1:-1))
    end do

    ! save the corners
    open(99,file='domain.dat',status='unknown')
    do i = 1,12
      write(99,'(2G20.10)') corners2(i,1)
    end do
    close(99)

    ! Find the shortest side of the hexagon (counting only the three
    ! sides where boundary points are to be generated).
    short = minval(sides(2:4))

    ! Get the number of boundary points to be generated for both left-
    ! and right-hand side.  These are chosen such that an even number of
    ! points are generated on each boundary segment.

    nb = 0
    nb = nb+2*nint(real(nb1,wp)*sides(2)/short)-2
    nb = nb+4*nint(real(nb1,wp)*sides(4)/short/2.0_wp)-4
    nb = nb+2*2*nint(real(nb1,wp)*sides(3)/short/2.0_wp)

    ! Create the arrays for the boundary points and normal vectors and
    ! the corresponding index arrays. There are two sets of points, one
    ! for the right-hand side and one for the left-hand side.

    ! The points are saved in rectangular and Fermi coordinates. The
    ! latter are defined as z=(r,t) when asinh(r) is the (signed)
    ! distance from the imaginary axis and t is the (signed) distance
    ! from z0=i of the point obtained by projecting z onto the imaginary
    ! axis.

    allocate(zb_r(nb),rb_r(nb),tb_r(nb),normals_r(nb,2),tangents_r(nb,2))
    allocate(zb_l(nb),rb_l(nb),tb_l(nb),normals_l(nb,2),tangents_l(nb,2))
    allocate(izb2(nb),izb3(nb),izbi(nb),izbir(nb)) ! index arrays

    ! Create the arrays for the internal points, which are used to
    ! integrate the square moduli of the basis functions.

    allocate(rp(nr),tp(nr))


    ! Calculate the boundary points for each side required, and their
    ! normal vectors. Note that the corner points are duplicated here,
    ! since they have two normal vectors.
    !
    ! Tangent vectors are also calculated.  The points are generated in
    ! the clockwise order along the boundary of the octagon on the
    ! right-hand side of the y-axis.

    ! First, generate the points on the 2nd boundary segment of the
    ! Y-piece.    Half of this segment is the 4th side of the hexagon,
    ! and the other half is its reflection. A second set of points with
    ! twisting is    also generated.  Note that ell2 = 2*sides(4) and
    ! ell3 = 2*sides(2).
    ! For the second segment, there are two separate halfs, so the
    ! numerical integral over this segment is also evaluated in two
    ! parts. 
    nb0 = 4*nint(real(nb1,wp)*sides(4)/short/2.0_wp)-4 ! this is divisible by 4
    t0 = angle(corners(5)-centres(4))
    s = 0.0_wp ! this parameter determines zb_r
    ss = modulo(tw2*ell2,ell2) ! this parameter determines zb_l
    ds = ell2/real(nb0-1,wp)
    h2 = ds ! saving the distance between adjacent points
    nzb2 = 0
    do ib = 1,nb0
      if(s > sides(4)) then
        s1 = ell2-s
        lr1 = .true.
      else
        s1 = s
        lr1 = .false.
      end if
      s2 = ss
      lr2 = .false.
      if(ss > sides(4)) then
      !if(ss-sides(4)>ds/2.0_wp) then
        s2 = ell2-ss
        lr2 = .true.
      end if
      !else if(ss > ell2) then
      if(ss-ell2>ds/2.0_wp) then
        s2 = ss-ell2
        lr2 = .false.
      end if
      t1 = 2.0_wp*atan(exp(s1)*tan(t0/2.0_wp))
      t2 = 2.0_wp*atan(exp(s2)*tan(t0/2.0_wp))
      if(t1 < 0.0_wp) t1 = t1+pi
      if(t2 < 0.0_wp) t2 = t2+pi
      ! boundary point on the right-hand side
      zb_r(ib) = radii(4)*(cos(t1)+iu*sin(t1))+centres(4)
      ! normal and tangent vectors in rectangular coordinates. These are
      ! converted into Fermi coordinates at the end of the routine.
      normals_r(ib,:) = (/ -cos(t1), -sin(t1) /)*aimag(zb_r(ib))
      tangents_r(ib,:) = (/ -sin(t1), cos(t1) /)*aimag(zb_r(ib))
      ! boundary point on the left-hand side, reflected to the right-hand side
      ! (it will be reflected back to the left later on)
      zb_l(ib) = radii(4)*(cos(t2)+iu*sin(t2))+centres(4)
      normals_l(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_l(ib))
      tangents_l(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_l(ib))
      if(lr1) then
        call reflect_p(centres(4),radii(4),zb_r(ib),normals_r(ib,:),tangents_r(ib,:))
      end if
      if(lr2) then
        call reflect_p(centres(4),radii(4),zb_l(ib),normals_l(ib,:),tangents_l(ib,:))
      end if
      s = s+ds
      ss = modulo(ss+ds,ell2)
      nzb2 = nzb2+1
      izb2(nzb2) = ib
    end do
    i = nzb2
    lb2 = ell2 ! length of this segment

    ! Generate the points on the 3rd boundary segment of the Y-piece. Half of
    ! this segment is the 2nd side of the hexagon, and the other half is its
    ! reflection. A second set of points with twisting is also generated.
    ! Here, one should note that ell2 = 2*sides(4) and ell3 = 2*sides(2).
    nb0 = 2*nint(real(nb1,wp)*sides(2)/short)-2 ! this is an even number
    !print *,'nb3 = ',nb0
    t0 = angle(corners(3)-centres(2))
    ds = ell3/real(nb0-1,wp)
    h3 = ds ! saving the distance between adjacent points
    s = 0.0_wp ! this parameter determines zb_r
    ss = modulo(tw3*ell3,ell3) ! this parameter determines zb_l
    nzb3 = 0
    do ib = i+1,i+nb0
      if(s > sides(2)) then
        s1 = ell3-s
        lr1 = .true.
      else
        s1 = s
        lr1 = .false.
      end if
      s2 = ss
      lr2 = .false.
      if(ss > sides(2)) then
      !if(ss-sides(2) > ds/2.0_wp) then
        s2 = ell3-ss
        lr2 = .true.
      end if
      !else if(ss > ell3) then
      if(ss-ell3>ds/2.0_wp) then
        s2 = ss-ell3
        lr2 = .false.
      end if
      t1 = 2.0_wp*atan(exp(s1)*tan(t0/2.0_wp))
      t2 = 2.0_wp*atan(exp(s2)*tan(t0/2.0_wp))
      if(t1 < 0.0_wp) t1 = t1+pi
      if(t2 < 0.0_wp) t2 = t2+pi
      ! boundary point on the right-hand side
      zb_r(ib) = radii(2)*(cos(t1)+iu*sin(t1))+centres(2)
      normals_r(ib,:) = (/ -cos(t1), -sin(t1) /)*aimag(zb_r(ib))
      tangents_r(ib,:) = (/ -sin(t1), cos(t1) /)*aimag(zb_r(ib))
      ! boundary point on the left-hand side, reflected to the right-hand side
      ! (it will be reflected back to the left later on)
      zb_l(ib) = radii(2)*(cos(t2)+iu*sin(t2))+centres(2)
      normals_l(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_l(ib))
      tangents_l(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_l(ib))
      if(lr1) then
        call reflect_p(centres(2),radii(2),zb_r(ib),normals_r(ib,:),tangents_r(ib,:))
      end if
      if(lr2) then
        call reflect_p(centres(2),radii(2),zb_l(ib),normals_l(ib,:),tangents_l(ib,:))
      end if
      s = s+ds
      ss = modulo(ss+ds,ell3)
      nzb3 = nzb3+1
      izb3(nzb3) = ib
    end do
    i = i+nzb3
    lb3 = ell3 ! length of this segment

    ! Generate points on the 3rd side of the hexagon.  This side will be
    ! identified with its reflection, to make a Y-piece.
    nb0 = 2*nint(real(nb1,wp)*sides(3)/short/2.0_wp) 
    t1 = angle(corners(4)-centres(3))
    s = 0.0_wp
    ds = sides(3)/real(nb0-1,wp)
    hi = ds ! saving the distance between adjacent points
    nzbi = 0
    do ib = i+1,i+nb0
      t2 = 2.0_wp*atan(exp(s)*tan(t1/2.0_wp))
      if(t2 < 0.0_wp) t2 = t2+pi
      ! points and vectors on the right-hand side
      zb_r(ib) = radii(3)*(cos(t2)+iu*sin(t2))+centres(3)
      normals_r(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_r(ib))
      tangents_r(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_r(ib))
      ! points and vectors on the left-hand side, which are the
      ! same up to a symmetry. The symmetry operation will be taken care
      ! of below
      zb_l(ib) = zb_r(ib)
      normals_l(ib,:) = normals_r(ib,:)
      tangents_l(ib,:) = tangents_r(ib,:)
      s = s+ds
      nzbi = nzbi+1
      izbi(nzbi) = ib
    end do
    i = i+nb0
    lbi = sides(3) ! length of this segment

    ! Reflect these points and vectors.
    nb0 = nzbi
    call reflect(centres(3),radii(3),zb_r(izbi(1):izbi(nb0)),normals_r(izbi(1):izbi(nb0),:),  &
       tangents_r(izbi(1):izbi(nb0),:),zb_r(i+1:i+nb0),normals_r(i+1:i+nb0,:),tangents_r(i+1:i+nb0,:))
    call reflect(centres(3),radii(3),zb_l(izbi(1):izbi(nb0)),normals_l(izbi(1):izbi(nb0),:),  &
       tangents_l(izbi(1):izbi(nb0),:),zb_l(i+1:i+nb0),normals_l(i+1:i+nb0,:),tangents_l(i+1:i+nb0,:))
    do ib = 1,nb0
      izbir(ib) = i+ib
    end do
    i = i+nb0

    ! get the Fermi coordinates (r,t)
    call rect2fermi(zb_r,rb_r,tb_r)
    call rect2fermi(zb_l,rb_l,tb_l)

    ! Update the points zb_l and the vectors to be on the left-hand
    ! side
    rb_l = -rb_l
    zb_l = -conjg(zb_l)
    normals_l(:,1) = -normals_l(:,1)
    tangents_l(:,1) = -tangents_l(:,1)

    ! Compute dimension of symplectic data space and allocate symplvec
    sympldim = 2*(2*nzbi + nzb2 + nzb3)
    allocate(sympl(sympldim),dsympl(sympldim))
   
    ! write the points into a file
    !open(99,file='z.dat',status='unknown')
    !do ib = 1,nzb2
    !   write(99,'(3G20.10)') zb_r(izb2(ib)),rb_r(izb2(ib))
    !end do
    !do ib = 1,nzb3
    !   write(99,'(3G20.10)') zb_r(izb3(ib)),rb_r(izb3(ib))
    !end do
    !do ib = 1,nzbi
    !   write(99,'(3G20.10)') zb_r(izbi(ib)),rb_r(izbi(ib))
    !end do
    !do ib = 1,nzbi
    !   write(99,'(3G20.10)') zb_r(izbir(ib)),rb_r(izbir(ib))
    !end do
    !close(99)
    !open(99,file='z2.dat',status='unknown')
    !do ib = 1,nzb2
    !   write(99,'(4G20.10)') zb_r(izb2(ib)),zb_l(izb2(ib))
    !end do
    !close(99)
    !open(99,file='z2a.dat',status='unknown')
    !do ib = 1,nzb2/2
    !   write(99,'(4G20.10)') zb_r(izb2(ib)),zb_l(izb2(ib))
    !end do
    !close(99)
    !open(99,file='z2b.dat',status='unknown')
    !do ib = nzb2/2+1,nzb2
    !   write(99,'(4G20.10)') zb_r(izb2(ib)),zb_l(izb2(ib))
    !end do
    !close(99)
    !open(99,file='z3.dat',status='unknown')
    !do ib = 1,nzb3
    !   write(99,'(4G20.10)') zb_r(izb3(ib)),zb_l(izb3(ib))
    !end do
    !close(99)
    !open(99,file='z3a.dat',status='unknown')
    !do ib = 1,nzb3/2
    !   write(99,'(4G20.10)') zb_r(izb3(ib)),zb_l(izb3(ib))
    !end do
    !close(99)
    !open(99,file='z3b.dat',status='unknown')
    !do ib = nzb3/2+1,nzb3
    !   write(99,'(4G20.10)') zb_r(izb3(ib)),zb_l(izb3(ib))
    !end do
    !open(99,file='zr1.dat',status='unknown')
    !do ib = 1,nzbi
    !   write(99,'(4G20.10)') zb_r(izbi(ib)),zb_l(izbi(ib))
    !end do
    !close(99)
    !open(99,file='zr2.dat',status='unknown')
    !do ib = 1,nzbi
    !   write(99,'(4G20.10)') zb_r(izbir(ib)),zb_l(izbir(ib))
    !end do
    !close(99)

    ! convert the normals and tangents into (r,t)-coordinates
    do ib = 1,nb
      v = vect2fermi(zb_r(ib),normals_r(ib,:))
      normals_r(ib,:) = v
      v = vect2fermi(zb_l(ib),normals_l(ib,:))
      normals_l(ib,:) = v
      v = vect2fermi(zb_r(ib),tangents_r(ib,:))
      tangents_r(ib,:) = v
      v = vect2fermi(zb_l(ib),tangents_l(ib,:))
      tangents_l(ib,:) = v
    end do


    write(*,*) 'r-range of boundary data: '
    write(*,'("[",G20.12,",",G20.12,"]")') minval(rb_r),maxval(rb_r)
    ! reset rc if required/requested
    if(rc < zero) then
    !This is used to get normalized matrices
    !thus integrate over an inscribed cylinder.
      rc = 1.0_wp*minval(rb_r)
      !write(*,'(A,G24.12)') 'rc was reset to be ',rc
    end if

    !---------------------------------------------------------------!
    ! Compute the minimal distance between nonadjacianet sides      !
    ! of the onctagon
    !---------------------------------------------------------------!
    
    LL = MIN(ell1, ell2, ell3, 2*a, 2*b, 2*c, 2*acosh(1+rc**2))
    write(*,*) 'Minimal distance between non-adjacient sides estimates as: '
    write(*,*) LL

    !---------------------------------------------------------------!
    ! Get the points used in the calculation of the overlap matrix. !
    ! The Fermi coordinates of these are stored in rp and tp.       !
    !---------------------------------------------------------------!
    dr = rc/real(nr-1,wp)
    tp = 0.0_wp ! t-values are not needed in the calculation
    do i = 1,nr
      rp(i) = real(i-1,wp)*dr
    end do
    ! allocate the arrays used in the spline integration
    allocate(fr(nr),gr(nr),cf(3,nr))
    close(99)

    return
  end subroutine genpoints

  subroutine getrelsingval(lam,sig)
    ! Calculate the subspace angle sigs(1) and the following singular
    ! values, if requested.
    use linalg, only : qr0, svdlist
    implicit none
    real(WP), intent(in) :: lam
    real(WP), dimension(:), intent(out) :: sig
    !if bundle valued we need complex matrices. For the moment real is enough
    !complex(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABmat
    real(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABmat
    real(WP), dimension(:), allocatable :: sigs
    integer :: ns ! the number of singular values to be returned
    integer :: n12,n22,i,j
    call getAB(lam)
    n12 = size(Amatr,1)
    n22 = size(Amatr,2)
    allocate(sigs(n22))
    ns = min(size(sig),n22)
    allocate(ABmat(3*n1,n2),Qmat(3*n1,n2),Rmat(n2,n2))
    ABmat(1:n1,:) = Amatr
    ABmat(n1+1:3*n1,:) = Bmatr
    call qr0(ABmat,Qmat,Rmat)
    call svdlist(Qmat(1:n1,:),sigs,ns)      
    deallocate(ABmat,Qmat,Rmat)
    sig = -1.0_wp
    sig(1:ns) = sigs(1:ns)
    deallocate(sigs)
    return
  end subroutine getrelsingval

subroutine writeevec(lam,sig0,nsig,nouf)
    ! write the eigenvector(s) corresponding to eigenvalue lam into a file
    ! These vectors are coefficients of the modes. If nsig > 1, multiplicity of
    ! the eigenvalue is assumed.
    ! Here the eigenvector coefficients are for non-normalized
    ! eigenfunctions. 
    use linalg, only : qr0,rlinsolve, rsvddcmp
    use basis, only : fz
    use util, only : sort
    implicit none

    real(WP), intent(in) :: lam
    real(WP) :: sig0 ! threshold for singular values
    integer, intent(in) :: nsig ! (max) number of singular vectors requested
    integer, intent(in) :: nouf ! output channel number

    integer :: isig ! number of small singular values

    real(WP) :: err1, deltalam
    real(WP) :: symplform, normconst
    real(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABMat
    real(WP), dimension(:,:), allocatable :: u,v,w,sw1,sw2, tildew
    complex(WP), dimension(:,:), allocatable :: cmplxw
    real(WP), dimension(:,:), allocatable :: esu, esv
    real(WP), dimension(:), allocatable :: esigs, wreal

    integer, dimension(:), allocatable :: ix

    real(WP), dimension(:), allocatable :: s
    integer :: im,ns,j,i,m
    complex(WP) :: twist1,twist2,twist3
    real(WP) :: el
    character(len=12) :: muoto
    integer :: n12,n22,nb11

    real(WP), dimension(:,:), allocatable :: minner ! matrix of inner product of degenerate eigenvalues

    ns = min(nbc,n2)

    if(nsig < 1 .or. nsig > ns) then
      write(*,*) 'Error in writeevec: nsig too large or small. nsig ns ',nsig,ns
      stop
    end if

    allocate(w(n2,nsig))

    call getAB(lam)
    n12 = size(Amat,1)
    n22 = size(Amat,2)
    nb11 = size(Bmat,1)
    allocate(s(ns))
    allocate(u(n12,ns))
    allocate(v(n22,ns))
    allocate(sw1(nb11,nsig))
    allocate(sw2(nb11,nsig))
    allocate(ABmat(3*n12,n22),Qmat(3*n12,n22),Rmat(n22,n22))
    ABmat(1:n12,:) = Amatr
    ABmat(n12+1:3*n12,:) = Bmatr
    call qr0(ABmat,Qmat,Rmat)

    !do the svd now!
    call rsvddcmp(Qmat(1:n12,:),s,v)
    
    !Now proceed solving!
    do j = 1,nsig
        call rlinsolve(Rmat,v(:,j),w(:,j))
    end do
   deallocate(ABmat,Qmat,Rmat)

   
    ! time to count how many eigenvalue we have
    isig =0
    do j = 1,nsig
        if(s(j)<sig0) then
          isig = isig + 1
        end if
    end do
    

    ! Use Green's formula to normalize the basis function (this needs reasonable accuracy in the solvers)
    deltalam = 1000_wp * lam * sqrt(eps)
    do j = 1,isig
        sw1(:,j) = MATMUL(Bmatr(:,:),w(:,j))
    end do
    call getAB(lam + deltalam)
    do j = 1,isig
        sw2(:,j) = MATMUL(Bmatr(:,:),w(:,j))
    end do
    do j = 1,isig
         sw2(:,j) = ( sw2(:,j) - sw1(:,j) ) / deltalam
    end do
    do j = 1,isig
        symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),j)*sw2(dsympl(im),j) + sw1(dsympl(im),j)*sw2(sympl(im),j)
        end do
        normconst = sqrt(abs(symplform))
        w(:,j) = w(:,j) / normconst
        ! in case isig > 1 we will need sw1 and sw2 for normalization later on
        if (isig > 1) then
          sw1(:,j) = sw1(:,j) / normconst
          sw2(:,j) = sw2(:,j) / normconst
        end if
    end do

    ! in case isig>1 lets orthonormalize the basis. We can compute the real a and complex inner products
    if (isig > 1) then
     allocate(minner(isig,isig))
     ! now upper and lower triangular part assuming that we are more or less self-adjoint
     ! if boundary quasi-orthogonality holds this is in vain. On the other hand it does not do any harm either
     ! to orthogonalise again
     do i = 1,isig
      ! we already computed the diagonal
      minner(i,i) = 1.0_wp
      do j = i+1 , isig
      symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),i)*sw2(dsympl(im),j) +  sw1(dsympl(im),i)*sw2(sympl(im),j)
        end do
      minner(i,j) = symplform
      minner(j,i) = minner(i,j)
      end do
     end do 
     ! now find an ONB using spectral decomposition
     allocate(esu(isig,isig),esv(isig,isig),esigs(isig))
     ! write(*,*) minner
     call rsvddcmp(minner,esigs,esv)
     allocate(tildew(n2,isig))
     do i=1,isig
      tildew(:,i) = zero
      do j = 1,isig
       tildew(:,i) = tildew(:,i) + esv(j,i)*w(:,j)
      end do
      w(:,i) = tildew(:,i)/sqrt(esigs(i))
     end do
     deallocate(minner,esu,esv,esigs,tildew)
    end if
    
    !we would like to have that with respect to the original basis (without normalization)        
    do j = 1,isig
        do im = 1,n2
         w(im,j) = w(im,j)/nrms(im)
        end do
    end do
    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)
    
    allocate(cmplxw(n2,isig))

    ! now translate back to the complex basis
    do j = 1,isig
     call tocomplex(w(:,j),cmplxw(:,j))
    end do

    ! save the (right) nsig eigenvectors with singular value smaller than sig0 into the output file
    if(muoto=='FORMATTED') then
      !write(nouf,*) n2
      do im = 1,n2
        if(im <= 2*N+1) then
          m = im-1-N
        else
          m = im-3*N-2
        end if
        write(nouf,'(I5)',advance='no') m
        do j = 1,isig
            write(nouf,'(2G20.10)',advance='no') cmplxw(im,j)
        end do
        write(nouf,*) 
      end do
    else
      write(nouf) n2
      do j = 1,isig
          write(nouf) cmplxw(:,j)
      end do
    end if

    
    deallocate(s,u,v,w,cmplxw,sw1,sw2)
    return
  end subroutine writeevec



subroutine writeerror(lam,sig0,nsig,nouf,fm2)
    
    ! write the theoretical error(s) corresponding to eigenvalue lam into a file    

    use linalg, only : qr0,rlinsolve, norm, rsvddcmp
    use basis, only : fz
    implicit none
    !format string for the best output
    character(len=100),intent(in) :: fm2
    real(WP), intent(in) :: lam
    real(WP) :: sig0 ! threshold for singular values to be considered
    integer, intent(in) :: nsig ! (max) number of errors of singular vectors requested
    integer, intent(in) :: nouf ! output channel number

    real(WP) :: err1
    !complex(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABMat
    real(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABMat
    !complex(WP), dimension(:,:), allocatable :: u,v,w
    real(WP), dimension(:,:), allocatable :: v,w
    real(WP), dimension(:), allocatable :: error
    real(WP), dimension(:), allocatable :: s
    integer :: im,ns,j,i,m
    complex(WP) :: twist1,twist2,twist3
    real(WP) :: el
    character(len=12) :: muoto
    integer :: n12,n22

    ns = min(nbc,n2)

    if(nsig < 1 .or. nsig > ns) then
      write(*,*) 'Error in writeerror: nsig too large or small. nsig ns ',nsig,ns
      stop
    end if

    allocate(w(n2,nsig))
    allocate(error(nsig))

    call getAB(lam)
    n12 = size(Amat,1)
    n22 = size(Amat,2)
    allocate(s(ns))
    allocate(v(n22,ns))
    allocate(ABmat(3*n12,n22),Qmat(3*n12,n22),Rmat(n22,n22))
    ABmat(1:n12,:) = Amatr
    ABmat(n12+1:3*n12,:) = Bmatr
    call qr0(ABmat,Qmat,Rmat)

    !do the svd now!
    call rsvddcmp(Qmat(1:n12,:),s,v)
    
    !Now proceed solving!
    do j = 1,nsig
        call rlinsolve(Rmat,v(:,j),w(:,j))
    end do
    !The error is now calculated from the singular vectors!
    do j = 1,nsig
        call rlinsolve(Rmat,v(:,j),w(:,j))
        error(j) = 5*( 33 / ( LL ** 2) + 6 / LL + 1)*norm(MATMUL(Amatr,w(:,j)))/norm(w(:,j))
    end do

    deallocate(ABmat,Qmat,Rmat)

    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)

    write(nouf,fm2) lam, error(:)

    deallocate(s,v,w,error)
    return
  end subroutine writeerror


  subroutine plot(lam,nsig,nouf,dl_,sig0)
    ! plot the eigenfunction corresponding to eigenvalue lam into a file
    use linalg, only : qr0, rlinsolve, rsvddcmp
    use basis, only : fz
    use fermi, only : fermi2rect
    use util, only : sort
    implicit none

    real(WP), intent(in) :: lam,dl_,sig0
    integer, intent(in) :: nsig ! maximal number of singular values
    integer, intent(in) :: nouf ! output channel number

    integer :: isig ! number of small singular values
   
    real(WP), dimension(:,:), allocatable :: v
    real(WP), dimension(:,:), allocatable :: eigf_r,eigf_l
    real(WP), dimension(:), allocatable :: s
    integer :: ns,i,m,im,j
    complex(WP), dimension(:,:), allocatable :: f_r,dfr_r,dft_r,dfn_r
    complex(WP), dimension(:,:), allocatable :: f_l,dfr_l,dft_l,dfn_l
    complex(WP) :: twist1,twist2,twist3
    real(WP) :: x
    real(WP), dimension(:,:), allocatable :: minner ! matrix of inner product of degenerate eigenvalues
	
    real(WP) :: deltalam
    real(WP) :: symplform, normconst
    real(WP), dimension(:,:), allocatable :: Qmat,Rmat,ABMat
    real(WP), dimension(:,:), allocatable :: sw1,sw2,w, tildew
    real(WP), dimension(:,:), allocatable :: esu, esv
    real(WP), dimension(:), allocatable :: esigs
    complex(WP), dimension(:,:), allocatable :: cmplxw
    real(WP) :: el
    character(len=12) :: muoto
    integer :: n12,n22,nb11
    
    !re-organizing grid needs an index array
    integer, dimension(:,:), allocatable :: integer
    
    ns = min(nbc,n2)


    dl = dl_
	
    allocate(w(n2,nsig))

    call getAB(lam)
    n12 = size(Amat,1)
    n22 = size(Amat,2)
    nb11 = size(Bmat,1)
    allocate(s(ns))
    allocate(v(n22,ns))
    allocate(sw1(nb11,nsig))
    allocate(sw2(nb11,nsig))
    allocate(ABmat(3*n12,n22),Qmat(3*n12,n22),Rmat(n22,n22))
    ABmat(1:n12,:) = Amatr
    ABmat(n12+1:3*n12,:) = Bmatr
    call qr0(ABmat,Qmat,Rmat)

    !do the svd now!
    call rsvddcmp(Qmat(1:n12,:),s,v)
    
    !Now proceed solving!
    do j = 1,nsig
        call rlinsolve(Rmat,v(:,j),w(:,j))
    end do
   deallocate(ABmat,Qmat,Rmat)

  ! time to count how many eigenvalue we have
    isig =0
    do j = 1,nsig
          if(s(j)<sig0) then
          isig = isig + 1
        end if
    end do

  
   

  ! Use Green's formula to normalize the basis function (this needs reasonable accuracy in the solvers)
    deltalam = 1000_wp * lam * sqrt(eps)
    do j = 1,isig
        sw1(:,j) = MATMUL(Bmatr(:,:),w(:,j))
    end do
    call getAB(lam + deltalam)
    do j = 1,isig
        sw2(:,j) = MATMUL(Bmatr(:,:),w(:,j))
    end do
    do j = 1,isig
         sw2(:,j) = ( sw2(:,j) - sw1(:,j) ) / deltalam
    end do
    do j = 1,isig
        symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),j)*sw2(dsympl(im),j) + sw1(dsympl(im),j)*sw2(sympl(im),j)
        end do
        normconst = sqrt(abs(symplform))
        w(:,j) = w(:,j) / normconst
        ! in case isig > 1 we will need sw1 and sw2 for normalization later on
        if (isig > 1) then
          sw1(:,j) = sw1(:,j) / normconst
          sw2(:,j) = sw2(:,j) / normconst
        end if
    end do

    ! in case isig>1 lets orthonormalize the basis. 
    if (isig > 1) then
     allocate(minner(isig,isig))
     ! now upper and lower triangular part assuming that we are more or less self-adjoint
     ! if boundary quasi-orthogonality holds this is in vain. On the other hand it does not do any harm either
     ! to orthogonalise again
     do i = 1,isig
      ! we already computed the diagonal
      minner(i,i) = 1.0_wp
      do j = i+1 , isig
      symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),i)*sw2(dsympl(im),j) +  sw1(dsympl(im),i)*sw2(sympl(im),j)
        end do
      minner(i,j) = symplform
      minner(j,i) = minner(i,j)
      end do
     end do 
     ! now find an ONB using spectral (=singular value) decomposition
     allocate(esu(isig,isig),esv(isig,isig),esigs(isig))
     ! write(*,*) minner
     call rsvddcmp(minner,esigs,esv)
     allocate(tildew(n2,isig))
     do i=1,isig
      tildew(:,i) = zero
      do j = 1,isig
       tildew(:,i) = tildew(:,i) + esv(j,i)*w(:,j)
      end do
      w(:,i) = tildew(:,i)/sqrt(esigs(i))
     end do
     deallocate(minner,esu,esv,esigs,tildew)
    end if
    
    !we would like to have that with respect to the original basis (without normalization)        
    do j = 1,isig
        do im = 1,n2
         w(im,j) = w(im,j)/nrms(im)
        end do
    end do
    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)
    
    allocate(cmplxw(n2,isig))

    ! now translate back to the complex basis
    do j = 1,isig
     call tocomplex(w(:,j),cmplxw(:,j))
    end do
    


    ! create a rectangular grid inside the surface, if not already done
    ! so

    if(.not.allocated(rgrid)) call setgrid()

    ! save into file for testing
    !open(34,file='zgridin.dat',status='unknown')
    !do i = 1,ngrid
    !  if(igrid(i) /= 0) then
    !    write(34,'(2G20.10)') zgrid(i)
    !  end if
    !end do
    !close(34)
    !open(34,file='zgridout.dat',status='unknown')
    !do i = 1,ngrid
    !  if(igrid(i) == 0) then
    !    write(34,'(2G20.10)') zgrid(i)
    !  end if
    !end do
    !close(34)

    allocate(f_r(nin,nm),dfr_r(nin,nm),dft_r(nin,nm),dfn_r(nin,nm))
    allocate(f_l(nin,nm),dfr_l(nin,nm),dft_l(nin,nm),dfn_l(nin,nm))
    allocate(eigf_r(nin,isig),eigf_l(nin,isig))

    ! evaluate the basis functions at the grid points which are inside the polygon
    call fz(0,ell1,lam,N,rgrid(1:nin),tgrid(1:nin),rtol,atol,f_r(:,1:nm/2),dfr_r(:,1:nm/2),dft_r(:,1:nm/2))
    call fz(1,ell1,lam,N,rgrid(1:nin),tgrid(1:nin),rtol,atol,f_r(:,nm/2+1:nm),dfr_r(:,nm/2+1:nm),dft_r(:,nm/2+1:nm))

    ! apply the first twisting parameter to get the corresponding values
    ! on the left-hand side

    ! antisymmetric functions
    do m = -N,N
      twist1 = exp(twopi*iu*tw1*real(m,wp))
      im = m+N+1
      f_l(:,im) = -f_r(:,im)*twist1
    end do

    ! symmetric functions
    do m = -N,N
      twist1 = exp(twopi*iu*tw1*real(m,wp))
      im = m+3*N+2
      f_l(:,im) = f_r(:,im)*twist1
    end do


    ! calculate the eigenfunction at the grid points
    
    do j = 1,isig
     eigf_r(:,j) = zero
     eigf_l(:,j) = zero
     do im = 1,n2
       eigf_r(:,j) = eigf_r(:,j) + cmplxw(im,j) * f_r(:,im)
       eigf_l(:,j) = eigf_l(:,j) + cmplxw(im,j) * f_l(:,im)
     end do
    end do
      
    
    
    ! save into the output file
    j = 0
    do i = 1,ngrid
      if(igrid(i) /= 0) then
        j = j+1
        write(nouf,'(4G20.10)',advance='no') zgrid(i)
        do im = 1,isig
         write(nouf,'(4G20.10)',advance='no') real(eigf_r(j,im),WP)
        end do
        write(nouf,*)
        write(nouf,'(4G20.10)',advance='no') -conjg(zgrid(i))
        do im = 1,isig
         write(nouf,'(4G20.10)',advance='no') real(eigf_l(j,im),WP)
        end do
        write(nouf,*)
      else
        write(nouf,'(4G20.10)',advance='no') zgrid(i)
        do im = 1,isig
         write(nouf,'(4G20.10)',advance='no') zero
        end do
        write(nouf,*)
        write(nouf,'(4G20.10)',advance='no') -conjg(zgrid(i))
        do im = 1,isig
         write(nouf,'(4G20.10)',advance='no') zero
        end do
        write(nouf,*)
      end if
    end do

    deallocate(s,v,w,cmplxw,sw1,sw2)
    deallocate(f_r,dfr_r,dft_r,dfn_r)
    deallocate(f_l,dfr_l,dft_l,dfn_l)
    deallocate(eigf_r,eigf_l)
    return
  end subroutine plot
  
subroutine setgrid()
    !------------------------------------------------------------!
    ! Create a rectangular grid of points on the surface. This   !
    ! will depend on the parameter dl. Each cell in the grid has !
    ! an approximate area of dl**2 in the eucledian metric NB:   !
    ! Only the right-hand side of the surface is included in the !
    ! grid. The left-hand side will be obtained by symmetry.     !
    !------------------------------------------------------------!
    use fermi, only : rect2fermi
    use util, only : acosh,asinh
    real(WP) :: a,b,c,x1,x2,y1,y2,x,y,r,t
    complex(WP) :: z,z2
    complex(WP), dimension(6) :: corners1
    complex(WP), dimension(8) :: corners
    real(WP) :: centres(5), radii(5), sides(6)
    integer :: i,j,nout
    logical :: inside(2)

    if(allocated(rgrid)) deallocate(rgrid)
    if(allocated(tgrid)) deallocate(tgrid)
    if(allocated(zgrid)) deallocate(zgrid)
    if(allocated(igrid)) deallocate(igrid)

    ! find the hexagon which forms one quadrant of the whole surface
    c = acosh((cosh(ell3/2.0_wp)+cosh(ell1/2.0_wp)*cosh(ell2/2.0_wp))/ &
      (sinh(ell1/2.0_wp)*sinh(ell2/2.0_wp)))
    a = asinh((sinh(c)/sinh(ell3/2.0_wp))*sinh(ell2/2.0_wp))
    b = asinh((sinh(c)/sinh(ell3/2.0_wp))*sinh(ell1/2.0_wp))
    call gethexagon(a,b,c,centres,corners1,radii,sides)

    ! find the corners of the whole surface, laid out on the hyperbolic
    ! plane (the right-most corners is n:o 1, and the rest are given in
    ! the clockwise order). Alex's picture helps here.
    corners(1) = corners1(5)
    corners(2) = corners1(4)
    corners(3) = corners1(3)
    corners(4) = 1.0_wp/conjg(corners1(3))
    corners(5) = 1.0_wp/conjg(corners1(4))
    corners(6) = 1.0_wp/conjg(corners1(5))
    corners(7) = 1.0_wp/conjg(corners1(1))
    corners(8) = corners1(6)

    ! find a rectangle circumscribing the right half of the surface
    x1 = 0.0_wp
    x2 = maxval(real(corners))
    y1 = minval(aimag(corners))
    y2 = maxval(aimag(corners))

    ! initialize the grid
    y = y1
    ngrid = 0
    do while(y <= y2)
      x = x1 + dl/2.0_wp
      do while(x <= x2)
        ngrid = ngrid+1
        x=x+dl!/y
      end do
      y=y+dl!/y
    end do
    allocate(rgrid(ngrid),tgrid(ngrid),zgrid(ngrid),igrid(ngrid))

    ! store the grid point coordinates and check which grid points are
    ! inside the polygon
    y = y1
    j = 0
    nin = 0
    igrid = 0
    do while(y <= y2)
      x = x1+dl/2.0_wp
      do while(x <= x2)
        j = j+1
        z = x+iu*y
        zgrid(j) = z
        ! check if z is inside the polygon defining the surface.
        inside = .true.
        z2 = z
        do i = 1,2 ! check both the 1st and 2nd hexagons defining the
                   ! right-hand side of the surface
          if(abs(z2-centres(1)) <= radii(1)) inside(i) = .false.
          if(abs(z2-centres(2)) <= radii(2)) inside(i) = .false.
          if(abs(z2-centres(3)) <= radii(3)) inside(i) = .false.
          if(abs(z2-centres(4)) <= radii(4)) inside(i) = .false.
          if(abs(z2-centres(5)) >= radii(5)) inside(i) = .false.
          z2 = 1.0_wp/conjg(z2)
        end do
        if(inside(1) .or. inside(2)) then
          nin = nin+1
          igrid(j) = nin
        end if
        x = x + dl!/y
      end do
      y = y + dl!/y
    end do

    ! find the fermi coordinates of the inside points
    j = 0
    do i = 1,ngrid
      z = zgrid(i)
      if(igrid(i) /= 0) then
        j = j+1
        call rect2fermi(z,r,t)
        rgrid(j) = r
        tgrid(j) = t
      end if
    end do

    return
  end subroutine setgrid
  

 

  subroutine getAB(lam)
    ! construct matrices A and B
    ! matrix A contains the difference of function values, tangential derivatives
    ! and their normal derivatives along the glued sides,
    ! the matrix B contains the values
    ! of the function and its normal and tangential derivatives at the boundary
    ! points.
    ! this also keeps track of the symplectic relation on the boundary data space
    ! hidden in the structure of the matrix B

    use basis, only : fz
    use util, only : fderiv
    real(WP), intent(in) :: lam
    integer :: ib,im,irow,m,nall,symplcounter
    real(WP), dimension(:), allocatable :: r,t
    complex(WP), dimension(:,:), allocatable :: f,dfr,dft,fp
    complex(WP), dimension(:,:), allocatable :: f_r,dfr_r,dft_r,dfn_r,dftan_r
    complex(WP), dimension(:,:), allocatable :: f_l,dfr_l,dft_l,dfn_l,dftan_l
    complex(WP) :: twist1

    Amat = 0.0_wp
    Bmat = 0.0_wp

    allocate(f_r(nb,nm),dfr_r(nb,nm),dft_r(nb,nm),dfn_r(nb,nm),dftan_r(nb,nm))
    allocate(f_l(nb,nm),dfr_l(nb,nm),dft_l(nb,nm),dfn_l(nb,nm),dftan_l(nb,nm))
    allocate(fp(nr,nm))

    ! set the weights used in the quadrature formula
    if(allocated(w2)) deallocate(w2)
    if(allocated(w3)) deallocate(w3)
    if(allocated(wi)) deallocate(wi)
    allocate(w2(nzb2),w3(nzb3),wi(nzbi))
    ! here, the Simpson rule is used
    ! this makes use of the fact that nzbi, nzb2 and nzb3 are even integers
    ! nzb2 is divisible by four, because the 2nd boundary segment has two
    ! separate parts.
    wi(1) = one
    w2(1) = one
    w3(1) = one
    wi(nzbi) = one
    w2(nzb2) = one
    w3(nzb3) = one
    do ib = 2,nzbi-2,2
      wi(ib) = 2.0_wp
      wi(ib+1) = 4.0_wp
    end do

    do ib = 2,nzb2/2-2,2
      w2(ib) = 2.0_wp
      w2(ib+1) = 4.0_wp
    end do
    w2(nzb2/2) = one
    w2(nzb2/2+1) = one
    do ib = nzb2/2+2,nzb2-2,2
      w2(ib) = 2.0_wp
      w2(ib+1) = 4.0_wp
    end do

    do ib = 2,nzb3-2,2
      w3(ib) = 2.0_wp
      w3(ib+1) = 4.0_wp
    end do
    wi = hi*wi/3.0_wp
    w2 = h2*w2/3.0_wp
    w3 = h3*w3/3.0_wp

    ! save the prefactors for the errors of the Simpson rule
    werr2 = h2**4/180.0_wp*lb2
    werr3 = h3**4/180.0_wp*lb3
    werri = hi**4/180.0_wp*lbi
 
    !----------------------------------------------------------------------------!
    ! get the values of the basis functions and their derivatives at the         !
    ! boundary points. Here, r,t,f,dfr,dft contain all the required values of r, !
    ! t,f,dfr and dft.                                                           !
    !----------------------------------------------------------------------------!

    nall = 2*nb+nr
    allocate(r(nall),t(nall),f(nall,nm),dfr(nall,nm),dft(nall,nm))

    r(1:nb)                 = rb_r(1:nb)
    t(1:nb)                 = tb_r(1:nb)
    r(nb+1:2*nb)            = rb_l(1:nb)
    t(nb+1:2*nb)            = tb_l(1:nb)
    r(2*nb+1:2*nb+nr) = rp
    t(2*nb+1:2*nb+nr) = tp

    ! calculate both the symmetric and antisymmetric basis functions on
    ! all the points

    call fz(0,ell1,lam,N,r,t,rtol,atol,f(:,1:nm/2),dfr(:,1:nm/2),dft(:,1:nm/2))
    call fz(1,ell1,lam,N,r,t,rtol,atol,f(:,nm/2+1:nm),dfr(:,nm/2+1:nm),dft(:,nm/2+1:nm))

    ! retrieve the individual arrays
    f_r   = f(1:nb,:)
    f_l   = f(nb+1:2*nb,:)
    fp    = f(2*nb+1:2*nb+nr,:)
    dfr_r = dfr(1:nb,:)
    dft_r = dft(1:nb,:)
    dfr_l = dfr(nb+1:2*nb,:)
    dft_l = dft(nb+1:2*nb,:)

    !--------------------------------------------------------------------!
    ! apply the first twisting parameter to get the corresponding values !
    ! on the left-hand side                                              !
    !--------------------------------------------------------------------!

    ! antisymmetric functions
    do m = -N,N
      twist1 = exp(twopi*iu*tw1*real(m,wp))
      im = m+N+1
      f_l(:,im) = f_l(1:nb,im)*twist1
      dfr_l(:,im) = dfr_l(1:nb,im)*twist1
      dft_l(:,im) = dft_l(1:nb,im)*twist1
    end do

    ! symmetric functions
    do m = -N,N
      twist1 = exp(twopi*iu*tw1*real(m,wp))
      im = m+3*N+2
      f_l(:,im) = f_l(1:nb,im)*twist1
      dfr_l(:,im) = dfr_l(1:nb,im)*twist1
      dft_l(:,im) = dft_l(1:nb,im)*twist1
    end do

    !-----------------------------------------------------------!
    ! calculate the normal derivatives                          !
    !-----------------------------------------------------------!
    do ib = 1,nb
      dfn_r(ib,:) = dfr_r(ib,:)*normals_r(ib,1)+dft_r(ib,:)*normals_r(ib,2)
      dfn_l(ib,:) = dfr_l(ib,:)*normals_l(ib,1)+dft_l(ib,:)*normals_l(ib,2)
    end do

    !--------------------------------------------------!
    ! calculate the tangential derivatives if required !
    !--------------------------------------------------!
    if(tans) then
      do ib = 1,nb
        dftan_r(ib,:) = dfr_r(ib,:)*tangents_r(ib,1)+dft_r(ib,:)*tangents_r(ib,2)
        dftan_l(ib,:) = dfr_l(ib,:)*tangents_l(ib,1)+dft_l(ib,:)*tangents_l(ib,2)
      end do
    end if

    irow = 1
    symplcounter = 1
    !---------------------------------------------------------!
    ! impose the glueing conditions for the separate Y-pieces !
    !---------------------------------------------------------!
    do ib = 1,nzbi
      Amat(irow,:) = f_r(izbi(ib),:)-f_r(izbir(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
      Bmat(irow,:) = f_r(izbi(ib),:)*sqrt(wi(ib))
      ! below there was a minus, but it is not clear to me why (Alex)
      Bmat(irow+n1,:) = f_r(izbir(ib),:)*sqrt(wi(ib))
      sympl(symplcounter) = irow
      sympl(symplcounter + 1) = irow + n1
      irow = irow+1
      Amat(irow,:) = dfn_r(izbi(ib),:)+dfn_r(izbir(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
      Bmat(irow,:) = dfn_r(izbi(ib),:)*sqrt(wi(ib))
      Bmat(irow+n1,:) = dfn_r(izbir(ib),:)*sqrt(wi(ib))
      dsympl(symplcounter) = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow+1
      if(tans) then ! tangential derivatives
        Amat(irow,:) = dftan_r(izbi(ib),:)+dftan_r(izbir(ib),:) ! note the + sign
        Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
        Bmat(irow,:) = dftan_r(izbi(ib),:)*sqrt(wi(ib))
        Bmat(irow+n1,:) = dftan_r(izbir(ib),:)*sqrt(wi(ib))
        irow = irow+1
      end if
      Amat(irow,:) = f_l(izbi(ib),:)-f_l(izbir(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
      Bmat(irow,:) = f_l(izbi(ib),:)*sqrt(wi(ib))
      Bmat(irow+n1,:) = f_l(izbir(ib),:)*sqrt(wi(ib))
      sympl(symplcounter) = irow
      sympl(symplcounter + 1) = irow + n1
      irow = irow+1
      Amat(irow,:) = dfn_l(izbi(ib),:)+dfn_l(izbir(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
      Bmat(irow,:) = dfn_l(izbi(ib),:)*sqrt(wi(ib))
      Bmat(irow+n1,:) = dfn_l(izbir(ib),:)*sqrt(wi(ib))
      dsympl(symplcounter) = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow+1
      if(tans) then ! tangential derivatives
        Amat(irow,:) = dftan_l(izbi(ib),:)+dftan_l(izbir(ib),:) ! note the + sign
        Amat(irow,:) = Amat(irow,:)*sqrt(wi(ib))
        Bmat(irow,:) = dftan_l(izbi(ib),:)*sqrt(wi(ib))
        Bmat(irow+n1,:) = dftan_l(izbir(ib),:)*sqrt(wi(ib))
        irow = irow+1
      end if
    end do

    !----------------------------!
    ! glue the Y-pieces together !
    !----------------------------!

    ! impose continuity of the functions and their normal derivatives
    do ib = 1,nzb2
      Amat(irow,:) = f_r(izb2(ib),:)-f_l(izb2(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(w2(ib))
      Bmat(irow,:) = f_r(izb2(ib),:)*sqrt(w2(ib))
      Bmat(irow+n1,:) = f_l(izb2(ib),:)*sqrt(w2(ib))
      sympl(symplcounter) = irow
      sympl(symplcounter + 1) = irow + n1
      irow = irow+1
      Amat(irow,:) = dfn_r(izb2(ib),:)+dfn_l(izb2(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(w2(ib))
      Bmat(irow,:) = dfn_r(izb2(ib),:)*sqrt(w2(ib))
      Bmat(irow+n1,:) = dfn_l(izb2(ib),:)*sqrt(w2(ib))
      dsympl(symplcounter) = irow
      dsympl(symplcounter + 1) = irow + n1
      irow = irow+1
      symplcounter = symplcounter + 2
    end do
    do ib = 1,nzb3
      Amat(irow,:) = f_r(izb3(ib),:)-f_l(izb3(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(w3(ib))
      Bmat(irow,:) = f_r(izb3(ib),:)*sqrt(w3(ib))
      Bmat(irow+n1,:) = f_l(izb3(ib),:)*sqrt(w3(ib))
      sympl(symplcounter) = irow
      sympl(symplcounter + 1) = irow + n1
      irow = irow+1
      Amat(irow,:) = dfn_r(izb3(ib),:)+dfn_l(izb3(ib),:)
      Amat(irow,:) = Amat(irow,:)*sqrt(w3(ib))
      Bmat(irow,:) = dfn_r(izb3(ib),:)*sqrt(w3(ib))
      Bmat(irow+n1,:) = dfn_l(izb3(ib),:)*sqrt(w3(ib))
      dsympl(symplcounter) = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow+1
    end do



    ! impose continuity of the tangential derivatives if required
    if(tans) then
      do ib = 1,nzb2
        Amat(irow,:) = dftan_r(izb2(ib),:)-dftan_l(izb2(ib),:)
        Amat(irow,:) = Amat(irow,:)*sqrt(w2(ib))
        Bmat(irow,:) = dftan_r(izb2(ib),:)*sqrt(w2(ib))
        Bmat(irow+n1,:) = dftan_l(izb2(ib),:)*sqrt(w2(ib))
        irow = irow+1
      end do
      do ib = 1,nzb3
        Amat(irow,:) = dftan_r(izb3(ib),:)-dftan_l(izb3(ib),:)
        Amat(irow,:) = Amat(irow,:)*sqrt(w3(ib))
        Bmat(irow,:) = dftan_r(izb3(ib),:)*sqrt(w3(ib))
        Bmat(irow+n1,:) = dftan_l(izb3(ib),:)*sqrt(w3(ib))
        irow = irow+1
      end do
    end if

    ! normalize the basis functions

    do im = 1,nm
      fr = abs(fp(1:nr,im))**2
      call fderiv(-1,nr,rp,fr,gr,cf)
      if(im <= 2*N+1) then
        m = im-N-1
      else
        m = im-3*N-2
      end if
      nrms(im) = sqrt(2.0_wp*ell1*gr(nr))
      Amat(:,im) = Amat(:,im)/nrms(im)
      Bmat(:,im) = Bmat(:,im)/nrms(im)
    end do

    ! now construct the real matrices out of these
    
    do ib = 1,n1
     call toreal(Amat(ib,:),AMatr(ib,:))
    end do
    do ib = 1,2*n1
     call toreal(Bmat(ib,:),BMatr(ib,:))
    end do

    deallocate(f_r,dfr_r,dft_r,dfn_r,dftan_r)
    deallocate(f_l,dfr_l,dft_l,dfn_l,dftan_l)
    return
  end subroutine getAB

  subroutine gethexagon(a,b,c,centres,corners,radii,sides)
    ! calculate the geodesics surrounding the hexagon, defined
    ! by the sides a,b and c
    use util, only : angle
    use fermi, only : dist
    real(WP), intent(in) :: a,b,c
    ! array for the corners of the hexagon, to be calculated in
    ! counterclockwise order
    complex(WP), dimension(6), intent(out) :: corners
    ! arrays for centres and radii of the geodesics giving the sides of the,
    ! except the last one, beta, which goes along the imaginary axis
    ! The centres lie on the real axis.
    real(WP), intent(out) :: centres(5), radii(5), sides(6)
    ! other variables
    real(WP) :: ta,tB,tc,b2,bn,d,s1,s2,sn,a2,a4
    integer :: j
    !
    corners(1) = iu
    centres(1) = zero
    radii(1)   = one
    centres(5) = zero
    ! determine the second corner
    ta = -asin(tanh(a))
    corners(2) = sinh(a)*cos(ta)+iu*(sinh(a)*sin(ta)+cosh(a))
    ! centre and radius of the geodesic gamma
    centres(2) = abs(corners(2))/cos(angle(corners(2)))
    radii(2) = abs(corners(2)-centres(2))
    ! use the intrinsic equation of the line B, which has a constant 
    ! distance c from the imaginary axis
    tc = -asin(tanh(c))
    tB = angle(-sin(tc)+iu*cos(tc))
    ! move the geodesic alpha so that side b gets the right length 
    ! using bisection algorithm. 
    b2 = 0.0_wp
    d = 0.01_wp
    s2=(radii(2)+centres(2))*cos(tB)/(1.0_wp-sin(tB))+d
    do while(b2-b < 0.0_wp)
      s2 = s2+d
      radii(4) = s2*tan(tB)
      centres(4) = s2/cos(tB)
      ! solve the equations giving the radius and centre of geodesic b
      centres(3) = (radii(2)**2-radii(4)**2-centres(2)**2+centres(4)**2)/2.0_wp/(centres(4)-centres(2))
      radii(3) = sqrt((centres(4)-centres(3))**2-radii(4)**2)
      a2 = atan(radii(3)/radii(2))
      a4 = pi-atan(radii(3)/radii(4))
      corners(3) = centres(2)+radii(2)*(cos(a2)+iu*sin(a2))
      corners(4) = centres(4)+radii(4)*(cos(a4)+iu*sin(a4))
      b2 = dist(corners(3),corners(4))
      corners(5) = s2*(-sin(tc)+iu*cos(tc))
      corners(6) = iu*s2
    end do
    s1 = s2-d
    ! bisection algorithm starts
    do while(s2-s1 > s2*eps)
    !do while(s2-s1 > 1.0e-12_wp)
      sn = (s2+s1)/2.0_wp
      radii(4) = sn*tan(tB)
      centres(4) = sn/cos(tB)
      ! solve the equations giving the radius and centre of geodesic b
      centres(3) = (radii(2)**2-radii(4)**2-centres(2)**2+   &
                   centres(4)**2)/2.0_wp/(centres(4)-centres(2))
      radii(3) = sqrt((centres(4)-centres(3))**2-radii(4)**2)
      a2 = atan(radii(3)/radii(2))
      a4 = pi-atan(radii(3)/radii(4))
      corners(3) = centres(2)+radii(2)*(cos(a2)+iu*sin(a2))
      corners(4) = centres(4)+radii(4)*(cos(a4)+iu*sin(a4))
      bn = dist(corners(3),corners(4))
      corners(5) = sn*(-sin(tc)+iu*cos(tc))
      corners(6) = iu*sn
      if(bn-b < 0.0_wp) then
        s1 = sn
      else
        s2 = sn
      end if
    end do
    radii(5) = abs(corners(6))
    ! calculate the side lengths
    do j = 1,6
      sides(j) = dist(corners(j),corners(modulo(j,6)+1))
    end do
    return
  end subroutine gethexagon

  subroutine reflect(x0,r0,z1,v1,vb1,z2,v2,vb2)
    ! Reflection defining the pasting of two hexagons into a pair of
    ! pants. Here its defined as z -> 1/conjg(z)
    ! Normal vectors given in v1 are reflected accordingly. This
    ! requires the centre x0 of the geodesic. Tangent vectors are given in vb1.

    real(WP), intent(in) :: r0,x0 ! radius and centre of the geodesic
    complex(WP), dimension(:), intent(in) :: z1
    real(WP), dimension(:,:), intent(in) :: v1,vb1
    complex(WP), dimension(:), intent(out) :: z2
    real(WP), dimension(:,:), intent(out) :: v2,vb2
!    real(WP), dimension(2,2) :: g
    real(WP) :: r2,x2,x,y
    integer :: n,i

    if(size(z1) /= size(v1,1) .or. size(v1,2) /= 2 .or. size(vb1,2) /= 2) then
      write(*,*) 'Error in reflect: wrong dimensions.'
      write(*,*) shape(v1),shape(vb1),size(z1)
      stop
    end if
    if(size(z1) /= size(z2) .or. any(shape(v1) /= shape(v2)) .or. &
      any(shape(vb1) /= shape(vb2))) then
      write(*,*) 'Error 2 in reflect: wrong dimensions.'
      write(*,*) size(z1),shape(v1),shape(vb1),size(z2),shape(v2),shape(vb2)
      stop
    end if

    n = size(z1)

    ! reflection of the points z1
    z2 = 1.0_wp/conjg(z1)

    ! find the new normal vectors v2 and tangent vectors vb2
    x2 =  x0/(x0**2-r0**2)! new centre
    r2 =  abs(r0/(x0**2-r0**2)) ! new radius
    do i = 1,n
      x = real(z2(i),wp)-x2
      y = aimag(z2(i))
      v2(i,:) = -(/ x,y /)/r2*y
      vb2(i,:) = (/ -v2(i,2), v2(i,1) /)
      ! point the new tangent vector to the opposite direction w.r.t. the
      ! y-axis
      !vb2(i,:) = -sign(one,vb2(i,1)*vb1(i,1))*vb2(i,:)
      ! point the new tangent vector to the same direction w.r.t. the y-axis
      if(vb2(i,1)*vb1(i,1) < zero) then
        vb2(i,:) = -vb2(i,:)
      end if
    end do

    return
  end subroutine reflect

  subroutine reflect_p(x0,r0,z1,v1,vb1)
    ! Reflection defining the pasting of two hexagons into a pair of
    ! pants. Here its defined as z -> 1/conjg(z)
    ! This is like subroutine reflect, but only one point z1 and its normal and
    ! tangential vectors v1, vb1 are given. They are changed in place.

    real(WP), intent(in) :: r0,x0 ! radius and centre of the geodesic
    complex(WP), intent(inout) :: z1
    real(WP), dimension(2), intent(inout) :: v1,vb1
    real(WP) :: r2,x2,x,y,vbx

    ! reflection of the point z1
    z1 = 1.0_wp/conjg(z1)

    ! find the new normal vectors v2 and tangent vectors vb2
    x2 =  x0/(x0**2-r0**2)! new centre
    r2 =  abs(r0/(x0**2-r0**2)) ! new radius
    x = real(z1,wp)-x2
    y = aimag(z1)
    v1 = -(/ x,y /)/r2*y
    vbx = vb1(1)
    vb1 = (/ -v1(2), v1(1) /)
    ! point the new tangent vector to the same direction w.r.t. the y-axis
    if(vb1(1)*vbx < zero) then
      vb1 = -vb1
    end if

    return
  end subroutine reflect_p

  subroutine mobius(g,z,z2)
    ! Mobius transformation z2 = g z
    ! with z a vector.
    real(WP), intent(in) :: g(2,2)
    complex(WP), dimension(:), intent(in) :: z
    complex(WP), dimension(:), intent(out) :: z2
    real(WP) :: det
    integer :: n,i
    det = g(1,1)*g(2,2)-g(1,2)*g(2,1)
    if(abs(det-1.0_wp) > 1e-10_wp) then
      write(*,*) 'Error in mobius: g should be a real ',  &
                 '2x2 matrix with determinant 1. det = ',det
      stop
    end if
    if(size(z2) /= size(z)) then
      write(*,*) 'error in mobius: wrong dimensions.'
      stop
    end if
    n = size(z)
    do i = 1,n
      z2(i) = (g(1,1)*z(i)+g(1,2))/(g(2,1)*z(i)+g(2,2))
    end do
    return
  end subroutine mobius

 subroutine toreal(x,y)

 complex(WP), dimension(:), intent(in) :: x 
 real(WP), dimension(:), intent(out) :: y

 integer :: m, j, rj
 
 do  j=1,n2

  if(j <= 2*N+1) then
       m = j -1-N
  else
       m = j-3*N-2  
  end if
  rj = j - 2*m
  if (m ==0) then
   y(j) = real((x(j)),wp)
  end if
  if (m > 0) then
   y(j) = real((x(j)+x(rj))/roottwo,WP)
   y(rj) = real((x(j)-x(rj))/(roottwo*iu),WP)
  end if
 end do

end subroutine toreal

subroutine tocomplex(x,y)
 real(WP), dimension(:), intent(in) :: x 
 complex(WP), dimension(:), intent(out) :: y

 integer :: m, j, rj
 
 do  j= 1,n2
  if(j <= 2*N+1) then
       m = j -1-N
  else
       m = j-3*N-2  
  end if
  rj = j - 2*m
  if (m == 0) then
   y(j) = cmplx(x(j),0.0_wp)
  end if
  if (m>0) then
   y(j) = cmplx(x(j)/roottwo,x(rj)/roottwo,WP)
   y(rj) = cmplx(x(j)/roottwo,-x(rj)/roottwo,WP)
  end if
 end do
 end subroutine tocomplex

end module surface

