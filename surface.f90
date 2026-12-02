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
  use, intrinsic :: iso_fortran_env, only : error_unit
  implicit none

  private
  public :: init,getrelsingval,getrelsingval_sector,get_num_sectors, &
            writeevec,writeerror,compute_error,plot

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
  real(WP) :: LL

  ! Fermi coordinates for the internal points
  real(WP), dimension(:), allocatable :: ri,ti

  ! Fermi coordinates for the internal points (new version)
  real(WP), dimension(:), allocatable :: ri1,ti1,ri2,ti2

  ! logical arrays telling which points are on the left-hand side
  logical, dimension(:), allocatable :: li1,li2

  ! Fermi coordinates and Gauss-Legendre weights of the points used in
  ! the calculation of the overlap matrix
  real(WP), dimension(:), allocatable :: rp,tp,wrp

  ! accuracy parameter N, i.e. Fourier modes on the cylinder go from -N to +N
  integer :: N

  ! number of basis functions = 2*(2*N+1) which includes both symmetric
  ! and antisymmetric basis functions
  integer :: nm 

  ! number of boundary conditions
  integer :: nbc

  ! precomputed real assembly geometry and trig tables (read-only after init)
  real(WP), dimension(:), allocatable :: sqrt_wi, sqrt_w2, sqrt_w3
  real(WP), dimension(:), allocatable :: rs_all
  integer, dimension(:), allocatable :: ix_all
  logical, dimension(:), allocatable :: is_neg_b
  real(WP), dimension(:,:), allocatable :: cos_b, sin_b

 
  ! dimensions of Amatr
  integer :: n1,n2

  ! discrete symmetry sectors and contiguous column permutation
  integer :: nsec
  integer :: sec_start(4), sec_end(4), sec_size(4)
  integer, dimension(:), allocatable :: col_map, orig_col

  ! parameter giving the length of the cylinder which defines the
  ! overlap matrix
  real(WP) :: rc

  ! relative and absolute tolerances used in the calculation of the basis functions
  real(WP) :: rtol,atol

  ! whether to impose the continuity of the tangential derivatives
  logical :: tans

  ! Volume of the cylinder of length rc and width ell1
  real(WP) :: Vol

  ! weights used in the quadrature formula
  real(WP), dimension(:), allocatable :: wi,w2,w3
  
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
    use util, only : sort
    real(WP), intent(in) :: ell1_,ell2_,ell3_,rc_,t1_,t2_,t3_,rtol_,atol_
    integer, intent(in) :: n_,nb1_,nr_
    logical, intent(in) :: tans_
    real(WP), intent(in), optional :: lam1_
    integer, intent(in), optional :: ode_method_
  
    integer :: nall, m, ib, irow, symplcounter, c0, c1, k1, isec, k, col
    integer :: im, phi_sign, rt_sign
    integer, dimension(:), allocatable :: sec_assign, sec_pos
    logical :: has_refl
    real(WP), dimension(:), allocatable :: r_all, theta_b

    if(ell1_ <= zero .or. ell2_ <= zero .or. ell3_ <= zero) then
      call fatal_error('Error in surface::init: Lengths ell1, ell2, ell3 must be > 0.')
    end if
    if(n_ < 0 .or. nb1_ < 2 .or. nr_ < 2) then
      call fatal_error('Error in surface::init: Invalid N (< 0), nb1 (< 2), or nr (< 2).')
    end if
    if(rtol_ <= zero .or. atol_ < zero) then
      call fatal_error('Error in surface::init: rtol must be > 0 and atol >= 0.')
    end if
    if(nb1_ <= n_ / 2) then
      write(error_unit, '(A,I0,A,I0,A)') 'Warning in surface::init: nb1 (', nb1_, &
        ') <= N/2 (', n_/2, ') may under-resolve Fourier modes and yield spurious small singular values.'
    end if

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
    

    ! generate the boundary and internal points
    call genpoints()

    write(*,*) nb,'boundary points'


    ! number of basis functions to be used
    nm = 2*(2*N+1)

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

    ! dimensions of matrix Amatr, used in the method
    n1 = nbc   
    n2 = nm
    if(n1 < n2) then
      call fatal_error('Error in surface::init: Underdetermined system (n1 < n2); increase nb1 or decrease N.')
    end if

    ! Precompute sqrt quadrature weights, sorted radii, and real trig tables
    if(allocated(sqrt_wi)) deallocate(sqrt_wi)
    if(allocated(sqrt_w2)) deallocate(sqrt_w2)
    if(allocated(sqrt_w3)) deallocate(sqrt_w3)
    if(allocated(rs_all)) deallocate(rs_all)
    if(allocated(ix_all)) deallocate(ix_all)
    if(allocated(is_neg_b)) deallocate(is_neg_b)
    if(allocated(cos_b)) deallocate(cos_b)
    if(allocated(sin_b)) deallocate(sin_b)

    allocate(sqrt_wi(nzbi), sqrt_w2(nzb2), sqrt_w3(nzb3))
    sqrt_wi = sqrt(wi)
    sqrt_w2 = sqrt(w2)
    sqrt_w3 = sqrt(w3)

    nall = 2*nb + nr
    allocate(r_all(nall), rs_all(nall), ix_all(nall), is_neg_b(2*nb), theta_b(2*nb))
    r_all(1:nb)          = rb_r(1:nb)
    r_all(nb+1:2*nb)     = rb_l(1:nb)
    r_all(2*nb+1:nall)   = rp(1:nr)
    call sort(abs(r_all), rs_all, ix_all)
    is_neg_b(1:nb)       = (rb_r(1:nb) < zero)
    is_neg_b(nb+1:2*nb)  = (rb_l(1:nb) < zero)
    theta_b(1:nb)        = twopi * tb_r(1:nb) / ell1 - pi * tw1
    theta_b(nb+1:2*nb)   = twopi * tb_l(1:nb) / ell1 + pi * tw1

    allocate(cos_b(2*nb, N), sin_b(2*nb, N))
    do m = 1, N
      cos_b(:, m) = roottwo * cos(real(m, wp) * theta_b)
      sin_b(:, m) = roottwo * sin(real(m, wp) * theta_b)
    end do
    deallocate(r_all, theta_b)

    ! Classify basis modes by hyperelliptic involution Phi and (if half-integer
    ! twists) reflection R_t so columns are stored contiguously per sector.
    has_refl = (abs(two * tw1 - real(nint(two * tw1), wp)) < 1.0e-12_wp .and. &
                abs(two * tw2 - real(nint(two * tw2), wp)) < 1.0e-12_wp .and. &
                abs(two * tw3 - real(nint(two * tw3), wp)) < 1.0e-12_wp)
    nsec = merge(4, 2, has_refl)
    k1 = nint(two * tw1)

    if(allocated(col_map)) deallocate(col_map)
    if(allocated(orig_col)) deallocate(orig_col)
    allocate(col_map(n2), orig_col(n2), sec_assign(n2), sec_pos(nsec))
    c0 = N + 1
    c1 = 3*N + 2

    ! m = 0 modes
    sec_assign(c1) = 1
    sec_assign(c0) = merge(3, 2, nsec == 4)
    do m = 1, N
      rt_sign = merge(1, -1, mod(k1 * m, 2) == 0)
      ! c0+m: p0 * cos(m*theta_hat) -> phi = -1, rt = rt_sign
      phi_sign = -1
      if(nsec == 2) then
        sec_assign(c0 + m) = merge(1, 2, phi_sign > 0)
      else
        sec_assign(c0 + m) = merge(1, 3, phi_sign > 0) + merge(0, 1, rt_sign > 0)
      end if
      ! c0-m: p0 * sin(m*theta_hat) -> phi = +1, rt = -rt_sign
      phi_sign = 1
      if(nsec == 2) then
        sec_assign(c0 - m) = merge(1, 2, phi_sign > 0)
      else
        sec_assign(c0 - m) = merge(1, 3, phi_sign > 0) + merge(0, 1, (-rt_sign) > 0)
      end if
      ! c1+m: p1 * cos(m*theta_hat) -> phi = +1, rt = rt_sign
      phi_sign = 1
      if(nsec == 2) then
        sec_assign(c1 + m) = merge(1, 2, phi_sign > 0)
      else
        sec_assign(c1 + m) = merge(1, 3, phi_sign > 0) + merge(0, 1, rt_sign > 0)
      end if
      ! c1-m: p1 * sin(m*theta_hat) -> phi = -1, rt = -rt_sign
      phi_sign = -1
      if(nsec == 2) then
        sec_assign(c1 - m) = merge(1, 2, phi_sign > 0)
      else
        sec_assign(c1 - m) = merge(1, 3, phi_sign > 0) + merge(0, 1, (-rt_sign) > 0)
      end if
    end do

    sec_size = 0
    do im = 1, n2
      isec = sec_assign(im)
      sec_size(isec) = sec_size(isec) + 1
    end do
    if(sum(sec_size(1:nsec)) /= n2) then
      call fatal_error('Error in surface::init: Symmetry sector partition mismatch.')
    end if
    sec_start = 1
    sec_end = 0
    col = 1
    do k = 1, nsec
      if(sec_size(k) > 0) then
        sec_start(k) = col
        sec_end(k) = col + sec_size(k) - 1
        col = sec_end(k) + 1
      else
        sec_start(k) = 1
        sec_end(k) = 0
      end if
      sec_pos(k) = sec_start(k)
    end do
    do im = 1, n2
      isec = sec_assign(im)
      col = sec_pos(isec)
      col_map(im) = col
      orig_col(col) = im
      sec_pos(isec) = col + 1
    end do
    deallocate(sec_assign, sec_pos)

    ! Precompute symplectic pairing maps once (invariant wrt lambda)
    irow = 1
    symplcounter = 1
    do ib = 1, nzbi
      sympl(symplcounter)      = irow
      sympl(symplcounter + 1)  = irow + n1
      irow = irow + 1
      dsympl(symplcounter)     = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow + 1
      if(tans) irow = irow + 1

      sympl(symplcounter)      = irow
      sympl(symplcounter + 1)  = irow + n1
      irow = irow + 1
      dsympl(symplcounter)     = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow + 1
      if(tans) irow = irow + 1
    end do
    do ib = 1, nzb2
      sympl(symplcounter)      = irow
      sympl(symplcounter + 1)  = irow + n1
      irow = irow + 1
      dsympl(symplcounter)     = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow + 1
    end do
    do ib = 1, nzb3
      sympl(symplcounter)      = irow
      sympl(symplcounter + 1)  = irow + n1
      irow = irow + 1
      dsympl(symplcounter)     = irow
      dsympl(symplcounter + 1) = irow + n1
      symplcounter = symplcounter + 2
      irow = irow + 1
    end do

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


    use util, only : acosh,asinh,angle,box_random,init_random_seed,gauss_legendre
    use fermi, only : rect2fermi,vect2fermi,project,dist,unproject,fermi2rect

    real(WP) :: a,b,c,short
    complex(WP), dimension(6) :: corners
    real(WP) :: centres(5), radii(5),s,t3,sides(6),ss,s1,s2,b2(3),b3(1)
    real(WP) :: centres2(12), radii2(12), sides2(12)
    complex(WP), dimension(12,2) :: corners2
    integer :: ib,i,nb0,ii,itwist2,itwist3,j0,j,j1,j2,iovar
    real(WP) :: v(2),x0,x1,y0,y1,r,t,t0,t1,t2,dr,y2,r0,rmin,r1,x2,r2,rmin2,dt
    real(WP) :: r1c,r2c,t1c,t2c
    complex(WP) :: z,z1c,z2c,z1,z2,z3,z4,cor1,cor2
    logical :: lr1,lr2
    logical, dimension(:), allocatable :: lc
    real(WP), dimension(:), allocatable :: s2_arr, s3_arr, si_arr, xg, wg
    character(len=200) :: iomsg_buf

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
    open(89,file='hexagon.out',status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in genpoints: Cannot open hexagon.out: ' // trim(iomsg_buf))
    end if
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
    open(99,file='domain.dat',status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in genpoints: Cannot open domain.dat: ' // trim(iomsg_buf))
    end if
    do i = 1,12
      write(99,'(2G20.10)') corners2(i,1)
    end do
    close(99)

    ! Find the shortest side of the hexagon (counting only the three
    ! sides where boundary points are to be generated).
    short = minval(sides(2:4))

    ! Build piecewise Gauss-Legendre nodes and weights on each smooth sub-panel
    ! of each boundary segment (splitting at reflection/twist discontinuities).
    if(allocated(w2)) deallocate(w2)
    if(allocated(w3)) deallocate(w3)
    if(allocated(wi)) deallocate(wi)

    b2(1) = sides(4)
    b2(2) = modulo(-tw2*ell2, ell2)
    b2(3) = modulo(sides(4) - tw2*ell2, ell2)
    call build_gl_panels(ell2, b2, nb1, short, s2_arr, w2)

    b3(1) = modulo(-tw3*ell3, ell3)
    call build_gl_panels(ell3, b3, nb1, short, s3_arr, w3)

    call build_gl_panels(sides(3), b3(1:0), nb1, short, si_arr, wi)

    nzb2 = size(s2_arr)
    nzb3 = size(s3_arr)
    nzbi = size(si_arr)
    nb = nzb2 + nzb3 + 2*nzbi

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

    allocate(rp(nr),tp(nr),wrp(nr))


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
    t0 = angle(corners(5)-centres(4))
    do ib = 1,nzb2
      s = s2_arr(ib)
      if(s > sides(4)) then
        s1 = max(zero,min(sides(4),ell2-s))
        lr1 = .true.
      else
        s1 = max(zero,min(sides(4),s))
        lr1 = .false.
      end if
      ss = modulo(tw2*ell2+s,ell2) ! this parameter determines zb_l
      if(ss > sides(4)) then
        s2 = max(zero,min(sides(4),ell2-ss))
        lr2 = .true.
      else
        s2 = max(zero,min(sides(4),ss))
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
      izb2(ib) = ib
    end do
    i = nzb2
    lb2 = ell2 ! length of this segment

    ! Generate the points on the 3rd boundary segment of the Y-piece. Half of
    ! this segment is the 2nd side of the hexagon, and the other half is its
    ! reflection. A second set of points with twisting is also generated.
    ! Here, one should note that ell2 = 2*sides(4) and ell3 = 2*sides(2).
    t0 = angle(corners(3)-centres(2))
    do ib = i+1,i+nzb3
      s = s3_arr(ib-i)
      ss = modulo(tw3*ell3+s,ell3) ! this parameter determines zb_l
      if(s > sides(2)) then
        s1 = max(zero,min(sides(2),ell3-s))
        lr1 = .true.
      else
        s1 = max(zero,min(sides(2),s))
        lr1 = .false.
      end if
      if(ss > sides(2)) then
        s2 = max(zero,min(sides(2),ell3-ss))
        lr2 = .true.
      else
        s2 = max(zero,min(sides(2),ss))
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
      izb3(ib-i) = ib
    end do
    i = i+nzb3
    lb3 = ell3 ! length of this segment

    ! Generate points on the 3rd side of the hexagon.  This side will be
    ! identified with its reflection, to make a Y-piece.
    t1 = angle(corners(4)-centres(3))
    do ib = i+1,i+nzbi
      s = si_arr(ib-i)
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
      izbi(ib-i) = ib
    end do
    i = i+nzbi
    lbi = sides(3) ! length of this segment
    deallocate(s2_arr, s3_arr, si_arr)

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
    ! Use nr-point Gauss-Legendre quadrature on [0, rc].            !
    !---------------------------------------------------------------!
    allocate(xg(nr), wg(nr))
    call gauss_legendre(nr, xg, wg)
    rp = half * rc * (xg + one)
    wrp = half * rc * wg
    tp = zero ! t-values are not needed in the calculation
    deallocate(xg, wg)

    return
  end subroutine genpoints

  subroutine build_gl_panels(L, breaks, nb1_in, short_len, s_out, w_out)
    ! Partition [0, L] at any interior breakpoints in breaks(:), and populate
    ! s_out(:) and w_out(:) with composite Gauss-Legendre nodes and weights.
    use util, only : sort, gauss_legendre
    real(WP), intent(in) :: L, short_len
    real(WP), dimension(:), intent(in) :: breaks
    integer, intent(in) :: nb1_in
    real(WP), dimension(:), allocatable, intent(out) :: s_out, w_out

    real(WP), dimension(:), allocatable :: raw, sorted, panels, xg, wg
    integer, dimension(:), allocatable :: ix
    integer :: nraw, npan, ntot, k, np, idx
    real(WP) :: tol, dL, mid, half_len

    tol = 100.0_wp * eps * L
    nraw = 2 + size(breaks)
    allocate(raw(nraw), sorted(nraw), ix(nraw), panels(nraw))
    raw(1) = zero
    raw(2) = L
    do k = 1, size(breaks)
      if(breaks(k) > tol .and. breaks(k) < L - tol) then
        raw(2 + k) = breaks(k)
      else
        raw(2 + k) = zero
      end if
    end do
    call sort(raw, sorted, ix)

    npan = 1
    panels(1) = sorted(1)
    do k = 2, nraw
      if(sorted(k) - panels(npan) > tol) then
        npan = npan + 1
        panels(npan) = sorted(k)
      end if
    end do

    ntot = 0
    do k = 1, npan - 1
      dL = panels(k + 1) - panels(k)
      np = max(2, nint(real(nb1_in, wp) * dL / short_len))
      ntot = ntot + np
    end do

    allocate(s_out(ntot), w_out(ntot))
    idx = 0
    do k = 1, npan - 1
      dL = panels(k + 1) - panels(k)
      np = max(2, nint(real(nb1_in, wp) * dL / short_len))
      allocate(xg(np), wg(np))
      call gauss_legendre(np, xg, wg)
      mid = 0.5_wp * (panels(k) + panels(k + 1))
      half_len = 0.5_wp * dL
      s_out(idx + 1 : idx + np) = mid + half_len * xg
      w_out(idx + 1 : idx + np) = half_len * wg
      idx = idx + np
      deallocate(xg, wg)
    end do

    deallocate(raw, sorted, ix, panels)
    return
  end subroutine build_gl_panels

  function get_num_sectors() result(k)
    ! Return the number of discrete symmetry sectors (2 or 4).
    integer :: k
    k = nsec
  end function get_num_sectors

  subroutine getrelsingval_sector(lam, isec, sig)
    ! Compute smallest singular values for symmetry sector isec (1..nsec).
    use linalg, only : subspace_svd
    implicit none
    real(WP), intent(in) :: lam
    integer, intent(in) :: isec
    real(WP), dimension(:), intent(out) :: sig
    real(WP), dimension(:), allocatable :: sigs, nrms_loc
    real(WP), dimension(:,:), allocatable :: A_loc, B_loc
    integer :: ns, nk, s1, s2

    if(isec < 1 .or. isec > nsec) then
      call fatal_error('Error in getrelsingval_sector: Sector index out of range.')
    end if
    nk = sec_size(isec)
    sig = -1.0_wp
    if(nk == 0) return

    allocate(A_loc(n1, n2), B_loc(2*n1, n2), nrms_loc(n2))
    call getAB_local(lam, A_loc, B_loc, nrms_loc)
    s1 = sec_start(isec)
    s2 = sec_end(isec)
    ns = min(size(sig), nk)
    allocate(sigs(ns))
    call subspace_svd(A_loc(:, s1:s2), B_loc(:, s1:s2), sigs, ns)
    sig(1:ns) = sigs(1:ns)
    deallocate(sigs, A_loc, B_loc, nrms_loc)
    return
  end subroutine getrelsingval_sector

  subroutine getrelsingval(lam,sig,use_sym)
    ! Calculate the subspace angle sigs(1) and the following singular
    ! values, if requested (using discrete symmetry block-diagonalization by default).
    use linalg, only : subspace_svd
    use util, only : sort
    implicit none
    real(WP), intent(in) :: lam
    real(WP), dimension(:), intent(out) :: sig
    logical, intent(in), optional :: use_sym
    real(WP), dimension(:), allocatable :: sigs, nrms_loc, s_all, s_sorted
    real(WP), dimension(:,:), allocatable :: A_loc, B_loc
    integer, dimension(:), allocatable :: ix
    integer :: ns, k, nk, s1, s2, nsk, ntot, offset
    logical :: do_sym

    do_sym = .true.
    if(present(use_sym)) do_sym = use_sym

    allocate(A_loc(n1, n2), B_loc(2*n1, n2), nrms_loc(n2))
    call getAB_local(lam, A_loc, B_loc, nrms_loc)
    ns = min(size(sig), n2)
    sig = -1.0_wp

    if(.not. do_sym) then
      allocate(sigs(ns))
      call subspace_svd(A_loc, B_loc, sigs, ns)
      sig(1:ns) = sigs(1:ns)
      deallocate(sigs)
    else
      ntot = 0
      do k = 1, nsec
        ntot = ntot + min(ns, sec_size(k))
      end do
      allocate(s_all(ntot), s_sorted(ntot), ix(ntot))
      offset = 0
      do k = 1, nsec
        nk = sec_size(k)
        if(nk == 0) cycle
        s1 = sec_start(k)
        s2 = sec_end(k)
        nsk = min(ns, nk)
        allocate(sigs(nsk))
        call subspace_svd(A_loc(:, s1:s2), B_loc(:, s1:s2), sigs, nsk)
        s_all(offset+1:offset+nsk) = sigs(1:nsk)
        offset = offset + nsk
        deallocate(sigs)
      end do
      call sort(s_all, s_sorted, ix)
      sig(1:ns) = s_sorted(1:ns)
      deallocate(s_all, s_sorted, ix)
    end if
    deallocate(A_loc, B_loc, nrms_loc)
    return
  end subroutine getrelsingval

  subroutine solve_sector_modes(A_loc, B_loc, nsig, s_out, w_out)
    ! Compute the nsig smallest singular values and right-singular coefficient
    ! vectors (in sector-permuted ordering) via sector-by-sector subspace_svd.
    use linalg, only : subspace_svd, rlinsolve
    use util, only : sort
    real(WP), dimension(:,:), intent(in) :: A_loc, B_loc
    integer, intent(in) :: nsig
    real(WP), dimension(:), intent(out) :: s_out
    real(WP), dimension(:,:), intent(out) :: w_out

    real(WP), dimension(:), allocatable :: s_cand, s_sorted, s_k, w_k
    real(WP), dimension(:,:), allocatable :: w_cand, v_k, R_k
    integer, dimension(:), allocatable :: ix
    integer :: ncand, k, nk, s1, s2, nsk, idx, j

    ncand = 0
    do k = 1, nsec
      ncand = ncand + min(nsig, sec_size(k))
    end do
    allocate(s_cand(ncand), s_sorted(ncand), ix(ncand), w_cand(n2, ncand))
    w_cand = zero
    idx = 0
    do k = 1, nsec
      nk = sec_size(k)
      if(nk == 0) cycle
      s1 = sec_start(k)
      s2 = sec_end(k)
      nsk = min(nsig, nk)
      allocate(s_k(nsk), v_k(nk, nsk), R_k(nk, nk), w_k(nk))
      call subspace_svd(A_loc(:, s1:s2), B_loc(:, s1:s2), s_k, nsk, v_k, R_k)
      do j = 1, nsk
        idx = idx + 1
        s_cand(idx) = s_k(j)
        call rlinsolve(R_k, v_k(:, j), w_k)
        w_cand(s1:s2, idx) = w_k
      end do
      deallocate(s_k, v_k, R_k, w_k)
    end do
    call sort(s_cand, s_sorted, ix)
    s_out(1:nsig) = s_sorted(1:nsig)
    do j = 1, nsig
      w_out(:, j) = w_cand(:, ix(j))
    end do
    deallocate(s_cand, s_sorted, ix, w_cand)
    return
  end subroutine solve_sector_modes

subroutine writeevec(lam,sig0,nsig,nouf)
    ! write the eigenvector(s) corresponding to eigenvalue lam into a file
    ! These vectors are coefficients of the modes. If nsig > 1, multiplicity of
    ! the eigenvalue is assumed.
    ! Here the eigenvector coefficients are for non-normalized
    ! eigenfunctions. 
    use linalg, only : subspace_svd, rlinsolve, rsvddcmp
    use basis, only : fz_both
    use util, only : sort
    implicit none

    real(WP), intent(in) :: lam
    real(WP) :: sig0 ! threshold for singular values
    integer, intent(in) :: nsig ! (max) number of singular vectors requested
    integer, intent(in) :: nouf ! output channel number

    integer :: isig ! number of small singular values

    real(WP) :: err1, deltalam
    real(WP) :: symplform, normconst
    real(WP), dimension(:,:), allocatable :: Rmat, A_loc, B_loc
    real(WP), dimension(:,:), allocatable :: v,w,w_orig,sw1,sw2, tildew
    complex(WP), dimension(:,:), allocatable :: cmplxw
    real(WP), dimension(:,:), allocatable :: esu, esv
    real(WP), dimension(:), allocatable :: esigs, wreal, nrms_loc, nrms_tmp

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
      call fatal_error('Error in writeevec: nsig out of valid range.')
    end if

    allocate(w(n2,nsig), w_orig(n2,nsig))
    allocate(A_loc(n1,n2), B_loc(2*n1,n2), nrms_loc(n2), nrms_tmp(n2))

    call getAB_local(lam, A_loc, B_loc, nrms_loc)
    n12 = n1
    n22 = n2
    nb11 = 2*n1
    allocate(s(nsig))
    allocate(sw1(nb11,nsig))
    allocate(sw2(nb11,nsig))
    call solve_sector_modes(A_loc, B_loc, nsig, s, w)

   
    ! time to count how many eigenvalue we have
    isig =0
    do j = 1,nsig
        if(s(j)<sig0) then
          isig = isig + 1
        end if
    end do
    if(isig == 0) then
      write(error_unit, '(A,G14.6,A,G14.6,A)') &
        'Warning in writeevec: No singular value below sig0 at lam = ', lam, ' (s(1) = ', s(1), ').'
    end if

    ! Use Green's formula to normalize the basis function (this needs reasonable accuracy in the solvers)
    deltalam = 1000.0_wp * max(one, abs(lam)) * sqrt(eps)
    do j = 1,isig
        sw1(:,j) = MATMUL(B_loc(:,:),w(:,j))
    end do
    call getAB_local(lam + deltalam, A_loc, B_loc, nrms_tmp)
    do j = 1,isig
        sw2(:,j) = MATMUL(B_loc(:,:),w(:,j))
    end do
    do j = 1,isig
         sw2(:,j) = ( sw2(:,j) - sw1(:,j) ) / deltalam
    end do
    do j = 1,isig
        symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),j)*sw2(dsympl(im),j) + sw1(dsympl(im),j)*sw2(sympl(im),j)
        end do
        if(abs(symplform) <= beta/eps) then
          call fatal_error('Error in writeevec: Symplectic norm is zero.')
        end if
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
      if(esigs(i) <= zero) then
        call fatal_error('Error in writeevec: Non-positive overlap singular value.')
      end if
      w(:,i) = tildew(:,i)/sqrt(esigs(i))
     end do
     deallocate(minner,esu,esv,esigs,tildew)
    end if
    
    !we would like to have that with respect to the original basis (without normalization)        
    w_orig = zero
    do j = 1,isig
        do im = 1,n2
         w_orig(orig_col(im),j) = w(im,j)/nrms_loc(im)
        end do
    end do
    deallocate(A_loc, B_loc, nrms_loc, nrms_tmp)
    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)
    
    allocate(cmplxw(n2,isig))

    ! now translate back to the complex basis
    do j = 1,isig
     call tocomplex(w_orig(:,j),cmplxw(:,j))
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

    
    deallocate(s,w,w_orig,cmplxw,sw1,sw2)
    return
  end subroutine writeevec



  subroutine compute_error(lam, nsig, err_out)
    ! Compute rigorous a posteriori eigenvalue error bounds for lam (thread-safe).
    use linalg, only : norm
    implicit none
    real(WP), intent(in) :: lam
    integer, intent(in) :: nsig
    real(WP), dimension(:), intent(out) :: err_out

    real(WP), dimension(:,:), allocatable :: A_loc, B_loc, w
    real(WP), dimension(:), allocatable :: s, nrms_loc
    integer :: ns, j

    ns = min(nbc, n2)
    if(nsig < 1 .or. nsig > ns .or. size(err_out) < nsig) then
      call fatal_error('Error in compute_error: nsig out of valid range.')
    end if

    allocate(A_loc(n1, n2), B_loc(2*n1, n2), nrms_loc(n2))
    allocate(w(n2, nsig), s(nsig))

    call getAB_local(lam, A_loc, B_loc, nrms_loc)
    call solve_sector_modes(A_loc, B_loc, nsig, s, w)

    do j = 1, nsig
      err_out(j) = 5.0_wp * (33.0_wp / (LL**2) + 6.0_wp / LL + one) * &
                   norm(matmul(A_loc, w(:, j))) / norm(w(:, j))
    end do

    deallocate(A_loc, B_loc, nrms_loc, w, s)
    return
  end subroutine compute_error


subroutine writeerror(lam,sig0,nsig,nouf,fm2)
    
    ! write the theoretical error(s) corresponding to eigenvalue lam into a file    

    implicit none
    !format string for the best output
    character(len=100),intent(in) :: fm2
    real(WP), intent(in) :: lam
    real(WP) :: sig0 ! threshold for singular values to be considered
    integer, intent(in) :: nsig ! (max) number of errors of singular vectors requested
    integer, intent(in) :: nouf ! output channel number

    real(WP), dimension(:), allocatable :: error
    character(len=12) :: muoto
    integer :: ns

    ns = min(nbc,n2)

    if(nsig < 1 .or. nsig > ns) then
      call fatal_error('Error in writeerror: nsig out of valid range.')
    end if

    allocate(error(nsig))
    call compute_error(lam, nsig, error)

    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)

    write(nouf,fm2) lam, error(:)

    deallocate(error)
    return
  end subroutine writeerror


  subroutine plot(lam,nsig,nouf,dl_,sig0)
    ! plot the eigenfunction corresponding to eigenvalue lam into a file
    use linalg, only : subspace_svd, rlinsolve, rsvddcmp
    use basis, only : fz_both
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
    real(WP), dimension(:,:), allocatable :: Rmat, A_loc, B_loc
    real(WP), dimension(:,:), allocatable :: sw1,sw2,w,w_orig, tildew
    real(WP), dimension(:,:), allocatable :: esu, esv
    real(WP), dimension(:), allocatable :: esigs, nrms_loc, nrms_tmp
    complex(WP), dimension(:,:), allocatable :: cmplxw
    real(WP) :: el
    character(len=12) :: muoto
    integer :: n12,n22,nb11
    
    ns = min(nbc,n2)
    if(nsig < 1 .or. nsig > ns) then
      call fatal_error('Error in plot: nsig out of valid range.')
    end if


    dl = dl_
	
    allocate(w(n2,nsig), w_orig(n2,nsig))
    allocate(A_loc(n1,n2), B_loc(2*n1,n2), nrms_loc(n2), nrms_tmp(n2))

    call getAB_local(lam, A_loc, B_loc, nrms_loc)
    n12 = n1
    n22 = n2
    nb11 = 2*n1
    allocate(s(nsig))
    allocate(sw1(nb11,nsig))
    allocate(sw2(nb11,nsig))
    call solve_sector_modes(A_loc, B_loc, nsig, s, w)

  ! time to count how many eigenvalue we have
    isig =0
    do j = 1,nsig
          if(s(j)<sig0) then
          isig = isig + 1
        end if
    end do
    if(isig == 0) then
      write(error_unit, '(A,G14.6,A,G14.6,A)') &
        'Warning in plot: No singular value below sig0 at lam = ', lam, ' (s(1) = ', s(1), ').'
    end if

  ! Use Green's formula to normalize the basis function (this needs reasonable accuracy in the solvers)
    deltalam = 1000.0_wp * max(one, abs(lam)) * sqrt(eps)
    do j = 1,isig
        sw1(:,j) = MATMUL(B_loc(:,:),w(:,j))
    end do
    call getAB_local(lam + deltalam, A_loc, B_loc, nrms_tmp)
    do j = 1,isig
        sw2(:,j) = MATMUL(B_loc(:,:),w(:,j))
    end do
    do j = 1,isig
         sw2(:,j) = ( sw2(:,j) - sw1(:,j) ) / deltalam
    end do
    do j = 1,isig
        symplform = 0.0_wp
        do im = 1,sympldim
         symplform = symplform - sw1(sympl(im),j)*sw2(dsympl(im),j) + sw1(dsympl(im),j)*sw2(sympl(im),j)
        end do
        if(abs(symplform) <= beta/eps) then
          call fatal_error('Error in plot: Symplectic norm is zero.')
        end if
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
      if(esigs(i) <= zero) then
        call fatal_error('Error in plot: Non-positive overlap singular value.')
      end if
      w(:,i) = tildew(:,i)/sqrt(esigs(i))
     end do
     deallocate(minner,esu,esv,esigs,tildew)
    end if
    
    !we would like to have that with respect to the original basis (without normalization)        
    w_orig = zero
    do j = 1,isig
        do im = 1,n2
         w_orig(orig_col(im),j) = w(im,j)/nrms_loc(im)
        end do
    end do
    deallocate(A_loc, B_loc, nrms_loc, nrms_tmp)
    ! check whether the output is to be formatted or unformatted
    inquire(nouf,form=muoto)
    
    allocate(cmplxw(n2,isig))

    ! now translate back to the complex basis
    do j = 1,isig
     call tocomplex(w_orig(:,j),cmplxw(:,j))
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
    call fz_both(ell1,lam,N,rgrid(1:nin),tgrid(1:nin),rtol,atol,f_r,dfr_r,dft_r)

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

    deallocate(s,w,w_orig,cmplxw,sw1,sw2)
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
  

 

  subroutine getAB_local(lam, Amatr_loc, Bmatr_loc, nrms_loc)
    ! Thread-safe local assembly of real matrices Amatr_loc and Bmatr_loc and radial
    ! normalization vector nrms_loc directly in the real cos/sin basis.
    use basis, only : rfun_both_sorted
    real(WP), intent(in) :: lam
    real(WP), dimension(:,:), intent(out) :: Amatr_loc, Bmatr_loc
    real(WP), dimension(:), intent(out) :: nrms_loc
    integer :: ib, i, irow, m, nall, c0, c1, nb_2
    integer :: ir, il, irr, ilr, ierr_any, ierr_loc
    real(WP) :: freq, nrm0, nrm1, sw, rad_int
    real(WP), dimension(:), allocatable :: p0, dp0, p1, dp1
    real(WP), dimension(:,:), allocatable :: f_b, dfr_b, dft_b, dfn_b, dftan_b
    real(WP), dimension(:,:), allocatable :: fp0_buf, fp1_buf

    Amatr_loc = zero
    Bmatr_loc = zero

    nall = 2*nb + nr
    nb_2 = 2*nb
    c0 = N + 1
    c1 = 3*N + 2
    ierr_any = 0

    allocate(f_b(nb_2, nm), dfr_b(nb_2, nm), dft_b(nb_2, nm), dfn_b(nb_2, nm), dftan_b(nb_2, nm))
    allocate(fp0_buf(nr, 0:N), fp1_buf(nr, 0:N))

!$omp parallel do default(shared) private(m,i,p0,dp0,p1,dp1,freq,ierr_loc) reduction(max:ierr_any) schedule(dynamic,1)
    do m = 0, N
      allocate(p0(nall), dp0(nall), p1(nall), dp1(nall))
      call rfun_both_sorted(m, ell1, lam, rs_all, ix_all, rtol, atol, p0, dp0, p1, dp1, ierr_loc)
      if(ierr_loc /= 0) then
        ierr_any = max(ierr_any, ierr_loc)
      else
        fp0_buf(:, m) = p0(nb_2+1:nall)
        fp1_buf(:, m) = p1(nb_2+1:nall)
        do i = 1, nb_2
          if(is_neg_b(i)) then
            p0(i) = -p0(i)
            dp1(i) = -dp1(i)
          end if
        end do
        if(m == 0) then
          f_b(:, col_map(c0))   = p0(1:nb_2)
          dfr_b(:, col_map(c0)) = dp0(1:nb_2)
          dft_b(:, col_map(c0)) = zero
          f_b(:, col_map(c1))   = p1(1:nb_2)
          dfr_b(:, col_map(c1)) = dp1(1:nb_2)
          dft_b(:, col_map(c1)) = zero
        else
          freq = twopi * real(m, wp) / ell1
          f_b(:, col_map(c0+m))   = p0(1:nb_2) * cos_b(:, m)
          dfr_b(:, col_map(c0+m)) = dp0(1:nb_2) * cos_b(:, m)
          f_b(:, col_map(c0-m))   = p0(1:nb_2) * sin_b(:, m)
          dfr_b(:, col_map(c0-m)) = dp0(1:nb_2) * sin_b(:, m)
          dft_b(:, col_map(c0+m)) = -freq * f_b(:, col_map(c0-m))
          dft_b(:, col_map(c0-m)) =  freq * f_b(:, col_map(c0+m))

          f_b(:, col_map(c1+m))   = p1(1:nb_2) * cos_b(:, m)
          dfr_b(:, col_map(c1+m)) = dp1(1:nb_2) * cos_b(:, m)
          f_b(:, col_map(c1-m))   = p1(1:nb_2) * sin_b(:, m)
          dfr_b(:, col_map(c1-m)) = dp1(1:nb_2) * sin_b(:, m)
          dft_b(:, col_map(c1+m)) = -freq * f_b(:, col_map(c1-m))
          dft_b(:, col_map(c1-m)) =  freq * f_b(:, col_map(c1+m))
        end if
      end if
      deallocate(p0, dp0, p1, dp1)
    end do
!$omp end parallel do
    if(ierr_any /= 0) then
      deallocate(f_b, dfr_b, dft_b, dfn_b, dftan_b, fp0_buf, fp1_buf)
      call fatal_error('Error in surface::getAB_local: Radial ODE integration failed.')
    end if

    !-----------------------------------------------------------!
    ! calculate the normal derivatives                          !
    !-----------------------------------------------------------!
    do ib = 1, nb
      dfn_b(ib, :)    = dfr_b(ib, :)    * normals_r(ib, 1) + dft_b(ib, :)    * normals_r(ib, 2)
      dfn_b(nb+ib, :) = dfr_b(nb+ib, :) * normals_l(ib, 1) + dft_b(nb+ib, :) * normals_l(ib, 2)
    end do

    !--------------------------------------------------!
    ! calculate the tangential derivatives if required !
    !--------------------------------------------------!
    if(tans) then
      do ib = 1, nb
        dftan_b(ib, :)    = dfr_b(ib, :)    * tangents_r(ib, 1) + dft_b(ib, :)    * tangents_r(ib, 2)
        dftan_b(nb+ib, :) = dfr_b(nb+ib, :) * tangents_l(ib, 1) + dft_b(nb+ib, :) * tangents_l(ib, 2)
      end do
    end if

    irow = 1
    !---------------------------------------------------------!
    ! impose the glueing conditions for the separate Y-pieces !
    !---------------------------------------------------------!
    do ib = 1, nzbi
      sw  = sqrt_wi(ib)
      ir  = izbi(ib)
      irr = izbir(ib)
      il  = nb + ir
      ilr = nb + irr

      Amatr_loc(irow, :)    = (f_b(ir, :) - f_b(irr, :)) * sw
      Bmatr_loc(irow, :)    = f_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = f_b(irr, :) * sw
      irow = irow + 1

      Amatr_loc(irow, :)    = (dfn_b(ir, :) + dfn_b(irr, :)) * sw
      Bmatr_loc(irow, :)    = dfn_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = dfn_b(irr, :) * sw
      irow = irow + 1

      if(tans) then
        Amatr_loc(irow, :)    = (dftan_b(ir, :) + dftan_b(irr, :)) * sw
        Bmatr_loc(irow, :)    = dftan_b(ir, :) * sw
        Bmatr_loc(irow+n1, :) = dftan_b(irr, :) * sw
        irow = irow + 1
      end if

      Amatr_loc(irow, :)    = (f_b(il, :) - f_b(ilr, :)) * sw
      Bmatr_loc(irow, :)    = f_b(il, :) * sw
      Bmatr_loc(irow+n1, :) = f_b(ilr, :) * sw
      irow = irow + 1

      Amatr_loc(irow, :)    = (dfn_b(il, :) + dfn_b(ilr, :)) * sw
      Bmatr_loc(irow, :)    = dfn_b(il, :) * sw
      Bmatr_loc(irow+n1, :) = dfn_b(ilr, :) * sw
      irow = irow + 1

      if(tans) then
        Amatr_loc(irow, :)    = (dftan_b(il, :) + dftan_b(ilr, :)) * sw
        Bmatr_loc(irow, :)    = dftan_b(il, :) * sw
        Bmatr_loc(irow+n1, :) = dftan_b(ilr, :) * sw
        irow = irow + 1
      end if
    end do

    !----------------------------!
    ! glue the Y-pieces together !
    !----------------------------!

    ! impose continuity of the functions and their normal derivatives
    do ib = 1, nzb2
      sw = sqrt_w2(ib)
      ir = izb2(ib)
      il = nb + ir

      Amatr_loc(irow, :)    = (f_b(ir, :) - f_b(il, :)) * sw
      Bmatr_loc(irow, :)    = f_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = f_b(il, :) * sw
      irow = irow + 1

      Amatr_loc(irow, :)    = (dfn_b(ir, :) + dfn_b(il, :)) * sw
      Bmatr_loc(irow, :)    = dfn_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = dfn_b(il, :) * sw
      irow = irow + 1
    end do

    do ib = 1, nzb3
      sw = sqrt_w3(ib)
      ir = izb3(ib)
      il = nb + ir

      Amatr_loc(irow, :)    = (f_b(ir, :) - f_b(il, :)) * sw
      Bmatr_loc(irow, :)    = f_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = f_b(il, :) * sw
      irow = irow + 1

      Amatr_loc(irow, :)    = (dfn_b(ir, :) + dfn_b(il, :)) * sw
      Bmatr_loc(irow, :)    = dfn_b(ir, :) * sw
      Bmatr_loc(irow+n1, :) = dfn_b(il, :) * sw
      irow = irow + 1
    end do

    ! impose continuity of the tangential derivatives if required
    if(tans) then
      do ib = 1, nzb2
        sw = sqrt_w2(ib)
        ir = izb2(ib)
        il = nb + ir
        Amatr_loc(irow, :)    = (dftan_b(ir, :) - dftan_b(il, :)) * sw
        Bmatr_loc(irow, :)    = dftan_b(ir, :) * sw
        Bmatr_loc(irow+n1, :) = dftan_b(il, :) * sw
        irow = irow + 1
      end do
      do ib = 1, nzb3
        sw = sqrt_w3(ib)
        ir = izb3(ib)
        il = nb + ir
        Amatr_loc(irow, :)    = (dftan_b(ir, :) - dftan_b(il, :)) * sw
        Bmatr_loc(irow, :)    = dftan_b(ir, :) * sw
        Bmatr_loc(irow+n1, :) = dftan_b(il, :) * sw
        irow = irow + 1
      end do
    end if

    ! normalize the basis functions (real +/-m pairs share the same radial norm)
    do m = 0, N
      rad_int = dot_product(wrp, fp0_buf(:, m)**2)
      if(rad_int <= zero) then
        deallocate(f_b, dfr_b, dft_b, dfn_b, dftan_b, fp0_buf, fp1_buf)
        call fatal_error('Error in surface::getAB_local: Non-positive antisymmetric radial norm integral.')
      end if
      nrm0 = sqrt(2.0_wp * ell1 * rad_int)

      rad_int = dot_product(wrp, fp1_buf(:, m)**2)
      if(rad_int <= zero) then
        deallocate(f_b, dfr_b, dft_b, dfn_b, dftan_b, fp0_buf, fp1_buf)
        call fatal_error('Error in surface::getAB_local: Non-positive symmetric radial norm integral.')
      end if
      nrm1 = sqrt(2.0_wp * ell1 * rad_int)

      if(m == 0) then
        nrms_loc(col_map(c0)) = nrm0
        Amatr_loc(:, col_map(c0)) = Amatr_loc(:, col_map(c0)) / nrm0
        Bmatr_loc(:, col_map(c0)) = Bmatr_loc(:, col_map(c0)) / nrm0
        nrms_loc(col_map(c1)) = nrm1
        Amatr_loc(:, col_map(c1)) = Amatr_loc(:, col_map(c1)) / nrm1
        Bmatr_loc(:, col_map(c1)) = Bmatr_loc(:, col_map(c1)) / nrm1
      else
        nrms_loc(col_map(c0+m)) = nrm0; nrms_loc(col_map(c0-m)) = nrm0
        Amatr_loc(:, col_map(c0+m)) = Amatr_loc(:, col_map(c0+m)) / nrm0
        Amatr_loc(:, col_map(c0-m)) = Amatr_loc(:, col_map(c0-m)) / nrm0
        Bmatr_loc(:, col_map(c0+m)) = Bmatr_loc(:, col_map(c0+m)) / nrm0
        Bmatr_loc(:, col_map(c0-m)) = Bmatr_loc(:, col_map(c0-m)) / nrm0

        nrms_loc(col_map(c1+m)) = nrm1; nrms_loc(col_map(c1-m)) = nrm1
        Amatr_loc(:, col_map(c1+m)) = Amatr_loc(:, col_map(c1+m)) / nrm1
        Amatr_loc(:, col_map(c1-m)) = Amatr_loc(:, col_map(c1-m)) / nrm1
        Bmatr_loc(:, col_map(c1+m)) = Bmatr_loc(:, col_map(c1+m)) / nrm1
        Bmatr_loc(:, col_map(c1-m)) = Bmatr_loc(:, col_map(c1-m)) / nrm1
      end if
    end do

    deallocate(f_b, dfr_b, dft_b, dfn_b, dftan_b, fp0_buf, fp1_buf)
    return
  end subroutine getAB_local

  subroutine gethexagon(a,b,c,centres,corners,radii,sides)
    ! calculate the geodesics surrounding the hexagon, defined
    ! by the sides a,b and c
    use util, only : angle, acosh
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
    real(WP) :: ta,tB,tc,sn,a2,a4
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
    ! Closed-form height sn = exp(ell1/2) from hyperbolic hexagon trigonometry
    sn = exp(acosh((cosh(b)+cosh(a)*cosh(c))/(sinh(a)*sinh(c))))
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
    corners(5) = sn*(-sin(tc)+iu*cos(tc))
    corners(6) = iu*sn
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
      call fatal_error('Error in reflect: wrong dimensions.')
    end if
    if(size(z1) /= size(z2) .or. any(shape(v1) /= shape(v2)) .or. &
      any(shape(vb1) /= shape(vb2))) then
      call fatal_error('Error 2 in reflect: wrong dimensions.')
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
      call fatal_error('Error in mobius: Matrix determinant must be 1.')
    end if
    if(size(z2) /= size(z)) then
      call fatal_error('Error in mobius: Dimension mismatch.')
    end if
    n = size(z)
    do i = 1,n
      z2(i) = (g(1,1)*z(i)+g(1,2))/(g(2,1)*z(i)+g(2,2))
    end do
    return
  end subroutine mobius

subroutine tocomplex(x,y)
 real(WP), dimension(:), intent(in) :: x 
 complex(WP), dimension(:), intent(out) :: y

 integer :: m, j, rj
 complex(WP) :: phase
 
 do  j= 1,n2
  if(j <= 2*N+1) then
       m = j -1-N
  else
       m = j-3*N-2  
  end if
  rj = j - 2*m
  if (m == 0) then
   y(j) = cmplx(x(j), zero, WP)
  end if
  if (m>0) then
   phase = exp(-iu * pi * tw1 * real(m, wp))
   y(j)  = cmplx(x(j)/roottwo, -x(rj)/roottwo, WP) * phase
   y(rj) = conjg(y(j))
  end if
 end do
 end subroutine tocomplex

end module surface

