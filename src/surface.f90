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
  !$ use omp_lib
  use, intrinsic :: iso_fortran_env, only : error_unit
  implicit none

  private
  public :: init,init_general,getrelsingval,getrelsingval_sector,get_num_sectors, &
            writeevec,writeerror,compute_error,init_error_test_grid,err_cert_t, &
            count_cluster_multiplicity,plot

  interface init
    module procedure init_legacy, init_general
  end interface init

  !----------------------------!
  ! Multi-chart data structures!
  !----------------------------!
  type :: pants_geom_t
    integer :: cuffs(3) = 0
    integer :: perm(3) = 0
    integer :: inv_perm(3) = 0
    real(WP) :: L_abc(3) = zero
    real(WP) :: a = zero, b = zero, c = zero
    real(WP) :: centres(5) = zero, radii(5) = zero, sides(6) = zero
    complex(WP) :: corners(6) = (zero, zero)
    integer :: chart_id = 0
    logical :: is_left_half = .false.
  end type pants_geom_t

  type :: cuff_t
    real(WP) :: length = zero, twist = zero
    integer :: pants_id(2) = 0, slot_id(2) = 0
    logical :: is_paired_axis = .false.
  end type cuff_t

  type :: chart_t
    integer :: chart_id = 0, pants_r = 0, pants_l = 0, paired_cuff = 0
    logical :: is_paired = .false.
    real(WP) :: ell_ref = zero, tau_ref = zero
    integer :: N_k = 0, n2 = 0, col_start = 0, col_end = 0
    integer :: nb_pts = 0, nb_rows = 0
    complex(WP), dimension(:), allocatable :: zb
    real(WP), dimension(:), allocatable :: rb, tb
    real(WP), dimension(:,:), allocatable :: normals_rt, tangents_rt
    real(WP) :: r_min = zero, r_max = zero, rc = zero
    integer :: nr_col = 0
    real(WP), dimension(:), allocatable :: rp, wrp, rs_all
    integer, dimension(:), allocatable :: ix_all
    real(WP), dimension(:,:), allocatable :: cos_b, sin_b
  end type chart_t

  type :: seam_t
    integer :: chart1 = 0, chart2 = 0, npts = 0, a_row_start = 0
    integer, dimension(:), allocatable :: idx1, idx2, b_row1, b_row2
    real(WP), dimension(:), allocatable :: sqrt_w
  end type seam_t

  type :: surface_t
    integer :: genus = 2, npants = 0, ncuffs = 0, ncharts = 0, nseams = 0
    integer :: n1 = 0, n2 = 0, sympldim = 0
    real(WP) :: LL = zero, short_len = zero
    type(pants_geom_t), dimension(:), allocatable :: pants
    type(cuff_t), dimension(:), allocatable :: cuffs
    type(chart_t), dimension(:), allocatable :: charts
    type(seam_t), dimension(:), allocatable :: seams
  end type surface_t

  type :: grid_chunk_t
    integer :: ngrid = 0, nin = 0
    integer, dimension(:), allocatable :: igrid
    real(WP), dimension(:), allocatable :: rgrid, tgrid
    complex(WP), dimension(:), allocatable :: zgrid
  end type grid_chunk_t

  type, private :: eval_buf_t
    real(WP), dimension(:,:), allocatable :: f_b, dfn_b, dftan_b
    real(WP), dimension(:,:), allocatable :: u_w, dn_w, dt_w
  end type eval_buf_t

  type, private :: seam_block_t
    logical :: same_chart = .false.
    real(WP), dimension(:,:), allocatable :: A1, A2
  end type seam_block_t

  type, private :: chart_rb_t
    real(WP), dimension(:,:), allocatable :: R, P_chol
  end type chart_rb_t

  type :: err_cert_t
    integer :: mult = 0
    real(WP) :: gap_ratio = zero
    real(WP) :: gram_min = zero
    real(WP) :: fine_ratio = one
    real(WP) :: res_u_max = zero
    real(WP) :: res_dn_max = zero
    real(WP) :: res_dt_max = zero
    real(WP) :: err_colloc_max = zero
    real(WP) :: err_fine_max = zero
    logical :: nsig_saturated = .false.
    logical :: under_resolved_nb1 = .false.
    logical :: ill_conditioned_gram = .false.
  end type err_cert_t

  logical, private :: is_legacy_mode = .true.
  integer, private :: multi_svd_mode = 0
  type(surface_t), private :: surf, test_surf
  type(grid_chunk_t), dimension(:), allocatable, private :: multi_grid
  logical, private :: multi_grid_ready = .false.
  logical, private :: test_grid_ready = .false.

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

  ! saved legacy hexagon geometry and interleaved fine-grid verification arrays (read-only after init)
  real(WP), private :: leg_centres(5) = zero, leg_radii(5) = zero, leg_sides(6) = zero, leg_short = zero
  complex(WP), private :: leg_corners(6) = (zero, zero)
  integer, private :: nzb2_t = 0, nzb3_t = 0, nzbi_t = 0, nb_t = 0, n1_t = 0
  complex(WP), dimension(:), allocatable, private :: zb_r_t, zb_l_t
  real(WP), dimension(:), allocatable, private :: rb_r_t, tb_r_t, rb_l_t, tb_l_t, rs_all_t
  real(WP), dimension(:,:), allocatable, private :: normals_r_t, normals_l_t, tangents_r_t, tangents_l_t, cos_b_t, sin_b_t
  integer, dimension(:), allocatable, private :: izb2_t, izb3_t, izbi_t, izbir_t, ix_all_t
  real(WP), dimension(:), allocatable, private :: sqrt_wi_t, sqrt_w2_t, sqrt_w3_t
  logical, dimension(:), allocatable, private :: is_neg_b_t
  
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

  subroutine init_legacy(ell1_,ell2_,ell3_,t1_,t2_,t3_,n_,nb1_,nr_,rc_, &
    rtol_,atol_,tans_,lam1_,ode_method_)
    ! subroutine which initializes the module data (legacy genus-2 theta fast path)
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

    is_legacy_mode = .true.
    call deallocate_test_grids()
    call deallocate_surface_t(surf)
    call deallocate_multi_grid()
    call deallocate_legacy_arrays()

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
  end subroutine init_legacy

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
    leg_centres = centres
    leg_radii = radii
    leg_sides = sides
    leg_corners = corners
    leg_short = short

    ! Build piecewise Gauss-Legendre nodes, boundary coordinates, and seam index tables.
    if(allocated(w2)) deallocate(w2)
    if(allocated(w3)) deallocate(w3)
    if(allocated(wi)) deallocate(wi)
    if(allocated(rp)) deallocate(rp)
    if(allocated(tp)) deallocate(tp)
    if(allocated(wrp)) deallocate(wrp)
    allocate(rp(nr),tp(nr),wrp(nr))

    call build_legacy_seam_grid(nb1, short, corners, centres, radii, sides, &
      nzb2, nzb3, nzbi, nb, lb2, lb3, lbi, w2, w3, wi, &
      zb_r, zb_l, rb_r, tb_r, rb_l, tb_l, &
      normals_r, normals_l, tangents_r, tangents_l, &
      izb2, izb3, izbi, izbir)

    ! Compute dimension of symplectic data space and allocate symplvec
    if(allocated(sympl)) deallocate(sympl)
    if(allocated(dsympl)) deallocate(dsympl)
    sympldim = 2*(2*nzbi + nzb2 + nzb3)
    allocate(sympl(sympldim),dsympl(sympldim))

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
    
    LL = MIN(ell1, ell2, ell3, two*a, two*b, two*c, two*asinh(rc))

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

  subroutine build_legacy_seam_grid(nb1_in, short_in, corners_in, centres_in, radii_in, sides_in, &
      nzb2_o, nzb3_o, nzbi_o, nb_o, lb2_o, lb3_o, lbi_o, w2_o, w3_o, wi_o, &
      zb_r_o, zb_l_o, rb_r_o, tb_r_o, rb_l_o, tb_l_o, &
      normals_r_o, normals_l_o, tangents_r_o, tangents_l_o, &
      izb2_o, izb3_o, izbi_o, izbir_o)
    ! Build seam GL quadrature, boundary coordinates, and (r,t) normals/tangents for legacy genus-2 domain.
    use util, only : angle
    use fermi, only : rect2fermi, vect2fermi
    integer, intent(in) :: nb1_in
    real(WP), intent(in) :: short_in, centres_in(5), radii_in(5), sides_in(6)
    complex(WP), intent(in) :: corners_in(6)
    integer, intent(out) :: nzb2_o, nzb3_o, nzbi_o, nb_o
    real(WP), intent(out) :: lb2_o, lb3_o, lbi_o
    real(WP), dimension(:), allocatable, intent(out) :: w2_o, w3_o, wi_o
    complex(WP), dimension(:), allocatable, intent(out) :: zb_r_o, zb_l_o
    real(WP), dimension(:), allocatable, intent(out) :: rb_r_o, tb_r_o, rb_l_o, tb_l_o
    real(WP), dimension(:,:), allocatable, intent(out) :: normals_r_o, normals_l_o, tangents_r_o, tangents_l_o
    integer, dimension(:), allocatable, intent(out) :: izb2_o, izb3_o, izbi_o, izbir_o

    real(WP) :: b2(3), b3(1), s, s1, s2, ss, t0, t1, t2, v(2)
    real(WP), dimension(:), allocatable :: s2_arr, s3_arr, si_arr
    integer :: ib, i, nb0
    logical :: lr1, lr2

    b2(1) = sides_in(4)
    b2(2) = modulo(-tw2*ell2, ell2)
    b2(3) = modulo(sides_in(4) - tw2*ell2, ell2)
    call build_gl_panels(ell2, b2, nb1_in, short_in, s2_arr, w2_o)

    b3(1) = modulo(-tw3*ell3, ell3)
    call build_gl_panels(ell3, b3, nb1_in, short_in, s3_arr, w3_o)

    call build_gl_panels(sides_in(3), b3(1:0), nb1_in, short_in, si_arr, wi_o)

    nzb2_o = size(s2_arr)
    nzb3_o = size(s3_arr)
    nzbi_o = size(si_arr)
    nb_o = nzb2_o + nzb3_o + 2*nzbi_o

    allocate(zb_r_o(nb_o), rb_r_o(nb_o), tb_r_o(nb_o), normals_r_o(nb_o,2), tangents_r_o(nb_o,2))
    allocate(zb_l_o(nb_o), rb_l_o(nb_o), tb_l_o(nb_o), normals_l_o(nb_o,2), tangents_l_o(nb_o,2))
    allocate(izb2_o(nb_o), izb3_o(nb_o), izbi_o(nb_o), izbir_o(nb_o))

    t0 = angle(corners_in(5)-centres_in(4))
    do ib = 1, nzb2_o
      s = s2_arr(ib)
      if(s > sides_in(4)) then
        s1 = max(zero,min(sides_in(4),ell2-s))
        lr1 = .true.
      else
        s1 = max(zero,min(sides_in(4),s))
        lr1 = .false.
      end if
      ss = modulo(tw2*ell2+s,ell2)
      if(ss > sides_in(4)) then
        s2 = max(zero,min(sides_in(4),ell2-ss))
        lr2 = .true.
      else
        s2 = max(zero,min(sides_in(4),ss))
        lr2 = .false.
      end if
      t1 = 2.0_wp*atan(exp(s1)*tan(t0/2.0_wp))
      t2 = 2.0_wp*atan(exp(s2)*tan(t0/2.0_wp))
      if(t1 < 0.0_wp) t1 = t1+pi
      if(t2 < 0.0_wp) t2 = t2+pi
      zb_r_o(ib) = radii_in(4)*(cos(t1)+iu*sin(t1))+centres_in(4)
      normals_r_o(ib,:) = (/ -cos(t1), -sin(t1) /)*aimag(zb_r_o(ib))
      tangents_r_o(ib,:) = (/ -sin(t1), cos(t1) /)*aimag(zb_r_o(ib))
      zb_l_o(ib) = radii_in(4)*(cos(t2)+iu*sin(t2))+centres_in(4)
      normals_l_o(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_l_o(ib))
      tangents_l_o(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_l_o(ib))
      if(lr1) call reflect_p(centres_in(4),radii_in(4),zb_r_o(ib),normals_r_o(ib,:),tangents_r_o(ib,:))
      if(lr2) call reflect_p(centres_in(4),radii_in(4),zb_l_o(ib),normals_l_o(ib,:),tangents_l_o(ib,:))
      izb2_o(ib) = ib
    end do
    i = nzb2_o
    lb2_o = ell2

    t0 = angle(corners_in(3)-centres_in(2))
    do ib = i+1, i+nzb3_o
      s = s3_arr(ib-i)
      ss = modulo(tw3*ell3+s,ell3)
      if(s > sides_in(2)) then
        s1 = max(zero,min(sides_in(2),ell3-s))
        lr1 = .true.
      else
        s1 = max(zero,min(sides_in(2),s))
        lr1 = .false.
      end if
      if(ss > sides_in(2)) then
        s2 = max(zero,min(sides_in(2),ell3-ss))
        lr2 = .true.
      else
        s2 = max(zero,min(sides_in(2),ss))
        lr2 = .false.
      end if
      t1 = 2.0_wp*atan(exp(s1)*tan(t0/2.0_wp))
      t2 = 2.0_wp*atan(exp(s2)*tan(t0/2.0_wp))
      if(t1 < 0.0_wp) t1 = t1+pi
      if(t2 < 0.0_wp) t2 = t2+pi
      zb_r_o(ib) = radii_in(2)*(cos(t1)+iu*sin(t1))+centres_in(2)
      normals_r_o(ib,:) = (/ -cos(t1), -sin(t1) /)*aimag(zb_r_o(ib))
      tangents_r_o(ib,:) = (/ -sin(t1), cos(t1) /)*aimag(zb_r_o(ib))
      zb_l_o(ib) = radii_in(2)*(cos(t2)+iu*sin(t2))+centres_in(2)
      normals_l_o(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_l_o(ib))
      tangents_l_o(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_l_o(ib))
      if(lr1) call reflect_p(centres_in(2),radii_in(2),zb_r_o(ib),normals_r_o(ib,:),tangents_r_o(ib,:))
      if(lr2) call reflect_p(centres_in(2),radii_in(2),zb_l_o(ib),normals_l_o(ib,:),tangents_l_o(ib,:))
      izb3_o(ib-i) = ib
    end do
    i = i + nzb3_o
    lb3_o = ell3

    t1 = angle(corners_in(4)-centres_in(3))
    do ib = i+1, i+nzbi_o
      s = si_arr(ib-i)
      t2 = 2.0_wp*atan(exp(s)*tan(t1/2.0_wp))
      if(t2 < 0.0_wp) t2 = t2+pi
      zb_r_o(ib) = radii_in(3)*(cos(t2)+iu*sin(t2))+centres_in(3)
      normals_r_o(ib,:) = (/ -cos(t2), -sin(t2) /)*aimag(zb_r_o(ib))
      tangents_r_o(ib,:) = (/ -sin(t2), cos(t2) /)*aimag(zb_r_o(ib))
      zb_l_o(ib) = zb_r_o(ib)
      normals_l_o(ib,:) = normals_r_o(ib,:)
      tangents_l_o(ib,:) = tangents_r_o(ib,:)
      izbi_o(ib-i) = ib
    end do
    i = i + nzbi_o
    lbi_o = sides_in(3)
    deallocate(s2_arr, s3_arr, si_arr)

    nb0 = nzbi_o
    call reflect(centres_in(3),radii_in(3),zb_r_o(izbi_o(1):izbi_o(nb0)),normals_r_o(izbi_o(1):izbi_o(nb0),:),  &
       tangents_r_o(izbi_o(1):izbi_o(nb0),:),zb_r_o(i+1:i+nb0),normals_r_o(i+1:i+nb0,:),tangents_r_o(i+1:i+nb0,:))
    call reflect(centres_in(3),radii_in(3),zb_l_o(izbi_o(1):izbi_o(nb0)),normals_l_o(izbi_o(1):izbi_o(nb0),:),  &
       tangents_l_o(izbi_o(1):izbi_o(nb0),:),zb_l_o(i+1:i+nb0),normals_l_o(i+1:i+nb0,:),tangents_l_o(i+1:i+nb0,:))
    do ib = 1, nb0
      izbir_o(ib) = i+ib
    end do

    call rect2fermi(zb_r_o, rb_r_o, tb_r_o)
    call rect2fermi(zb_l_o, rb_l_o, tb_l_o)
    rb_l_o = -rb_l_o
    zb_l_o = -conjg(zb_l_o)
    normals_l_o(:,1) = -normals_l_o(:,1)
    tangents_l_o(:,1) = -tangents_l_o(:,1)

    do ib = 1, nb_o
      v = vect2fermi(zb_r_o(ib), normals_r_o(ib,:))
      normals_r_o(ib,:) = v
      v = vect2fermi(zb_l_o(ib), normals_l_o(ib,:))
      normals_l_o(ib,:) = v
      v = vect2fermi(zb_r_o(ib), tangents_r_o(ib,:))
      tangents_r_o(ib,:) = v
      v = vect2fermi(zb_l_o(ib), tangents_l_o(ib,:))
      tangents_l_o(ib,:) = v
    end do
  end subroutine build_legacy_seam_grid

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

    if(.not. is_legacy_mode) then
      if(isec /= 1) then
        call fatal_error('Error in getrelsingval_sector: Only sector 1 exists in general multi-chart mode.')
      end if
      call getrelsingval_multi(lam, sig)
      return
    end if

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

    if(.not. is_legacy_mode) then
      call getrelsingval_multi(lam, sig)
      return
    end if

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

pure real(WP) function error_bound_const(L_val)
    ! Strohmaier-Uski geometric prefactor c(L) mapping seam jump residuals to eigenvalue error bounds.
    real(WP), intent(in) :: L_val
    error_bound_const = 5.0_wp * (33.0_wp / (L_val * L_val) + 6.0_wp / L_val + one)
  end function error_bound_const

  subroutine legacy_jump_norms(r_vec, res_u, res_dn, res_dt)
    ! Partition a legacy seam residual vector A_loc*w into [u], [dn u], and [dtan u] Euclidean norms.
    real(WP), dimension(:), intent(in) :: r_vec
    real(WP), intent(out) :: res_u, res_dn, res_dt
    real(WP) :: su, sdn, sdt
    integer :: ib, irow

    su = zero
    sdn = zero
    sdt = zero
    irow = 1
    do ib = 1, nzbi
      su = su + r_vec(irow)**2
      sdn = sdn + r_vec(irow + 1)**2
      irow = irow + 2
      if(tans) then
        sdt = sdt + r_vec(irow)**2
        irow = irow + 1
      end if
      su = su + r_vec(irow)**2
      sdn = sdn + r_vec(irow + 1)**2
      irow = irow + 2
      if(tans) then
        sdt = sdt + r_vec(irow)**2
        irow = irow + 1
      end if
    end do
    do ib = 1, nzb2 + nzb3
      su = su + r_vec(irow)**2
      sdn = sdn + r_vec(irow + 1)**2
      irow = irow + 2
    end do
    if(tans) then
      do ib = 1, nzb2 + nzb3
        sdt = sdt + r_vec(irow)**2
        irow = irow + 1
      end do
    end if
    res_u = sqrt(su)
    res_dn = sqrt(sdn)
    res_dt = sqrt(sdt)
  end subroutine legacy_jump_norms

  pure integer function count_cluster_multiplicity(s_vals, sig0_in, rtol_in) result(mult)
    ! Infer eigenspace multiplicity from ascending singular values < sig0_in, splitting
    ! at the sharpest spectral gap (>= 100x above rtol floor) so nearby clusters do not merge.
    real(WP), dimension(:), intent(in) :: s_vals
    real(WP), intent(in) :: sig0_in
    real(WP), intent(in), optional :: rtol_in

    integer :: ns, n_cand, k, best_k
    real(WP) :: floor_val, outer_ratio, ratio, best_ratio

    ns = size(s_vals)
    n_cand = 0
    do k = 1, ns
      if(s_vals(k) < sig0_in) then
        n_cand = n_cand + 1
      else
        exit
      end if
    end do
    mult = n_cand
    if(n_cand <= 1) return

    floor_val = 1.0e-5_wp
    if(present(rtol_in)) floor_val = max(floor_val, 100.0_wp * rtol_in)

    outer_ratio = zero
    if(n_cand < ns) then
      outer_ratio = s_vals(n_cand + 1) / max(s_vals(n_cand), 1.0e-15_wp)
    end if

    best_k = 0
    best_ratio = zero
    do k = 1, n_cand - 1
      if(s_vals(k + 1) >= floor_val) then
        ratio = s_vals(k + 1) / max(s_vals(k), 1.0e-15_wp)
        if(ratio >= 100.0_wp .and. ratio > best_ratio) then
          best_ratio = ratio
          best_k = k
        end if
      end if
    end do

    if(best_k > 0 .and. best_ratio > outer_ratio) then
      mult = best_k
    end if
  end function count_cluster_multiplicity

  subroutine orthonormalize_gram_ordered(minner, w_modes, caller_name, gram_min_val, Aw_modes)
    ! Order-preserving L^2(Sigma) Gram-Schmidt (upper Cholesky W <- W * R^{-1}) in ascending
    ! singular-value order so larger-residual modes cannot contaminate better-converged modes.
    use linalg, only : chol_factor_spd, rsvddcmp
    real(WP), dimension(:,:), intent(in) :: minner
    real(WP), dimension(:,:), intent(inout) :: w_modes
    character(len=*), intent(in) :: caller_name
    real(WP), intent(out) :: gram_min_val
    real(WP), dimension(:,:), intent(inout), optional :: Aw_modes

    integer :: m, i, j, info
    real(WP), dimension(:,:), allocatable :: minner_svd, esv, R_chol, tildew, tilde_Aw
    real(WP), dimension(:), allocatable :: esigs

    m = size(minner, 1)
    if(m <= 1) then
      gram_min_val = one
      return
    end if

    allocate(minner_svd(m, m), esv(m, m), esigs(m), R_chol(m, m))
    minner_svd = minner
    call rsvddcmp(minner_svd, esigs, esv)
    gram_min_val = minval(esigs(1:m))

    R_chol = minner
    call chol_factor_spd(R_chol, info)
    if(info == 0) then
      do j = 1, m
        do i = 1, j - 1
          w_modes(:, j) = w_modes(:, j) - R_chol(i, j) * w_modes(:, i)
          if(present(Aw_modes)) Aw_modes(:, j) = Aw_modes(:, j) - R_chol(i, j) * Aw_modes(:, i)
        end do
        w_modes(:, j) = w_modes(:, j) / R_chol(j, j)
        if(present(Aw_modes)) Aw_modes(:, j) = Aw_modes(:, j) / R_chol(j, j)
      end do
    else
      allocate(tildew(size(w_modes, 1), m))
      tildew = matmul(w_modes(:, 1:m), esv)
      if(present(Aw_modes)) then
        allocate(tilde_Aw(size(Aw_modes, 1), m))
        tilde_Aw = matmul(Aw_modes(:, 1:m), esv)
      end if
      do i = 1, m
        if(esigs(i) <= zero) then
          if(present(Aw_modes)) deallocate(tilde_Aw)
          deallocate(tildew, minner_svd, esv, esigs, R_chol)
          call fatal_error('Error in ' // trim(caller_name) // ': Non-positive overlap singular value.')
        end if
        w_modes(:, i) = tildew(:, i) / sqrt(esigs(i))
        if(present(Aw_modes)) Aw_modes(:, i) = tilde_Aw(:, i) / sqrt(esigs(i))
      end do
      if(present(Aw_modes)) deallocate(tilde_Aw)
      deallocate(tildew)
    end if
    deallocate(minner_svd, esv, esigs, R_chol)
  end subroutine orthonormalize_gram_ordered

  subroutine finalize_cert_diagnostics(isig_in, nsig_in, s_vals, gram_min_val, c_err, &
      w_modes, ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, nrms_nonmode, err_out, cert_out)
    ! Combine collocation and fine-grid separated jump norms into sharp error bounds and certification metrics.
    use linalg, only : norm
    integer, intent(in) :: isig_in, nsig_in
    real(WP), dimension(:), intent(in) :: s_vals, ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, nrms_nonmode
    real(WP), dimension(:,:), intent(in) :: w_modes
    real(WP), intent(in) :: gram_min_val, c_err
    real(WP), dimension(:), intent(out), optional :: err_out
    type(err_cert_t), intent(out), optional :: cert_out

    real(WP) :: denom, r_c, r_f, e_c, e_f, r_max_ratio
    real(WP) :: max_u, max_dn, max_dt, max_ec, max_ef
    integer :: j

    max_u = zero
    max_dn = zero
    max_dt = zero
    max_ec = zero
    max_ef = zero
    r_max_ratio = one

    if(isig_in > 0) r_max_ratio = zero
    do j = 1, isig_in
      denom = max(one, norm(w_modes(:, j)))
      r_c = hypot(ru_c(j), rdn_c(j)) / denom
      r_f = hypot(ru_f(j), rdn_f(j)) / denom
      e_c = c_err * r_c
      e_f = c_err * r_f
      if(present(err_out)) err_out(j) = max(e_c, e_f)
      max_u = max(max_u, ru_c(j) / denom, ru_f(j) / denom)
      max_dn = max(max_dn, rdn_c(j) / denom, rdn_f(j) / denom)
      max_dt = max(max_dt, rdt_c(j) / denom, rdt_f(j) / denom)
      max_ec = max(max_ec, e_c)
      max_ef = max(max_ef, e_f)
      r_max_ratio = max(r_max_ratio, r_f / max(r_c, 1.0e-16_wp))
    end do

    do j = isig_in + 1, nsig_in
      denom = max(nrms_nonmode(j), 1.0e-16_wp)
      r_c = hypot(ru_c(j), rdn_c(j)) / denom
      e_c = c_err * r_c
      if(j == 1 .and. isig_in == 0) then
        r_f = hypot(ru_f(1), rdn_f(1)) / denom
        e_f = c_err * r_f
        r_max_ratio = r_f / max(r_c, 1.0e-16_wp)
        max_u = max(ru_c(1) / denom, ru_f(1) / denom)
        max_dn = max(rdn_c(1) / denom, rdn_f(1) / denom)
        max_dt = max(rdt_c(1) / denom, rdt_f(1) / denom)
        max_ec = e_c
        max_ef = e_f
        if(present(err_out)) err_out(1) = max(e_c, e_f)
      else
        if(present(err_out)) err_out(j) = e_c
      end if
    end do

    if(present(cert_out)) then
      cert_out%mult = isig_in
      if(isig_in == 0) then
        cert_out%gap_ratio = one
      else if(isig_in >= nsig_in) then
        cert_out%gap_ratio = zero
      else
        cert_out%gap_ratio = s_vals(isig_in + 1) / max(s_vals(isig_in), 1.0e-16_wp)
      end if
      cert_out%gram_min = gram_min_val
      cert_out%fine_ratio = r_max_ratio
      cert_out%res_u_max = max_u
      cert_out%res_dn_max = max_dn
      cert_out%res_dt_max = max_dt
      cert_out%err_colloc_max = max_ec
      cert_out%err_fine_max = max_ef
      cert_out%nsig_saturated = (isig_in >= nsig_in)
      cert_out%under_resolved_nb1 = (r_max_ratio > 5.0_wp .and. max_ef > 100.0_wp * rtol)
      cert_out%ill_conditioned_gram = (isig_in > 1 .and. gram_min_val < 0.1_wp)
    end if
  end subroutine finalize_cert_diagnostics

  subroutine compute_orthonormal_modes_legacy(lam, sig0_in, nsig_in, isig_out, w_out, nrms_out, &
      caller_name, err_out, cert_out)
    ! Solve smallest modes on legacy genus-2 domain, normalize via central-difference Green's formula,
    ! orthonormalize degenerate subspaces, and optionally compute interleaved fine-grid error bounds.
    use linalg, only : norm
    real(WP), intent(in) :: lam, sig0_in
    integer, intent(in) :: nsig_in
    integer, intent(out) :: isig_out
    real(WP), dimension(:,:), intent(out) :: w_out
    real(WP), dimension(:), intent(out) :: nrms_out
    character(len=*), intent(in) :: caller_name
    real(WP), dimension(:), intent(out), optional :: err_out
    type(err_cert_t), intent(out), optional :: cert_out

    real(WP), dimension(:,:), allocatable :: A_loc, B_loc, Aw_colloc, sw1, sw2, sw_minus
    real(WP), dimension(:,:), allocatable :: minner, w_nonmode_1
    real(WP), dimension(:), allocatable :: s, nrms_tmp, collar_nrms
    real(WP), dimension(:), allocatable :: ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f
    real(WP) :: deltalam, symplform, s_ij, s_ji, normconst, gram_min_val, c_err
    integer :: ns, j, i, im, nb11, nf_test
    logical :: need_cert

    ns = min(nbc, n2)
    if(nsig_in < 1 .or. nsig_in > ns) then
      call fatal_error('Error in ' // trim(caller_name) // ': nsig out of valid range.')
    end if
    need_cert = present(err_out) .or. present(cert_out)
    if(present(err_out)) then
      if(size(err_out) < nsig_in) call fatal_error('Error in ' // trim(caller_name) // ': err_out too small.')
    end if

    nb11 = 2 * n1
    allocate(A_loc(n1, n2), B_loc(nb11, n2), nrms_tmp(n2), s(nsig_in))
    call getAB_local(lam, A_loc, B_loc, nrms_out)
    call solve_sector_modes(A_loc, B_loc, nsig_in, s, w_out(1:n2, 1:nsig_in))

    isig_out = count_cluster_multiplicity(s, sig0_in, rtol)
    if(isig_out == 0) then
      write(error_unit, '(A,A,A,G14.6,A,G14.6,A)') &
        'Warning in ', trim(caller_name), ': No singular value below sig0 at lam = ', &
        lam, ' (s(1) = ', s(1), ').'
    end if

    if(need_cert) then
      allocate(Aw_colloc(n1, nsig_in), collar_nrms(nsig_in))
      do j = 1, nsig_in
        Aw_colloc(:, j) = matmul(A_loc, w_out(1:n2, j))
        collar_nrms(j) = norm(w_out(1:n2, j))
      end do
    end if

    gram_min_val = zero
    if(isig_out >= 1) then
      allocate(sw1(nb11, isig_out), sw2(nb11, isig_out))
      deltalam = max(1.0e-5_wp, rtol**(one / 3.0_wp)) * max(one, abs(lam))
      do j = 1, isig_out
        sw1(:, j) = matmul(B_loc, w_out(1:n2, j))
      end do
      call getAB_local(lam + deltalam, A_loc, B_loc, nrms_tmp)
      do j = 1, isig_out
        sw2(:, j) = matmul(B_loc, w_out(1:n2, j))
      end do
      if(lam > deltalam) then
        allocate(sw_minus(nb11, isig_out))
        call getAB_local(lam - deltalam, A_loc, B_loc, nrms_tmp)
        do j = 1, isig_out
          sw_minus(:, j) = matmul(B_loc, w_out(1:n2, j))
          sw2(:, j) = (sw2(:, j) - sw_minus(:, j)) / (two * deltalam)
        end do
        deallocate(sw_minus)
      else
        do j = 1, isig_out
          sw2(:, j) = (sw2(:, j) - sw1(:, j)) / deltalam
        end do
      end if

      do j = 1, isig_out
        symplform = zero
        do im = 1, sympldim
          symplform = symplform - sw1(sympl(im), j) * sw2(dsympl(im), j) + &
                      sw1(dsympl(im), j) * sw2(sympl(im), j)
        end do
        if(abs(symplform) <= beta / eps) then
          call fatal_error('Error in ' // trim(caller_name) // ': Symplectic norm is zero.')
        end if
        normconst = sqrt(abs(symplform))
        w_out(:, j) = w_out(:, j) / normconst
        if(need_cert) Aw_colloc(:, j) = Aw_colloc(:, j) / normconst
        if(isig_out > 1) then
          sw1(:, j) = sw1(:, j) / normconst
          sw2(:, j) = sw2(:, j) / normconst
        end if
      end do

      if(isig_out > 1) then
        allocate(minner(isig_out, isig_out))
        do i = 1, isig_out
          minner(i, i) = one
          do j = i + 1, isig_out
            s_ij = zero
            s_ji = zero
            do im = 1, sympldim
              s_ij = s_ij - sw1(sympl(im), i) * sw2(dsympl(im), j) + &
                     sw1(dsympl(im), i) * sw2(sympl(im), j)
              s_ji = s_ji - sw1(sympl(im), j) * sw2(dsympl(im), i) + &
                     sw1(dsympl(im), j) * sw2(sympl(im), i)
            end do
            symplform = half * (s_ij + s_ji)
            minner(i, j) = symplform
            minner(j, i) = symplform
          end do
        end do
        if(need_cert) then
          call orthonormalize_gram_ordered(minner, w_out(:, 1:isig_out), caller_name, &
            gram_min_val, Aw_modes=Aw_colloc(:, 1:isig_out))
        else
          call orthonormalize_gram_ordered(minner, w_out(:, 1:isig_out), caller_name, gram_min_val)
        end if
        deallocate(minner)
      else
        gram_min_val = one
      end if
      deallocate(sw1, sw2)
    end if

    if(need_cert) then
      nf_test = max(1, isig_out)
      allocate(ru_c(nsig_in), rdn_c(nsig_in), rdt_c(nsig_in), &
               ru_f(nf_test), rdn_f(nf_test), rdt_f(nf_test))
      do j = 1, nsig_in
        call legacy_jump_norms(Aw_colloc(:, j), ru_c(j), rdn_c(j), rdt_c(j))
      end do
      if(isig_out >= 1) then
        call eval_fine_residuals_legacy(lam, w_out(:, 1:isig_out), ru_f, rdn_f, rdt_f)
      else
        allocate(w_nonmode_1(n2, 1))
        w_nonmode_1(:, 1) = w_out(:, 1)
        call eval_fine_residuals_legacy(lam, w_nonmode_1, ru_f, rdn_f, rdt_f)
        deallocate(w_nonmode_1)
      end if
      c_err = error_bound_const(LL)
      call finalize_cert_diagnostics(isig_out, nsig_in, s, gram_min_val, c_err, &
        w_out(:, 1:max(1, isig_out)), ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, &
        collar_nrms, err_out=err_out, cert_out=cert_out)
      deallocate(ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, Aw_colloc, collar_nrms)
    end if

    deallocate(A_loc, B_loc, nrms_tmp, s)
  end subroutine compute_orthonormal_modes_legacy

subroutine writeevec(lam,sig0,nsig,nouf,err_out,cert_out)
    ! write the eigenvector(s) corresponding to eigenvalue lam into a file
    ! These vectors are coefficients of the modes. If nsig > 1, multiplicity of
    ! the eigenvalue is assumed.
    ! Here the eigenvector coefficients are for non-normalized
    ! eigenfunctions.
    implicit none

    real(WP), intent(in) :: lam
    real(WP) :: sig0 ! threshold for singular values
    integer, intent(in) :: nsig ! (max) number of singular vectors requested
    integer, intent(in) :: nouf ! output channel number
    real(WP), dimension(:), intent(out), optional :: err_out
    type(err_cert_t), intent(out), optional :: cert_out

    integer :: isig
    real(WP), dimension(:,:), allocatable :: w, w_orig
    complex(WP), dimension(:,:), allocatable :: cmplxw
    real(WP), dimension(:), allocatable :: nrms_loc
    integer :: im, j, m
    character(len=12) :: muoto

    if(.not. is_legacy_mode) then
      call writeevec_multi(lam, sig0, nsig, nouf, err_out=err_out, cert_out=cert_out)
      return
    end if

    allocate(w(n2, nsig), w_orig(n2, nsig), nrms_loc(n2))
    call compute_orthonormal_modes_legacy(lam, sig0, nsig, isig, w, nrms_loc, &
      'writeevec', err_out=err_out, cert_out=cert_out)

    ! translate back to unnormalized real then complex Fourier coefficients
    w_orig = zero
    do j = 1, isig
      do im = 1, n2
        w_orig(orig_col(im), j) = w(im, j) / nrms_loc(im)
      end do
    end do
    deallocate(nrms_loc)

    inquire(nouf, form=muoto)
    allocate(cmplxw(n2, isig))
    do j = 1, isig
      call tocomplex(w_orig(:, j), cmplxw(:, j))
    end do

    if(muoto == 'FORMATTED') then
      do im = 1, n2
        if(im <= 2*N+1) then
          m = im - 1 - N
        else
          m = im - 3*N - 2
        end if
        write(nouf, '(I5)', advance='no') m
        do j = 1, isig
          write(nouf, '(2G20.10)', advance='no') cmplxw(im, j)
        end do
        write(nouf, *)
      end do
    else
      write(nouf) n2
      do j = 1, isig
        write(nouf) cmplxw(:, j)
      end do
    end if

    deallocate(w, w_orig, cmplxw)
    return
  end subroutine writeevec


  subroutine compute_error(lam, nsig, err_out, sig0_in, cert_out)
    ! Compute certified a posteriori eigenvalue error bounds for lam (thread-safe).
    implicit none
    real(WP), intent(in) :: lam
    integer, intent(in) :: nsig
    real(WP), dimension(:), intent(out) :: err_out
    real(WP), intent(in), optional :: sig0_in
    type(err_cert_t), intent(out), optional :: cert_out

    real(WP), dimension(:,:), allocatable :: w
    real(WP), dimension(:), allocatable :: nrms_loc
    real(WP) :: sig0_eff
    integer :: isig

    sig0_eff = 0.05_wp
    if(present(sig0_in)) sig0_eff = sig0_in

    if(.not. is_legacy_mode) then
      call compute_error_multi(lam, nsig, err_out, sig0_eff, cert_out)
      return
    end if

    allocate(w(n2, nsig), nrms_loc(n2))
    call compute_orthonormal_modes_legacy(lam, sig0_eff, nsig, isig, w, nrms_loc, &
      'compute_error', err_out=err_out, cert_out=cert_out)
    deallocate(w, nrms_loc)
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

    if(.not. is_legacy_mode) then
      call plot_multi(lam, nsig, nouf, dl_, sig0)
      return
    end if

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

  subroutine deallocate_legacy_arrays()
    ! Release legacy allocatable module arrays when re-initializing.
    if(allocated(zb_r)) deallocate(zb_r)
    if(allocated(zb_l)) deallocate(zb_l)
    if(allocated(rb_r)) deallocate(rb_r)
    if(allocated(tb_r)) deallocate(tb_r)
    if(allocated(rb_l)) deallocate(rb_l)
    if(allocated(tb_l)) deallocate(tb_l)
    if(allocated(normals_r)) deallocate(normals_r)
    if(allocated(normals_l)) deallocate(normals_l)
    if(allocated(tangents_r)) deallocate(tangents_r)
    if(allocated(tangents_l)) deallocate(tangents_l)
    if(allocated(izb2)) deallocate(izb2)
    if(allocated(izb3)) deallocate(izb3)
    if(allocated(izbi)) deallocate(izbi)
    if(allocated(izbir)) deallocate(izbir)
    if(allocated(sympl)) deallocate(sympl)
    if(allocated(dsympl)) deallocate(dsympl)
    if(allocated(rp)) deallocate(rp)
    if(allocated(tp)) deallocate(tp)
    if(allocated(wrp)) deallocate(wrp)
    if(allocated(w2)) deallocate(w2)
    if(allocated(w3)) deallocate(w3)
    if(allocated(wi)) deallocate(wi)
    if(allocated(sqrt_wi)) deallocate(sqrt_wi)
    if(allocated(sqrt_w2)) deallocate(sqrt_w2)
    if(allocated(sqrt_w3)) deallocate(sqrt_w3)
    if(allocated(rs_all)) deallocate(rs_all)
    if(allocated(ix_all)) deallocate(ix_all)
    if(allocated(is_neg_b)) deallocate(is_neg_b)
    if(allocated(cos_b)) deallocate(cos_b)
    if(allocated(sin_b)) deallocate(sin_b)
    if(allocated(col_map)) deallocate(col_map)
    if(allocated(orig_col)) deallocate(orig_col)
    if(allocated(igrid)) deallocate(igrid)
    if(allocated(rgrid)) deallocate(rgrid)
    if(allocated(tgrid)) deallocate(tgrid)
    if(allocated(zgrid)) deallocate(zgrid)
  end subroutine deallocate_legacy_arrays

  subroutine deallocate_test_grids()
    ! Release independent interleaved fine-grid verification arrays for both modes.
    if(allocated(zb_r_t)) deallocate(zb_r_t)
    if(allocated(zb_l_t)) deallocate(zb_l_t)
    if(allocated(rb_r_t)) deallocate(rb_r_t)
    if(allocated(tb_r_t)) deallocate(tb_r_t)
    if(allocated(rb_l_t)) deallocate(rb_l_t)
    if(allocated(tb_l_t)) deallocate(tb_l_t)
    if(allocated(normals_r_t)) deallocate(normals_r_t)
    if(allocated(normals_l_t)) deallocate(normals_l_t)
    if(allocated(tangents_r_t)) deallocate(tangents_r_t)
    if(allocated(tangents_l_t)) deallocate(tangents_l_t)
    if(allocated(izb2_t)) deallocate(izb2_t)
    if(allocated(izb3_t)) deallocate(izb3_t)
    if(allocated(izbi_t)) deallocate(izbi_t)
    if(allocated(izbir_t)) deallocate(izbir_t)
    if(allocated(sqrt_wi_t)) deallocate(sqrt_wi_t)
    if(allocated(sqrt_w2_t)) deallocate(sqrt_w2_t)
    if(allocated(sqrt_w3_t)) deallocate(sqrt_w3_t)
    if(allocated(rs_all_t)) deallocate(rs_all_t)
    if(allocated(ix_all_t)) deallocate(ix_all_t)
    if(allocated(is_neg_b_t)) deallocate(is_neg_b_t)
    if(allocated(cos_b_t)) deallocate(cos_b_t)
    if(allocated(sin_b_t)) deallocate(sin_b_t)
    nzb2_t = 0; nzb3_t = 0; nzbi_t = 0; nb_t = 0; n1_t = 0
    call deallocate_surface_t(test_surf)
    test_grid_ready = .false.
  end subroutine deallocate_test_grids

  subroutine build_legacy_test_grid()
    ! Build interleaved fine boundary grid (nb1_test = 2*nb1 + 1) for legacy error verification.
    use util, only : sort
    real(WP), dimension(:), allocatable :: w2_t, w3_t, wi_t, r_all_t, theta_t
    real(WP) :: lb2_t, lb3_t, lbi_t
    integer :: nall_t, m, nb1_test

    nb1_test = 2 * nb1 + 1
    call build_legacy_seam_grid(nb1_test, leg_short, leg_corners, leg_centres, leg_radii, leg_sides, &
      nzb2_t, nzb3_t, nzbi_t, nb_t, lb2_t, lb3_t, lbi_t, w2_t, w3_t, wi_t, &
      zb_r_t, zb_l_t, rb_r_t, tb_r_t, rb_l_t, tb_l_t, &
      normals_r_t, normals_l_t, tangents_r_t, tangents_l_t, &
      izb2_t, izb3_t, izbi_t, izbir_t)

    n1_t = 2 * (nzb2_t + nzb3_t) + 4 * nzbi_t + merge(nzb2_t + nzb3_t + 2 * nzbi_t, 0, tans)
    allocate(sqrt_wi_t(nzbi_t), sqrt_w2_t(nzb2_t), sqrt_w3_t(nzb3_t))
    sqrt_wi_t = sqrt(wi_t)
    sqrt_w2_t = sqrt(w2_t)
    sqrt_w3_t = sqrt(w3_t)
    deallocate(w2_t, w3_t, wi_t)

    nall_t = 2 * nb_t + nr
    allocate(r_all_t(nall_t), rs_all_t(nall_t), ix_all_t(nall_t), is_neg_b_t(2 * nb_t), theta_t(2 * nb_t))
    r_all_t(1:nb_t) = rb_r_t(1:nb_t)
    r_all_t(nb_t + 1:2 * nb_t) = rb_l_t(1:nb_t)
    r_all_t(2 * nb_t + 1:nall_t) = rp(1:nr)
    call sort(abs(r_all_t), rs_all_t, ix_all_t)
    is_neg_b_t(1:nb_t) = (rb_r_t(1:nb_t) < zero)
    is_neg_b_t(nb_t + 1:2 * nb_t) = (rb_l_t(1:nb_t) < zero)
    theta_t(1:nb_t) = twopi * tb_r_t(1:nb_t) / ell1 - pi * tw1
    theta_t(nb_t + 1:2 * nb_t) = twopi * tb_l_t(1:nb_t) / ell1 + pi * tw1
    allocate(cos_b_t(2 * nb_t, N), sin_b_t(2 * nb_t, N))
    do m = 1, N
      cos_b_t(:, m) = roottwo * cos(real(m, wp) * theta_t)
      sin_b_t(:, m) = roottwo * sin(real(m, wp) * theta_t)
    end do
    deallocate(r_all_t, theta_t)
  end subroutine build_legacy_test_grid

  subroutine build_multi_test_grid()
    ! Build interleaved fine boundary grid (nb1_test = 2*nb1 + 1) sharing collar quadrature with surf.
    use util, only : sort, gauss_legendre
    use fermi, only : rect2fermi, vect2fermi
    integer :: K, P, C, seam_idx, cuff_id, ib, npts, c1, c2, j, m, nall, nrc, nb1_test
    integer :: p1, p2, p_idx, s1_loc, s2_loc, stride, irow
    integer, dimension(:), allocatable :: seam_cuff_id, ch_pt_pos
    real(WP), dimension(:), allocatable :: s_arr, w_arr, r_all, theta_b
    real(WP) :: L_cuff, tau_c, s_val, s2_val, brk3(3), empty_brk(1)
    real(WP) :: r1, t1_v, r2, t2_v, n_rt1(2), t_rt1(2), n_rt2(2), t_rt2(2), n_rect1(2), t_rect1(2)
    real(WP) :: n_rect2(2), t_rect2(2)
    complex(WP) :: z1, z2

    nb1_test = 2 * nb1 + 1
    P = surf%npants
    C = surf%ncuffs
    K = surf%ncharts

    test_surf%genus = surf%genus
    test_surf%npants = P
    test_surf%ncuffs = C
    test_surf%ncharts = K
    test_surf%nseams = surf%nseams
    test_surf%n2 = surf%n2
    test_surf%short_len = surf%short_len
    allocate(test_surf%pants(P), test_surf%cuffs(C), test_surf%charts(K), test_surf%seams(surf%nseams))
    test_surf%pants = surf%pants
    test_surf%cuffs = surf%cuffs

    do j = 1, K
      test_surf%charts(j)%chart_id = surf%charts(j)%chart_id
      test_surf%charts(j)%pants_r = surf%charts(j)%pants_r
      test_surf%charts(j)%pants_l = surf%charts(j)%pants_l
      test_surf%charts(j)%paired_cuff = surf%charts(j)%paired_cuff
      test_surf%charts(j)%is_paired = surf%charts(j)%is_paired
      test_surf%charts(j)%ell_ref = surf%charts(j)%ell_ref
      test_surf%charts(j)%tau_ref = surf%charts(j)%tau_ref
      test_surf%charts(j)%N_k = surf%charts(j)%N_k
      test_surf%charts(j)%n2 = surf%charts(j)%n2
      test_surf%charts(j)%col_start = surf%charts(j)%col_start
      test_surf%charts(j)%col_end = surf%charts(j)%col_end
      test_surf%charts(j)%r_min = surf%charts(j)%r_min
      test_surf%charts(j)%r_max = surf%charts(j)%r_max
      test_surf%charts(j)%rc = surf%charts(j)%rc
      test_surf%charts(j)%nr_col = surf%charts(j)%nr_col
      test_surf%charts(j)%nb_pts = 0
      test_surf%charts(j)%nb_rows = 0
      nrc = surf%charts(j)%nr_col
      allocate(test_surf%charts(j)%rp(nrc), test_surf%charts(j)%wrp(nrc))
      test_surf%charts(j)%rp = surf%charts(j)%rp
      test_surf%charts(j)%wrp = surf%charts(j)%wrp
    end do

    allocate(seam_cuff_id(test_surf%nseams))
    do p_idx = 1, P
      seam_cuff_id(p_idx) = 0
    end do
    seam_idx = P
    do cuff_id = 1, C
      if(.not. test_surf%cuffs(cuff_id)%is_paired_axis) then
        seam_idx = seam_idx + 1
        seam_cuff_id(seam_idx) = cuff_id
      end if
    end do

    stride = merge(3, 2, tans)
    irow = 1
    empty_brk(1) = zero
    do seam_idx = 1, test_surf%nseams
      cuff_id = seam_cuff_id(seam_idx)
      if(cuff_id == 0) then
        p_idx = seam_idx
        call build_gl_panels(test_surf%pants(p_idx)%b, empty_brk(1:0), nb1_test, test_surf%short_len, s_arr, w_arr)
        c1 = test_surf%pants(p_idx)%chart_id
        c2 = c1
      else
        L_cuff = test_surf%cuffs(cuff_id)%length
        tau_c = test_surf%cuffs(cuff_id)%twist
        brk3 = [half * L_cuff, modulo(half * L_cuff - tau_c * L_cuff, L_cuff), modulo(-tau_c * L_cuff, L_cuff)]
        call build_gl_panels(L_cuff, brk3, nb1_test, test_surf%short_len, s_arr, w_arr)
        p1 = test_surf%cuffs(cuff_id)%pants_id(1)
        p2 = test_surf%cuffs(cuff_id)%pants_id(2)
        c1 = test_surf%pants(p1)%chart_id
        c2 = test_surf%pants(p2)%chart_id
      end if
      npts = size(s_arr)
      test_surf%seams(seam_idx)%chart1 = c1
      test_surf%seams(seam_idx)%chart2 = c2
      test_surf%seams(seam_idx)%npts = npts
      test_surf%seams(seam_idx)%a_row_start = irow
      allocate(test_surf%seams(seam_idx)%idx1(npts), test_surf%seams(seam_idx)%idx2(npts), &
               test_surf%seams(seam_idx)%b_row1(npts), test_surf%seams(seam_idx)%b_row2(npts), &
               test_surf%seams(seam_idx)%sqrt_w(npts))
      test_surf%seams(seam_idx)%sqrt_w = sqrt(w_arr)
      test_surf%charts(c1)%nb_pts = test_surf%charts(c1)%nb_pts + npts
      test_surf%charts(c2)%nb_pts = test_surf%charts(c2)%nb_pts + npts
      irow = irow + stride * npts
      deallocate(s_arr, w_arr)
    end do
    test_surf%n1 = irow - 1

    allocate(ch_pt_pos(K))
    ch_pt_pos = 1
    do j = 1, K
      nall = test_surf%charts(j)%nb_pts
      allocate(test_surf%charts(j)%zb(nall), test_surf%charts(j)%rb(nall), test_surf%charts(j)%tb(nall), &
               test_surf%charts(j)%normals_rt(nall, 2), test_surf%charts(j)%tangents_rt(nall, 2))
    end do

    do seam_idx = 1, test_surf%nseams
      cuff_id = seam_cuff_id(seam_idx)
      if(cuff_id == 0) then
        p_idx = seam_idx
        call build_gl_panels(test_surf%pants(p_idx)%b, empty_brk(1:0), nb1_test, test_surf%short_len, s_arr, w_arr)
      else
        L_cuff = test_surf%cuffs(cuff_id)%length
        tau_c = test_surf%cuffs(cuff_id)%twist
        brk3 = [half * L_cuff, modulo(half * L_cuff - tau_c * L_cuff, L_cuff), modulo(-tau_c * L_cuff, L_cuff)]
        call build_gl_panels(L_cuff, brk3, nb1_test, test_surf%short_len, s_arr, w_arr)
        p1 = test_surf%cuffs(cuff_id)%pants_id(1)
        p2 = test_surf%cuffs(cuff_id)%pants_id(2)
        s1_loc = test_surf%pants(p1)%inv_perm(test_surf%cuffs(cuff_id)%slot_id(1))
        s2_loc = test_surf%pants(p2)%inv_perm(test_surf%cuffs(cuff_id)%slot_id(2))
      end if
      c1 = test_surf%seams(seam_idx)%chart1
      c2 = test_surf%seams(seam_idx)%chart2
      npts = test_surf%seams(seam_idx)%npts
      do ib = 1, npts
        s_val = s_arr(ib)
        if(cuff_id == 0) then
          call arc_on_semicircle(test_surf%pants(p_idx)%centres(3), test_surf%pants(p_idx)%radii(3), &
            test_surf%pants(p_idx)%corners(3), test_surf%pants(p_idx)%corners(4), s_val, z1, n_rect1, t_rect1)
          call reflect_unit_circle(z1, n_rect1, t_rect1, .true., z2, n_rect2, t_rect2)
          call rect2fermi(z1, r1, t1_v); call rect2fermi(z2, r2, t2_v)
          n_rt1 = vect2fermi(z1, n_rect1); t_rt1 = vect2fermi(z1, t_rect1)
          n_rt2 = vect2fermi(z2, n_rect2); t_rt2 = vect2fermi(z2, t_rect2)
          if(test_surf%pants(p_idx)%is_left_half) then
            call apply_left_half_transform(test_surf%charts(c1), z1, r1, t1_v, n_rt1, t_rt1)
            call apply_left_half_transform(test_surf%charts(c2), z2, r2, t2_v, n_rt2, t_rt2)
          end if
        else
          call eval_pants_slot(test_surf%pants(p1), s1_loc, s_val, z1, r1, t1_v, n_rt1, t_rt1)
          if(test_surf%pants(p1)%is_left_half) call apply_left_half_transform(test_surf%charts(c1), z1, r1, t1_v, n_rt1, t_rt1)
          s2_val = modulo(half * L_cuff - tau_c * L_cuff - s_val, L_cuff)
          call eval_pants_slot(test_surf%pants(p2), s2_loc, s2_val, z2, r2, t2_v, n_rt2, t_rt2)
          if(test_surf%pants(p2)%is_left_half) call apply_left_half_transform(test_surf%charts(c2), z2, r2, t2_v, n_rt2, t_rt2)
        end if
        test_surf%seams(seam_idx)%idx1(ib) = ch_pt_pos(c1)
        test_surf%charts(c1)%zb(ch_pt_pos(c1)) = z1
        test_surf%charts(c1)%rb(ch_pt_pos(c1)) = r1
        test_surf%charts(c1)%tb(ch_pt_pos(c1)) = t1_v
        test_surf%charts(c1)%normals_rt(ch_pt_pos(c1), :) = n_rt1
        test_surf%charts(c1)%tangents_rt(ch_pt_pos(c1), :) = t_rt1
        ch_pt_pos(c1) = ch_pt_pos(c1) + 1

        test_surf%seams(seam_idx)%idx2(ib) = ch_pt_pos(c2)
        test_surf%charts(c2)%zb(ch_pt_pos(c2)) = z2
        test_surf%charts(c2)%rb(ch_pt_pos(c2)) = r2
        test_surf%charts(c2)%tb(ch_pt_pos(c2)) = t2_v
        test_surf%charts(c2)%normals_rt(ch_pt_pos(c2), :) = n_rt2
        test_surf%charts(c2)%tangents_rt(ch_pt_pos(c2), :) = t_rt2
        ch_pt_pos(c2) = ch_pt_pos(c2) + 1
      end do
      deallocate(s_arr, w_arr)
    end do
    deallocate(ch_pt_pos, seam_cuff_id)

    do j = 1, K
      nrc = test_surf%charts(j)%nr_col
      nall = test_surf%charts(j)%nb_pts + nrc
      allocate(r_all(nall), test_surf%charts(j)%rs_all(nall), test_surf%charts(j)%ix_all(nall))
      r_all(1:test_surf%charts(j)%nb_pts) = test_surf%charts(j)%rb(1:test_surf%charts(j)%nb_pts)
      r_all(test_surf%charts(j)%nb_pts + 1:nall) = test_surf%charts(j)%rp(1:nrc)
      call sort(r_all, test_surf%charts(j)%rs_all, test_surf%charts(j)%ix_all)
      allocate(theta_b(test_surf%charts(j)%nb_pts), test_surf%charts(j)%cos_b(test_surf%charts(j)%nb_pts, N), &
               test_surf%charts(j)%sin_b(test_surf%charts(j)%nb_pts, N))
      theta_b = twopi * test_surf%charts(j)%tb / test_surf%charts(j)%ell_ref
      do m = 1, N
        test_surf%charts(j)%cos_b(:, m) = roottwo * cos(real(m, wp) * theta_b)
        test_surf%charts(j)%sin_b(:, m) = roottwo * sin(real(m, wp) * theta_b)
      end do
      deallocate(r_all, theta_b)
    end do
  end subroutine build_multi_test_grid

  subroutine init_error_test_grid()
    ! Build interleaved fine boundary test grid (2*nb1 + 1) once for the initialized surface.
    !$omp critical(err_test_grid_init)
    if(.not. test_grid_ready) then
      if(is_legacy_mode) then
        call build_legacy_test_grid()
      else
        call build_multi_test_grid()
      end if
      test_grid_ready = .true.
    end if
    !$omp end critical(err_test_grid_init)
  end subroutine init_error_test_grid

  subroutine eval_fine_residuals_legacy(lam, w_in, res_u, res_dn, res_dt)
    ! Evaluate separated [u], [dn u], [dtan u] seam jump norms on interleaved fine grid (legacy mode).
    use basis, only : rfun_both_sorted
    real(WP), intent(in) :: lam
    real(WP), dimension(:,:), intent(in) :: w_in
    real(WP), dimension(:), intent(out) :: res_u, res_dn, res_dt

    integer :: nb_2, nall_t, c0, c1, m, i, ib, ir, irr, il, ilr, nmodes, ierr_any, ierr_loc, j
    real(WP) :: freq, rad_int, nrm0, nrm1, sw
    real(WP), dimension(:), allocatable :: p0, dp0, p1, dp1, su, sdn, sdt
    real(WP), dimension(:,:), allocatable :: f_b, dfr_b, dft_b, dfn_b, dftan_b
    real(WP), dimension(:,:), allocatable :: fp0_buf, fp1_buf, u_w, dn_w, dt_w

    if(.not. test_grid_ready) call init_error_test_grid()
    nmodes = size(w_in, 2)
    nb_2 = 2 * nb_t
    nall_t = nb_2 + nr
    c0 = N + 1
    c1 = 3 * N + 2
    ierr_any = 0

    allocate(f_b(nb_2, n2), dfr_b(nb_2, n2), dft_b(nb_2, n2), dfn_b(nb_2, n2))
    if(tans) allocate(dftan_b(nb_2, n2))
    allocate(fp0_buf(nr, 0:N), fp1_buf(nr, 0:N))

    do m = 0, N
      allocate(p0(nall_t), dp0(nall_t), p1(nall_t), dp1(nall_t))
      call rfun_both_sorted(m, ell1, lam, rs_all_t, ix_all_t, rtol, atol, p0, dp0, p1, dp1, ierr_loc)
      if(ierr_loc /= 0) then
        ierr_any = max(ierr_any, ierr_loc)
      else
        fp0_buf(:, m) = p0(nb_2 + 1:nall_t)
        fp1_buf(:, m) = p1(nb_2 + 1:nall_t)
        do i = 1, nb_2
          if(is_neg_b_t(i)) then
            p0(i) = -p0(i)
            dp1(i) = -dp1(i)
          end if
        end do
        if(m == 0) then
          f_b(:, col_map(c0)) = p0(1:nb_2);   dfr_b(:, col_map(c0)) = dp0(1:nb_2); dft_b(:, col_map(c0)) = zero
          f_b(:, col_map(c1)) = p1(1:nb_2);   dfr_b(:, col_map(c1)) = dp1(1:nb_2); dft_b(:, col_map(c1)) = zero
        else
          freq = twopi * real(m, wp) / ell1
          f_b(:, col_map(c0+m))   = p0(1:nb_2) * cos_b_t(:, m)
          dfr_b(:, col_map(c0+m)) = dp0(1:nb_2) * cos_b_t(:, m)
          f_b(:, col_map(c0-m))   = p0(1:nb_2) * sin_b_t(:, m)
          dfr_b(:, col_map(c0-m)) = dp0(1:nb_2) * sin_b_t(:, m)
          dft_b(:, col_map(c0+m)) = -freq * f_b(:, col_map(c0-m))
          dft_b(:, col_map(c0-m)) =  freq * f_b(:, col_map(c0+m))

          f_b(:, col_map(c1+m))   = p1(1:nb_2) * cos_b_t(:, m)
          dfr_b(:, col_map(c1+m)) = dp1(1:nb_2) * cos_b_t(:, m)
          f_b(:, col_map(c1-m))   = p1(1:nb_2) * sin_b_t(:, m)
          dfr_b(:, col_map(c1-m)) = dp1(1:nb_2) * sin_b_t(:, m)
          dft_b(:, col_map(c1+m)) = -freq * f_b(:, col_map(c1-m))
          dft_b(:, col_map(c1-m)) =  freq * f_b(:, col_map(c1+m))
        end if
      end if
      deallocate(p0, dp0, p1, dp1)
    end do
    if(ierr_any /= 0) then
      deallocate(f_b, dfr_b, dft_b, dfn_b, fp0_buf, fp1_buf)
      if(allocated(dftan_b)) deallocate(dftan_b)
      call fatal_error('Error in eval_fine_residuals_legacy: Radial ODE integration failed.')
    end if

    do ib = 1, nb_t
      dfn_b(ib, :)        = dfr_b(ib, :)        * normals_r_t(ib, 1) + dft_b(ib, :)        * normals_r_t(ib, 2)
      dfn_b(nb_t + ib, :) = dfr_b(nb_t + ib, :) * normals_l_t(ib, 1) + dft_b(nb_t + ib, :) * normals_l_t(ib, 2)
      if(tans) then
        dftan_b(ib, :)        = dfr_b(ib, :)        * tangents_r_t(ib, 1) + dft_b(ib, :)        * tangents_r_t(ib, 2)
        dftan_b(nb_t + ib, :) = dfr_b(nb_t + ib, :) * tangents_l_t(ib, 1) + dft_b(nb_t + ib, :) * tangents_l_t(ib, 2)
      end if
    end do

    do m = 0, N
      rad_int = dot_product(wrp, fp0_buf(:, m)**2)
      nrm0 = sqrt(two * ell1 * rad_int)
      rad_int = dot_product(wrp, fp1_buf(:, m)**2)
      nrm1 = sqrt(two * ell1 * rad_int)
      if(m == 0) then
        f_b(:, col_map(c0)) = f_b(:, col_map(c0)) / nrm0; dfn_b(:, col_map(c0)) = dfn_b(:, col_map(c0)) / nrm0
        f_b(:, col_map(c1)) = f_b(:, col_map(c1)) / nrm1; dfn_b(:, col_map(c1)) = dfn_b(:, col_map(c1)) / nrm1
        if(tans) then
          dftan_b(:, col_map(c0)) = dftan_b(:, col_map(c0)) / nrm0
          dftan_b(:, col_map(c1)) = dftan_b(:, col_map(c1)) / nrm1
        end if
      else
        f_b(:, col_map(c0+m)) = f_b(:, col_map(c0+m)) / nrm0; dfn_b(:, col_map(c0+m)) = dfn_b(:, col_map(c0+m)) / nrm0
        f_b(:, col_map(c0-m)) = f_b(:, col_map(c0-m)) / nrm0; dfn_b(:, col_map(c0-m)) = dfn_b(:, col_map(c0-m)) / nrm0
        f_b(:, col_map(c1+m)) = f_b(:, col_map(c1+m)) / nrm1; dfn_b(:, col_map(c1+m)) = dfn_b(:, col_map(c1+m)) / nrm1
        f_b(:, col_map(c1-m)) = f_b(:, col_map(c1-m)) / nrm1; dfn_b(:, col_map(c1-m)) = dfn_b(:, col_map(c1-m)) / nrm1
        if(tans) then
          dftan_b(:, col_map(c0+m)) = dftan_b(:, col_map(c0+m)) / nrm0
          dftan_b(:, col_map(c0-m)) = dftan_b(:, col_map(c0-m)) / nrm0
          dftan_b(:, col_map(c1+m)) = dftan_b(:, col_map(c1+m)) / nrm1
          dftan_b(:, col_map(c1-m)) = dftan_b(:, col_map(c1-m)) / nrm1
        end if
      end if
    end do
    deallocate(dfr_b, dft_b, fp0_buf, fp1_buf)

    allocate(u_w(nb_2, nmodes), dn_w(nb_2, nmodes), su(nmodes), sdn(nmodes), sdt(nmodes))
    u_w = matmul(f_b, w_in)
    dn_w = matmul(dfn_b, w_in)
    if(tans) then
      allocate(dt_w(nb_2, nmodes))
      dt_w = matmul(dftan_b, w_in)
    end if
    su = zero; sdn = zero; sdt = zero

    do ib = 1, nzbi_t
      sw = sqrt_wi_t(ib)
      ir = izbi_t(ib); irr = izbir_t(ib)
      il = nb_t + ir;  ilr = nb_t + irr
      su  = su  + ((u_w(ir, :) - u_w(irr, :)) * sw)**2 + ((u_w(il, :) - u_w(ilr, :)) * sw)**2
      sdn = sdn + ((dn_w(ir, :) + dn_w(irr, :)) * sw)**2 + ((dn_w(il, :) + dn_w(ilr, :)) * sw)**2
      if(tans) then
        sdt = sdt + ((dt_w(ir, :) + dt_w(irr, :)) * sw)**2 + ((dt_w(il, :) + dt_w(ilr, :)) * sw)**2
      end if
    end do
    do ib = 1, nzb2_t
      sw = sqrt_w2_t(ib); ir = izb2_t(ib); il = nb_t + ir
      su  = su  + ((u_w(ir, :) - u_w(il, :)) * sw)**2
      sdn = sdn + ((dn_w(ir, :) + dn_w(il, :)) * sw)**2
      if(tans) sdt = sdt + ((dt_w(ir, :) - dt_w(il, :)) * sw)**2
    end do
    do ib = 1, nzb3_t
      sw = sqrt_w3_t(ib); ir = izb3_t(ib); il = nb_t + ir
      su  = su  + ((u_w(ir, :) - u_w(il, :)) * sw)**2
      sdn = sdn + ((dn_w(ir, :) + dn_w(il, :)) * sw)**2
      if(tans) sdt = sdt + ((dt_w(ir, :) - dt_w(il, :)) * sw)**2
    end do

    do j = 1, nmodes
      res_u(j) = sqrt(su(j))
      res_dn(j) = sqrt(sdn(j))
      res_dt(j) = sqrt(sdt(j))
    end do

    deallocate(f_b, dfn_b, u_w, dn_w, su, sdn, sdt)
    if(tans) deallocate(dftan_b, dt_w)
  end subroutine eval_fine_residuals_legacy

  subroutine deallocate_surface_t(s)
    ! Release all allocatable fields inside a surface_t instance.
    type(surface_t), intent(inout) :: s
    integer :: k
    if(allocated(s%pants)) deallocate(s%pants)
    if(allocated(s%cuffs)) deallocate(s%cuffs)
    if(allocated(s%charts)) then
      do k = 1, size(s%charts)
        if(allocated(s%charts(k)%zb)) deallocate(s%charts(k)%zb)
        if(allocated(s%charts(k)%rb)) deallocate(s%charts(k)%rb)
        if(allocated(s%charts(k)%tb)) deallocate(s%charts(k)%tb)
        if(allocated(s%charts(k)%normals_rt)) deallocate(s%charts(k)%normals_rt)
        if(allocated(s%charts(k)%tangents_rt)) deallocate(s%charts(k)%tangents_rt)
        if(allocated(s%charts(k)%rp)) deallocate(s%charts(k)%rp)
        if(allocated(s%charts(k)%wrp)) deallocate(s%charts(k)%wrp)
        if(allocated(s%charts(k)%rs_all)) deallocate(s%charts(k)%rs_all)
        if(allocated(s%charts(k)%ix_all)) deallocate(s%charts(k)%ix_all)
        if(allocated(s%charts(k)%cos_b)) deallocate(s%charts(k)%cos_b)
        if(allocated(s%charts(k)%sin_b)) deallocate(s%charts(k)%sin_b)
      end do
      deallocate(s%charts)
    end if
    if(allocated(s%seams)) then
      do k = 1, size(s%seams)
        if(allocated(s%seams(k)%idx1)) deallocate(s%seams(k)%idx1)
        if(allocated(s%seams(k)%idx2)) deallocate(s%seams(k)%idx2)
        if(allocated(s%seams(k)%b_row1)) deallocate(s%seams(k)%b_row1)
        if(allocated(s%seams(k)%b_row2)) deallocate(s%seams(k)%b_row2)
        if(allocated(s%seams(k)%sqrt_w)) deallocate(s%seams(k)%sqrt_w)
      end do
      deallocate(s%seams)
    end if
    s%genus = 2; s%npants = 0; s%ncuffs = 0; s%ncharts = 0; s%nseams = 0
    s%n1 = 0; s%n2 = 0; s%sympldim = 0; s%LL = zero
  end subroutine deallocate_surface_t

  subroutine deallocate_multi_grid()
    ! Release plotting grids allocated for multi-chart surfaces.
    integer :: k
    if(allocated(multi_grid)) then
      do k = 1, size(multi_grid)
        if(allocated(multi_grid(k)%igrid)) deallocate(multi_grid(k)%igrid)
        if(allocated(multi_grid(k)%rgrid)) deallocate(multi_grid(k)%rgrid)
        if(allocated(multi_grid(k)%tgrid)) deallocate(multi_grid(k)%tgrid)
        if(allocated(multi_grid(k)%zgrid)) deallocate(multi_grid(k)%zgrid)
      end do
      deallocate(multi_grid)
    end if
    multi_grid_ready = .false.
  end subroutine deallocate_multi_grid

  subroutine validate_and_build_topology(g, ell_in, tw_in, pants_in, s)
    ! Validate Fenchel-Nielsen graph topology: degree-3 pants connectivity and BFS connectedness.
    integer, intent(in) :: g
    real(WP), dimension(:), intent(in) :: ell_in, tw_in
    integer, dimension(:,:), intent(in) :: pants_in
    type(surface_t), intent(inout) :: s

    integer :: P, C, p_idx, slot_idx, cuff_id, q_head, q_tail, cur_p, nxt_p, j
    integer, dimension(:), allocatable :: cuff_cnt, queue
    logical, dimension(:), allocatable :: visited

    P = 2 * g - 2
    C = 3 * g - 3
    if(size(ell_in) < C .or. size(tw_in) < C .or. &
       size(pants_in, 1) < 3 .or. size(pants_in, 2) < P) then
      call fatal_error('Error in surface::init_general: Input array sizes smaller than required for genus.')
    end if
    if(any(ell_in(1:C) <= zero)) then
      call fatal_error('Error in surface::init_general: All cuff lengths ell(1:3g-3) must be > 0.')
    end if

    s%genus = g
    s%npants = P
    s%ncuffs = C
    allocate(s%pants(P), s%cuffs(C), cuff_cnt(C))
    cuff_cnt = 0

    do cuff_id = 1, C
      s%cuffs(cuff_id)%length = ell_in(cuff_id)
      s%cuffs(cuff_id)%twist = tw_in(cuff_id)
      s%cuffs(cuff_id)%is_paired_axis = .false.
    end do

    do p_idx = 1, P
      do slot_idx = 1, 3
        cuff_id = pants_in(slot_idx, p_idx)
        if(cuff_id < 1 .or. cuff_id > C) then
          deallocate(cuff_cnt)
          call fatal_error('Error in surface::init_general: Cuff index in pants(:,:) out of range 1..3g-3.')
        end if
        s%pants(p_idx)%cuffs(slot_idx) = cuff_id
        cuff_cnt(cuff_id) = cuff_cnt(cuff_id) + 1
        if(cuff_cnt(cuff_id) > 2) then
          deallocate(cuff_cnt)
          call fatal_error('Error in surface::init_general: Each cuff must appear exactly twice in pants(:,:).')
        end if
        s%cuffs(cuff_id)%pants_id(cuff_cnt(cuff_id)) = p_idx
        s%cuffs(cuff_id)%slot_id(cuff_cnt(cuff_id)) = slot_idx
      end do
    end do

    if(any(cuff_cnt(1:C) /= 2)) then
      deallocate(cuff_cnt)
      call fatal_error('Error in surface::init_general: Each cuff must appear exactly twice in pants(:,:).')
    end if
    deallocate(cuff_cnt)

    ! Breadth-first search over pants 1..P to verify connected surface
    allocate(visited(P), queue(P))
    visited = .false.
    visited(1) = .true.
    queue(1) = 1
    q_head = 1
    q_tail = 1
    do while(q_head <= q_tail)
      cur_p = queue(q_head)
      q_head = q_head + 1
      do slot_idx = 1, 3
        cuff_id = s%pants(cur_p)%cuffs(slot_idx)
        do j = 1, 2
          nxt_p = s%cuffs(cuff_id)%pants_id(j)
          if(.not. visited(nxt_p)) then
            visited(nxt_p) = .true.
            q_tail = q_tail + 1
            queue(q_tail) = nxt_p
          end if
        end do
      end do
    end do

    if(q_tail /= P) then
      deallocate(visited, queue)
      call fatal_error('Error in surface::init_general: Pants decomposition graph is disconnected.')
    end if
    deallocate(visited, queue)
  end subroutine validate_and_build_topology

  subroutine arc_on_semicircle(x0, r0, z_start, z_end, s, z_out, n_rect, t_rect)
    ! Evaluate point, outward Euclidean-scaled normal (y*n_hyp), and unit-speed tangent at arc length s.
    use util, only : angle
    real(WP), intent(in) :: x0, r0, s
    complex(WP), intent(in) :: z_start, z_end
    complex(WP), intent(out) :: z_out
    real(WP), dimension(2), intent(out) :: n_rect, t_rect
    real(WP) :: th_s, th_e, dir_sign, th, y, tx, ty

    th_s = angle(z_start - x0)
    th_e = angle(z_end - x0)
    dir_sign = merge(one, -one, th_e > th_s)
    th = two * atan(exp(dir_sign * s) * tan(half * th_s))
    if(th < zero) th = th + pi
    z_out = x0 + r0 * cmplx(cos(th), sin(th), wp)
    y = aimag(z_out)
    tx = dir_sign * (-sin(th)) * y
    ty = dir_sign * cos(th) * y
    t_rect = [tx, ty]
    n_rect = [ty, -tx]
  end subroutine arc_on_semicircle

  subroutine reflect_unit_circle(z1, n1_in, t1_in, flip_tan, z2_out, n2_out, t2_out)
    ! Exact pushforward under reflection w = 1/conjg(z) across the unit circle.
    complex(WP), intent(in) :: z1
    real(WP), dimension(2), intent(in) :: n1_in, t1_in
    logical, intent(in) :: flip_tan
    complex(WP), intent(out) :: z2_out
    real(WP), dimension(2), intent(out) :: n2_out, t2_out
    real(WP) :: x, y, r2, inv_r4, a, b

    x = real(z1, wp)
    y = aimag(z1)
    r2 = x * x + y * y
    inv_r4 = one / (r2 * r2)
    z2_out = one / conjg(z1)
    a = (y * y - x * x) * inv_r4
    b = -two * x * y * inv_r4
    n2_out = [a * n1_in(1) + b * n1_in(2), b * n1_in(1) - a * n1_in(2)]
    t2_out = [a * t1_in(1) + b * t1_in(2), b * t1_in(1) - a * t1_in(2)]
    if(flip_tan) t2_out = -t2_out
  end subroutine reflect_unit_circle

  subroutine eval_pants_slot(pg, local_slot, s, z_out, r_out, t_out, n_rt, t_rt)
    ! Evaluate point and outward normal / positively oriented tangent in (r,t) Fermi coords on a pants cuff slot.
    use fermi, only : rect2fermi, vect2fermi
    type(pants_geom_t), intent(in) :: pg
    integer, intent(in) :: local_slot
    real(WP), intent(in) :: s
    complex(WP), intent(out) :: z_out
    real(WP), intent(out) :: r_out, t_out
    real(WP), dimension(2), intent(out) :: n_rt, t_rt
    real(WP) :: L, n_rect(2), t_rect(2), n_mid(2), t_mid(2)
    complex(WP) :: z_mid

    L = pg%L_abc(local_slot)
    select case(local_slot)
      case(1)
        t_out = half * L - s
        r_out = zero
        z_out = iu * exp(t_out)
        n_rt = [-one, zero]
        t_rt = [zero, -one]
      case(2)
        if(s <= half * L) then
          call arc_on_semicircle(pg%centres(2), pg%radii(2), pg%corners(2), pg%corners(3), &
            s, z_out, n_rect, t_rect)
        else
          call arc_on_semicircle(pg%centres(2), pg%radii(2), pg%corners(2), pg%corners(3), &
            max(zero, L - s), z_mid, n_mid, t_mid)
          call reflect_unit_circle(z_mid, n_mid, t_mid, .true., z_out, n_rect, t_rect)
        end if
        call rect2fermi(z_out, r_out, t_out)
        n_rt = vect2fermi(z_out, n_rect)
        t_rt = vect2fermi(z_out, t_rect)
      case(3)
        if(s <= half * L) then
          call arc_on_semicircle(pg%centres(4), pg%radii(4), pg%corners(4), pg%corners(5), &
            s, z_out, n_rect, t_rect)
        else
          call arc_on_semicircle(pg%centres(4), pg%radii(4), pg%corners(4), pg%corners(5), &
            max(zero, L - s), z_mid, n_mid, t_mid)
          call reflect_unit_circle(z_mid, n_mid, t_mid, .true., z_out, n_rect, t_rect)
        end if
        call rect2fermi(z_out, r_out, t_out)
        n_rt = vect2fermi(z_out, n_rect)
        t_rt = vect2fermi(z_out, t_rect)
      case default
        call fatal_error('Error in eval_pants_slot: Invalid local slot index.')
    end select
  end subroutine eval_pants_slot

  subroutine apply_left_half_transform(ch, z, r, t, n_rt, t_rt)
    ! Push boundary coordinates and (r,t) derivative vectors from left pants to paired chart coords.
    type(chart_t), intent(in) :: ch
    complex(WP), intent(inout) :: z
    real(WP), intent(inout) :: r, t
    real(WP), dimension(2), intent(inout) :: n_rt, t_rt
    real(WP) :: delta

    delta = (ch%tau_ref - half) * ch%ell_ref
    z = -exp(delta) / z
    r = -r
    t = -t + delta
    n_rt = -n_rt
    t_rt = -t_rt
  end subroutine apply_left_half_transform

  subroutine init_general(genus_, ell_, twist_, pants_, n_, nb1_, nr_, rc_, &
      rtol_, atol_, tans_, chart_mode_, svd_mode_)
    ! Initialize arbitrary genus >= 2 surface using derived-type multi-chart decomposition.
    use util, only : sort, acosh, asinh, gauss_legendre
    use fermi, only : rect2fermi, vect2fermi
    integer, intent(in) :: genus_, n_, nb1_, nr_
    real(WP), dimension(:), intent(in) :: ell_, twist_
    integer, dimension(:,:), intent(in) :: pants_
    real(WP), intent(in) :: rc_, rtol_, atol_
    logical, intent(in) :: tans_
    integer, intent(in), optional :: chart_mode_, svd_mode_

    integer :: mode, P, C, K, p_idx, p_r, p_l, j_max, j, cuff_id, seam_idx, ib, npts
    integer :: p1, p2, s1_loc, s2_loc, c1, c2, irow, stride, col_cur, tot_pts
    integer :: nall, nr_c, m, iovar, nb_tot, k_idx, idx
    integer, dimension(:), allocatable :: cuff_order, paired_slot, seam_cuff_id, ch_pt_pos, ch_row_pos
    logical, dimension(:), allocatable :: pants_paired
    real(WP) :: L_A, L_B, L_C, short_len, s_val, s2_val, tau_c, L_cuff
    real(WP) :: r1, t1_v, r2, t2_v, n_rt1(2), t_rt1(2), n_rt2(2), t_rt2(2)
    real(WP) :: n_rect1(2), t_rect1(2), n_rect2(2), t_rect2(2), rc_max, LL_k
    real(WP) :: brk3(3), empty_brk(1)
    complex(WP) :: z1, z2, oct_c(8)
    real(WP), dimension(:), allocatable :: neg_len_sorted, s_arr, w_arr, xg, wg, r_all, theta_b
    character(len=200) :: iomsg_buf

    if(genus_ < 2 .or. genus_ > MAX_GENUS) then
      call fatal_error('Error in surface::init_general: genus must be in 2..MAX_GENUS.')
    end if
    if(n_ < 0 .or. nb1_ < 2 .or. nr_ < 2) then
      call fatal_error('Error in surface::init_general: Invalid N (< 0), nb1 (< 2), or nr (< 2).')
    end if
    if(rtol_ <= zero .or. atol_ < zero) then
      call fatal_error('Error in surface::init_general: rtol must be > 0 and atol >= 0.')
    end if
    mode = 1
    if(present(chart_mode_)) mode = chart_mode_
    if(mode == 0) mode = 1
    if(mode /= 1 .and. mode /= 2) then
      call fatal_error('Error in surface::init_general: Unsupported chart_mode (must be 0, 1, or 2).')
    end if
    multi_svd_mode = 0
    if(present(svd_mode_)) multi_svd_mode = svd_mode_
    if(multi_svd_mode < 0 .or. multi_svd_mode > 2) then
      call fatal_error('Error in surface::init_general: Unsupported svd_mode (must be 0, 1, or 2).')
    end if

    is_legacy_mode = .false.
    call deallocate_test_grids()
    call deallocate_surface_t(surf)
    call deallocate_multi_grid()
    call deallocate_legacy_arrays()

    N = n_
    nb1 = nb1_
    nr = nr_
    rc = rc_
    rtol = rtol_
    atol = atol_
    tans = tans_
    nsec = 1

    call validate_and_build_topology(genus_, ell_, twist_, pants_, surf)
    P = surf%npants
    C = surf%ncuffs
    allocate(pants_paired(P), paired_slot(P))
    pants_paired = .false.
    paired_slot = 0

    if(mode == 2) then
      allocate(cuff_order(C), neg_len_sorted(C))
      call sort(-ell_(1:C), neg_len_sorted, cuff_order)
      do idx = 1, C
        cuff_id = cuff_order(idx)
        p1 = surf%cuffs(cuff_id)%pants_id(1)
        p2 = surf%cuffs(cuff_id)%pants_id(2)
        if(p1 /= p2 .and. (.not. pants_paired(p1)) .and. (.not. pants_paired(p2))) then
          surf%cuffs(cuff_id)%is_paired_axis = .true.
          pants_paired(p1) = .true.
          pants_paired(p2) = .true.
          paired_slot(p1) = surf%cuffs(cuff_id)%slot_id(1)
          paired_slot(p2) = surf%cuffs(cuff_id)%slot_id(2)
        end if
      end do
      deallocate(cuff_order, neg_len_sorted)
    end if

    K = count(surf%cuffs(1:C)%is_paired_axis) + count(.not. pants_paired)
    surf%ncharts = K
    allocate(surf%charts(K))

    short_len = inf
    do p_idx = 1, P
      if(paired_slot(p_idx) > 0) then
        j_max = paired_slot(p_idx)
      else
        j_max = maxloc(ell_(surf%pants(p_idx)%cuffs(1:3)), dim=1)
      end if
      surf%pants(p_idx)%perm(1) = j_max
      surf%pants(p_idx)%perm(2) = mod(j_max, 3) + 1
      surf%pants(p_idx)%perm(3) = mod(j_max + 1, 3) + 1
      do j = 1, 3
        surf%pants(p_idx)%inv_perm(surf%pants(p_idx)%perm(j)) = j
        cuff_id = surf%pants(p_idx)%cuffs(surf%pants(p_idx)%perm(j))
        surf%pants(p_idx)%L_abc(j) = ell_(cuff_id)
      end do
      L_A = surf%pants(p_idx)%L_abc(1)
      L_B = surf%pants(p_idx)%L_abc(2)
      L_C = surf%pants(p_idx)%L_abc(3)

      surf%pants(p_idx)%c = acosh((cosh(L_B/two) + cosh(L_A/two)*cosh(L_C/two)) / &
                                  (sinh(L_A/two)*sinh(L_C/two)))
      surf%pants(p_idx)%a = asinh((sinh(surf%pants(p_idx)%c)/sinh(L_B/two)) * sinh(L_C/two))
      surf%pants(p_idx)%b = asinh((sinh(surf%pants(p_idx)%c)/sinh(L_B/two)) * sinh(L_A/two))

      call gethexagon(surf%pants(p_idx)%a, surf%pants(p_idx)%b, surf%pants(p_idx)%c, &
        surf%pants(p_idx)%centres, surf%pants(p_idx)%corners, &
        surf%pants(p_idx)%radii, surf%pants(p_idx)%sides)

      short_len = min(short_len, half * L_B, half * L_C, surf%pants(p_idx)%b)
    end do
    surf%short_len = short_len

    k_idx = 0
    do cuff_id = 1, C
      if(.not. surf%cuffs(cuff_id)%is_paired_axis) cycle
      k_idx = k_idx + 1
      p1 = surf%cuffs(cuff_id)%pants_id(1)
      p2 = surf%cuffs(cuff_id)%pants_id(2)
      surf%pants(p1)%chart_id = k_idx
      surf%pants(p1)%is_left_half = .false.
      surf%pants(p2)%chart_id = k_idx
      surf%pants(p2)%is_left_half = .true.
      surf%charts(k_idx)%chart_id = k_idx
      surf%charts(k_idx)%is_paired = .true.
      surf%charts(k_idx)%pants_r = p1
      surf%charts(k_idx)%pants_l = p2
      surf%charts(k_idx)%paired_cuff = cuff_id
      surf%charts(k_idx)%ell_ref = surf%cuffs(cuff_id)%length
      surf%charts(k_idx)%tau_ref = surf%cuffs(cuff_id)%twist
    end do
    do p_idx = 1, P
      if(pants_paired(p_idx)) cycle
      k_idx = k_idx + 1
      surf%pants(p_idx)%chart_id = k_idx
      surf%pants(p_idx)%is_left_half = .false.
      surf%charts(k_idx)%chart_id = k_idx
      surf%charts(k_idx)%is_paired = .false.
      surf%charts(k_idx)%pants_r = p_idx
      surf%charts(k_idx)%pants_l = 0
      surf%charts(k_idx)%paired_cuff = 0
      surf%charts(k_idx)%ell_ref = surf%pants(p_idx)%L_abc(1)
      surf%charts(k_idx)%tau_ref = zero
    end do
    deallocate(pants_paired, paired_slot)

    col_cur = 1
    do k_idx = 1, K
      surf%charts(k_idx)%N_k = N
      surf%charts(k_idx)%n2 = 2 * (2 * N + 1)
      surf%charts(k_idx)%col_start = col_cur
      surf%charts(k_idx)%col_end = col_cur + surf%charts(k_idx)%n2 - 1
      col_cur = surf%charts(k_idx)%col_end + 1
    end do
    surf%n2 = col_cur - 1

    if(all(surf%charts%is_paired)) then
      if(nb1_ <= n_ / 2) then
        write(error_unit, '(A,I0,A,I0,A)') 'Warning in surface::init_general: nb1 (', nb1_, &
          ') <= N/2 (', n_/2, ') may under-resolve Fourier modes along cuff boundaries and yield spurious small singular values.'
      end if
    else if(nb1_ <= n_) then
      write(error_unit, '(A,I0,A,I0,A)') 'Warning in surface::init_general: nb1 (', nb1_, &
        ') <= N (', n_, ') may under-resolve Fourier modes along cuff boundaries and yield spurious small singular values.'
    end if

    open(89, file='hexagon.out', status='unknown', iostat=iovar, iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in init_general: Cannot open hexagon.out: ' // trim(iomsg_buf))
    end if
    do p_idx = 1, P
      do j = 1, 5
        write(89, '(4G20.10)') surf%pants(p_idx)%centres(j), surf%pants(p_idx)%radii(j), &
          surf%pants(p_idx)%corners(j + 1)
      end do
    end do
    close(89)

    open(99, file='domain.dat', status='unknown', iostat=iovar, iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in init_general: Cannot open domain.dat: ' // trim(iomsg_buf))
    end if
    do p_idx = 1, P
      oct_c(1) = surf%pants(p_idx)%corners(5)
      oct_c(2) = surf%pants(p_idx)%corners(4)
      oct_c(3) = surf%pants(p_idx)%corners(3)
      oct_c(4) = one / conjg(surf%pants(p_idx)%corners(3))
      oct_c(5) = one / conjg(surf%pants(p_idx)%corners(4))
      oct_c(6) = one / conjg(surf%pants(p_idx)%corners(5))
      oct_c(7) = one / conjg(surf%pants(p_idx)%corners(1))
      oct_c(8) = surf%pants(p_idx)%corners(6)
      do j = 1, 8
        write(99, '(2G20.10)') oct_c(j)
      end do
    end do
    close(99)

    ! Pass 1: Build GL quadrature per non-axis seam and accumulate chart point counts
    surf%nseams = P + count(.not. surf%cuffs(1:C)%is_paired_axis)
    allocate(surf%seams(surf%nseams), seam_cuff_id(surf%nseams))
    do p_idx = 1, P
      seam_cuff_id(p_idx) = 0
    end do
    seam_idx = P
    do cuff_id = 1, C
      if(.not. surf%cuffs(cuff_id)%is_paired_axis) then
        seam_idx = seam_idx + 1
        seam_cuff_id(seam_idx) = cuff_id
      end if
    end do

    stride = merge(3, 2, tans)
    irow = 1
    tot_pts = 0
    empty_brk(1) = zero

    do seam_idx = 1, surf%nseams
      cuff_id = seam_cuff_id(seam_idx)
      if(cuff_id == 0) then
        p_idx = seam_idx
        call build_gl_panels(surf%pants(p_idx)%b, empty_brk(1:0), nb1, short_len, s_arr, w_arr)
        c1 = surf%pants(p_idx)%chart_id
        c2 = c1
      else
        L_cuff = surf%cuffs(cuff_id)%length
        tau_c = surf%cuffs(cuff_id)%twist
        brk3 = [half * L_cuff, modulo(half * L_cuff - tau_c * L_cuff, L_cuff), &
                modulo(-tau_c * L_cuff, L_cuff)]
        call build_gl_panels(L_cuff, brk3, nb1, short_len, s_arr, w_arr)
        p1 = surf%cuffs(cuff_id)%pants_id(1)
        p2 = surf%cuffs(cuff_id)%pants_id(2)
        c1 = surf%pants(p1)%chart_id
        c2 = surf%pants(p2)%chart_id
      end if

      npts = size(s_arr)
      surf%seams(seam_idx)%chart1 = c1
      surf%seams(seam_idx)%chart2 = c2
      surf%seams(seam_idx)%npts = npts
      surf%seams(seam_idx)%a_row_start = irow
      allocate(surf%seams(seam_idx)%idx1(npts), surf%seams(seam_idx)%idx2(npts), &
               surf%seams(seam_idx)%b_row1(npts), surf%seams(seam_idx)%b_row2(npts), &
               surf%seams(seam_idx)%sqrt_w(npts))
      surf%seams(seam_idx)%sqrt_w = sqrt(w_arr)

      surf%charts(c1)%nb_pts = surf%charts(c1)%nb_pts + npts
      surf%charts(c1)%nb_rows = surf%charts(c1)%nb_rows + stride * npts
      surf%charts(c2)%nb_pts = surf%charts(c2)%nb_pts + npts
      surf%charts(c2)%nb_rows = surf%charts(c2)%nb_rows + stride * npts
      irow = irow + stride * npts
      tot_pts = tot_pts + npts
      deallocate(s_arr, w_arr)
    end do

    surf%n1 = irow - 1
    surf%sympldim = 2 * tot_pts
    if(surf%n1 < surf%n2) then
      call fatal_error('Error in surface::init_general: Underdetermined system (n1 < n2); increase nb1 or decrease N.')
    end if
    do j = 1, K
      if(surf%charts(j)%nb_rows < surf%charts(j)%n2) then
        call fatal_error('Error in surface::init_general: Chart B_k has fewer rows than columns; increase nb1.')
      end if
      nall = surf%charts(j)%nb_pts
      allocate(surf%charts(j)%zb(nall), surf%charts(j)%rb(nall), surf%charts(j)%tb(nall), &
               surf%charts(j)%normals_rt(nall, 2), surf%charts(j)%tangents_rt(nall, 2))
    end do

    ! Pass 2: Populate chart boundary coordinates and normals/tangents
    allocate(ch_pt_pos(K), ch_row_pos(K))
    ch_pt_pos = 1
    ch_row_pos = 1
    nb_tot = 0

    do seam_idx = 1, surf%nseams
      cuff_id = seam_cuff_id(seam_idx)
      if(cuff_id == 0) then
        p_idx = seam_idx
        call build_gl_panels(surf%pants(p_idx)%b, empty_brk(1:0), nb1, short_len, s_arr, w_arr)
      else
        L_cuff = surf%cuffs(cuff_id)%length
        tau_c = surf%cuffs(cuff_id)%twist
        brk3 = [half * L_cuff, modulo(half * L_cuff - tau_c * L_cuff, L_cuff), &
                modulo(-tau_c * L_cuff, L_cuff)]
        call build_gl_panels(L_cuff, brk3, nb1, short_len, s_arr, w_arr)
        p1 = surf%cuffs(cuff_id)%pants_id(1)
        p2 = surf%cuffs(cuff_id)%pants_id(2)
        s1_loc = surf%pants(p1)%inv_perm(surf%cuffs(cuff_id)%slot_id(1))
        s2_loc = surf%pants(p2)%inv_perm(surf%cuffs(cuff_id)%slot_id(2))
      end if

      c1 = surf%seams(seam_idx)%chart1
      c2 = surf%seams(seam_idx)%chart2
      npts = surf%seams(seam_idx)%npts

      do ib = 1, npts
        s_val = s_arr(ib)
        if(cuff_id == 0) then
          call arc_on_semicircle(surf%pants(p_idx)%centres(3), surf%pants(p_idx)%radii(3), &
            surf%pants(p_idx)%corners(3), surf%pants(p_idx)%corners(4), s_val, z1, n_rect1, t_rect1)
          call reflect_unit_circle(z1, n_rect1, t_rect1, .true., z2, n_rect2, t_rect2)
          call rect2fermi(z1, r1, t1_v)
          call rect2fermi(z2, r2, t2_v)
          n_rt1 = vect2fermi(z1, n_rect1); t_rt1 = vect2fermi(z1, t_rect1)
          n_rt2 = vect2fermi(z2, n_rect2); t_rt2 = vect2fermi(z2, t_rect2)
          if(surf%pants(p_idx)%is_left_half) then
            call apply_left_half_transform(surf%charts(c1), z1, r1, t1_v, n_rt1, t_rt1)
            call apply_left_half_transform(surf%charts(c2), z2, r2, t2_v, n_rt2, t_rt2)
          end if
        else
          call eval_pants_slot(surf%pants(p1), s1_loc, s_val, z1, r1, t1_v, n_rt1, t_rt1)
          if(surf%pants(p1)%is_left_half) then
            call apply_left_half_transform(surf%charts(c1), z1, r1, t1_v, n_rt1, t_rt1)
          end if
          s2_val = modulo(half * L_cuff - tau_c * L_cuff - s_val, L_cuff)
          call eval_pants_slot(surf%pants(p2), s2_loc, s2_val, z2, r2, t2_v, n_rt2, t_rt2)
          if(surf%pants(p2)%is_left_half) then
            call apply_left_half_transform(surf%charts(c2), z2, r2, t2_v, n_rt2, t_rt2)
          end if
        end if

        surf%seams(seam_idx)%idx1(ib) = ch_pt_pos(c1)
        surf%seams(seam_idx)%b_row1(ib) = ch_row_pos(c1)
        surf%charts(c1)%zb(ch_pt_pos(c1)) = z1
        surf%charts(c1)%rb(ch_pt_pos(c1)) = r1
        surf%charts(c1)%tb(ch_pt_pos(c1)) = t1_v
        surf%charts(c1)%normals_rt(ch_pt_pos(c1), :) = n_rt1
        surf%charts(c1)%tangents_rt(ch_pt_pos(c1), :) = t_rt1
        ch_pt_pos(c1) = ch_pt_pos(c1) + 1
        ch_row_pos(c1) = ch_row_pos(c1) + stride

        surf%seams(seam_idx)%idx2(ib) = ch_pt_pos(c2)
        surf%seams(seam_idx)%b_row2(ib) = ch_row_pos(c2)
        surf%charts(c2)%zb(ch_pt_pos(c2)) = z2
        surf%charts(c2)%rb(ch_pt_pos(c2)) = r2
        surf%charts(c2)%tb(ch_pt_pos(c2)) = t2_v
        surf%charts(c2)%normals_rt(ch_pt_pos(c2), :) = n_rt2
        surf%charts(c2)%tangents_rt(ch_pt_pos(c2), :) = t_rt2
        ch_pt_pos(c2) = ch_pt_pos(c2) + 1
        ch_row_pos(c2) = ch_row_pos(c2) + stride
      end do
      deallocate(s_arr, w_arr)
    end do
    deallocate(ch_pt_pos, ch_row_pos, seam_cuff_id)

    ! Pass 3: Build collar GL quadrature, sorted radial nodes, trig tables, and LL
    allocate(xg(nr), wg(nr))
    call gauss_legendre(nr, xg, wg)

    surf%LL = inf
    do j = 1, K
      p_r = surf%charts(j)%pants_r
      rc_max = min(sinh(surf%pants(p_r)%a), sinh(surf%pants(p_r)%c))
      if(surf%charts(j)%is_paired) then
        p_l = surf%charts(j)%pants_l
        rc_max = min(rc_max, sinh(surf%pants(p_l)%a), sinh(surf%pants(p_l)%c))
      end if
      if(rc < zero) then
        surf%charts(j)%rc = rc_max
      else
        surf%charts(j)%rc = min(rc, rc_max)
      end if

      if(surf%charts(j)%is_paired) then
        nr_c = 2 * nr
        surf%charts(j)%nr_col = nr_c
        allocate(surf%charts(j)%rp(nr_c), surf%charts(j)%wrp(nr_c))
        surf%charts(j)%rp(1:nr)        = half * surf%charts(j)%rc * (xg - one)
        surf%charts(j)%wrp(1:nr)       = half * surf%charts(j)%rc * wg
        surf%charts(j)%rp(nr+1:nr_c)   = half * surf%charts(j)%rc * (xg + one)
        surf%charts(j)%wrp(nr+1:nr_c)  = half * surf%charts(j)%rc * wg

        surf%charts(j)%r_min = min(-surf%charts(j)%rc, minval(surf%charts(j)%rb))
        surf%charts(j)%r_max = max(surf%charts(j)%rc, maxval(surf%charts(j)%rb))

        p_l = surf%charts(j)%pants_l
        LL_k = min(surf%pants(p_r)%L_abc(1), surf%pants(p_r)%L_abc(2), surf%pants(p_r)%L_abc(3), &
                   surf%pants(p_l)%L_abc(1), surf%pants(p_l)%L_abc(2), surf%pants(p_l)%L_abc(3), &
                   surf%pants(p_r)%a + surf%pants(p_l)%a, surf%pants(p_r)%c + surf%pants(p_l)%c, &
                   two * surf%pants(p_r)%b, two * surf%pants(p_l)%b, two * asinh(surf%charts(j)%rc))
      else
        nr_c = nr
        surf%charts(j)%nr_col = nr_c
        allocate(surf%charts(j)%rp(nr_c), surf%charts(j)%wrp(nr_c))
        surf%charts(j)%rp = half * surf%charts(j)%rc * (xg + one)
        surf%charts(j)%wrp = half * surf%charts(j)%rc * wg

        surf%charts(j)%r_min = min(zero, minval(surf%charts(j)%rb))
        surf%charts(j)%r_max = max(surf%charts(j)%rc, maxval(surf%charts(j)%rb))

        LL_k = min(surf%pants(p_r)%L_abc(1), surf%pants(p_r)%L_abc(2), surf%pants(p_r)%L_abc(3), &
                   surf%pants(p_r)%a, surf%pants(p_r)%b, surf%pants(p_r)%c, asinh(surf%charts(j)%rc))
      end if
      surf%LL = min(surf%LL, LL_k)

      nall = surf%charts(j)%nb_pts + nr_c
      allocate(r_all(nall), surf%charts(j)%rs_all(nall), surf%charts(j)%ix_all(nall))
      r_all(1:surf%charts(j)%nb_pts) = surf%charts(j)%rb(1:surf%charts(j)%nb_pts)
      r_all(surf%charts(j)%nb_pts+1:nall) = surf%charts(j)%rp(1:nr_c)
      call sort(r_all, surf%charts(j)%rs_all, surf%charts(j)%ix_all)

      allocate(theta_b(surf%charts(j)%nb_pts), surf%charts(j)%cos_b(surf%charts(j)%nb_pts, N), &
               surf%charts(j)%sin_b(surf%charts(j)%nb_pts, N))
      theta_b = twopi * surf%charts(j)%tb / surf%charts(j)%ell_ref
      do m = 1, N
        surf%charts(j)%cos_b(:, m) = roottwo * cos(real(m, wp) * theta_b)
        surf%charts(j)%sin_b(:, m) = roottwo * sin(real(m, wp) * theta_b)
      end do
      deallocate(r_all, theta_b)

      nb_tot = nb_tot + surf%charts(j)%nb_pts
    end do
    deallocate(xg, wg)

    ! Sync compatibility scalars used by tasks.f90 bounds and logging
    n1 = surf%n1
    n2 = surf%n2
    nbc = surf%n1
    LL = surf%LL
    nsec = 1
    sec_start = 1
    sec_end = 0
    sec_size = 0
    sec_end(1) = n2
    sec_size(1) = n2
    nb = nb_tot

    write(*,'(I8,A,I3,A,I3,A,G12.5)') nb, ' boundary point-sides across ', K, ' charts (g = ', genus_, '), LL = ', surf%LL
  end subroutine init_general

  logical function use_sparse_svd()
    ! Return true when multi-chart assembly should use the block-sparse preconditioned LOBPCG SVD solver.
    if(multi_svd_mode == 2) then
      use_sparse_svd = .true.
    else if(multi_svd_mode == 1) then
      use_sparse_svd = .false.
    else
      use_sparse_svd = (surf%ncharts >= 4 .and. surf%n2 > 500)
    end if
  end function use_sparse_svd

  subroutine eval_surface_basis(s_obj, lam, need_dftan, ev)
    ! Evaluate per-chart normalized radial/Fourier basis matrices and outward/tangential boundary derivatives.
    use basis, only : rfun_chart_modes
    type(surface_t), intent(in) :: s_obj
    real(WP), intent(in) :: lam
    logical, intent(in) :: need_dftan
    type(eval_buf_t), dimension(:), allocatable, intent(out) :: ev

    real(WP), dimension(:), allocatable :: p1, dp1, p2, dp2
    real(WP), dimension(:,:), allocatable :: dfr_b, dft_b
    integer :: k, m, ib, Nk, n2k, nbp, nrc, nall, c0, c1_idx
    integer :: ierr_any, ierr_loc
    real(WP) :: freq

    allocate(ev(s_obj%ncharts))
    ierr_any = 0

    do k = 1, s_obj%ncharts
      Nk = s_obj%charts(k)%N_k
      n2k = s_obj%charts(k)%n2
      nbp = s_obj%charts(k)%nb_pts
      nrc = s_obj%charts(k)%nr_col
      nall = nbp + nrc
      c0 = Nk + 1
      c1_idx = 3 * Nk + 2

      allocate(ev(k)%f_b(nbp, n2k), ev(k)%dfn_b(nbp, n2k))
      allocate(dfr_b(nbp, n2k), dft_b(nbp, n2k))
      if(need_dftan) allocate(ev(k)%dftan_b(nbp, n2k))

!$omp parallel do if(.not. omp_in_parallel()) default(shared) private(m,p1,dp1,p2,dp2,freq,ierr_loc) reduction(max:ierr_any) schedule(dynamic,1)
      do m = 0, Nk
        allocate(p1(nall), dp1(nall), p2(nall), dp2(nall))
        call rfun_chart_modes(m, s_obj%charts(k)%ell_ref, lam, s_obj%charts(k)%r_min, &
          s_obj%charts(k)%r_max, s_obj%charts(k)%rs_all, s_obj%charts(k)%ix_all, nbp, &
          s_obj%charts(k)%wrp, rtol, atol, p1, dp1, p2, dp2, ierr_loc)
        if(ierr_loc /= 0) then
          ierr_any = max(ierr_any, ierr_loc)
        else
          if(m == 0) then
            ev(k)%f_b(:, c0) = p1(1:nbp)
            dfr_b(:, c0)     = dp1(1:nbp)
            dft_b(:, c0)     = zero
            ev(k)%f_b(:, c1_idx) = p2(1:nbp)
            dfr_b(:, c1_idx)     = dp2(1:nbp)
            dft_b(:, c1_idx)     = zero
          else
            freq = twopi * real(m, wp) / s_obj%charts(k)%ell_ref
            ev(k)%f_b(:, c0+m)   = p1(1:nbp) * s_obj%charts(k)%cos_b(:, m)
            dfr_b(:, c0+m)       = dp1(1:nbp) * s_obj%charts(k)%cos_b(:, m)
            ev(k)%f_b(:, c0-m)   = p1(1:nbp) * s_obj%charts(k)%sin_b(:, m)
            dfr_b(:, c0-m)       = dp1(1:nbp) * s_obj%charts(k)%sin_b(:, m)
            dft_b(:, c0+m)       = -freq * ev(k)%f_b(:, c0-m)
            dft_b(:, c0-m)       =  freq * ev(k)%f_b(:, c0+m)

            ev(k)%f_b(:, c1_idx+m) = p2(1:nbp) * s_obj%charts(k)%cos_b(:, m)
            dfr_b(:, c1_idx+m)     = dp2(1:nbp) * s_obj%charts(k)%cos_b(:, m)
            ev(k)%f_b(:, c1_idx-m) = p2(1:nbp) * s_obj%charts(k)%sin_b(:, m)
            dfr_b(:, c1_idx-m)     = dp2(1:nbp) * s_obj%charts(k)%sin_b(:, m)
            dft_b(:, c1_idx+m)     = -freq * ev(k)%f_b(:, c1_idx-m)
            dft_b(:, c1_idx-m)     =  freq * ev(k)%f_b(:, c1_idx+m)
          end if
        end if
        deallocate(p1, dp1, p2, dp2)
      end do
!$omp end parallel do

      if(ierr_any /= 0) then
        deallocate(dfr_b, dft_b)
        call free_eval_buf(ev)
        call fatal_error('Error in surface::eval_surface_basis: Radial ODE integration failed.')
      end if

      do ib = 1, nbp
        ev(k)%dfn_b(ib, :) = dfr_b(ib, :) * s_obj%charts(k)%normals_rt(ib, 1) + &
                             dft_b(ib, :) * s_obj%charts(k)%normals_rt(ib, 2)
        if(need_dftan) then
          ev(k)%dftan_b(ib, :) = dfr_b(ib, :) * s_obj%charts(k)%tangents_rt(ib, 1) + &
                                 dft_b(ib, :) * s_obj%charts(k)%tangents_rt(ib, 2)
        end if
      end do
      deallocate(dfr_b, dft_b)
    end do
  end subroutine eval_surface_basis

  subroutine free_eval_buf(ev)
    ! Release temporary per-chart evaluation buffers.
    type(eval_buf_t), dimension(:), allocatable, intent(inout) :: ev
    integer :: k
    if(allocated(ev)) then
      do k = 1, size(ev)
        if(allocated(ev(k)%f_b)) deallocate(ev(k)%f_b)
        if(allocated(ev(k)%dfn_b)) deallocate(ev(k)%dfn_b)
        if(allocated(ev(k)%dftan_b)) deallocate(ev(k)%dftan_b)
        if(allocated(ev(k)%u_w)) deallocate(ev(k)%u_w)
        if(allocated(ev(k)%dn_w)) deallocate(ev(k)%dn_w)
        if(allocated(ev(k)%dt_w)) deallocate(ev(k)%dt_w)
      end do
      deallocate(ev)
    end if
  end subroutine free_eval_buf

  subroutine assemble_chart_Bk(k, ev_k, B_k)
    ! Build boundary trace matrix B_k for chart k across all incident seams.
    integer, intent(in) :: k
    type(eval_buf_t), intent(in) :: ev_k
    real(WP), dimension(:,:), allocatable, intent(out) :: B_k
    integer :: s, ib, i1, i2, br1, br2
    real(WP) :: sw

    allocate(B_k(surf%charts(k)%nb_rows, surf%charts(k)%n2))
    B_k = zero
    do s = 1, surf%nseams
      if(surf%seams(s)%chart1 == k) then
        do ib = 1, surf%seams(s)%npts
          i1 = surf%seams(s)%idx1(ib)
          br1 = surf%seams(s)%b_row1(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          B_k(br1,   :) = ev_k%f_b(i1, :)   * sw
          B_k(br1+1, :) = ev_k%dfn_b(i1, :) * sw
          if(tans) B_k(br1+2, :) = ev_k%dftan_b(i1, :) * sw
        end do
      end if
      if(surf%seams(s)%chart2 == k) then
        do ib = 1, surf%seams(s)%npts
          i2 = surf%seams(s)%idx2(ib)
          br2 = surf%seams(s)%b_row2(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          B_k(br2,   :) = ev_k%f_b(i2, :)   * sw
          B_k(br2+1, :) = ev_k%dfn_b(i2, :) * sw
          if(tans) B_k(br2+2, :) = ev_k%dftan_b(i2, :) * sw
        end do
      end if
    end do
  end subroutine assemble_chart_Bk

  subroutine assemble_multi_chart(lam, A_loc, RB_loc, w_in, sw_u, sw_dn)
    ! Thread-safe multi-chart assembly: builds A_loc and block-diagonal RB_loc, or Green's trace vectors.
    use linalg, only : qr_r
    real(WP), intent(in) :: lam
    real(WP), dimension(:,:), intent(out), optional :: A_loc, RB_loc
    real(WP), dimension(:,:), intent(in), optional :: w_in
    real(WP), dimension(:,:), intent(out), optional :: sw_u, sw_dn

    type(eval_buf_t), dimension(:), allocatable :: ev
    real(WP), dimension(:,:), allocatable :: B_k
    integer :: k, ib, nbp, cs, ce
    integer :: s, ar, stride, i1, i2, c_a, c_b, isig, pos, tot_pts
    real(WP) :: sw

    call eval_surface_basis(surf, lam, (tans .and. present(A_loc)), ev)

    if(present(A_loc)) then
      A_loc = zero
      RB_loc = zero
    end if
    isig = 0
    if(present(w_in)) then
      isig = size(w_in, 2)
      sw_u = zero
      sw_dn = zero
      do k = 1, surf%ncharts
        nbp = surf%charts(k)%nb_pts
        cs = surf%charts(k)%col_start
        ce = surf%charts(k)%col_end
        allocate(ev(k)%u_w(nbp, isig), ev(k)%dn_w(nbp, isig))
        ev(k)%u_w  = matmul(ev(k)%f_b, w_in(cs:ce, 1:isig))
        ev(k)%dn_w = matmul(ev(k)%dfn_b, w_in(cs:ce, 1:isig))
      end do
    end if

    stride = merge(3, 2, tans)

    if(present(A_loc)) then
      do s = 1, surf%nseams
        c_a = surf%seams(s)%chart1
        c_b = surf%seams(s)%chart2
        cs = surf%charts(c_a)%col_start
        ce = surf%charts(c_a)%col_end
        do ib = 1, surf%seams(s)%npts
          ar = surf%seams(s)%a_row_start + stride * (ib - 1)
          i1 = surf%seams(s)%idx1(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          A_loc(ar,   cs:ce) = A_loc(ar,   cs:ce) + ev(c_a)%f_b(i1, :)   * sw
          A_loc(ar+1, cs:ce) = A_loc(ar+1, cs:ce) + ev(c_a)%dfn_b(i1, :) * sw
          if(tans) A_loc(ar+2, cs:ce) = A_loc(ar+2, cs:ce) + ev(c_a)%dftan_b(i1, :) * sw
        end do
        cs = surf%charts(c_b)%col_start
        ce = surf%charts(c_b)%col_end
        do ib = 1, surf%seams(s)%npts
          ar = surf%seams(s)%a_row_start + stride * (ib - 1)
          i2 = surf%seams(s)%idx2(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          A_loc(ar,   cs:ce) = A_loc(ar,   cs:ce) - ev(c_b)%f_b(i2, :)   * sw
          A_loc(ar+1, cs:ce) = A_loc(ar+1, cs:ce) + ev(c_b)%dfn_b(i2, :) * sw
          if(tans) A_loc(ar+2, cs:ce) = A_loc(ar+2, cs:ce) + ev(c_b)%dftan_b(i2, :) * sw
        end do
      end do

      do k = 1, surf%ncharts
        call assemble_chart_Bk(k, ev(k), B_k)
        cs = surf%charts(k)%col_start
        ce = surf%charts(k)%col_end
        call qr_r(B_k, RB_loc(cs:ce, cs:ce))
        deallocate(B_k)
      end do
    end if

    if(present(w_in) .and. isig > 0) then
      tot_pts = surf%sympldim / 2
      pos = 0
      do s = 1, surf%nseams
        c_a = surf%seams(s)%chart1
        c_b = surf%seams(s)%chart2
        do ib = 1, surf%seams(s)%npts
          pos = pos + 1
          i1 = surf%seams(s)%idx1(ib)
          i2 = surf%seams(s)%idx2(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          sw_u(pos, 1:isig)            = ev(c_a)%u_w(i1, 1:isig)  * sw
          sw_dn(pos, 1:isig)           = ev(c_a)%dn_w(i1, 1:isig) * sw
          sw_u(tot_pts + pos, 1:isig)  = ev(c_b)%u_w(i2, 1:isig)  * sw
          sw_dn(tot_pts + pos, 1:isig) = ev(c_b)%dn_w(i2, 1:isig) * sw
        end do
      end do
    end if

    call free_eval_buf(ev)
  end subroutine assemble_multi_chart

  subroutine free_sparse_data(seams_blk, charts_rb)
    ! Deallocate block-sparse seam blocks and per-chart RB/preconditioner storage.
    type(seam_block_t), dimension(:), allocatable, intent(inout) :: seams_blk
    type(chart_rb_t), dimension(:), allocatable, intent(inout) :: charts_rb
    integer :: i

    if(allocated(seams_blk)) then
      do i = 1, size(seams_blk)
        if(allocated(seams_blk(i)%A1)) deallocate(seams_blk(i)%A1)
        if(allocated(seams_blk(i)%A2)) deallocate(seams_blk(i)%A2)
      end do
      deallocate(seams_blk)
    end if
    if(allocated(charts_rb)) then
      do i = 1, size(charts_rb)
        if(allocated(charts_rb(i)%R)) deallocate(charts_rb(i)%R)
        if(allocated(charts_rb(i)%P_chol)) deallocate(charts_rb(i)%P_chol)
      end do
      deallocate(charts_rb)
    end if
  end subroutine free_sparse_data

  subroutine assemble_multi_sparse(lam, seams_blk, charts_rb)
    ! Assemble block-sparse seam operators, per-chart QR factors R_{B,k}, and Block-Jacobi Cholesky preconditioners.
    use linalg, only : qr_r, syrk_add, tri_solve_upper, chol_factor_spd
    real(WP), intent(in) :: lam
    type(seam_block_t), dimension(:), allocatable, intent(out) :: seams_blk
    type(chart_rb_t), dimension(:), allocatable, intent(out) :: charts_rb

    type(eval_buf_t), dimension(:), allocatable :: ev
    real(WP), dimension(:,:), allocatable :: B_k, M_kk, H_try
    integer :: s, k, ib, ar, stride, m_s, c_a, c_b, i1, i2, n2k, i, info, itry
    real(WP) :: sw, shift_vals(3)

    shift_vals = [1.0e-3_wp, 1.0e-2_wp, 1.0e-1_wp]
    call eval_surface_basis(surf, lam, tans, ev)

    stride = merge(3, 2, tans)
    allocate(seams_blk(surf%nseams), charts_rb(surf%ncharts))

    do s = 1, surf%nseams
      c_a = surf%seams(s)%chart1
      c_b = surf%seams(s)%chart2
      m_s = stride * surf%seams(s)%npts
      seams_blk(s)%same_chart = (c_a == c_b)
      allocate(seams_blk(s)%A1(m_s, surf%charts(c_a)%n2))
      if(seams_blk(s)%same_chart) then
        do ib = 1, surf%seams(s)%npts
          ar = 1 + stride * (ib - 1)
          i1 = surf%seams(s)%idx1(ib)
          i2 = surf%seams(s)%idx2(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          seams_blk(s)%A1(ar,   :) = (ev(c_a)%f_b(i1, :)   - ev(c_a)%f_b(i2, :))   * sw
          seams_blk(s)%A1(ar+1, :) = (ev(c_a)%dfn_b(i1, :) + ev(c_a)%dfn_b(i2, :)) * sw
          if(tans) then
            seams_blk(s)%A1(ar+2, :) = (ev(c_a)%dftan_b(i1, :) + ev(c_a)%dftan_b(i2, :)) * sw
          end if
        end do
      else
        allocate(seams_blk(s)%A2(m_s, surf%charts(c_b)%n2))
        do ib = 1, surf%seams(s)%npts
          ar = 1 + stride * (ib - 1)
          i1 = surf%seams(s)%idx1(ib)
          i2 = surf%seams(s)%idx2(ib)
          sw = surf%seams(s)%sqrt_w(ib)
          seams_blk(s)%A1(ar,   :) =  ev(c_a)%f_b(i1, :)   * sw
          seams_blk(s)%A1(ar+1, :) =  ev(c_a)%dfn_b(i1, :) * sw
          seams_blk(s)%A2(ar,   :) = -ev(c_b)%f_b(i2, :)   * sw
          seams_blk(s)%A2(ar+1, :) =  ev(c_b)%dfn_b(i2, :) * sw
          if(tans) then
            seams_blk(s)%A1(ar+2, :) = ev(c_a)%dftan_b(i1, :) * sw
            seams_blk(s)%A2(ar+2, :) = ev(c_b)%dftan_b(i2, :) * sw
          end if
        end do
      end if
    end do

    do k = 1, surf%ncharts
      n2k = surf%charts(k)%n2
      allocate(charts_rb(k)%R(n2k, n2k), charts_rb(k)%P_chol(n2k, n2k))
      call assemble_chart_Bk(k, ev(k), B_k)
      call qr_r(B_k, charts_rb(k)%R)
      deallocate(B_k)

      allocate(M_kk(n2k, n2k), H_try(n2k, n2k))
      M_kk = zero
      do s = 1, surf%nseams
        if(surf%seams(s)%chart1 == k) call syrk_add(seams_blk(s)%A1, M_kk)
        if(.not. seams_blk(s)%same_chart .and. surf%seams(s)%chart2 == k) then
          call syrk_add(seams_blk(s)%A2, M_kk)
        end if
      end do

      ! Compute H_kk = R_{B,k}^{-T} * M_kk * R_{B,k}^{-1} via two left R^{-T} solves + transpose.
      call tri_solve_upper(charts_rb(k)%R, M_kk, 'T')
      M_kk = transpose(M_kk)
      call tri_solve_upper(charts_rb(k)%R, M_kk, 'T')
      M_kk = half * (M_kk + transpose(M_kk))

      info = -1
      do itry = 1, 3
        H_try = M_kk
        do i = 1, n2k
          H_try(i, i) = H_try(i, i) + shift_vals(itry)
        end do
        call chol_factor_spd(H_try, info)
        if(info == 0) exit
      end do
      if(info /= 0) then
        H_try = zero
        do i = 1, n2k
          H_try(i, i) = one
        end do
      end if
      charts_rb(k)%P_chol = H_try
      deallocate(M_kk, H_try)
    end do

    call free_eval_buf(ev)
  end subroutine assemble_multi_sparse

  subroutine apply_Atilde(seams_blk, charts_rb, X, Y)
    ! Compute Y = A * blkdiag(R_{B,k}^{-1}) * X using block-sparse seam blocks.
    use linalg, only : tri_solve_upper, gemm_add
    type(seam_block_t), dimension(:), intent(in) :: seams_blk
    type(chart_rb_t), dimension(:), intent(in) :: charts_rb
    real(WP), dimension(:,:), intent(in) :: X
    real(WP), dimension(:,:), intent(out) :: Y

    real(WP), dimension(:,:), allocatable :: V
    integer :: ncol, k, cs_a, ce_a, cs_b, ce_b, s, ar, ar_end, c_a, c_b

    ncol = size(X, 2)
    allocate(V(surf%n2, ncol))
    V = X
    do k = 1, surf%ncharts
      cs_a = surf%charts(k)%col_start
      ce_a = surf%charts(k)%col_end
      call tri_solve_upper(charts_rb(k)%R, V(cs_a:ce_a, 1:ncol), 'N')
    end do

    do s = 1, surf%nseams
      c_a = surf%seams(s)%chart1
      cs_a = surf%charts(c_a)%col_start
      ce_a = surf%charts(c_a)%col_end
      ar = surf%seams(s)%a_row_start
      ar_end = ar + size(seams_blk(s)%A1, 1) - 1
      call gemm_add('N', 'N', one, seams_blk(s)%A1, V(cs_a:ce_a, 1:ncol), zero, Y(ar:ar_end, 1:ncol))
      if(.not. seams_blk(s)%same_chart) then
        c_b = surf%seams(s)%chart2
        cs_b = surf%charts(c_b)%col_start
        ce_b = surf%charts(c_b)%col_end
        call gemm_add('N', 'N', one, seams_blk(s)%A2, V(cs_b:ce_b, 1:ncol), one, Y(ar:ar_end, 1:ncol))
      end if
    end do
    deallocate(V)
  end subroutine apply_Atilde

  subroutine apply_Atilde_T(seams_blk, charts_rb, Y, Z)
    ! Compute Z = blkdiag(R_{B,k}^{-T}) * A^T * Y using block-sparse seam blocks.
    use linalg, only : tri_solve_upper, gemm_add
    type(seam_block_t), dimension(:), intent(in) :: seams_blk
    type(chart_rb_t), dimension(:), intent(in) :: charts_rb
    real(WP), dimension(:,:), intent(in) :: Y
    real(WP), dimension(:,:), intent(out) :: Z

    integer :: ncol, k, cs_a, ce_a, cs_b, ce_b, s, ar, ar_end, c_a, c_b

    ncol = size(Y, 2)
    Z = zero
    do s = 1, surf%nseams
      c_a = surf%seams(s)%chart1
      cs_a = surf%charts(c_a)%col_start
      ce_a = surf%charts(c_a)%col_end
      ar = surf%seams(s)%a_row_start
      ar_end = ar + size(seams_blk(s)%A1, 1) - 1
      call gemm_add('T', 'N', one, seams_blk(s)%A1, Y(ar:ar_end, 1:ncol), one, Z(cs_a:ce_a, 1:ncol))
      if(.not. seams_blk(s)%same_chart) then
        c_b = surf%seams(s)%chart2
        cs_b = surf%charts(c_b)%col_start
        ce_b = surf%charts(c_b)%col_end
        call gemm_add('T', 'N', one, seams_blk(s)%A2, Y(ar:ar_end, 1:ncol), one, Z(cs_b:ce_b, 1:ncol))
      end if
    end do

    do k = 1, surf%ncharts
      cs_a = surf%charts(k)%col_start
      ce_a = surf%charts(k)%col_end
      call tri_solve_upper(charts_rb(k)%R, Z(cs_a:ce_a, 1:ncol), 'T')
    end do
  end subroutine apply_Atilde_T

  subroutine mgs_orthonormalize_block(V, n_cols, X_orth, n_x, n_kept, AV, AX_orth)
    ! Orthonormalize V(:, 1:n_cols) against X_orth(:, 1:n_x) and itself, propagating exact combinations to AV.
    use linalg, only : gemm_add
    real(WP), dimension(:,:), intent(inout) :: V
    integer, intent(in) :: n_cols, n_x
    real(WP), dimension(:,:), intent(in) :: X_orth
    integer, intent(out) :: n_kept
    real(WP), dimension(:,:), intent(inout), optional :: AV
    real(WP), dimension(:,:), intent(in), optional :: AX_orth

    real(WP), dimension(:), allocatable :: norm0
    real(WP), dimension(:,:), allocatable :: coeffs
    integer :: j, q, pass
    real(WP) :: alpha, nrm

    n_kept = 0
    if(n_cols <= 0) return

    allocate(norm0(n_cols))
    do j = 1, n_cols
      norm0(j) = sqrt(dot_product(V(:, j), V(:, j)))
    end do

    if(n_x > 0) then
      allocate(coeffs(n_x, n_cols))
      do pass = 1, 2
        call gemm_add('T', 'N', one, X_orth(:, 1:n_x), V(:, 1:n_cols), zero, coeffs)
        call gemm_add('N', 'N', -one, X_orth(:, 1:n_x), coeffs, one, V(:, 1:n_cols))
        if(present(AV) .and. present(AX_orth)) then
          call gemm_add('N', 'N', -one, AX_orth(:, 1:n_x), coeffs, one, AV(:, 1:n_cols))
        end if
      end do
      deallocate(coeffs)
    end if

    do j = 1, n_cols
      if(norm0(j) <= zero) cycle
      do pass = 1, 2
        do q = 1, n_kept
          alpha = dot_product(V(:, q), V(:, j))
          V(:, j) = V(:, j) - alpha * V(:, q)
          if(present(AV)) AV(:, j) = AV(:, j) - alpha * AV(:, q)
        end do
      end do
      nrm = sqrt(dot_product(V(:, j), V(:, j)))
      if(nrm > 1.0e-12_wp * norm0(j) .and. nrm > 1.0e-13_wp) then
        n_kept = n_kept + 1
        V(:, n_kept) = V(:, j) / nrm
        if(present(AV)) AV(:, n_kept) = AV(:, j) / nrm
      end if
    end do
    deallocate(norm0)
  end subroutine mgs_orthonormalize_block

  subroutine solve_multi_modes_sparse(seams_blk, charts_rb, nsig_in, s_out, converged, w_out, x_out)
    ! Block-Jacobi preconditioned LOBPCG with SVD Rayleigh-Ritz on Atilde = A * blkdiag(R_{B,k}^{-1}).
    use linalg, only : qr0, qr_r, rsvddcmp, chol_solve_spd, tri_solve_upper, gemm_add
    type(seam_block_t), dimension(:), intent(in) :: seams_blk
    type(chart_rb_t), dimension(:), intent(in) :: charts_rb
    integer, intent(in) :: nsig_in
    real(WP), dimension(:), intent(out) :: s_out
    logical, intent(out) :: converged
    real(WP), dimension(:,:), intent(out), optional :: w_out, x_out

    integer, parameter :: MAX_LOBPCG_ITER = 250
    integer :: n1l, n2l, b, m_sub, nw, np, np_next, n_act, locked, iter, stable_cnt, i, j, k, cs, ce
    real(WP) :: tol_j
    real(WP), dimension(:), allocatable :: sig_cur, sig_prev, sig_sq, res_norm, s_sub
    real(WP), dimension(:,:), allocatable :: X, AX, G, R, W, AW, P, AP, P_new, AP_new
    real(WP), dimension(:,:), allocatable :: Z, AZ, R_sub, V_sub, R_init, Q_init, empty_x

    n1l = surf%n1
    n2l = surf%n2
    b = min(n2l, max(nsig_in + 4, nsig_in + nsig_in / 2 + 2))
    if(3 * b > n1l .or. 2 * b > n2l) then
      converged = .false.
      return
    end if

    allocate(X(n2l, b), AX(n1l, b), G(n2l, b), R(n2l, b))
    allocate(W(n2l, b), AW(n1l, b), P(n2l, b), AP(n1l, b), P_new(n2l, b), AP_new(n1l, b))
    allocate(Z(n2l, 3 * b), AZ(n1l, 3 * b), R_sub(3 * b, 3 * b), V_sub(3 * b, 3 * b))
    allocate(s_sub(3 * b), sig_cur(b), sig_prev(nsig_in), sig_sq(b), res_norm(b))
    allocate(Q_init(n2l, b), R_init(b, b), empty_x(n2l, 1))

    ! Deterministic OpenMP-safe initial basis X
    do j = 1, b
      do i = 1, n2l
        X(i, j) = sin(real((j - 1) * n2l + i, wp) * 1.234567890123_wp) + &
                  half * cos(real(i * 37 + j * 17, wp))
      end do
    end do
    call qr0(X, Q_init, R_init)
    X = Q_init
    deallocate(Q_init, R_init)

    call apply_Atilde(seams_blk, charts_rb, X, AX)
    call qr_r(AX, R_sub(1:b, 1:b))
    call rsvddcmp(R_sub(1:b, 1:b), sig_cur(1:b), V_sub(1:b, 1:b))
    call gemm_add('N', 'N', one, X,  V_sub(1:b, 1:b), zero, Z(:, 1:b))
    X = Z(:, 1:b)
    call gemm_add('N', 'N', one, AX, V_sub(1:b, 1:b), zero, AZ(:, 1:b))
    AX = AZ(:, 1:b)
    sig_sq = sig_cur**2

    np = 0
    stable_cnt = 0
    sig_prev = sig_cur(1:nsig_in)
    converged = .false.
    do iter = 1, MAX_LOBPCG_ITER
      call apply_Atilde_T(seams_blk, charts_rb, AX, G)
      do j = 1, b
        R(:, j) = G(:, j) - sig_sq(j) * X(:, j)
        res_norm(j) = sqrt(dot_product(R(:, j), R(:, j)))
      end do

      locked = 0
      do j = 1, nsig_in
        tol_j = 1.0e-9_wp * max(one, sig_cur(j))
        if(res_norm(j) <= tol_j) then
          locked = locked + 1
        else
          exit
        end if
      end do
      if(locked == nsig_in) then
        converged = .true.
        exit
      end if

      if(iter >= 20 .and. maxval(abs(sig_cur(1:nsig_in) - sig_prev)) <= 1.0e-12_wp .and. &
         maxval(res_norm(1:nsig_in)) <= 1.0e-6_wp * max(one, maxval(sig_cur(1:nsig_in)))) then
        stable_cnt = stable_cnt + 1
        if(stable_cnt >= 3) then
          converged = .true.
          exit
        end if
      else
        stable_cnt = 0
      end if
      sig_prev = sig_cur(1:nsig_in)

      n_act = b - locked
      W(:, 1:n_act) = R(:, locked+1:b)
      do k = 1, surf%ncharts
        cs = surf%charts(k)%col_start
        ce = surf%charts(k)%col_end
        call chol_solve_spd(charts_rb(k)%P_chol, W(cs:ce, 1:n_act))
      end do

      call mgs_orthonormalize_block(W, n_act, X, b, nw)
      if(nw == 0) then
        converged = (maxval(res_norm(1:nsig_in)) <= 1.0e-7_wp * max(one, maxval(sig_cur(1:nsig_in))))
        exit
      end if
      call apply_Atilde(seams_blk, charts_rb, W(:, 1:nw), AW(:, 1:nw))

      Z(:, 1:b) = X
      Z(:, b+1:b+nw) = W(:, 1:nw)
      AZ(:, 1:b) = AX
      AZ(:, b+1:b+nw) = AW(:, 1:nw)
      m_sub = b + nw

      if(np > 0) then
        call mgs_orthonormalize_block(P, np, Z(:, 1:m_sub), m_sub, np_next, AV=AP, AX_orth=AZ(:, 1:m_sub))
        if(np_next > 0) then
          Z(:, m_sub+1:m_sub+np_next) = P(:, 1:np_next)
          AZ(:, m_sub+1:m_sub+np_next) = AP(:, 1:np_next)
          m_sub = m_sub + np_next
        end if
      end if

      call qr_r(AZ(:, 1:m_sub), R_sub(1:m_sub, 1:m_sub))
      call rsvddcmp(R_sub(1:m_sub, 1:m_sub), s_sub(1:m_sub), V_sub(1:m_sub, 1:m_sub))

      call gemm_add('N', 'N', one, Z(:, 1:m_sub),  V_sub(1:m_sub, 1:b), zero, X)
      call gemm_add('N', 'N', one, AZ(:, 1:m_sub), V_sub(1:m_sub, 1:b), zero, AX)
      sig_cur = s_sub(1:b)
      sig_sq = sig_cur**2

      if(m_sub > b) then
        call gemm_add('N', 'N', one, Z(:, b+1:m_sub),  V_sub(b+1:m_sub, locked+1:b), zero, P_new(:, 1:n_act))
        call gemm_add('N', 'N', one, AZ(:, b+1:m_sub), V_sub(b+1:m_sub, locked+1:b), zero, AP_new(:, 1:n_act))
        call mgs_orthonormalize_block(P_new, n_act, empty_x, 0, np, AV=AP_new)
        if(np > 0) then
          P(:, 1:np) = P_new(:, 1:np)
          AP(:, 1:np) = AP_new(:, 1:np)
        end if
      else
        np = 0
      end if
    end do

    if(converged) then
      s_out(1:nsig_in) = sig_cur(1:nsig_in) / sqrt(one + sig_cur(1:nsig_in)**2)
      if(present(x_out)) x_out(:, 1:nsig_in) = X(:, 1:nsig_in)
      if(present(w_out)) then
        w_out(:, 1:nsig_in) = X(:, 1:nsig_in)
        do k = 1, surf%ncharts
          cs = surf%charts(k)%col_start
          ce = surf%charts(k)%col_end
          call tri_solve_upper(charts_rb(k)%R, w_out(cs:ce, 1:nsig_in), 'N')
        end do
      end if
    end if

    deallocate(X, AX, G, R, W, AW, P, AP, P_new, AP_new, Z, AZ, R_sub, V_sub, s_sub, &
               sig_cur, sig_prev, sig_sq, res_norm, empty_x)
  end subroutine solve_multi_modes_sparse

  subroutine getrelsingval_multi(lam, sig)
    ! Compute smallest singular values for multi-chart surface using sparse LOBPCG or dense RB SVD.
    use linalg, only : subspace_svd_rb
    real(WP), intent(in) :: lam
    real(WP), dimension(:), intent(out) :: sig
    real(WP), dimension(:,:), allocatable :: A_loc, RB_loc
    real(WP), dimension(:), allocatable :: sigs
    type(seam_block_t), dimension(:), allocatable :: seams_blk
    type(chart_rb_t), dimension(:), allocatable :: charts_rb
    integer :: ns
    logical :: converged

    ns = min(size(sig), surf%n1, surf%n2)
    sig = -one
    allocate(sigs(ns))

    if(use_sparse_svd()) then
      call assemble_multi_sparse(lam, seams_blk, charts_rb)
      call solve_multi_modes_sparse(seams_blk, charts_rb, ns, sigs, converged)
      call free_sparse_data(seams_blk, charts_rb)
      if(converged) then
        sig(1:ns) = sigs(1:ns)
        deallocate(sigs)
        return
      end if
      write(error_unit, '(A,G14.6)') 'Warning in surface::getrelsingval_multi: Sparse LOBPCG fell back to dense SVD at lam = ', lam
    end if

    allocate(A_loc(surf%n1, surf%n2), RB_loc(surf%n2, surf%n2))
    call assemble_multi_chart(lam, A_loc=A_loc, RB_loc=RB_loc)
    call subspace_svd_rb(A_loc, RB_loc, sigs, ns)
    sig(1:ns) = sigs(1:ns)
    deallocate(A_loc, RB_loc, sigs)
  end subroutine getrelsingval_multi

  subroutine multi_jump_norms(r_vec, res_u, res_dn, res_dt)
    ! Partition a multi-chart seam residual vector into [u], [dn u], and [dtan u] Euclidean norms.
    use linalg, only : norm
    real(WP), dimension(:), intent(in) :: r_vec
    real(WP), intent(out) :: res_u, res_dn, res_dt
    integer :: stride, ntot

    ntot = size(r_vec)
    stride = merge(3, 2, tans)
    res_u = norm(r_vec(1:ntot:stride))
    res_dn = norm(r_vec(2:ntot:stride))
    if(tans) then
      res_dt = norm(r_vec(3:ntot:stride))
    else
      res_dt = zero
    end if
  end subroutine multi_jump_norms

  subroutine eval_fine_residuals_multi(lam, w_in, res_u, res_dn, res_dt)
    ! Evaluate separated [u], [dn u], [dtan u] seam jump norms on interleaved fine grid (multi-chart mode).
    real(WP), intent(in) :: lam
    real(WP), dimension(:,:), intent(in) :: w_in
    real(WP), dimension(:), intent(out) :: res_u, res_dn, res_dt

    type(eval_buf_t), dimension(:), allocatable :: ev
    real(WP), dimension(:), allocatable :: su, sdn, sdt
    integer :: k, s, ib, c_a, c_b, i1, i2, cs, ce, nmodes, j
    real(WP) :: sw

    if(.not. test_grid_ready) call init_error_test_grid()
    nmodes = size(w_in, 2)
    call eval_surface_basis(test_surf, lam, tans, ev)

    do k = 1, test_surf%ncharts
      cs = test_surf%charts(k)%col_start
      ce = test_surf%charts(k)%col_end
      allocate(ev(k)%u_w(test_surf%charts(k)%nb_pts, nmodes), &
               ev(k)%dn_w(test_surf%charts(k)%nb_pts, nmodes))
      ev(k)%u_w  = matmul(ev(k)%f_b, w_in(cs:ce, 1:nmodes))
      ev(k)%dn_w = matmul(ev(k)%dfn_b, w_in(cs:ce, 1:nmodes))
      if(tans) then
        allocate(ev(k)%dt_w(test_surf%charts(k)%nb_pts, nmodes))
        ev(k)%dt_w = matmul(ev(k)%dftan_b, w_in(cs:ce, 1:nmodes))
      end if
    end do

    allocate(su(nmodes), sdn(nmodes), sdt(nmodes))
    su = zero; sdn = zero; sdt = zero
    do s = 1, test_surf%nseams
      c_a = test_surf%seams(s)%chart1
      c_b = test_surf%seams(s)%chart2
      do ib = 1, test_surf%seams(s)%npts
        i1 = test_surf%seams(s)%idx1(ib)
        i2 = test_surf%seams(s)%idx2(ib)
        sw = test_surf%seams(s)%sqrt_w(ib)
        su  = su  + ((ev(c_a)%u_w(i1, :)  - ev(c_b)%u_w(i2, :))  * sw)**2
        sdn = sdn + ((ev(c_a)%dn_w(i1, :) + ev(c_b)%dn_w(i2, :)) * sw)**2
        if(tans) then
          sdt = sdt + ((ev(c_a)%dt_w(i1, :) + ev(c_b)%dt_w(i2, :)) * sw)**2
        end if
      end do
    end do

    do j = 1, nmodes
      res_u(j) = sqrt(su(j))
      res_dn(j) = sqrt(sdn(j))
      res_dt(j) = sqrt(sdt(j))
    end do

    deallocate(su, sdn, sdt)
    call free_eval_buf(ev)
  end subroutine eval_fine_residuals_multi

  subroutine solve_multi_modes(lam, nsig_in, s_out, w_out, A_out, Aw_out)
    ! Solve smallest nsig_in singular values, right-singular coefficient vectors, and optional seam residuals Aw_out.
    use linalg, only : subspace_svd_rb, rlinsolve
    real(WP), intent(in) :: lam
    integer, intent(in) :: nsig_in
    real(WP), dimension(:), intent(out) :: s_out
    real(WP), dimension(:,:), intent(out) :: w_out
    real(WP), dimension(:,:), intent(out), optional :: A_out, Aw_out

    real(WP), dimension(:,:), allocatable :: A_loc, RB_loc, v_loc, R_loc, v_tilde
    type(seam_block_t), dimension(:), allocatable :: seams_blk
    type(chart_rb_t), dimension(:), allocatable :: charts_rb
    integer :: j
    logical :: converged

    if(use_sparse_svd() .and. .not. present(A_out)) then
      call assemble_multi_sparse(lam, seams_blk, charts_rb)
      if(present(Aw_out)) then
        allocate(v_tilde(surf%n2, nsig_in))
        call solve_multi_modes_sparse(seams_blk, charts_rb, nsig_in, s_out(1:nsig_in), converged, &
          w_out=w_out(1:surf%n2, 1:nsig_in), x_out=v_tilde)
        if(converged) then
          call apply_Atilde(seams_blk, charts_rb, v_tilde, Aw_out(1:surf%n1, 1:nsig_in))
          call free_sparse_data(seams_blk, charts_rb)
          deallocate(v_tilde)
          return
        end if
        deallocate(v_tilde)
      else
        call solve_multi_modes_sparse(seams_blk, charts_rb, nsig_in, s_out(1:nsig_in), converged, &
          w_out=w_out(1:surf%n2, 1:nsig_in))
        if(converged) then
          call free_sparse_data(seams_blk, charts_rb)
          return
        end if
      end if
      call free_sparse_data(seams_blk, charts_rb)
      write(error_unit, '(A,G14.6)') 'Warning in surface::solve_multi_modes: Sparse LOBPCG fell back to dense SVD at lam = ', lam
    end if

    allocate(A_loc(surf%n1, surf%n2), RB_loc(surf%n2, surf%n2), &
             v_loc(surf%n2, nsig_in), R_loc(surf%n2, surf%n2))
    call assemble_multi_chart(lam, A_loc=A_loc, RB_loc=RB_loc)
    call subspace_svd_rb(A_loc, RB_loc, s_out(1:nsig_in), nsig_in, v_loc, R_loc)
    do j = 1, nsig_in
      call rlinsolve(R_loc, v_loc(:, j), w_out(1:surf%n2, j))
    end do
    if(present(Aw_out)) then
      Aw_out(1:surf%n1, 1:nsig_in) = matmul(A_loc, w_out(1:surf%n2, 1:nsig_in))
    end if
    if(present(A_out)) A_out = A_loc
    deallocate(A_loc, RB_loc, v_loc, R_loc)
  end subroutine solve_multi_modes

  subroutine compute_orthonormal_modes_multi(lam, sig0_in, nsig_in, isig_out, w_out, caller_name, err_out, cert_out)
    ! Shared central-difference Green's formula L^2(Sigma) normalization, orthonormalization,
    ! and optional interleaved fine-grid error certification.
    use linalg, only : norm
    real(WP), intent(in) :: lam, sig0_in
    integer, intent(in) :: nsig_in
    integer, intent(out) :: isig_out
    real(WP), dimension(:,:), intent(out) :: w_out
    character(len=*), intent(in) :: caller_name
    real(WP), dimension(:), intent(out), optional :: err_out
    type(err_cert_t), intent(out), optional :: cert_out

    real(WP), dimension(:), allocatable :: s, collar_nrms, ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f
    real(WP), dimension(:,:), allocatable :: sw1_u, sw1_dn, sw2_u, sw2_dn, swm_u, swm_dn
    real(WP), dimension(:,:), allocatable :: minner, Aw_colloc, w_nonmode_1
    real(WP) :: deltalam, symplform, s_ij, s_ji, normconst, gram_min_val, c_err
    integer :: j, i, ns, nf_test
    logical :: need_cert

    ns = min(surf%n1, surf%n2)
    if(nsig_in < 1 .or. nsig_in > ns) then
      call fatal_error('Error in ' // trim(caller_name) // ': nsig out of valid range.')
    end if
    need_cert = present(err_out) .or. present(cert_out)
    if(present(err_out)) then
      if(size(err_out) < nsig_in) call fatal_error('Error in ' // trim(caller_name) // ': err_out too small.')
    end if

    allocate(s(nsig_in))
    if(need_cert) then
      allocate(Aw_colloc(surf%n1, nsig_in), collar_nrms(nsig_in))
      call solve_multi_modes(lam, nsig_in, s, w_out, Aw_out=Aw_colloc)
      do j = 1, nsig_in
        collar_nrms(j) = norm(w_out(1:surf%n2, j))
      end do
    else
      call solve_multi_modes(lam, nsig_in, s, w_out)
    end if

    isig_out = count_cluster_multiplicity(s, sig0_in, rtol)
    if(isig_out == 0) then
      write(error_unit, '(A,A,A,G14.6,A,G14.6,A)') &
        'Warning in ', trim(caller_name), ': No singular value below sig0 at lam = ', &
        lam, ' (s(1) = ', s(1), ').'
    end if

    gram_min_val = zero
    if(isig_out >= 1) then
      deltalam = max(1.0e-5_wp, rtol**(one / 3.0_wp)) * max(one, abs(lam))
      allocate(sw1_u(surf%sympldim, isig_out), sw1_dn(surf%sympldim, isig_out), &
               sw2_u(surf%sympldim, isig_out), sw2_dn(surf%sympldim, isig_out))
      call assemble_multi_chart(lam, w_in=w_out(:, 1:isig_out), sw_u=sw1_u, sw_dn=sw1_dn)
      call assemble_multi_chart(lam + deltalam, w_in=w_out(:, 1:isig_out), sw_u=sw2_u, sw_dn=sw2_dn)
      if(lam > deltalam) then
        allocate(swm_u(surf%sympldim, isig_out), swm_dn(surf%sympldim, isig_out))
        call assemble_multi_chart(lam - deltalam, w_in=w_out(:, 1:isig_out), sw_u=swm_u, sw_dn=swm_dn)
        sw2_u = (sw2_u - swm_u) / (two * deltalam)
        sw2_dn = (sw2_dn - swm_dn) / (two * deltalam)
        deallocate(swm_u, swm_dn)
      else
        sw2_u = (sw2_u - sw1_u) / deltalam
        sw2_dn = (sw2_dn - sw1_dn) / deltalam
      end if

      do j = 1, isig_out
        symplform = -dot_product(sw1_u(:, j), sw2_dn(:, j)) + dot_product(sw1_dn(:, j), sw2_u(:, j))
        if(abs(symplform) <= beta / eps) then
          deallocate(s, sw1_u, sw1_dn, sw2_u, sw2_dn)
          if(need_cert) deallocate(Aw_colloc, collar_nrms)
          call fatal_error('Error in ' // trim(caller_name) // ': Symplectic norm is zero.')
        end if
        normconst = sqrt(abs(symplform))
        w_out(:, j) = w_out(:, j) / normconst
        if(need_cert) Aw_colloc(:, j) = Aw_colloc(:, j) / normconst
        if(isig_out > 1) then
          sw1_u(:, j) = sw1_u(:, j) / normconst
          sw1_dn(:, j) = sw1_dn(:, j) / normconst
          sw2_u(:, j) = sw2_u(:, j) / normconst
          sw2_dn(:, j) = sw2_dn(:, j) / normconst
        end if
      end do

      if(isig_out > 1) then
        allocate(minner(isig_out, isig_out))
        do i = 1, isig_out
          minner(i, i) = one
          do j = i + 1, isig_out
            s_ij = -dot_product(sw1_u(:, i), sw2_dn(:, j)) + dot_product(sw1_dn(:, i), sw2_u(:, j))
            s_ji = -dot_product(sw1_u(:, j), sw2_dn(:, i)) + dot_product(sw1_dn(:, j), sw2_u(:, i))
            symplform = half * (s_ij + s_ji)
            minner(i, j) = symplform
            minner(j, i) = symplform
          end do
        end do
        if(need_cert) then
          call orthonormalize_gram_ordered(minner, w_out(:, 1:isig_out), caller_name, &
            gram_min_val, Aw_modes=Aw_colloc(:, 1:isig_out))
        else
          call orthonormalize_gram_ordered(minner, w_out(:, 1:isig_out), caller_name, gram_min_val)
        end if
        deallocate(minner)
      else
        gram_min_val = one
      end if
      deallocate(sw1_u, sw1_dn, sw2_u, sw2_dn)
    end if

    if(need_cert) then
      nf_test = max(1, isig_out)
      allocate(ru_c(nsig_in), rdn_c(nsig_in), rdt_c(nsig_in), &
               ru_f(nf_test), rdn_f(nf_test), rdt_f(nf_test))
      do j = 1, nsig_in
        call multi_jump_norms(Aw_colloc(:, j), ru_c(j), rdn_c(j), rdt_c(j))
      end do
      if(isig_out >= 1) then
        call eval_fine_residuals_multi(lam, w_out(:, 1:isig_out), ru_f, rdn_f, rdt_f)
      else
        allocate(w_nonmode_1(surf%n2, 1))
        w_nonmode_1(:, 1) = w_out(:, 1)
        call eval_fine_residuals_multi(lam, w_nonmode_1, ru_f, rdn_f, rdt_f)
        deallocate(w_nonmode_1)
      end if
      c_err = error_bound_const(surf%LL)
      call finalize_cert_diagnostics(isig_out, nsig_in, s, gram_min_val, c_err, &
        w_out(:, 1:max(1, isig_out)), ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, &
        collar_nrms, err_out=err_out, cert_out=cert_out)
      deallocate(ru_c, rdn_c, rdt_c, ru_f, rdn_f, rdt_f, Aw_colloc, collar_nrms)
    end if

    deallocate(s)
  end subroutine compute_orthonormal_modes_multi

  subroutine writeevec_multi(lam, sig0_in, nsig_in, nouf, err_out, cert_out)
    ! Write L^2-orthonormal multi-chart eigenfunction coefficients to file channel nouf.
    real(WP), intent(in) :: lam, sig0_in
    integer, intent(in) :: nsig_in, nouf
    real(WP), dimension(:), intent(out), optional :: err_out
    type(err_cert_t), intent(out), optional :: cert_out
    real(WP), dimension(:,:), allocatable :: w
    character(len=12) :: muoto
    integer :: isig, k, j, Nk, c0, c1_idx, im, m_val, parity

    allocate(w(surf%n2, nsig_in))
    call compute_orthonormal_modes_multi(lam, sig0_in, nsig_in, isig, w, &
      'writeevec_multi', err_out=err_out, cert_out=cert_out)

    inquire(nouf, form=muoto)
    if(muoto == 'FORMATTED') then
      do k = 1, surf%ncharts
        Nk = surf%charts(k)%N_k
        c0 = Nk + 1
        c1_idx = 3 * Nk + 2
        do im = 1, surf%charts(k)%n2
          if(im <= 2 * Nk + 1) then
            m_val = im - c0
            parity = 0
          else
            m_val = im - c1_idx
            parity = 1
          end if
          write(nouf, '(I4,I5,I3)', advance='no') k, m_val, parity
          do j = 1, isig
            write(nouf, '(G20.10)', advance='no') w(surf%charts(k)%col_start + im - 1, j)
          end do
          write(nouf, *)
        end do
      end do
    else
      write(nouf) surf%n2
      do j = 1, isig
        write(nouf) w(:, j)
      end do
    end if
    deallocate(w)
  end subroutine writeevec_multi

  subroutine compute_error_multi(lam, nsig_in, err_out, sig0_in, cert_out)
    ! Compute certified a posteriori eigenvalue error bounds on multi-chart surface.
    real(WP), intent(in) :: lam, sig0_in
    integer, intent(in) :: nsig_in
    real(WP), dimension(:), intent(out) :: err_out
    type(err_cert_t), intent(out), optional :: cert_out

    real(WP), dimension(:,:), allocatable :: w
    integer :: ns, isig

    ns = min(surf%n1, surf%n2)
    if(nsig_in < 1 .or. nsig_in > ns .or. size(err_out) < nsig_in) then
      call fatal_error('Error in compute_error_multi: nsig out of valid range.')
    end if

    allocate(w(surf%n2, nsig_in))
    call compute_orthonormal_modes_multi(lam, sig0_in, nsig_in, isig, w, &
      'compute_error_multi', err_out=err_out(1:nsig_in), cert_out=cert_out)
    deallocate(w)
  end subroutine compute_error_multi

  subroutine scan_pants_grid_half(pg, dl_in, x_offset, is_left, delta, fill, ng_pos, nin_pos, grid)
    ! Count or populate upper-half-plane grid points inside one pair-of-pants half, transforming left halves into chart coords.
    use fermi, only : rect2fermi
    type(pants_geom_t), intent(in) :: pg
    real(WP), intent(in) :: dl_in, delta
    real(WP), intent(inout) :: x_offset
    logical, intent(in) :: is_left, fill
    integer, intent(inout) :: ng_pos, nin_pos
    type(grid_chunk_t), intent(inout) :: grid

    integer :: i
    real(WP) :: x1, x2, y1, y2, x, y, r_val, t_val
    complex(WP) :: z, z2, oct_c(8)
    logical :: inside(2)

    oct_c(1) = pg%corners(5)
    oct_c(2) = pg%corners(4)
    oct_c(3) = pg%corners(3)
    oct_c(4) = one / conjg(pg%corners(3))
    oct_c(5) = one / conjg(pg%corners(4))
    oct_c(6) = one / conjg(pg%corners(5))
    oct_c(7) = one / conjg(pg%corners(1))
    oct_c(8) = pg%corners(6)

    x1 = zero
    x2 = maxval(real(oct_c))
    y1 = minval(aimag(oct_c))
    y2 = maxval(aimag(oct_c))

    y = y1
    do while(y <= y2)
      x = x1 + half * dl_in
      do while(x <= x2)
        ng_pos = ng_pos + 1
        if(fill) then
          z = x + iu * y
          grid%zgrid(ng_pos) = z + x_offset
          inside = .true.
          z2 = z
          do i = 1, 2
            if(abs(z2 - pg%centres(1)) <= pg%radii(1)) inside(i) = .false.
            if(abs(z2 - pg%centres(2)) <= pg%radii(2)) inside(i) = .false.
            if(abs(z2 - pg%centres(3)) <= pg%radii(3)) inside(i) = .false.
            if(abs(z2 - pg%centres(4)) <= pg%radii(4)) inside(i) = .false.
            if(abs(z2 - pg%centres(5)) >= pg%radii(5)) inside(i) = .false.
            z2 = one / conjg(z2)
          end do
          if(inside(1) .or. inside(2)) then
            nin_pos = nin_pos + 1
            grid%igrid(ng_pos) = nin_pos
            call rect2fermi(z, r_val, t_val)
            if(is_left) then
              r_val = -r_val
              t_val = -t_val + delta
            end if
            grid%rgrid(nin_pos) = r_val
            grid%tgrid(nin_pos) = t_val
          end if
        end if
        x = x + dl_in
      end do
      y = y + dl_in
    end do
    if(fill) x_offset = x_offset + x2 + one
  end subroutine scan_pants_grid_half

  subroutine setgrid_multi(dl_in)
    ! Build side-by-side upper-half-plane Euclidean grids for all charts in multi-chart mode.
    real(WP), intent(in) :: dl_in
    integer :: k, ng_pos, nin_pos
    real(WP) :: x_offset, delta

    call deallocate_multi_grid()
    allocate(multi_grid(surf%ncharts))
    x_offset = zero

    do k = 1, surf%ncharts
      delta = (surf%charts(k)%tau_ref - half) * surf%charts(k)%ell_ref
      ng_pos = 0
      nin_pos = 0
      call scan_pants_grid_half(surf%pants(surf%charts(k)%pants_r), dl_in, x_offset, .false., &
        zero, .false., ng_pos, nin_pos, multi_grid(k))
      if(surf%charts(k)%is_paired) then
        call scan_pants_grid_half(surf%pants(surf%charts(k)%pants_l), dl_in, x_offset, .true., &
          delta, .false., ng_pos, nin_pos, multi_grid(k))
      end if

      multi_grid(k)%ngrid = ng_pos
      allocate(multi_grid(k)%zgrid(ng_pos), multi_grid(k)%igrid(ng_pos), &
               multi_grid(k)%rgrid(ng_pos), multi_grid(k)%tgrid(ng_pos))
      multi_grid(k)%igrid = 0

      ng_pos = 0
      nin_pos = 0
      call scan_pants_grid_half(surf%pants(surf%charts(k)%pants_r), dl_in, x_offset, .false., &
        zero, .true., ng_pos, nin_pos, multi_grid(k))
      if(surf%charts(k)%is_paired) then
        call scan_pants_grid_half(surf%pants(surf%charts(k)%pants_l), dl_in, x_offset, .true., &
          delta, .true., ng_pos, nin_pos, multi_grid(k))
      end if
      multi_grid(k)%nin = nin_pos
    end do
    multi_grid_ready = .true.
  end subroutine setgrid_multi

  subroutine plot_multi(lam, nsig_in, nouf, dl_, sig0_in)
    ! Evaluate orthonormalized multi-chart eigenfunctions on rectangular plotting grids.
    use basis, only : rfun_chart_modes
    use util, only : sort
    real(WP), intent(in) :: lam, dl_, sig0_in
    integer, intent(in) :: nsig_in, nouf

    real(WP), dimension(:,:), allocatable :: w, f_g, eigf
    real(WP), dimension(:), allocatable :: r_raw, rs_g, theta_g, p1, dp1, p2, dp2, cm, sm
    integer, dimension(:), allocatable :: ix_g
    integer :: isig, k, m, i, j, Nk, n2k, nin_k, nrc, nall, c0, c1_idx, cs, ce, ierr_loc
    real(WP) :: r_min_eff, r_max_eff

    dl = dl_
    allocate(w(surf%n2, nsig_in))
    call compute_orthonormal_modes_multi(lam, sig0_in, nsig_in, isig, w, 'plot_multi')
    if(.not. multi_grid_ready) call setgrid_multi(dl_)

    do k = 1, surf%ncharts
      nin_k = multi_grid(k)%nin
      Nk = surf%charts(k)%N_k
      n2k = surf%charts(k)%n2
      nrc = surf%charts(k)%nr_col
      cs = surf%charts(k)%col_start
      ce = surf%charts(k)%col_end

      if(nin_k > 0 .and. isig > 0) then
        nall = nin_k + nrc
        allocate(r_raw(nall), rs_g(nall), ix_g(nall), theta_g(nin_k))
        allocate(p1(nall), dp1(nall), p2(nall), dp2(nall), cm(nin_k), sm(nin_k))
        allocate(f_g(nin_k, n2k), eigf(nin_k, isig))
        r_raw(1:nin_k) = multi_grid(k)%rgrid(1:nin_k)
        r_raw(nin_k+1:nall) = surf%charts(k)%rp(1:nrc)
        call sort(r_raw, rs_g, ix_g)
        theta_g = twopi * multi_grid(k)%tgrid(1:nin_k) / surf%charts(k)%ell_ref
        r_min_eff = min(surf%charts(k)%r_min, rs_g(1))
        r_max_eff = max(surf%charts(k)%r_max, rs_g(nall))

        c0 = Nk + 1
        c1_idx = 3 * Nk + 2
        do m = 0, Nk
          call rfun_chart_modes(m, surf%charts(k)%ell_ref, lam, r_min_eff, r_max_eff, &
            rs_g, ix_g, nin_k, surf%charts(k)%wrp, rtol, atol, p1, dp1, p2, dp2, ierr_loc)
          if(ierr_loc /= 0) then
            call fatal_error('Error in plot_multi: Radial ODE integration failed.')
          end if
          if(m == 0) then
            f_g(:, c0) = p1(1:nin_k)
            f_g(:, c1_idx) = p2(1:nin_k)
          else
            cm = roottwo * cos(real(m, wp) * theta_g)
            sm = roottwo * sin(real(m, wp) * theta_g)
            f_g(:, c0+m)     = p1(1:nin_k) * cm
            f_g(:, c0-m)     = p1(1:nin_k) * sm
            f_g(:, c1_idx+m) = p2(1:nin_k) * cm
            f_g(:, c1_idx-m) = p2(1:nin_k) * sm
          end if
        end do
        eigf = matmul(f_g, w(cs:ce, 1:isig))
        deallocate(r_raw, rs_g, ix_g, theta_g, p1, dp1, p2, dp2, cm, sm, f_g)
      end if

      j = 0
      do i = 1, multi_grid(k)%ngrid
        if(multi_grid(k)%igrid(i) /= 0) then
          j = j + 1
          write(nouf, '(4G20.10)', advance='no') multi_grid(k)%zgrid(i)
          do m = 1, isig
            write(nouf, '(4G20.10)', advance='no') eigf(j, m)
          end do
          write(nouf, *)
        else
          write(nouf, '(4G20.10)', advance='no') multi_grid(k)%zgrid(i)
          do m = 1, isig
            write(nouf, '(4G20.10)', advance='no') zero
          end do
          write(nouf, *)
        end if
      end do
      if(allocated(eigf)) deallocate(eigf)
    end do
    deallocate(w)
  end subroutine plot_multi

end module surface

