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


module linalg
  ! linear algebra routines
  use params
  implicit none

  interface norm
    module procedure norm_m,norm_v,norm_cv
  end interface

  interface rsvddcmp
   module procedure rsvddcmpr, rsvddcmpc
  end interface   

  interface svddcmp
   module procedure svddcmpc, svddcmpr
  end interface  

  interface rlinsolve
   module procedure rlinsolver,rlinsolvec
  end interface  

  interface qr0
    module procedure qr0rr,qr0c
  end interface

  interface svdlist
    module procedure svdlistc,svdlistr
  end interface

  private
  public :: norm, qr0, qr_r, subspace_svd, subspace_svd_rb, dagger, idmat, svdlist, &
            colpivot, permute, invpermute, normalize, svddcmp, proj, proj2, &
            gramschmidt, eigval, diag, invmul, inv3x3, eigval2, rlinsolve, &
            pseudoinverse, inv2x2, rsvddcmp, tri_solve_upper, chol_factor_spd, &
            chol_solve_spd, gemm_add, syrk_add

  ! Reusable LAPACK scratch buffers (grown on demand across calls)
  real(WP), dimension(:), allocatable, private :: ws_work, ws_tau, ws_sig
  integer(LAPACK_INT), dimension(:), allocatable, private :: ws_iwork
  real(WP), dimension(:,:), allocatable, private :: ws_a, ws_b, ws_rst, ws_u2, ws_vt
!$omp threadprivate(ws_work, ws_tau, ws_sig, ws_iwork, ws_a, ws_b, ws_rst, ws_u2, ws_vt)

  contains

  subroutine ensure_rvec(vec, n)
    real(WP), dimension(:), allocatable, intent(inout) :: vec
    integer(LAPACK_INT), intent(in) :: n
    if(.not. allocated(vec)) then
      allocate(vec(n))
    else if(size(vec) < n) then
      deallocate(vec)
      allocate(vec(n))
    end if
  end subroutine ensure_rvec

  subroutine ensure_ivec(vec, n)
    integer(LAPACK_INT), dimension(:), allocatable, intent(inout) :: vec
    integer(LAPACK_INT), intent(in) :: n
    if(.not. allocated(vec)) then
      allocate(vec(n))
    else if(size(vec) < n) then
      deallocate(vec)
      allocate(vec(n))
    end if
  end subroutine ensure_ivec

  subroutine ensure_rmat(mat, m, n)
    real(WP), dimension(:,:), allocatable, intent(inout) :: mat
    integer(LAPACK_INT), intent(in) :: m, n
    integer(LAPACK_INT) :: lda
    if(mod(m, 16_LAPACK_INT) == 0_LAPACK_INT) then
      lda = m
    else
      lda = (m/16_LAPACK_INT + 1_LAPACK_INT)*16_LAPACK_INT
    end if
    if(.not. allocated(mat)) then
      allocate(mat(lda, n))
    else if(size(mat, 1) < lda .or. size(mat, 2) < n) then
      deallocate(mat)
      allocate(mat(lda, n))
    end if
  end subroutine ensure_rmat

  subroutine normalize(v)
    ! normalize a vector
    complex(WP), dimension(:), intent(inout) :: v
    v = v/norm(v)
    return
  end subroutine normalize

  function permute(v,jp) result(w)
    ! permutation of vector indeces
    complex(WP), dimension(:), intent(in) :: v
    integer, dimension(size(v)), intent(in) :: jp
    complex(WP), dimension(size(v)) :: w
    integer :: i
    do i = 1,size(v)
      w(i) = v(jp(i))
    end do
    return
  end function permute

  function invpermute(v,jp) result(w)
    ! inverse permutation of vector indeces
    complex(WP), dimension(:), intent(in) :: v
    integer, dimension(size(v)), intent(in) :: jp
    complex(WP), dimension(size(v)) :: w
    integer :: i
    do i = 1,size(v)
      w(jp(i)) = v(i)
    end do
    return
  end function invpermute

  function colpivot(a,jp) result(ap)
    ! column permutation of a matrix
    complex(WP), dimension(:,:), intent(in) :: a
    integer, dimension(size(a,2)), intent(in) :: jp
    complex(WP), dimension(size(a,1),size(a,2)) :: ap
    integer :: i,n
    n = size(a,2)
    do i = 1,n
      ap(:,i) = a(:,jp(i))
    end do
    return
  end function colpivot

  function idmat(n) result(a)
    ! identity matrix
    integer, intent(in) :: n
    complex(WP), dimension(n,n) :: a
    integer :: i
    a = zero
    do i = 1,n
      a(i,i) = one
    end do
    return
  end function idmat

  function norm_v(a) result(c)
    ! 2-norm of a vector a
    real(wp), dimension(:), intent(in) :: a
    real(wp) :: c
    c = sqrt(sum(a**2))
    return
  end function norm_v

  function norm_cv(a) result(c)
    ! 2-norm of a complex vector a
    complex(wp), dimension(:), intent(in) :: a
    real(wp) :: c
    c = sqrt(abs(dot_product(a,a)))
    return
  end function norm_cv

  function norm_m(a) result(c)
    ! 2-norm of a matrix
    complex(wp), dimension(:,:), intent(in) :: a
    real(wp) :: c
    integer :: i
    c = zero
    do i = 1,size(a,1)
      c = max(c,sum(abs(a(i,:))))
    end do
    return
  end function norm_m

    subroutine qr0rr(A,Q,R)
    ! economy size QR decomposition of matrix A
    ! Similar to Matlab's qr(A,0). 
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(out) :: Q,R
    real(WP), dimension(:,:), allocatable :: A2
    real(WP), dimension(:), allocatable :: tau,work
    integer :: i,j
    integer(LAPACK_INT) :: m,n,info,lwork,lda
    ! LAPACK routines
    external :: DGEQRF,DORGQR
    m = size(A,1)
    n = size(A,2)
    info = 0
    if(m < n) then
      call fatal_error('Error in qr0rr: n cannot be larger than m here.')
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      call fatal_error('Error in qr0rr: Dimension mismatch in Q.')
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      call fatal_error('Error in qr0rr: Dimension mismatch in R.')
    end if
    ! lda should be >= m. It's worthwhile to choose it to be a multiple of 16
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n),tau(min(m,n)))
    A2(1:m,1:n) = A
    allocate(work(1))
    ! first determine the optimal LWORK
    lwork = -1
    call DGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error 1 in qr0rr: DGEQRF workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))
    call DGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error 2 in qr0rr: DGEQRF failed.')
    end if
    ! get the upper triangular matrix R
    do i = 1,n
      R(i,1:i-1) = 0.0_wp
      do j = i,n
        R(i,j) = A2(i,j)
      end do
    end do
    ! get n leading columns of the matrix Q
    call DORGQR(m,n,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error in qr0rr: DORGQR failed.')
    end if
    Q = A2(1:m,1:n)
    deallocate(A2,tau,work)
    return
  end subroutine qr0rr

  subroutine qr_r(A, R)
    ! Compute only the upper-triangular R factor of A = Q * R (without forming Q)
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(out) :: R
    integer(LAPACK_INT) :: m, n, info, lwork, lda
    real(WP) :: wq(1)
    integer :: j
    external :: DGEQRF

    m = size(A, 1)
    n = size(A, 2)
    if(m < n) then
      call fatal_error('Error in qr_r: n cannot be larger than m here.')
    end if
    if(size(R, 1) /= n .or. size(R, 2) /= n) then
      call fatal_error('Error in qr_r: Dimension mismatch in R.')
    end if

    call ensure_rmat(ws_a, m, n)
    call ensure_rvec(ws_tau, n)
    lda = int(size(ws_a, 1), LAPACK_INT)
    ws_a(1:m, 1:n) = A

    lwork = -1_LAPACK_INT
    call DGEQRF(m, n, ws_a, lda, ws_tau, wq, lwork, info)
    if(info /= 0) then
      call fatal_error('Error 1 in qr_r: DGEQRF workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(wq(1), LAPACK_INT))
    call ensure_rvec(ws_work, lwork)
    call DGEQRF(m, n, ws_a, lda, ws_tau, ws_work, lwork, info)
    if(info /= 0) then
      call fatal_error('Error 2 in qr_r: DGEQRF failed.')
    end if

    do j = 1, int(n)
      R(1:j, j) = ws_a(1:j, j)
      if(j < int(n)) R(j+1:int(n), j) = zero
    end do
    return
  end subroutine qr_r

  subroutine subspace_svd(A, B, s, ns, v, Rmat)
    ! Compute the smallest ns singular values s(1:ns) (ascending) and optionally
    ! right singular vectors v(:,1:ns) of Q(1:m1,:), where [A; B] = Q * Rmat.
    ! When m1 >= n and m2 >= n, reduces A and B via R-factors alone (skipping
    ! the (m1+m2)x n DORGQR) and runs DGESDD on an n x n matrix.
    real(WP), dimension(:,:), intent(in) :: A, B
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in) :: ns
    real(WP), dimension(:,:), intent(out), optional :: v, Rmat

    integer(LAPACK_INT) :: m1, m2, n, m3, mtot, nb, info, lwork, lq
    integer(LAPACK_INT) :: lda_a, lda_b, lda_st, ldu, ldvt
    real(WP) :: wq(1)
    integer :: i, j, nb_int
    character(len=1) :: jobz
    external :: DGEQRF, DORGQR, DGESDD

    m1 = size(A, 1)
    m2 = size(B, 1)
    n  = size(A, 2)
    if(size(B, 2) /= n) then
      call fatal_error('Error in subspace_svd: Column mismatch between A and B.')
    end if
    if(m1 + m2 < n) then
      call fatal_error('Error in subspace_svd: m1 + m2 < n.')
    end if
    nb = min(m1, n)
    nb_int = int(nb)
    if(ns < 1 .or. ns > nb_int .or. size(s) < ns) then
      call fatal_error('Error in subspace_svd: Invalid ns or s too small.')
    end if
    if(present(v)) then
      if(size(v, 1) < int(n) .or. size(v, 2) < ns) then
        call fatal_error('Error in subspace_svd: Dimension mismatch in v.')
      end if
      jobz = 'S'
    else
      jobz = 'N'
    end if
    if(present(Rmat)) then
      if(size(Rmat, 1) /= int(n) .or. size(Rmat, 2) /= int(n)) then
        call fatal_error('Error in subspace_svd: Dimension mismatch in Rmat.')
      end if
    end if

    call ensure_rvec(ws_tau, n)
    call ensure_rvec(ws_sig, nb)
    call ensure_ivec(ws_iwork, 8_LAPACK_INT * nb)

    if(jobz == 'S') then
      call ensure_rmat(ws_u2, max(1_LAPACK_INT, merge(n, m1, m1 >= n .and. m2 >= n)), nb)
      call ensure_rmat(ws_vt, nb, n)
      ldu  = int(size(ws_u2, 1), LAPACK_INT)
      ldvt = int(size(ws_vt, 1), LAPACK_INT)
    else
      call ensure_rmat(ws_u2, 1_LAPACK_INT, 1_LAPACK_INT)
      call ensure_rmat(ws_vt, 1_LAPACK_INT, 1_LAPACK_INT)
      ldu  = 1_LAPACK_INT
      ldvt = 1_LAPACK_INT
    end if

    if(m1 >= n .and. m2 >= n) then
      m3 = 2_LAPACK_INT * n
      call ensure_rmat(ws_a, m1, n)
      call ensure_rmat(ws_b, m2, n)
      call ensure_rmat(ws_rst, m3, n)
      lda_a  = int(size(ws_a, 1), LAPACK_INT)
      lda_b  = int(size(ws_b, 1), LAPACK_INT)
      lda_st = int(size(ws_rst, 1), LAPACK_INT)

      lwork = -1_LAPACK_INT
      call DGEQRF(m1, n, ws_a, lda_a, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (DGEQRF A query): LAPACK error.')
      lq = nint(wq(1), LAPACK_INT)
      call DGEQRF(m2, n, ws_b, lda_b, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (DGEQRF B query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DGEQRF(m3, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (DGEQRF Rst query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DORGQR(m3, n, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (DORGQR Rst query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DGESDD(jobz, n, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  wq, lwork, ws_iwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (DGESDD query): LAPACK error.')
      lq = max(1_LAPACK_INT, lq, nint(wq(1), LAPACK_INT))
      call ensure_rvec(ws_work, lq)

      ws_a(1:m1, 1:n) = A
      call DGEQRF(m1, n, ws_a, lda_a, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (DGEQRF A): LAPACK error.')
      end if

      ws_b(1:m2, 1:n) = B
      call DGEQRF(m2, n, ws_b, lda_b, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (DGEQRF B): LAPACK error.')
      end if

      ws_rst(1:m3, 1:n) = zero
      do j = 1, int(n)
        ws_rst(1:j, j) = ws_a(1:j, j)
        ws_rst(int(n)+1:int(n)+j, j) = ws_b(1:j, j)
      end do

      call DGEQRF(m3, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (DGEQRF Rst): LAPACK error.')
      end if

      if(present(Rmat)) then
        do j = 1, int(n)
          Rmat(1:j, j) = ws_rst(1:j, j)
          if(j < int(n)) Rmat(j+1:int(n), j) = zero
        end do
      end if

      call DORGQR(m3, n, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (DORGQR Rst): LAPACK error.')
      end if

      call DGESDD(jobz, n, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  ws_work, lq, ws_iwork, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (DGESDD): LAPACK error.')
      end if
    else
      mtot = m1 + m2
      call ensure_rmat(ws_rst, mtot, n)
      lda_st = int(size(ws_rst, 1), LAPACK_INT)

      lwork = -1_LAPACK_INT
      call DGEQRF(mtot, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (fallback DGEQRF query): LAPACK error.')
      lq = nint(wq(1), LAPACK_INT)
      call DORGQR(mtot, n, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (fallback DORGQR query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DGESDD(jobz, m1, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  wq, lwork, ws_iwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd (fallback DGESDD query): LAPACK error.')
      lq = max(1_LAPACK_INT, lq, nint(wq(1), LAPACK_INT))
      call ensure_rvec(ws_work, lq)

      ws_rst(1:m1, 1:n) = A
      ws_rst(m1+1:mtot, 1:n) = B
      call DGEQRF(mtot, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (fallback DGEQRF): LAPACK error.')
      end if

      if(present(Rmat)) then
        do j = 1, int(n)
          Rmat(1:j, j) = ws_rst(1:j, j)
          if(j < int(n)) Rmat(j+1:int(n), j) = zero
        end do
      end if

      call DORGQR(mtot, n, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (fallback DORGQR): LAPACK error.')
      end if

      call DGESDD(jobz, m1, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  ws_work, lq, ws_iwork, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd (fallback DGESDD): LAPACK error.')
      end if
    end if

    do i = 1, ns
      s(i) = ws_sig(nb_int - i + 1)
    end do
    if(present(v)) then
      do i = 1, ns
        v(1:int(n), i) = ws_vt(nb_int - i + 1, 1:int(n))
      end do
    end if
    return
  end subroutine subspace_svd

  subroutine subspace_svd_rb(A, RB, s, ns, v, Rmat)
    ! Compute the smallest ns singular values s(1:ns) (ascending) and optionally
    ! right singular vectors v(:,1:ns) of Q(1:m1,:), where [A; RB] = Q * Rmat
    ! and RB is already upper-triangular (e.g. blkdiag of chart QR factors).
    real(WP), dimension(:,:), intent(in) :: A, RB
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in) :: ns
    real(WP), dimension(:,:), intent(out), optional :: v, Rmat

    integer(LAPACK_INT) :: m1, n, m3, mtot, nb, info, lwork, lq
    integer(LAPACK_INT) :: lda_a, lda_st, ldu, ldvt
    real(WP) :: wq(1)
    integer :: i, j, nb_int
    character(len=1) :: jobz
    external :: DGEQRF, DORGQR, DGESDD

    m1 = size(A, 1)
    n  = size(A, 2)
    if(size(RB, 1) /= n .or. size(RB, 2) /= n) then
      call fatal_error('Error in subspace_svd_rb: Dimension mismatch in RB.')
    end if
    nb = min(m1, n)
    nb_int = int(nb)
    if(ns < 1 .or. ns > nb_int .or. size(s) < ns) then
      call fatal_error('Error in subspace_svd_rb: Invalid ns or s too small.')
    end if
    if(present(v)) then
      if(size(v, 1) < int(n) .or. size(v, 2) < ns) then
        call fatal_error('Error in subspace_svd_rb: Dimension mismatch in v.')
      end if
      jobz = 'S'
    else
      jobz = 'N'
    end if
    if(present(Rmat)) then
      if(size(Rmat, 1) /= int(n) .or. size(Rmat, 2) /= int(n)) then
        call fatal_error('Error in subspace_svd_rb: Dimension mismatch in Rmat.')
      end if
    end if

    call ensure_rvec(ws_tau, n)
    call ensure_rvec(ws_sig, nb)
    call ensure_ivec(ws_iwork, 8_LAPACK_INT * nb)

    if(jobz == 'S') then
      call ensure_rmat(ws_u2, max(1_LAPACK_INT, merge(n, m1, m1 >= n)), nb)
      call ensure_rmat(ws_vt, nb, n)
      ldu  = int(size(ws_u2, 1), LAPACK_INT)
      ldvt = int(size(ws_vt, 1), LAPACK_INT)
    else
      call ensure_rmat(ws_u2, 1_LAPACK_INT, 1_LAPACK_INT)
      call ensure_rmat(ws_vt, 1_LAPACK_INT, 1_LAPACK_INT)
      ldu  = 1_LAPACK_INT
      ldvt = 1_LAPACK_INT
    end if

    if(m1 >= n) then
      m3 = 2_LAPACK_INT * n
      call ensure_rmat(ws_a, m1, n)
      call ensure_rmat(ws_rst, m3, n)
      lda_a  = int(size(ws_a, 1), LAPACK_INT)
      lda_st = int(size(ws_rst, 1), LAPACK_INT)

      lwork = -1_LAPACK_INT
      call DGEQRF(m1, n, ws_a, lda_a, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (DGEQRF A query): LAPACK error.')
      lq = nint(wq(1), LAPACK_INT)
      call DGEQRF(m3, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (DGEQRF Rst query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DORGQR(m3, n, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (DORGQR Rst query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DGESDD(jobz, n, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  wq, lwork, ws_iwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (DGESDD query): LAPACK error.')
      lq = max(1_LAPACK_INT, lq, nint(wq(1), LAPACK_INT))
      call ensure_rvec(ws_work, lq)

      ws_a(1:m1, 1:n) = A
      call DGEQRF(m1, n, ws_a, lda_a, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (DGEQRF A): LAPACK error.')
      end if

      ws_rst(1:m3, 1:n) = zero
      do j = 1, int(n)
        ws_rst(1:j, j) = ws_a(1:j, j)
        ws_rst(int(n)+1:int(n)+j, j) = RB(1:j, j)
      end do

      call DGEQRF(m3, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (DGEQRF Rst): LAPACK error.')
      end if

      if(present(Rmat)) then
        do j = 1, int(n)
          Rmat(1:j, j) = ws_rst(1:j, j)
          if(j < int(n)) Rmat(j+1:int(n), j) = zero
        end do
      end if

      call DORGQR(m3, n, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (DORGQR Rst): LAPACK error.')
      end if

      call DGESDD(jobz, n, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  ws_work, lq, ws_iwork, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (DGESDD): LAPACK error.')
      end if
    else
      mtot = m1 + n
      call ensure_rmat(ws_rst, mtot, n)
      lda_st = int(size(ws_rst, 1), LAPACK_INT)

      lwork = -1_LAPACK_INT
      call DGEQRF(mtot, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (fallback DGEQRF query): LAPACK error.')
      lq = nint(wq(1), LAPACK_INT)
      call DORGQR(mtot, n, n, ws_rst, lda_st, ws_tau, wq, lwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (fallback DORGQR query): LAPACK error.')
      lq = max(lq, nint(wq(1), LAPACK_INT))
      call DGESDD(jobz, m1, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  wq, lwork, ws_iwork, info)
      if(info /= 0) call fatal_error('Error in subspace_svd_rb (fallback DGESDD query): LAPACK error.')
      lq = max(1_LAPACK_INT, lq, nint(wq(1), LAPACK_INT))
      call ensure_rvec(ws_work, lq)

      ws_rst(1:m1, 1:n) = A
      ws_rst(m1+1:mtot, 1:n) = RB
      call DGEQRF(mtot, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (fallback DGEQRF): LAPACK error.')
      end if

      if(present(Rmat)) then
        do j = 1, int(n)
          Rmat(1:j, j) = ws_rst(1:j, j)
          if(j < int(n)) Rmat(j+1:int(n), j) = zero
        end do
      end if

      call DORGQR(mtot, n, n, ws_rst, lda_st, ws_tau, ws_work, lq, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (fallback DORGQR): LAPACK error.')
      end if

      call DGESDD(jobz, m1, n, ws_rst, lda_st, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                  ws_work, lq, ws_iwork, info)
      if(info /= 0) then
        call fatal_error('Error in subspace_svd_rb (fallback DGESDD): LAPACK error.')
      end if
    end if

    do i = 1, ns
      s(i) = ws_sig(nb_int - i + 1)
    end do
    if(present(v)) then
      do i = 1, ns
        v(1:int(n), i) = ws_vt(nb_int - i + 1, 1:int(n))
      end do
    end if
    return
  end subroutine subspace_svd_rb

  subroutine qr0c(A,Q,R)
    ! economy size QR decomposition of matrix A
    ! Similar to Matlab's qr(A,0). 
    complex(WP), dimension(:,:), intent(in) :: A
    complex(WP), dimension(:,:), intent(out) :: Q,R
    complex(WP), dimension(:,:), allocatable :: A2
    complex(WP), dimension(:), allocatable :: tau,work
    integer :: i,j
    integer(LAPACK_INT) :: m,n,info,lwork,lda
    ! LAPACK routines
    external :: ZGEQRF,ZUNGQR
    m = size(A,1)
    n = size(A,2)
    info = 0
    if(m < n) then
      call fatal_error('Error in qr0c: n cannot be larger than m here.')
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      call fatal_error('Error in qr0c: Dimension mismatch in Q.')
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      call fatal_error('Error in qr0c: Dimension mismatch in R.')
    end if
    ! lda should be >= m. It's worthwhile to choose it to be a multiple of 16
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n),tau(min(m,n)))
    A2(1:m,1:n) = A
    allocate(work(1))
    ! first determine the optimal LWORK
    lwork = -1
    call ZGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error 1 in qr0c: ZGEQRF workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))
    call ZGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error in qr0c: ZGEQRF failed.')
    end if
    ! get the upper triangular matrix R
    do i = 1,n
      R(i,1:i-1) = 0.0_wp
      do j = i,n
        R(i,j) = A2(i,j)
      end do
    end do
    ! get n leading columns of the matrix Q
    call ZUNGQR(m,n,n,A2,lda,tau,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error in qr0c: ZUNGQR failed.')
    end if
    Q = A2(1:m,1:n)
    deallocate(A2,tau,work)
    return
  end subroutine qr0c

  subroutine qr0r(A,Q,R)
    ! economy size QR decomposition of matrix A
    ! Similar to Matlab's qr(A,0).
    ! Stabilized Gram-Schmidt process is used
    ! in this version. A is a real matrix.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(inout) :: Q,R
    integer :: m,n,i,j
    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in qr0r: n cannot be larger than m here.')
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      call fatal_error('Error in qr0r: Dimension mismatch in Q.')
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      call fatal_error('Error in qr0r: Dimension mismatch in R.')
    end if
    Q = A
    do j = 1,n
      do i = 1,j-1
        Q(:,j) = Q(:,j) - projr(Q(:,i),Q(:,j))
      end do
      if(norm(Q(:,j)) <= beta/eps) then
        call fatal_error('Error in qr0r: Linearly dependent columns.')
      end if
      Q(:,j) = Q(:,j)/norm(Q(:,j))
    end do
    R = matmul(transpose(Q),A)
    return
  end subroutine qr0r

  

  subroutine svddcmpc(A,u,s,v)
    ! singular value decomposition of matrix A
    ! The output arrays u and v will contain the left and right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    complex(WP), dimension(:,:), intent(out) :: u,v

    integer :: nb,i
    integer(LAPACK_INT) :: m,n,lda,ldu,ldvt,info,lwork
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig,rwork
    complex(WP), dimension(:,:), allocatable :: A2,u2,vt
    integer, dimension(:), allocatable :: ix
    ! LAPACK routine
    external :: ZGESVD

    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    info = 0
    if(size(u,1) /= m .or. size(u,2) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimensions of u.')
    end if
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimensions of v.')
    end if
    if(size(s) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimension of s.')
    end if

    ! lda should be >= m. It's worthwhile to choose it to be a multiple
    ! of 16, since this improves numerical stability
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n))
    A2(1:m,1:n) = A
    if (lda>m) then
     A2(m+1:lda,1:n) = zero
    end if

    ! ditto for ldu
    if(mod(m,16) == 0) then
      ldu = m
    else
      ldu = (m/16+1)*16
    end if
    allocate(u2(ldu,nb))

    ! lda should be >= n. It's worthwhile to choose it to be a multiple of 16
    if(mod(n,16) == 0) then
      ldvt = n
    else
      ldvt = (n/16+1)*16
    end if
    allocate(vt(ldvt,n))
    allocate(rwork(5*nb),sig(nb),ix(nb))

    ! determine the optimal size of the work array
    allocate(work(1))
    lwork = -1
    call ZGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in svddcmpc: ZGESVD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))

    ! calculate the decomposition
    call ZGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in svddcmpc: ZGESVD failed.')
    end if

    ! output
    call sort(nb,sig,s,ix)
    do i = 1,nb
      u(:,i) = u2(1:m,ix(i))
      v(:,i) = conjg(vt(ix(i),:))
    end do

    deallocate(work,rwork,A2,u2,vt,sig,ix)
    return
  end subroutine svddcmpc

subroutine rsvddcmpc(A,s,v)
    ! singular value decomposition of matrix A without left singular vector
    ! The output array v will contain the  right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    complex(WP), dimension(:,:), intent(out) :: v

    integer :: nb,i
    integer(LAPACK_INT) :: m,n,lda,ldu,ldvt,info,lwork
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig,rwork
    complex(WP), dimension(:,:), allocatable :: A2,u2,vt
    integer, dimension(:), allocatable :: ix
    ! LAPACK routine
    external :: ZGESVD

    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    info = 0
    
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      call fatal_error('Error in rsvddcmpc: Wrong dimensions of v.')
    end if
    if(size(s) /= nb) then
      call fatal_error('Error in rsvddcmpc: Wrong dimension of s.')
    end if

    ! lda should be >= m. It's worthwhile to choose it to be a multiple
    ! of 16, since this improves numerical stability
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n))
    A2(1:m,1:n) = A
    if (lda>m) then
     A2(m+1:lda,1:n) = zero
    end if

    ! ldu is unused when JOBU = 'N'
    ldu = 1
    allocate(u2(1,1))

    ! lda should be >= n. It's worthwhile to choose it to be a multiple of 16
    if(mod(n,16) == 0) then
      ldvt = n
    else
      ldvt = (n/16+1)*16
    end if
    allocate(vt(ldvt,n))
    allocate(rwork(5*nb),sig(nb),ix(nb))

    ! determine the optimal size of the work array
    allocate(work(1))
    lwork = -1
    call ZGESVD('N','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in rsvddcmpc: ZGESVD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))

    ! calculate the decomposition
    call ZGESVD('N','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in rsvddcmpc: ZGESVD failed.')
    end if

    ! output
    call sort(nb,sig,s,ix)
    do i = 1,nb
      v(:,i) = conjg(vt(ix(i),:))
    end do

    deallocate(work,rwork,A2,u2,vt,sig,ix)
    return
  end subroutine rsvddcmpc


 subroutine rsvddcmpr(A,s,v)
    ! singular value decomposition of real matrix A
    ! The output array v will contain the right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    real(WP), dimension(:,:), intent(out) :: v

    integer :: nb_int, i
    integer(LAPACK_INT) :: m, n, nb, lda, ldu, ldvt, info, lwork
    real(WP) :: wq(1)
    external :: DGESDD

    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    nb_int = int(nb)
    info = 0

    if(size(v,1) /= int(n) .or. size(v,2) /= nb_int) then
      call fatal_error('Error in rsvddcmpr: Wrong dimensions of v.')
    end if
    if(size(s) /= nb_int) then
      call fatal_error('Error in rsvddcmpr: Wrong dimension of s.')
    end if

    call ensure_rmat(ws_a, m, n)
    call ensure_rmat(ws_u2, m, nb)
    call ensure_rmat(ws_vt, nb, n)
    call ensure_rvec(ws_sig, nb)
    call ensure_ivec(ws_iwork, 8_LAPACK_INT * nb)

    lda  = int(size(ws_a, 1), LAPACK_INT)
    ldu  = int(size(ws_u2, 1), LAPACK_INT)
    ldvt = int(size(ws_vt, 1), LAPACK_INT)
    ws_a(1:m, 1:n) = A

    lwork = -1_LAPACK_INT
    call DGESDD('S', m, n, ws_a, lda, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                wq, lwork, ws_iwork, info)
    if(info /= 0) then
      call fatal_error('Error in rsvddcmpr: DGESDD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(wq(1), LAPACK_INT))
    call ensure_rvec(ws_work, lwork)
    call DGESDD('S', m, n, ws_a, lda, ws_sig, ws_u2, ldu, ws_vt, ldvt, &
                ws_work, lwork, ws_iwork, info)
    if(info /= 0) then
      call fatal_error('Error in rsvddcmpr: DGESDD failed.')
    end if

    do i = 1, nb_int
      s(i) = ws_sig(nb_int - i + 1)
      v(1:int(n), i) = ws_vt(nb_int - i + 1, 1:int(n))
    end do
    return
  end subroutine rsvddcmpr

  

  subroutine svddcmpr(A,u,s,v)
    ! singular value decomposition of real matrix A
    ! The output arrays u and v will contain the left and right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    real(WP), dimension(:,:), intent(out) :: u,v

    integer :: nb,i
    integer(LAPACK_INT) :: m,n,lda,ldu,ldvt,info,lwork
    real(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig
    real(WP), dimension(:,:), allocatable :: A2,u2,vt
    integer, dimension(:), allocatable :: ix
    ! LAPACK routine
    external :: DGESVD

    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    info = 0
    if(size(u,1) /= m .or. size(u,2) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimensions of u.')
    end if
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimensions of v.')
    end if
    if(size(s) /= nb) then
      call fatal_error('Error in svddcmpr: Wrong dimension of s.')
    end if

    ! lda should be >= m. It's worthwhile to choose it to be a multiple
    ! of 16, since this improves numerical stability
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n))
    A2(1:m,1:n) = A
    if (lda>m) then
     A2(m+1:lda,1:n) = zero
    end if

    ! ditto for ldu
    if(mod(m,16) == 0) then
      ldu = m
    else
      ldu = (m/16+1)*16
    end if
    allocate(u2(ldu,nb))

    ! lda should be >= n. It's worthwhile to choose it to be a multiple of 16
    if(mod(n,16) == 0) then
      ldvt = n
    else
      ldvt = (n/16+1)*16
    end if
    allocate(vt(ldvt,n))
    allocate(sig(nb),ix(nb))

    ! determine the optimal size of the work array
    allocate(work(1))
    lwork = -1
    call DGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error in svddcmpr: DGESVD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))
    ! calculate the decomposition
    call DGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,info)
    if(info /= 0) then
      call fatal_error('Error in svddcmpr: DGESVD failed.')
    end if

    ! output
    call sort(nb,sig,s,ix)
    do i = 1,nb
      u(:,i) = u2(1:m,ix(i))
      v(:,i) = vt(ix(i),:)
    end do

    deallocate(work,A2,u2,vt,sig,ix)
    return
  end subroutine svddcmpr

  

  subroutine svdlistc(A,s,ns)
    ! singular value list of matrix A
    ! A new version that does not use NAG. Instead, it uses the LAPACK
    ! routine ZGESVD.
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in), optional :: ns
    integer :: nb,nf,nsig
    integer(LAPACK_INT) :: m,n,info,lda,lwork,ldu,ldvt
    complex(WP), dimension(1,1) :: u,vt ! dummy arrays
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig,rwork,sig2
    complex(WP), dimension(:,:), allocatable :: A2
    integer, dimension(:), allocatable :: ix
    ! LAPACK routine
    external :: ZGESVD
    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    info = 0
    if(present(ns)) then
      nsig = min(nb,ns)
    else
      nsig = nb
    end if
    if(size(s) < nsig) then
      call fatal_error('Error in svdlistc: Output array s too small.')
    end if
    ! lda should be >= m. It's worthwhile to choose it to be a multiple of 16
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n))
    A2(1:m,1:n) = A
    if (lda>m) then
     A2(m+1:lda,1:n) = zero
    end if
   
    allocate(rwork(5*nb),sig(nb),sig2(nb),ix(nb))
    ! determine the optimal size of the work array
    allocate(work(1))
    ldu = 1
    ldvt = 1
    lwork = -1
    call ZGESVD('N','N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in svdlistc: ZGESVD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))
    ! get the singular values
    call ZGESVD('N','N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      call fatal_error('Error in svdlistc: ZGESVD failed.')
    end if
    ! sort 
    call sort(nb,sig,sig2,ix)
    ! sig is an array of singular values in descending order
    s(1:nsig) = sig2(1:nsig)
    deallocate(work,rwork,A2,sig,sig2,ix)
    return
  end subroutine svdlistc

  subroutine svdlistr(A,s,ns)
    ! singular value list of real matrix A using divide-and-conquer DGESDD.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in), optional :: ns
    integer :: nb_int, nsig, i
    integer(LAPACK_INT) :: m, n, nb, info, lda, lwork, ldu, ldvt
    real(WP) :: wq(1), u_dum(1,1), vt_dum(1,1)
    external :: DGESDD

    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    nb_int = int(nb)
    info = 0
    if(present(ns)) then
      nsig = min(nb_int, ns)
    else
      nsig = nb_int
    end if
    if(size(s) < nsig) then
      call fatal_error('Error in svdlistr: Output array s too small.')
    end if
    if(nb == 0_LAPACK_INT .or. nsig < 1) then
      call fatal_error('Error in svdlistr: Invalid matrix dimensions or ns.')
    end if

    call ensure_rmat(ws_a, m, n)
    call ensure_rvec(ws_sig, nb)
    call ensure_ivec(ws_iwork, 8_LAPACK_INT * nb)
    lda = int(size(ws_a, 1), LAPACK_INT)
    ws_a(1:m, 1:n) = A

    ldu = 1_LAPACK_INT
    ldvt = 1_LAPACK_INT
    lwork = -1_LAPACK_INT
    call DGESDD('N', m, n, ws_a, lda, ws_sig, u_dum, ldu, vt_dum, ldvt, &
                wq, lwork, ws_iwork, info)
    if(info /= 0) then
      call fatal_error('Error in svdlistr: DGESDD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(wq(1), LAPACK_INT))
    call ensure_rvec(ws_work, lwork)
    call DGESDD('N', m, n, ws_a, lda, ws_sig, u_dum, ldu, vt_dum, ldvt, &
                ws_work, lwork, ws_iwork, info)
    if(info /= 0) then
      call fatal_error('Error in svdlistr: DGESDD failed.')
    end if

    do i = 1, nsig
      s(i) = ws_sig(nb_int - i + 1)
    end do
    return
  end subroutine svdlistr

  

  
  subroutine svdlist3(A,s,ns)
    ! singular value list of matrix A
    ! This is similar to svdlist1, but uses the driver ZGESDD instead of ZGESVD
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in), optional :: ns
    integer :: nb,nf,nsig
    integer(LAPACK_INT) :: m,n,info,lda,lwork,ldu,ldvt
    complex(WP), dimension(1,1) :: u,vt ! dummy arrays
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig,rwork,sig2
    complex(WP), dimension(:,:), allocatable :: A2
    integer, dimension(:), allocatable :: ix
    integer(LAPACK_INT), dimension(:), allocatable :: iwork
    ! LAPACK routine
    external :: ZGESDD
    m = size(A,1)
    n = size(A,2)
    nb = min(m,n)
    info = 0
    if(present(ns)) then
      nsig = min(nb,ns)
    else
      nsig = nb
    end if
    if(size(s) < nsig) then
      call fatal_error('Error in svdlist3: Output array s too small.')
    end if
    ! lda should be >= m. It's worthwhile to choose it to be a multiple of 16
    if(mod(m,16) == 0) then
      lda = m
    else
      lda = (m/16+1)*16
    end if
    allocate(A2(lda,n))
    A2(1:m,1:n) = A
    if (lda>m) then
      A2(m+1:lda,1:n) = zero
    end if
    allocate(rwork(5*nb),sig(nb),sig2(nb),ix(nb),iwork(8*nb))
    ! determine the optimal size of the work array
    allocate(work(1))
    ldu = 1
    ldvt = 1
    lwork = -1
    call ZGESDD('N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,rwork,iwork,info)
    if(info /= 0) then
      call fatal_error('Error in svdlist3: ZGESDD workspace query failed.')
    end if
    lwork = max(1_LAPACK_INT, nint(real(work(1)), LAPACK_INT))
    deallocate(work)
    allocate(work(lwork))
    ! get the singular values
    call ZGESDD('N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,rwork,iwork,info)
    if(info /= 0) then
      call fatal_error('Error in svdlist3: ZGESDD failed.')
    end if
    ! sort 
    call sort(nb,sig,sig2,ix)
    ! sig is an array of singular values in descending order
    s(1:nsig) = sig2(1:nsig)
    deallocate(work,rwork,iwork,A2,sig,sig2,ix)
    return
  end subroutine svdlist3

  function proj(u,v) result(a0)
    ! projection of vector v onto u
    complex(WP), dimension(:), intent(in) :: u,v
    complex(WP), dimension(size(u)) :: a0
    complex(WP) :: z
    if(size(u) /= size(v)) then
      call fatal_error('Error in proj: Input vectors have different lengths.')
    end if
    z = dot_product(u,v)/dot_product(u,u)
    a0 = z*u
    return
  end function proj

  function proj2(u,v) result(x)
    ! proj2(u,v) = proj(u,v)/u
    complex(WP), dimension(:), intent(in) :: u,v
    complex(WP) :: x
    x = dot_product(u,v)/dot_product(u,u)
    return
  end function proj2

  function projr(u,v) result(a0)
    ! projection of real vector a onto e
    real(WP), dimension(:), intent(in) :: u,v
    real(WP), dimension(size(u)) :: a0
    real(WP) :: z
    z = dot_product(u,v)/dot_product(u,u)
    a0 = z*u
    return
  end function projr

  function dagger(A) result(Ad)
    ! Ad = A^\dagger
    complex(WP), dimension(:,:), intent(in) :: A
    complex(WP), dimension(size(A,2),size(A,1)) :: Ad
    Ad = transpose(conjg(A))
    return
  end function dagger

 subroutine rlinsolver(R,v,w)
    ! solve upper triangular set of linear equations
    ! R w = v
    real(WP), dimension(:,:), intent(in) :: R
    real(WP), dimension(:), intent(in) :: v
    real(WP), dimension(:), intent(out) :: w
    integer :: m, j
    m = size(R,1)
    if(size(R,2) /= m .or. size(v) /= m .or. size(w) /= m) then
      call fatal_error('Error in rlinsolver: Dimension mismatch.')
    end if
    if(abs(R(m,m)) <= beta/eps) then
      call fatal_error('Error in rlinsolver: Zero diagonal element in R.')
    end if
    w(m) = v(m)/R(m,m)
    do j = m-1,1,-1
      if(abs(R(j,j)) <= beta/eps) then
        call fatal_error('Error in rlinsolver: Zero diagonal element in R.')
      end if
      w(j) = (v(j)-sum(R(j,j+1:m)*w(j+1:m)))/R(j,j)
    end do
    return
  end subroutine rlinsolver

  subroutine rlinsolvec(R,v,w)
    ! solve upper triangular set of linear equations
    ! R w = v
    complex(WP), dimension(:,:), intent(in) :: R
    complex(WP), dimension(:), intent(in) :: v
    complex(WP), dimension(:), intent(out) :: w
    integer :: m, j
    m = size(R,1)
    if(size(R,2) /= m .or. size(v) /= m .or. size(w) /= m) then
      call fatal_error('Error in rlinsolvec: Dimension mismatch.')
    end if
    if(abs(R(m,m)) <= beta/eps) then
      call fatal_error('Error in rlinsolver: Zero diagonal element in R.')
    end if
    w(m) = v(m)/R(m,m)
    do j = m-1,1,-1
      if(abs(R(j,j)) <= beta/eps) then
        call fatal_error('Error in rlinsolver: Zero diagonal element in R.')
      end if
      w(j) = (v(j)-sum(R(j,j+1:m)*w(j+1:m)))/R(j,j)
    end do
    return
  end subroutine rlinsolvec


  subroutine sort(n,x,y,ix,dir)
    ! Sorts an array x into ascending order by Shell's method.
    ! Gives the sorted list in an array y and the index table
    ! in an array ix.
    ! This is the routine as the one in
    ! module util, but used only locally here.
    ! The optional argument dir determines whether the sorting is
    ! to be done ascending (1, default) or descending (-1) order.
    integer, intent(in) :: n
    real(WP), dimension(n), intent(in) :: x
    real(WP), dimension(n), intent(out) :: y
    integer, dimension(n), intent(out) :: ix
    integer, intent(in), optional :: dir
    integer :: i,j,k,inc
    real(WP) :: v,order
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
2   continue
      inc = inc/3
      ! outer loop of straight insertion
      do i = inc+1,n
        v = y(i)
        k = ix(i)
        j = i
        ! inner loop of straight insertion
3       if(order*y(j-inc) > order*v) then
          y(j) = y(j-inc)
          ix(j) = ix(j-inc)
          j = j-inc
          if(j <= inc) goto 4
          goto 3
        end if
4       y(j) = v
        ix(j) = k
      end do
      if(inc > 1) goto 2
    return
  end subroutine sort

  subroutine gramschmidt(v)
    ! orthonormalization of vectors v using the Gram-Schmidt process. This is the
    ! stabilized Gram-Schmidt process.
    complex(WP), dimension(:,:), intent(inout) :: v
    integer :: n,i,j
    n = size(v,2) ! number of vectors
    ! start Gram-Schmidt
    do j = 1,n
      do i = 1,j-1
        v(:,j) = v(:,j) - proj(v(:,i),v(:,j))
        !v(:,j) = v(:,j) - dot_product(v(:,i),v(:,j))*v(:,i)
      end do
      v(:,j) = v(:,j)/norm(v(:,j))
    end do
    return
  end subroutine gramschmidt

  function eigval(A) result(x)
    ! Calculate the eigenvalues of a complex square matrix A, which is assumed to be
    ! Hermitian. This will call a LAPACK routine.
    complex(WP), dimension(:,:) :: A
    real(WP), dimension(size(A,1)) :: x
    complex(WP), dimension(size(A,1),size(A,2)) :: A2
    integer(LAPACK_INT) :: n,lwork,info
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: rwork
    external :: ZHEEV
    n = size(A,1)
    if(size(A,2) /= n) then
      call fatal_error('Error in eigval: A is not a square matrix.')
    end if
    lwork = 2*n
    allocate(work(lwork),rwork(max(1,3*n-2)))
    A2 = A
    call ZHEEV('N','U',n,A2,n,x,work,lwork,rwork,info)
    if(info /= 0) then
      call fatal_error('Error in eigval: ZHEEV failed.')
    end if
    deallocate(work,rwork)
    return
  end function eigval

 

  function eigval2(A) result(x)
    ! Calculate the eigenvalues of a complex square matrix A, without assuming
    ! that it is Hermitian. This will call a LAPACK routine.
    complex(WP), dimension(:,:) :: A
    complex(WP), dimension(size(A,1)) :: x
    complex(WP), dimension(size(A,1),size(A,2)) :: A2
    complex(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: rwork
    complex(WP), dimension(1,1) :: vl,vr
    integer(LAPACK_INT) :: n,info,lda,lwork
    external :: ZGEEV
    n = size(A,1)
    if(size(A,2) /= n) then
      call fatal_error('Error in eigval2: A is not a square matrix.')
    end if
    lwork = 3*n
    allocate(work(lwork),rwork(2*n))
    A2 = A
    lda = 1
    call ZGEEV('N','N',n,A2,n,x,vl,lda,vr,lda,work,lwork,rwork,info)
    if(info /= 0) then
      call fatal_error('Error in eigval2: ZGEEV failed.')
    end if
    deallocate(work,rwork)
    return
  end function eigval2

  function diag(d) result(mat)
    ! return a complex diagonal matrix with diagonal elements given in vector d
    real(WP), dimension(:), intent(in) :: d
    complex(WP), dimension(size(d),size(d)) :: mat
    integer :: n,i
    n = size(d)
    mat = zero
    do i = 1,n
      mat(i,i) = d(i)
    end do
    return
  end function diag

  function inv3x3(A) result(B)
    ! calculate B = A^-1, where A is a complex 3x3 matrix, by using Cramer's
    ! rule
    complex(WP), dimension(3,3), intent(in) :: A
    complex(WP), dimension(3,3) :: B,C
    complex(WP) :: d
    ! adjugate matrix
    B(1,1) = A(2,2)*A(3,3)-A(2,3)*A(3,2)
    B(1,2) = -(A(2,1)*A(3,3)-A(2,3)*A(3,1))
    B(1,3) = A(2,1)*A(3,2)-A(2,2)*A(3,1)
    B(2,1) = -(A(1,2)*A(3,3)-A(1,3)*A(3,2))
    B(2,2) = A(1,1)*A(3,3)-A(1,3)*A(3,1)
    B(2,3) = -(A(1,1)*A(3,2)-A(1,2)*A(3,1))
    B(3,1) = A(1,2)*A(2,3)-A(1,3)*A(2,2)
    B(3,2) = -(A(1,1)*A(2,3)-A(1,3)*A(2,1))
    B(3,3) = A(1,1)*A(2,2)-A(1,2)*A(2,1)
    B = transpose(B)
    ! determinant
    C = matmul(A,B)
    d = C(1,1)
    !print *,'determinant ',d
    if(abs(d) < eps) then
      call fatal_error('Error in inv3x3: The matrix is singular.')
    end if
    ! final result
    B = B/d
    return
  end function inv3x3

  function inv2x2(A) result(B)
    ! calculate B = A^-1, where A is a real 2x2 matrix
    real(WP), dimension(2,2), intent(in) :: A
    real(WP), dimension(2,2) :: B
    real(WP) :: d
    ! determinant
    d = A(1,1)*A(2,2)-A(1,2)*A(2,1)
    if(abs(d) < eps) then
      call fatal_error('Error in inv2x2: The matrix is singular.')
    end if
    B = reshape( (/ A(2,2),-A(2,1),-A(1,2),A(1,1) /), (/2,2/) )
    B = B/d
    return
  end function inv2x2

  function invmul(A,B) result(C)
    ! calculate the matrix product A^-1.B of two square matrices
    complex(WP), dimension(:,:), intent(in) :: A,B
    complex(WP), dimension(size(A,1),size(A,2)) :: C,D
    integer(LAPACK_INT), dimension(:), allocatable :: ipiv
    integer(LAPACK_INT) :: n,info
    external :: ZGESV ! LAPACK routine
    n = size(A,1)
    if(size(A,2) /= n .or. size(B,1) /= n .or. size(B,2) /= n) then
      call fatal_error('Error in invmul: Wrong dimensions.')
    end if
    allocate(ipiv(n))
    D = A
    C = B
    call ZGESV(n,n,D,n,ipiv,C,n,info)
    if(info /= 0) then
      call fatal_error('Error in invmul: ZGESV failed.')
    end if
    deallocate(ipiv)
    return
  end function invmul

  function pseudoinverse(a) result(b)
    ! return the pseudoinverse of a matrix a
    complex(WP), dimension(:,:), intent(in) :: a
    complex(WP), dimension(size(a,2),size(a,1)) :: b
    integer :: m,n,nb
    complex(WP), dimension(:,:), allocatable :: u,v
    real(WP), dimension(:), allocatable :: s
    integer :: j
    m = size(a,1)
    n = size(a,2)
    nb = min(m,n)
    allocate(u(m,m),s(nb),v(n,nb))
    u = zero
    b = zero
    call svddcmp(a,u(:,1:nb),s,v)
    do j = 1,nb
      b(:,j) = v(:,j)/s(j)
    end do
    b = matmul(b,dagger(u))
    deallocate(u,s,v)
    return
  end function pseudoinverse

  subroutine tri_solve_upper(R, X, trans)
    ! Solve op(R) * Y = X in place for upper-triangular R (trans = 'N' or 'T').
    real(WP), dimension(:,:), intent(in) :: R
    real(WP), dimension(:,:), intent(inout) :: X
    character(len=1), intent(in) :: trans
    integer(LAPACK_INT) :: n, k
    external :: DTRSM

    n = int(size(R, 1), LAPACK_INT)
    k = int(size(X, 2), LAPACK_INT)
    if(size(R, 2) /= int(n) .or. size(X, 1) /= int(n)) then
      call fatal_error('Error in tri_solve_upper: Dimension mismatch.')
    end if
    if(n == 0_LAPACK_INT .or. k == 0_LAPACK_INT) return
    call DTRSM('L', 'U', trans, 'N', n, k, one, R, n, X, n)
  end subroutine tri_solve_upper

  subroutine chol_factor_spd(H, info)
    ! In-place upper Cholesky factorization H = U^T * U.
    real(WP), dimension(:,:), intent(inout) :: H
    integer, intent(out) :: info
    integer(LAPACK_INT) :: n, info_lp
    external :: DPOTRF

    n = int(size(H, 1), LAPACK_INT)
    if(size(H, 2) /= int(n)) then
      call fatal_error('Error in chol_factor_spd: Matrix must be square.')
    end if
    if(n == 0_LAPACK_INT) then
      info = 0
      return
    end if
    call DPOTRF('U', n, H, n, info_lp)
    info = int(info_lp)
  end subroutine chol_factor_spd

  subroutine chol_solve_spd(U, X)
    ! Solve U^T * U * Y = X in place given upper Cholesky factor U.
    real(WP), dimension(:,:), intent(in) :: U
    real(WP), dimension(:,:), intent(inout) :: X
    integer(LAPACK_INT) :: n, k, info_lp
    external :: DPOTRS

    n = int(size(U, 1), LAPACK_INT)
    k = int(size(X, 2), LAPACK_INT)
    if(size(U, 2) /= int(n) .or. size(X, 1) /= int(n)) then
      call fatal_error('Error in chol_solve_spd: Dimension mismatch.')
    end if
    if(n == 0_LAPACK_INT .or. k == 0_LAPACK_INT) return
    call DPOTRS('U', n, k, U, n, X, n, info_lp)
    if(info_lp /= 0_LAPACK_INT) then
      call fatal_error('Error in chol_solve_spd: DPOTRS failed.')
    end if
  end subroutine chol_solve_spd

  subroutine gemm_add(transa, transb, alpha, A, B, beta, C)
    ! Compute C = alpha * op(A) * op(B) + beta * C via BLAS DGEMM.
    character(len=1), intent(in) :: transa, transb
    real(WP), intent(in) :: alpha, beta
    real(WP), dimension(:,:), intent(in) :: A, B
    real(WP), dimension(:,:), intent(inout) :: C
    integer(LAPACK_INT) :: m, n, k, ka, kb, lda, ldb, ldc
    external :: DGEMM

    lda = max(1_LAPACK_INT, int(size(A, 1), LAPACK_INT))
    ldb = max(1_LAPACK_INT, int(size(B, 1), LAPACK_INT))
    ldc = max(1_LAPACK_INT, int(size(C, 1), LAPACK_INT))
    m = int(size(C, 1), LAPACK_INT)
    n = int(size(C, 2), LAPACK_INT)
    ka = merge(int(size(A, 1), LAPACK_INT), int(size(A, 2), LAPACK_INT), transa == 'T' .or. transa == 't')
    kb = merge(int(size(B, 2), LAPACK_INT), int(size(B, 1), LAPACK_INT), transb == 'T' .or. transb == 't')
    if(ka /= kb) then
      call fatal_error('Error in gemm_add: Inner dimension mismatch.')
    end if
    k = ka
    if(m == 0_LAPACK_INT .or. n == 0_LAPACK_INT) return
    if(k == 0_LAPACK_INT) then
      if(beta == zero) then
        C = zero
      else
        C = beta * C
      end if
      return
    end if
    call DGEMM(transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc)
  end subroutine gemm_add

  subroutine syrk_add(A, H)
    ! Update symmetric matrix H = H + A^T * A using DSYRK.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(inout) :: H
    integer(LAPACK_INT) :: m, n, lda, ldh
    integer :: i, j, n_int
    external :: DSYRK

    m = int(size(A, 1), LAPACK_INT)
    n = int(size(A, 2), LAPACK_INT)
    n_int = int(n)
    if(size(H, 1) /= n_int .or. size(H, 2) /= n_int) then
      call fatal_error('Error in syrk_add: Dimension mismatch.')
    end if
    if(m == 0_LAPACK_INT .or. n == 0_LAPACK_INT) return
    lda = m
    ldh = n
    call DSYRK('U', 'T', n, m, one, A, lda, one, H, ldh)
    do j = 1, n_int
      do i = 1, j - 1
        H(j, i) = H(i, j)
      end do
    end do
  end subroutine syrk_add

end module linalg
