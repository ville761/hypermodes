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
    module procedure qr0r,qr0c2
  end interface

  interface svdlist
    module procedure svdlistc,svdlistr
  end interface

  interface bidiag
    module procedure bidiagr,bidiagc
  end interface

  private
  public :: norm, qr0, qr_r, subspace_svd, subspace_svd_rb, rsvddcmp, dagger, rlinsolve, idmat, &
            svdlist, colpivot, permute, invpermute, normalize, proj, &
            gramschmidt, diag, inv3x3, evtri, &
            bidiag, eigval, svddcmp, eigval2, inv2x2, &
            tri_solve_upper, chol_factor_spd, chol_solve_spd, gemm_add, syrk_add
 
  contains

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

  subroutine qr0c(A,Q,R)
    ! economy size QR decomposition of matrix A
    ! Similar to Matlab's qr(A,0)
    ! stabilized Gram-Schmidt process is used
    complex(WP), dimension(:,:), intent(in) :: A
    complex(WP), dimension(:,:), intent(out) :: Q,R
    integer :: m,n,i,j
    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in qr0c: n cannot be larger than m here.')
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      call fatal_error('Error in qr0c: Dimension mismatch in Q.')
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      call fatal_error('Error in qr0c: Dimension mismatch in R.')
    end if
    Q = A
    call gramschmidt(Q)
    R = matmul(transpose(conjg(Q)),A)
    return
  end subroutine qr0c

  subroutine qr0c2(A,Q,R)
    ! economy size QR decomposition of matrix A
    ! Similar to Matlab's qr(A,0)
    ! This version uses the Householder transformations, and is loosely based on
    ! Sec. 3.3. in Matrix Computations by G. H. Golub and C. F. van Loan.
    complex(WP), dimension(:,:), intent(in) :: A
    complex(WP), dimension(:,:), intent(out) :: Q,R
    integer :: m,n,i,j,k,l
    real(WP) :: mm,s,tol
    complex(WP) :: c
    complex(WP), dimension(:,:), allocatable :: x
    real(WP), dimension(:), allocatable :: b

    ! machine dependent tolerance parameter. See J.H. Wilkinson and C. Reinsch,
    ! Linear Algebra, p. 140, and Ref. [11] therein.
    tol = beta/eps

    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in qr0c2: n cannot be larger than m here.')
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      call fatal_error('Error in qr0c2: Dimension mismatch in Q.')
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      call fatal_error('Error in qr0c2: Dimension mismatch in R.')
    end if

    Q = A
    allocate(x(m,n),b(n))
    c = zero

    ! Reduce to upper triangular form, which gives R
    do k = 1,n
      mm = maxval(abs(Q(k:m,k)))
      if(mm > tol .and. k < m) then
        s = zero
        do i = k,m
          x(i,k) = Q(i,k)/mm
          s = s+abs(x(i,k))**2
        end do
        s = sqrt(s)
        b(k) = 1.0_wp/(s*(s+abs(x(k,k))))
        x(k,k) = x(k,k)+s*x(k,k)/abs(x(k,k))
        do j = k,n
          c = dot_product(x(k:m,k),Q(k:m,j))
          c = b(k)*c
          Q(k:m,j) = Q(k:m,j)-c*x(k:m,k)
        end do
      end if
    end do
    R = Q(1:n,1:n)

    ! Obtain Q by accumulating the Householder transformations in reverse order.
    Q = zero
    do j = 1,n
      Q(j,j) = one
    end do
    do k = n,1,-1
      if(k < m) then
        do j = k,n
          c = dot_product(x(k:m,k),Q(k:m,j))
          c = b(k)*c
          Q(k:m,j) = Q(k:m,j)-c*x(k:m,k)
        end do
      end if
    end do

    deallocate(x,b)

    return
  end subroutine qr0c2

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

  subroutine qr_r(A, R)
    ! Compute upper-triangular R factor of A = Q * R
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(out) :: R
    real(WP), dimension(:,:), allocatable :: Q
    if(size(A,1) < size(A,2)) then
      call fatal_error('Error in qr_r: n cannot be larger than m here.')
    end if
    if(size(R,1) /= size(A,2) .or. size(R,2) /= size(A,2)) then
      call fatal_error('Error in qr_r: Dimension mismatch in R.')
    end if
    allocate(Q(size(A,1), size(A,2)))
    call qr0r(A, Q, R)
    deallocate(Q)
    return
  end subroutine qr_r

  subroutine subspace_svd(A, B, s, ns, v, Rmat)
    ! Fallback implementation matching linalg::subspace_svd for non-LAPACK builds
    real(WP), dimension(:,:), intent(in) :: A, B
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in) :: ns
    real(WP), dimension(:,:), intent(out), optional :: v, Rmat
    integer :: m1, m2, n, nb
    real(WP), dimension(:,:), allocatable :: ABmat, Qmat, Rtmp, v_full
    real(WP), dimension(:), allocatable :: s_full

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
    if(ns < 1 .or. ns > nb .or. size(s) < ns) then
      call fatal_error('Error in subspace_svd: Invalid ns or s too small.')
    end if
    if(present(v)) then
      if(size(v, 1) < n .or. size(v, 2) < ns) then
        call fatal_error('Error in subspace_svd: Dimension mismatch in v.')
      end if
    end if
    if(present(Rmat)) then
      if(size(Rmat, 1) /= n .or. size(Rmat, 2) /= n) then
        call fatal_error('Error in subspace_svd: Dimension mismatch in Rmat.')
      end if
    end if
    allocate(ABmat(m1+m2, n), Qmat(m1+m2, n), Rtmp(n, n))
    ABmat(1:m1, :) = A
    ABmat(m1+1:m1+m2, :) = B
    call qr0r(ABmat, Qmat, Rtmp)
    if(present(Rmat)) Rmat = Rtmp
    if(present(v)) then
      allocate(s_full(nb), v_full(n, nb))
      call rsvddcmpr(Qmat(1:m1, :), s_full, v_full)
      s(1:ns) = s_full(1:ns)
      v(1:n, 1:ns) = v_full(1:n, 1:ns)
      deallocate(s_full, v_full)
    else
      call svdlistr(Qmat(1:m1, :), s, ns)
    end if
    deallocate(ABmat, Qmat, Rtmp)
    return
  end subroutine subspace_svd

  subroutine subspace_svd_rb(A, RB, s, ns, v, Rmat)
    ! Fallback implementation delegating pre-factored RB directly to subspace_svd
    real(WP), dimension(:,:), intent(in) :: A, RB
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in) :: ns
    real(WP), dimension(:,:), intent(out), optional :: v, Rmat
    if(size(RB, 1) /= size(A, 2) .or. size(RB, 2) /= size(A, 2)) then
      call fatal_error('Error in subspace_svd_rb: Dimension mismatch in RB.')
    end if
    call subspace_svd(A, RB, s, ns, v, Rmat)
    return
  end subroutine subspace_svd_rb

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


  subroutine svdlistc(A,sval,ns)
    ! singular value list of matrix A
    ! This version does not use LAPACK.
    ! Reference: G. Golub and W. Kahan, Journal of the Society for Industrial 
    ! and Applied Mathematics: Series B, Numerical Analysis, Vol. 2, 
    ! No. 2 (1965) pp. 205-224.
    ! Here, for simplicity m >= n.
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: sval
    integer, intent(in), optional :: ns ! number of requested singular values
    !logical, intent(in), optional :: doqr ! dummy argument for compatibility

    integer :: nsig,m,n,i
    complex(WP), dimension(:,:), allocatable :: A2,Q
    complex(WP), dimension(:), allocatable :: d,e
    real(WP), dimension(:), allocatable :: d2,e2
    real(WP) :: s,t

    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in svdlistc: m < n.')
    end if
    if(present(ns)) then
      nsig = min(n,ns)
    else
      nsig = n
    end if
    if(size(sval) < nsig) then
      call fatal_error('Error in svdlistc: Wrong dimension of sval.')
    end if

    ! first, QR factorize, if required
    ! status: this is not useful unless the triangularity of R is taken into
    ! account in the reduction to bidiagonal form. 
    !if(2*m*n**2+2*n**3 < 4*m*n**2-4*n**3/3) then
    if(.false.) then
      allocate(Q(m,n),A2(n,n))
      call qr0(A,Q,A2)
      deallocate(Q)
    else
      allocate(A2(m,n))
      A2 = A
    end if

    ! reduce A to bidiagonal form
    allocate(d(n),e(n-1))
    call bidiag(A2,d,e)
    deallocate(A2)

    ! construct the real symmetric tridiagonal matrix S (this will be slower than
    ! using the matrix K, below, but more stable with small singular values)
    allocate(d2(2*n),e2(2*n-1))
    d2 = 0.0_wp
    do i = 1,n
      s = abs(d(i))
      e2(2*i-1) = s
      if(i < n) then
        t = abs(e(i))
        e2(2*i) = t
      end if
    end do

    ! get the lowest nonnegative eigenvalues of S
    call evtri(n+1,n+nsig,d2,e2,sval)

    !! construct the real symmetric tridiagonal matrix K
    !allocate(d2(n),e2(n-1))
    !d2 = zero
    !do i = 1,n
    !  s = abs(d(i))
    !  d2(i) = d2(i) + s**2 ! diagonal element (a part of it)
    !  if(i < n) then
    !    t = abs(e(i))
    !    e2(i) = s*t        ! sub- and superdiagonals
    !    d2(i+1) = t**2     ! diagonal element (the other part)
    !  end if
    !end do

!    ! get the eigenvalues of K
!    call evtri(nsig,d2,e2,sval)
!
!    ! singular values
!    if(any(sval(1:nsig) < 0.0_wp)) then
!      write(*,*) 'Warning: A negative singular value obtained.'
!      write(*,*) sval(1:nsig)
!    end if
!    sval(1:nsig) = sqrt(abs(sval(1:nsig)))

    deallocate(d,e,d2,e2)
    return
  end subroutine svdlistc

  subroutine svdlistr(A,sval,ns)
    ! singular value list of matrix A
    ! This version does not use LAPACK.
    ! Reference: G. Golub and W. Kahan, Journal of the Society for Industrial 
    ! and Applied Mathematics: Series B, Numerical Analysis, Vol. 2, 
    ! No. 2 (1965) pp. 205-224.
    ! Here, for simplicity m >= n.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: sval
    integer, intent(in), optional :: ns ! number of requested singular values
    !logical, intent(in), optional :: doqr ! dummy argument for compatibility

    integer :: nsig,m,n,i
    real(WP), dimension(:,:), allocatable :: A2,Q
    real(WP), dimension(:), allocatable :: d,e
    real(WP), dimension(:), allocatable :: d2,e2
    real(WP) :: s,t

    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in svdlistr: m < n.')
    end if
    if(present(ns)) then
      nsig = min(n,ns)
    else
      nsig = n
    end if
    if(size(sval) < nsig) then
      call fatal_error('Error in svdlistr: Wrong dimension of sval.')
    end if

    ! first, QR factorize, if required
    ! status: this is not useful unless the triangularity of R is taken into
    ! account in the reduction to bidiagonal form. 
    !if(2*m*n**2+2*n**3 < 4*m*n**2-4*n**3/3) then
    if(.false.) then
      allocate(Q(m,n),A2(n,n))
      call qr0(A,Q,A2)
      deallocate(Q)
    else
      allocate(A2(m,n))
      A2 = A
    end if

    ! reduce A to bidiagonal form
    allocate(d(n),e(n-1))
    call bidiag(A2,d,e)
    deallocate(A2)

    ! construct the real symmetric tridiagonal matrix S (this will be slower than
    ! using the matrix K, below, but more stable with small singular values)
    allocate(d2(2*n),e2(2*n-1))
    d2 = 0.0_wp
    do i = 1,n
      s = abs(d(i))
      e2(2*i-1) = s
      if(i < n) then
        t = abs(e(i))
        e2(2*i) = t
      end if
    end do

    ! get the lowest nonnegative eigenvalues of S
    call evtri(n+1,n+nsig,d2,e2,sval)

    !! construct the real symmetric tridiagonal matrix K
    !allocate(d2(n),e2(n-1))
    !d2 = zero
    !do i = 1,n
    !  s = abs(d(i))
    !  d2(i) = d2(i) + s**2 ! diagonal element (a part of it)
    !  if(i < n) then
    !    t = abs(e(i))
    !    e2(i) = s*t        ! sub- and superdiagonals
    !    d2(i+1) = t**2     ! diagonal element (the other part)
    !  end if
    !end do

!    ! get the eigenvalues of K
!    call evtri(nsig,d2,e2,sval)
!
!    ! singular values
!    if(any(sval(1:nsig) < 0.0_wp)) then
!      write(*,*) 'Warning: A negative singular value obtained.'
!      write(*,*) sval(1:nsig)
!    end if
!    sval(1:nsig) = sqrt(abs(sval(1:nsig)))

    deallocate(d,e,d2,e2)
    return
  end subroutine svdlistr

subroutine rsvddcmpc(A,s,v)
    ! singular value decomposition of matrix A without left singular vector
    ! The output array v will contain the  right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    ! This is a dummy routine to maintain the same interface with linalg.f90
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    complex(WP), dimension(:,:), intent(out) :: v

    return
  end subroutine rsvddcmpc

subroutine rsvddcmpr(A,s,v)
    ! singular value decomposition of matrix A without left singular vector
    ! The output array v will contain the  right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    ! This is a dummy routine to maintain the same interface with linalg.f90
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    real(WP), dimension(:,:), intent(out) :: v

    return
  end subroutine rsvddcmpr

  subroutine svddcmpc(A,u,s,v)
    ! singular value decomposition of matrix A
    ! The output arrays u and v will contain the left and right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    ! This is a dummy subroutine, which does not really calculate anything.
    complex(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    complex(WP), dimension(:,:), intent(out) :: u,v

    s = zero
    u = zero
    v = zero

    return
  end subroutine svddcmpc

  subroutine svddcmpr(A,u,s,v)
    ! singular value decomposition of matrix A
    ! The output arrays u and v will contain the left and right singular
    ! vectors corresponding to the singular values given in the array s,
    ! in ascending order. The vectors are in the columns of the
    ! matrices.
    ! This is a dummy subroutine, which does not really calculate anything.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    real(WP), dimension(:,:), intent(out) :: u,v

    s = zero
    u = zero
    v = zero

    return
  end subroutine svddcmpr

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
      call fatal_error('Error in rlinsolvec: Zero diagonal element in R.')
    end if
    w(m) = v(m)/R(m,m)
    do j = m-1,1,-1
      if(abs(R(j,j)) <= beta/eps) then
        call fatal_error('Error in rlinsolvec: Zero diagonal element in R.')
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

  subroutine evtri(m1,m2,d,e,x,eps0)
    ! calculate the eigenvalues of a symmetric tridiagonal matrix T, of which
    ! diagonal elements are given in array d, and off-diagonal elements in array
    ! e.
    ! This returns the eigenvalues lambda[m1],...,lambda[m2]. The bisection
    ! method is applied instead of the QL algorithm. Reference: W. Barth, R. S.
    ! Martin and J. H. Wilkinson, Calculation of the Eigenvalues of a Symmetric
    ! Tridiagonal Matrix by the Method of Bisection, in J. H. Wilkinson and C.
    ! Reinsch (edit.) Linear Algebra, Springer-Verlag, 1971. Prepublished in
    ! Numer.  Math. 9, 386-393 (1967).
    integer, intent(in) :: m1,m2
    real(WP), intent(in), optional :: eps0
    real(WP), dimension(:), intent(in) :: d,e
    real(WP), dimension(:), intent(out) :: x

    integer :: n,i,z,a,k
    real(WP), dimension(:), allocatable :: c,b,b2,wu
    real(WP) :: h,xmin,xmax,eps2,eps1,q,x1,xu,x0

    if(m2 < m1) return
    if(m1 < 1) then
      call fatal_error('Error in evtri: m1 < 1.')
    end if
    n = size(d)
    if(size(x) < m2-m1+1 .or. size(e) < n-1) then
      call fatal_error('Error in evtri: Wrong dimensions.')
    end if
    if(m2 > n) then
      call fatal_error('Error in evtri: Too many eigenvalues requested.')
    end if

    ! eps1 is the error tolerated in the smalled eigenvalue.
    ! if eps1 == 0, then the machine precision will be used.
    if(present(eps0)) then
      eps1 = eps0
      if(eps1 < zero) then
        eps1 = zero
      end if
    else
      eps1 = zero
    end if

    allocate(c(n),b(n),b2(n),wu(m1:m2))
    c = d(:)  ! diagonal elements
    b(2:n) = e(1:n-1) ! sub- and superdiagonal elements
    b(1) = zero
    b2 = b**2

    ! find the interval [xmin,xmax] where the eigenvalues are contained, based
    ! on Gerschgorin's theorem
    xmin = c(n) - abs(b(n))
    xmax = c(n) + abs(b(n))
    do i = n-1,1,-1
      h = abs(b(i))+abs(b(i+1))
      if(c(i)+h > xmax) xmax = c(i)+h
      if(c(i)-h < xmin) xmin = c(i)-h
    end do

    ! get the maximum machine precision on the interval [xmin,xmax]
    eps2 = eps*max(abs(xmin),abs(xmax))
    ! eps1 is the preassigned tolerance of the calculated eigenvalues
    if(abs(eps1) <= zero) eps1 = eps2
    ! upper limit for the error of all eigenvalues
    eps2 = 0.5_wp*eps1+7.0_wp*eps2

    ! inner block
    x0 = xmax
    x(1:(m2-m1+1)) = xmax
    wu(m1:m2) = xmin
    !z = 0 ! total number of bisections
    ! loop for the k-th eigenvalue
    ! xu is the current _lower_ bound for the k-th eigenvalue, x0 is the upper bound
    do k = m2,m1,-1
      xu = xmin
      do i = k,m1,-1
        if(xu < wu(i)) then
          xu = wu(i)
          exit
        end if
      end do
      if(x0 > x(k-m1+1)) x0 = x(k-m1+1)
      ! bisection loop
      do while(x0-xu > 2.0_wp*eps*(abs(xu)+abs(x0))+eps1)
        x1 = (xu+x0)/2.0_wp
        !z = z+1
        ! Sturm sequence
        a = 0
        q = 1.0_wp
        do i = 1,n
          !if(abs(q) >= eps*abs(b(i))) then
          if(abs(q) >= beta) then
            q = c(i)-x1-b2(i)/q
          else
            q = c(i)-x1-abs(b(i))/eps
          end if
          if(q < zero) a=a+1
        end do
        if(a < k) then
          if(a < m1) then
            wu(m1) = x1
            xu = x1
          else 
            wu(a+1) = x1
            xu = x1
            if(x(a-m1+1) > x1) x(a-m1+1) = x1
          end if
        else
          x0 = x1
        end if
      end do
      x(k-m1+1) = (x0+xu)/2.0_wp
    end do
    ! end inner block

    deallocate(c,b,b2,wu)
    return
  end subroutine evtri

  function pythag(a,b) result(f)
    ! computes sqrt(a^2+b^2) without destructive underflow or overflow
    ! From Numerical Recipes.
    real(WP), intent(in) :: a,b
    real(WP) :: f,absa,absb
    absa = abs(a)
    absb = abs(b)
    if(absa > absb) then
      f = absa*sqrt(one+(absb/absa)**2)
    else
      if(absb < eps) then
        f = zero
      else
        f = absb*sqrt(one+(absa/absb)**2)
      end if
    end if
    return
  end function pythag

  subroutine bidiagc(A,d,e,P)
    ! Reduce a complex matrix A into bidiagonal form. A should be a mxn-matrix
    ! where m >= n (otherwise, replace A with A^H before calling this routine).
    ! The obtained diagonal elements are returned in d(1:n) and the
    ! superdiagonal elements in e(1:n-1). This makes use of the Householder
    ! transformations, as explained in Sec. 3.3. in Matrix Computations by G. H.
    ! Golub and C. F. van Loan. This routine was written from scratch, since I
    ! could not find a suitable code for complex matrices.
    ! If the optional array argument P is given, it will the contain the vectors
    ! in the Householder transformations in the form 1-2*x*x^H and 1-2*y*y^H.
    ! See below.
    complex(WP), dimension(:,:), intent(in) :: A
    complex(WP), dimension(:), intent(out) :: d,e
    complex(WP), dimension(:,:), intent(out), optional :: P
    complex(WP), dimension(:,:), allocatable :: A2
    integer :: m,n,k,i,j,l
    real(WP) :: mm,s,b,tol,h
    complex(WP) :: c
    complex(WP), dimension(:), allocatable :: x,y

    ! machine dependent tolerance parameter. See J.H. Wilkinson and C. Reinsch,
    ! Linear Algebra, p. 140, and Ref. [11] therein.
    tol = beta/eps

    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in bidiagc: m < n.')
    end if
    if(size(d) < n .or. size(e) < n-1) then
      call fatal_error('Error in bidiagc: Wrong dimensions.')
    end if
    if(present(P)) then
      if(size(P,1) < m .or. size(P,2) < n) then
        call fatal_error('Error in bidiagc: Wrong dimensions of P.')
      end if
    end if

    allocate(A2(m,n),x(m),y(m))
    A2 = A

    do k = 1,n
      mm = maxval(abs(A2(k:m,k)))
      if(mm > tol .and. k < m) then
        s = zero
        do i = k,m
          x(i) = A2(i,k)/mm
          s = s+abs(x(i))**2
        end do
        s = sqrt(s)
        h = abs(x(k))
        b = 1.0_wp/(s*(s+h))
        if(h > tol) then
          x(k) = x(k)+s*x(k)/h
        else
          x(k) = s
        end if
        do j = k,n
          c = dot_product(x(k:m),A2(k:m,j))
          c = b*c
          A2(k:m,j) = A2(k:m,j)-c*x(k:m)
        end do
        if(present(P)) then
          ! save the non-zero elements of x into the k'th column of P
          P(k:m,k) = b/2.0_wp*x(k:m)
        end if
      end if

      l = k+1
      if(l < n) then
        mm = maxval(abs(A2(k,l:n)))
        if(mm > tol) then
          s = zero
          do j = l,n
            y(j) = A2(k,j)/mm
            s = s+abs(y(j))**2
          end do
          s = sqrt(s)
          h = abs(y(l))
          b = 1.0_wp/(s*(s+h))
          if(h > tol) then
            y(l) = y(l)+s*y(l)/h
          else
            y(l) = s
          end if
          do i = k,m
            c = dot_product(y(l:n),A2(i,l:n))
            c = b*c
            A2(i,l:n) = A2(i,l:n)-c*y(l:n)
          end do
        end if
        if(present(P)) then
          ! save the non-zero elements of y into the k'th row of P
          P(k,l:n) = b/2.0_wp*y(l:n)
        end if
      end if
    end do

    do i = 1,n
      d(i)=A2(i,i)
    end do
    do i = 1,n-1
      e(i) = A2(i,i+1)
    end do

    deallocate(A2,x,y)
    return
  end subroutine bidiagc

  subroutine bidiagr(A,d,e,P)
    ! Reduce a real matrix A into bidiagonal form. A should be a mxn-matrix
    ! where m >= n (otherwise, replace A with A^H before calling this routine).
    ! The obtained diagonal elements are returned in d(1:n) and the
    ! superdiagonal elements in e(1:n-1). This makes use of the Householder
    ! transformations, as explained in Sec. 3.3. in Matrix Computations by G. H.
    ! Golub and C. F. van Loan. This routine was written from scratch, since I
    ! could not find a suitable code for complex matrices.
    ! If the optional array argument P is given, it will the contain the vectors
    ! in the Householder transformations in the form 1-2*x*x^H and 1-2*y*y^H.
    ! See below.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: d,e
    real(WP), dimension(:,:), intent(out), optional :: P
    real(WP), dimension(:,:), allocatable :: A2
    integer :: m,n,k,i,j,l
    real(WP) :: mm,s,b,tol,h
    real(WP) :: c
    real(WP), dimension(:), allocatable :: x,y

    ! machine dependent tolerance parameter. See J.H. Wilkinson and C. Reinsch,
    ! Linear Algebra, p. 140, and Ref. [11] therein.
    tol = beta/eps

    m = size(A,1)
    n = size(A,2)
    if(m < n) then
      call fatal_error('Error in bidiagr: m < n.')
    end if
    if(size(d) < n .or. size(e) < n-1) then
      call fatal_error('Error in bidiagr: Wrong dimensions.')
    end if
    if(present(P)) then
      if(size(P,1) < m .or. size(P,2) < n) then
        call fatal_error('Error in bidiagr: Wrong dimensions of P.')
      end if
    end if

    allocate(A2(m,n),x(m),y(m))
    A2 = A

    do k = 1,n
      mm = maxval(abs(A2(k:m,k)))
      if(mm > tol .and. k < m) then
        s = zero
        do i = k,m
          x(i) = A2(i,k)/mm
          s = s+abs(x(i))**2
        end do
        s = sqrt(s)
        h = abs(x(k))
        b = 1.0_wp/(s*(s+h))
        if(h > tol) then
          x(k) = x(k)+s*x(k)/h
        else
          x(k) = s
        end if
        do j = k,n
          c = dot_product(x(k:m),A2(k:m,j))
          c = b*c
          A2(k:m,j) = A2(k:m,j)-c*x(k:m)
        end do
        if(present(P)) then
          ! save the non-zero elements of x into the k'th column of P
          P(k:m,k) = b/2.0_wp*x(k:m)
        end if
      end if

      l = k+1
      if(l < n) then
        mm = maxval(abs(A2(k,l:n)))
        if(mm > tol) then
          s = zero
          do j = l,n
            y(j) = A2(k,j)/mm
            s = s+abs(y(j))**2
          end do
          s = sqrt(s)
          h = abs(y(l))
          b = 1.0_wp/(s*(s+h))
          if(h > tol) then
            y(l) = y(l)+s*y(l)/h
          else
            y(l) = s
          end if
          do i = k,m
            c = dot_product(y(l:n),A2(i,l:n))
            c = b*c
            A2(i,l:n) = A2(i,l:n)-c*y(l:n)
          end do
        end if
        if(present(P)) then
          ! save the non-zero elements of y into the k'th row of P
          P(k,l:n) = b/2.0_wp*y(l:n)
        end if
      end if
    end do

    do i = 1,n
      d(i)=A2(i,i)
    end do
    do i = 1,n-1
      e(i) = A2(i,i+1)
    end do

    deallocate(A2,x,y)
    return
  end subroutine bidiagr

  function eigval(A) result(x)
    ! Calculate the eigenvalues of a complex square matrix A, which is assumed to be
    ! Hermitian. This is just a dummy routine for compatibility purposes.
    complex(WP), dimension(:,:) :: A
    real(WP), dimension(size(A,1)) :: x
    x = zero
    return
  end function eigval

  function eigval2(A) result(x)
    ! Calculate the eigenvalues of a complex square matrix A, without assuming
    ! that it is Hermitian.
    ! This is a dummy subroutine which does not calculate anything.
    complex(WP), dimension(:,:) :: A
    complex(WP), dimension(size(A,1)) :: x
    x = zero
    return
  end function eigval2

  subroutine tri_solve_upper(R, X, trans)
    ! Solve op(R) * Y = X in place for upper-triangular R (trans = 'N' or 'T').
    real(WP), dimension(:,:), intent(in) :: R
    real(WP), dimension(:,:), intent(inout) :: X
    character(len=1), intent(in) :: trans
    integer :: n, k, i, j, col

    n = size(R, 1)
    k = size(X, 2)
    if(size(R, 2) /= n .or. size(X, 1) /= n) then
      call fatal_error('Error in tri_solve_upper: Dimension mismatch.')
    end if
    if(n == 0 .or. k == 0) return

    if(trans == 'T' .or. trans == 't') then
      do col = 1, k
        do i = 1, n
          do j = 1, i - 1
            X(i, col) = X(i, col) - R(j, i) * X(j, col)
          end do
          X(i, col) = X(i, col) / R(i, i)
        end do
      end do
    else
      do col = 1, k
        do i = n, 1, -1
          do j = i + 1, n
            X(i, col) = X(i, col) - R(i, j) * X(j, col)
          end do
          X(i, col) = X(i, col) / R(i, i)
        end do
      end do
    end if
  end subroutine tri_solve_upper

  subroutine chol_factor_spd(H, info)
    ! In-place upper Cholesky factorization H = U^T * U.
    real(WP), dimension(:,:), intent(inout) :: H
    integer, intent(out) :: info
    integer :: n, i, j
    real(WP) :: s

    n = size(H, 1)
    if(size(H, 2) /= n) then
      call fatal_error('Error in chol_factor_spd: Matrix must be square.')
    end if
    info = 0
    do j = 1, n
      s = H(j, j) - dot_product(H(1:j-1, j), H(1:j-1, j))
      if(s <= zero) then
        info = j
        return
      end if
      H(j, j) = sqrt(s)
      do i = j + 1, n
        H(j, i) = (H(j, i) - dot_product(H(1:j-1, j), H(1:j-1, i))) / H(j, j)
      end do
    end do
  end subroutine chol_factor_spd

  subroutine chol_solve_spd(U, X)
    ! Solve U^T * U * Y = X in place given upper Cholesky factor U.
    real(WP), dimension(:,:), intent(in) :: U
    real(WP), dimension(:,:), intent(inout) :: X
    call tri_solve_upper(U, X, 'T')
    call tri_solve_upper(U, X, 'N')
  end subroutine chol_solve_spd

  subroutine gemm_add(transa, transb, alpha, A, B, beta, C)
    ! Compute C = alpha * op(A) * op(B) + beta * C.
    character(len=1), intent(in) :: transa, transb
    real(WP), intent(in) :: alpha, beta
    real(WP), dimension(:,:), intent(in) :: A, B
    real(WP), dimension(:,:), intent(inout) :: C
    real(WP), dimension(:,:), allocatable :: tmp
    logical :: ta, tb

    ta = (transa == 'T' .or. transa == 't')
    tb = (transb == 'T' .or. transb == 't')
    allocate(tmp(size(C, 1), size(C, 2)))
    if(.not. ta .and. .not. tb) then
      tmp = matmul(A, B)
    else if(ta .and. .not. tb) then
      tmp = matmul(transpose(A), B)
    else if(.not. ta .and. tb) then
      tmp = matmul(A, transpose(B))
    else
      tmp = matmul(transpose(A), transpose(B))
    end if
    if(beta == zero) then
      C = alpha * tmp
    else
      C = alpha * tmp + beta * C
    end if
    deallocate(tmp)
  end subroutine gemm_add

  subroutine syrk_add(A, H)
    ! Update symmetric matrix H = H + A^T * A.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:,:), intent(inout) :: H
    H = H + matmul(transpose(A), A)
  end subroutine syrk_add

end module linalg
