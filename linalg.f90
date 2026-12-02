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
  public :: norm, qr0, dagger, idmat, svdlist, &
            colpivot, permute, invpermute, normalize, svddcmp, proj, proj2, &
            gramschmidt, eigval, diag, invmul, inv3x3, eigval2, rlinsolve, &
            pseudoinverse,inv2x2, rsvddcmp
 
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
      write(*,*) 'Error in qr0rr: n cannot be larger than m here.'
      stop
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      write(*,*) 'Error in qr0rr: Dimension mismatch in Q.'
      stop
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      write(*,*) 'Error in qr0rr: Dimension mismatch in R.'
      stop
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
    if(info < 0) then
      write(*,*) 'Error 1 in qr0rr: DGEQRF returned info = ',info
      stop
    end if
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    call DGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info < 0) then
      write(*,*) 'Error 2 in qr0rr: DGEQRF returned info = ',info
      stop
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
    if(info < 0) then
      write(*,*) 'Error in qr0rr: DORGQR returned info = ',info
      stop
    end if
    Q = A2(1:m,1:n)
    deallocate(A2,tau,work)
    return
  end subroutine qr0rr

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
      write(*,*) 'Error in qr0c: n cannot be larger than m here.'
      stop
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      write(*,*) 'Error in qr0c: Dimension mismatch in Q.'
      stop
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      write(*,*) 'Error in qr0c: Dimension mismatch in R.'
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    call ZGEQRF(m,n,A2,lda,tau,work,lwork,info)
    if(info < 0) then
      write(*,*) 'Error in qr0c: ZGEQRF returned info = ',info
      stop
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
    if(info < 0) then
      write(*,*) 'Error in qr0c: ZUNGQR returned info = ',info
      stop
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
      write(*,*) 'Error in qr0r: n cannot be larger than m here.'
      stop
    end if
    if(size(Q,1) /= m .or. size(Q,2) /= n) then
      write(*,*) 'Error in qr0r: Dimension mismatch in Q.'
      stop
    end if
    if(size(R,1) /= n .or. size(R,2) /= n) then
      write(*,*) 'Error in qr0r: Dimension mismatch in R.'
      stop
    end if
    Q = A
    do j = 1,n
      do i = 1,j-1
        Q(:,j) = Q(:,j) - projr(Q(:,i),Q(:,j))
      end do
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
      write(*,*) 'Error in svd: Wrong dimensions of u.'
      stop
    end if
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      write(*,*) 'Error in svd: Wrong dimensions of v.'
      stop
    end if
    if(size(s) /= nb) then
      write(*,*) 'Error in svd: Wrong dimension of s.'
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))

    ! calculate the decomposition
    call ZGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      write(*,*) 'Error in svd. ZGESVD returns info = ',info
      stop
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
      write(*,*) 'Error in svd: Wrong dimensions of v.'
      stop
    end if
    if(size(s) /= nb) then
      write(*,*) 'Error in svd: Wrong dimension of s.'
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))

    ! calculate the decomposition
    call ZGESVD('N','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      write(*,*) 'Error in svd. ZGESVD returns info = ',info
      stop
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
    
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      write(*,*) 'Error in svd: Wrong dimensions of v.'
      stop
    end if
    if(size(s) /= nb) then
      write(*,*) 'Error in svd: Wrong dimension of s.'
      stop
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
    allocate(sig(nb),ix(nb))

    ! determine the optimal size of the work array
    allocate(work(1))
    lwork = -1
    call DGESVD('N','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,info)
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    ! calculate the decomposition
    call DGESVD('N','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,info)
    if(info /= 0) then
      write(*,*) 'Error in svd. DGESVD returns info = ',info
      stop
    end if

    ! output
    call sort(nb,sig,s,ix)
    do i = 1,nb
      v(:,i) = vt(ix(i),:)
    end do

    deallocate(work,A2,u2,vt,sig,ix)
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
      write(*,*) 'Error in svd: Wrong dimensions of u.'
      stop
    end if
    if(size(v,1) /= n .or. size(v,2) /= nb) then
      write(*,*) 'Error in svd: Wrong dimensions of v.'
      stop
    end if
    if(size(s) /= nb) then
      write(*,*) 'Error in svd: Wrong dimension of s.'
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    ! calculate the decomposition
    call DGESVD('S','S',m,n,A2,lda,sig,u2,ldu,vt,ldvt,work,lwork,info)
    if(info /= 0) then
      write(*,*) 'Error in svd. DGESVD returns info = ',info
      stop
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
      write(*,*) 'Error in svdlist: Output array s too small.'
      write(*,*) 'size(s) nsig',size(s),nsig
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    ! get the singular values
    call ZGESVD('N','N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,RWORK,info)
    if(info /= 0) then
      write(*,*) 'Error in svdlistc. ZGESVD returns info = ',info
      stop
    end if
    ! sort 
    call sort(nb,sig,sig2,ix)
    ! sig is an array of singular values in descending order
    s(1:nsig) = sig2(1:nsig)
    deallocate(work,rwork,A2,sig,sig2,ix)
    return
  end subroutine svdlistc

  subroutine svdlistr(A,s,ns)
    ! singular value list of matrix A
    ! A new version that does not use NAG. Instead, it uses the LAPACK
    ! routine ZGESVD.
    real(WP), dimension(:,:), intent(in) :: A
    real(WP), dimension(:), intent(out) :: s
    integer, intent(in), optional :: ns
    integer :: nb,nf,nsig
    integer(LAPACK_INT) :: m,n,info,lda,lwork,ldu,ldvt
    real(WP), dimension(1,1) :: u,vt ! dummy arrays
    real(WP), dimension(:), allocatable :: work
    real(WP), dimension(:), allocatable :: sig,sig2
    real(WP), dimension(:,:), allocatable :: A2
    integer, dimension(:), allocatable :: ix
    ! LAPACK routine
    external :: DGESVD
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
      write(*,*) 'Error in svdlist: Output array s too small.'
      write(*,*) 'size(s) nsig',size(s),nsig
      stop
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

    allocate(sig(nb),sig2(nb),ix(nb))
    ! determine the optimal size of the work array
    allocate(work(1))
    ldu = 1
    ldvt = 1
    lwork = -1
    call DGESVD('N','N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,info)
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    ! get the singular values
    call DGESVD('N','N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,info)
    if(info /= 0) then
      write(*,*) 'Error in svdlistr. DGESVD returns info = ',info
      stop
    end if
    ! sort 
    call sort(nb,sig,sig2,ix)
    ! sig is an array of singular values in descending order
    s(1:nsig) = sig2(1:nsig)
    deallocate(work,A2,sig,sig2,ix)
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
      write(*,*) 'Error in svdlist: Output array s too small.'
      write(*,*) 'size(s) nsig',size(s),nsig
      stop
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
    lwork = nint(real(work(1)))
    deallocate(work)
    allocate(work(lwork))
    ! get the singular values
    call ZGESDD('N',m,n,A2,lda,sig,u,ldu,vt,ldvt,work,lwork,rwork,iwork,info)
    if(info /= 0) then
      write(*,*) 'Error in svdlist3. ZGESDD returns info = ',info
      stop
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
      write(*,*) 'Error in proj: Input vectors have different lengths.'
      stop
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
      write(*,*) 'Error in rlinsolve: Dimension mismatch.'
      stop
    end if
    w(m) = v(m)/R(m,m)
    do j = m-1,1,-1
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
      write(*,*) 'Error in rlinsolve: Dimension mismatch.'
      stop
    end if
    w(m) = v(m)/R(m,m)
    do j = m-1,1,-1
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
      write(*,*) 'Error in eigval: A is not a square matrix.'
      stop
    end if
    lwork = 2*n
    allocate(work(lwork),rwork(max(1,3*n-2)))
    A2 = A
    call ZHEEV('N','U',n,A2,n,x,work,lwork,rwork,info)
    if(info /= 0) then
      write(*,*) 'Error in eigval. ZHEEV returns info = ',info
      stop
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
      write(*,*) 'Error in eigval2: A is not a square matrix.'
      stop
    end if
    lwork = 3*n
    allocate(work(lwork),rwork(2*n))
    A2 = A
    lda = 1
    call ZGEEV('N','N',n,A2,n,x,vl,lda,vr,lda,work,lwork,rwork,info)
    if(info /= 0) then
      write(*,*) 'Error in eigval. ZGEEV returns info = ',info
      stop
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
      write(*,*) 'Error in inv3x3: The matrix is singular.'
      stop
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
      write(*,*) 'Error in inv2x2: The matrix is singular.'
      stop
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
      write(*,*) 'Error in invmul. Wrong dimensions.'
      stop
    end if
    allocate(ipiv(n))
    D = A
    C = B
    call ZGESV(n,n,D,n,ipiv,C,n,info)
    if(info /= 0) then
      write(*,*) 'Error in invmul: ZGESV returns info = ',info
      stop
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

end module linalg
