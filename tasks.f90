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


module tasks

use params
!$ use omp_lib
implicit none
public
private :: refine_minimum, grow_scan_chunk, scan_chunk_t

type :: scan_chunk_t
  integer :: n = 0
  real(WP), dimension(:), allocatable :: lam
  real(WP), dimension(:,:), allocatable :: sigs
end type scan_chunk_t

integer, dimension(20), private :: isav
real(WP), dimension(20), private :: rsav
logical, dimension(20), private :: lsav
character(len=100), dimension(20), private :: csav
real(WP), dimension(6), private :: pcom,xicom
integer, private :: ncom

contains

subroutine task1(ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf,rc, &
    nsig,bisec,nbi,sig0,ouf2,nr,rtol,atol,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)
  ! This routine can be called from the main routine. It searches for
  ! the eigenvalues of the Laplace operator on a hyperbolic surface
  ! given by MW - Fenchel-Nielsen parameters.

  use params
  use surface, only : init, init_general, getrelsingval
  use util, only : free_memory
  implicit none
  integer, parameter :: nsmax = 64 ! max number of singular values given

  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nsig, nbi, nr
  real(WP), intent(in) :: lam0,lam1,dlam1,dlam2,rc,sig0,rtol,atol
  character(len=*), intent(in) :: ouf,ouf2
  logical, intent(in) :: bisec,tans
  integer, intent(in), optional :: genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  real(WP) :: x1,x2,x3,y1,y2,y3,dlam,lam,dchunk,c_lo,c_hi
  real(WP), dimension(nsmax) :: cur_sigs,tmp_sigs
  real(WP), dimension(:), allocatable :: all_lam,cand_lam
  real(WP), dimension(:,:), allocatable :: all_sigs,cand_sigs
  integer, dimension(:), allocatable :: cand_idx
  type(scan_chunk_t), dimension(:), allocatable :: chunks
  character(len=100) :: fm1,fm2
  character(len=200) :: iomsg_buf
  integer :: i,j,ns,ic,jc,np,cap,ntot,offset,nchunks,nthreads,ncand,iovar
  logical :: have_sigs

  !write(*,*) 'precision = ',prec
  !write(*,*) 'epsilon   = ',eps
  !write(*,*) 'tiny   = ',beta
  !write(*,*) 'huge   = ',inf

  if(dlam1 <= zero .or. lam1 < lam0 .or. dlam2 < zero) then
    call fatal_error('Error in task1: Invalid lambda range or step parameters.')
  end if
  ns = nsig
  if(nsig < 1) then
    ns = 1
  else if(nsig > nsmax) then
    ns = nsmax
  end if
  ! output formats
  if(prec < 10) then
    write(fm1,10) prec+10,prec
    if(ns < 9) then
      write(fm2,11) ns+1,prec+10,prec
    else
      write(fm2,12) ns+1,prec+10,prec
    end if
   else
    write(fm1,13) prec+10,prec
    if(ns < 9) then
      write(fm2,14) ns+1,prec+10,prec
    else
      write(fm2,15) ns+1,prec+10,prec
    end if
   end if
10 format('(2G',I2,'.',I1,')')
11 format('(',I1,'G',I2,'.',I1,')')
12 format('(',I2,'G',I2,'.',I1,')')
13 format('(2G',I2,'.',I2,')')
14 format('(',I1,'G',I2,'.',I2,')')
15 format('(',I2,'G',I2,'.',I2,')')

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  !----------------------------------------------------------------!
  ! Compute the smallest singular value for various values of the           !
  ! eigenvalue lambda using dynamic OpenMP chunk scheduling.       !
  !----------------------------------------------------------------!

  nthreads = 1
  !$ nthreads = omp_get_max_threads()
  if(nthreads <= 1 .or. lam1 - lam0 <= two * dlam1) then
    nchunks = 1
  else
    nchunks = min(64, max(4 * nthreads, ceiling(lam1 - lam0)))
    nchunks = min(nchunks, max(1, int((lam1 - lam0) / (two * dlam1))))
  end if
  allocate(chunks(nchunks))
  dchunk = (lam1 - lam0) / real(nchunks, wp)

!$omp parallel do default(shared) private(ic, c_lo, c_hi, cap, np, lam, dlam, cur_sigs) schedule(dynamic, 1)
  do ic = 1, nchunks
    c_lo = lam0 + real(ic - 1, wp) * dchunk
    if(ic == nchunks) then
      c_hi = lam1
    else
      c_hi = lam0 + real(ic, wp) * dchunk
    end if
    cap = max(8, ceiling((c_hi - c_lo) / dlam1) + 4)
    allocate(chunks(ic)%lam(cap), chunks(ic)%sigs(ns, cap))
    np = 0
    lam = c_lo
    do while((ic == nchunks .and. lam <= c_hi) .or. (ic < nchunks .and. lam < c_hi))
      call getrelsingval(lam, cur_sigs(1:ns))
      call free_memory
      np = np + 1
      if(np > cap) call grow_scan_chunk(chunks(ic), cap)
      chunks(ic)%lam(np) = lam
      chunks(ic)%sigs(1:ns, np) = cur_sigs(1:ns)
      dlam = max(dlam1, sqrt(lam + one) * cur_sigs(1) * dlam2)
      lam = lam + dlam
    end do
    chunks(ic)%n = np
  end do
!$omp end parallel do

  ntot = 0
  do ic = 1, nchunks
    ntot = ntot + chunks(ic)%n
  end do
  allocate(all_lam(ntot), all_sigs(ns, ntot))
  offset = 0
  do ic = 1, nchunks
    np = chunks(ic)%n
    if(np > 0) then
      all_lam(offset+1:offset+np) = chunks(ic)%lam(1:np)
      all_sigs(1:ns, offset+1:offset+np) = chunks(ic)%sigs(1:ns, 1:np)
      offset = offset + np
    end if
    if(allocated(chunks(ic)%lam)) deallocate(chunks(ic)%lam)
    if(allocated(chunks(ic)%sigs)) deallocate(chunks(ic)%sigs)
  end do
  deallocate(chunks)

  open(99,file=ouf,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task1: Cannot open ' // trim(ouf) // ': ' // trim(iomsg_buf))
  end if
  do i = 1, ntot
    write(*,fm1) all_lam(i), all_sigs(1, i)
    write(99,fm2) all_lam(i), all_sigs(1:ns, i)
  end do
  close(99)

  ! search for eigenvalues, if requested
  if(bisec) then
    ncand = 0
    do i = 2, ntot - 1
      if(all_sigs(1, i) < sig0 .and. all_sigs(1, i) < all_sigs(1, i-1) .and. &
         all_sigs(1, i) < all_sigs(1, i+1)) then
        ncand = ncand + 1
      end if
    end do
    allocate(cand_idx(ncand), cand_lam(ncand), cand_sigs(ns, ncand))
    jc = 0
    do i = 2, ntot - 1
      if(all_sigs(1, i) < sig0 .and. all_sigs(1, i) < all_sigs(1, i-1) .and. &
         all_sigs(1, i) < all_sigs(1, i+1)) then
        jc = jc + 1
        cand_idx(jc) = i
      end if
    end do

!$omp parallel do default(shared) private(jc, i, x1, x2, x3, y1, y2, y3, lam, tmp_sigs, have_sigs) schedule(dynamic, 1)
    do jc = 1, ncand
      i = cand_idx(jc)
      x1 = all_lam(i-1)
      x2 = all_lam(i)
      x3 = all_lam(i+1)
      y1 = all_sigs(1, i-1)
      y2 = all_sigs(1, i)
      y3 = all_sigs(1, i+1)
      have_sigs = .false.
      call refine_minimum(x1, x2, x3, y1, y2, y3, nbi, ns, lam, tmp_sigs(1:ns), have_sigs, .false., fm1)
      cand_lam(jc) = lam
      cand_sigs(1:ns, jc) = tmp_sigs(1:ns)
    end do
!$omp end parallel do

    open(99,file=ouf2,status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in task1: Cannot open ' // trim(ouf2) // ': ' // trim(iomsg_buf))
    end if
    do j = 1, ncand
      write(*,'(A,I3,A1)',advance='no') 'Estimated eigenvalue n:o',j,':'
      write(*,fm1) cand_lam(j), cand_sigs(1, j)
      write(99,fm2) cand_lam(j), cand_sigs(1:ns, j)
    end do
    close(99)
    deallocate(cand_idx, cand_lam, cand_sigs)
  end if
  deallocate(all_lam, all_sigs)
  return
end subroutine task1



subroutine task2(infile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig,ouf4,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)

  !-----------------------------------------------------------------------------!
  ! This task  writes the eigenvectors obtained                                 !
  ! These vectors give the coefficients for each mode when the eigenfunction is !
  ! expanded in them, and optionally writes a posteriori error estimates (ouf4).!
  !-----------------------------------------------------------------------------!

  use params
  use surface, only : init, init_general, writeevec
  implicit none

  character(len=*) :: infile
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,sig0
  logical, intent(in) :: tans
  integer, intent(in) :: nsig
  character(len=*), intent(in), optional :: ouf4
  integer, intent(in), optional :: genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  real(WP), dimension(:), allocatable :: lams
  real(WP), dimension(:,:), allocatable :: err_all
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar,iu_out
  character(len=8) :: ouf
  character(len=100) :: fm2
  character(len=200) :: iomsg_buf
  
  ! read the eigenvalues from the given file
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task2: Cannot open ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  nlam = 0
  do
    read(99,*,iostat=iovar,iomsg=iomsg_buf)
    if(iovar < 0) exit
    if(iovar > 0) then
      close(99)
      call fatal_error('Error in task2: Failed scanning ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
    nlam = nlam+1
  end do
  close(99)
  if(nlam <= 0) then
    call fatal_error('Error in task2: No eigenvalues found in ' // trim(infile) // '.')
  end if
  allocate(lams(nlam))
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task2: Cannot reopen ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    read(99,*,iostat=iovar,iomsg=iomsg_buf) lams(ilam)
    if(iovar /= 0) then
      close(99)
      call fatal_error('Error in task2: Failed reading eigenvalue from ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
  end do
  close(99)

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  do ilam = 1, nlam
    write(*,*) 'lambda = ', lams(ilam)
  end do

  if(present(ouf4)) then
    allocate(err_all(nsig, nlam))
  end if

!$omp parallel do default(shared) private(ilam, lam, ouf, iu_out, iovar, iomsg_buf) schedule(dynamic, 1)
  do ilam = 1,nlam
    lam = lams(ilam)
    write(ouf,'("v.",I4.4)') ilam
    open(newunit=iu_out,file=ouf,status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in task2: Cannot open ' // trim(ouf) // ': ' // trim(iomsg_buf))
    end if
    if(present(ouf4)) then
      call writeevec(lam,sig0,nsig,iu_out,err_out=err_all(:, ilam))
    else
      call writeevec(lam,sig0,nsig,iu_out)
    end if
    close(iu_out)
  end do
!$omp end parallel do

  if(present(ouf4)) then
    if(prec < 10) then
      if(nsig < 9) then
        write(fm2,11) nsig+1,prec+10,prec
      else
        write(fm2,12) nsig+1,prec+10,prec
      end if
    else
      if(nsig < 9) then
        write(fm2,14) nsig+1,prec+10,prec
      else
        write(fm2,15) nsig+1,prec+10,prec
      end if
    end if
11  format('(',I1,'G',I2,'.',I1,')')
12  format('(',I2,'G',I2,'.',I1,')')
14  format('(',I1,'G',I2,'.',I2,')')
15  format('(',I2,'G',I2,'.',I2,')')

    open(99,file=ouf4,status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in task2: Cannot open ' // trim(ouf4) // ': ' // trim(iomsg_buf))
    end if
    do ilam = 1, nlam
      write(99,fm2) lams(ilam), err_all(:, ilam)
    end do
    close(99)
    deallocate(err_all)
  end if
  deallocate(lams)

  return
end subroutine task2



subroutine task3(ell1,ell2,ell3,t1,t2,t3,dlam,N,nb1,rc, &
    nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)

  ! this routine takes previously calculated eigenvalues, and tries to refine
  ! them.

  use params
  use surface, only : init, init_general, getrelsingval
  implicit none

  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: nsig, N, nb1, nr, nbi
  character(len=*), intent(in) :: ouf2,ouf3
  real(WP), intent(in) :: rc,rtol,atol,dlam
  logical, intent(in) :: tans
  integer, intent(in), optional :: genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  real(WP), dimension(:), allocatable :: lams
  integer :: ilam,i0,nlam,iovar
  real(WP) :: x1,x2,x3,y1,y2,y3,lam
  real(WP), dimension(nsig) :: sigs
  real(WP), dimension(:,:), allocatable :: s0,out_sigs
  real(WP), dimension(:), allocatable :: out_lam
  logical, dimension(:), allocatable :: refined
  character(len=100) :: fm1,fm2,my_ouf3,my_ouf2
  character(len=200) :: iomsg_buf
  integer :: i
  logical :: have_sigs
  integer :: my_nlam,nlam1,nlam2,ilam2
  integer :: ierr,my_id,nthreads
  character(len=3) :: cid

  if(nsig < 1 .or. dlam <= zero .or. nbi < 1) then
    call fatal_error('Error in task3: Invalid nsig, dlam, or nbi.')
  end if
  my_id=0
  nthreads=1
  ! output formats
  if(prec < 10) then
    write(fm1,10) prec+10,prec
    if(nsig < 9) then
      write(fm2,11) nsig+1,prec+10,prec
    else
      write(fm2,12) nsig+1,prec+10,prec
    end if
   else
    write(fm1,13) prec+10,prec
    if(nsig < 9) then
      write(fm2,14) nsig+1,prec+10,prec
    else
      write(fm2,15) nsig+1,prec+10,prec
    end if
   end if
10 format('(2G',I2,'.',I1,')')
11 format('(',I1,'G',I2,'.',I1,')')
12 format('(',I2,'G',I2,'.',I1,')')
13 format('(2G',I2,'.',I2,')')
14 format('(',I1,'G',I2,'.',I2,')')
15 format('(',I2,'G',I2,'.',I2,')')
  
  ! read the eigenvalues from the given file
  ! first, get the names of the eigenvalue files (input = my_ouf2 /output = my_ouf3)
  write(cid,'(I3.3)') my_id
  my_ouf2 = trim(ouf2) // '.' // cid
  my_ouf3 = trim(ouf3) // '.' // cid
  open(99,file=my_ouf2,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task3: Cannot open ' // trim(my_ouf2) // ': ' // trim(iomsg_buf))
  end if
  nlam = 0
  do
    read(99,*,iostat=iovar,iomsg=iomsg_buf)
    if(iovar < 0) exit
    if(iovar > 0) then
      close(99)
      call fatal_error('Error in task3: Failed scanning ' // trim(my_ouf2) // ': ' // trim(iomsg_buf))
    end if
    nlam = nlam+1
  end do
  close(99)
  if(nlam <= 0) then
    call fatal_error('Error in task3: No eigenvalues found in ' // trim(my_ouf2) // '.')
  end if
  allocate(lams(nlam))
  allocate(s0(3*nlam,nsig+1))
  s0 = zero
  open(99,file=my_ouf2,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task3: Cannot reopen ' // trim(my_ouf2) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    read(99,*,iostat=iovar,iomsg=iomsg_buf) lam
    if(iovar /= 0) then
      close(99)
      call fatal_error('Error in task3: Failed reading data from ' // trim(my_ouf2) // ': ' // trim(iomsg_buf))
    end if
    s0(3*ilam-1,1) = lam
    s0(3*ilam-2,1) = lam-dlam
    s0(3*ilam,1)   = lam+dlam
  end do
  close(99)
  write(*,*) 'Thread ',my_id,' original eigenvalues:'
  do ilam = 1,nlam
    write(*,'(G20.10)') s0(3*ilam-1,1)
  end do

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  allocate(out_lam(nlam), out_sigs(nsig, nlam), refined(nlam))
  write(*,*) 'Improving the eigenvalues...'

!$omp parallel do default(shared) private(i, x1, x2, x3, y1, y2, y3, lam, sigs, have_sigs) schedule(dynamic, 1)
  do i = 1,nlam
    call getrelsingval(s0(3*i-2,1),s0(3*i-2,2:))
    call getrelsingval(s0(3*i-1,1),s0(3*i-1,2:))
    call getrelsingval(s0(3*i,1),s0(3*i,2:))
    if(s0(3*i-1,2) < s0(3*i-2,2) .and. s0(3*i-1,2) < s0(3*i,2)) then
      x1 = s0(3*i-2,1)
      x2 = s0(3*i-1,1)
      x3 = s0(3*i,1)
      y1 = s0(3*i-2,2)
      y2 = s0(3*i-1,2)
      y3 = s0(3*i,2)
      sigs(1:nsig) = s0(3*i-1,2:nsig+1)
      have_sigs = .true.
      call refine_minimum(x1, x2, x3, y1, y2, y3, nbi, nsig, lam, sigs(1:nsig), have_sigs, .false., fm1)
      refined(i) = .true.
      out_lam(i) = lam
      out_sigs(1:nsig, i) = sigs(1:nsig)
    else
      refined(i) = .false.
      out_lam(i) = s0(3*i-1, 1)
      out_sigs(1:nsig, i) = s0(3*i-1, 2:2+nsig-1)
    end if
  end do
!$omp end parallel do

  ! refine the previous eigenvalues
  open(99,file=my_ouf3,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task3: Cannot open ' // trim(my_ouf3) // ': ' // trim(iomsg_buf))
  end if
  do i = 1, nlam
    if(refined(i)) then
      write(*,'(A,I3,A1)',advance='no') 'Estimated eigenvalue n:o',i,':'
      write(*,fm1) out_lam(i), out_sigs(1, i)
    else
      write(*,*) 'Could not refine eigenvalue n:o',i
    end if
    write(99,fm2) out_lam(i), out_sigs(1:nsig, i)
  end do
  close(99)
  deallocate(s0, lams, out_lam, out_sigs, refined)

  return
end subroutine task3


subroutine task4(infile,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig,ilam0,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !This gives an error estimate for a given list of eigenvalues!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use params
  use surface, only : init, init_general, compute_error
  implicit none

  character(len=*) :: infile
  character(len=*), intent(in) :: ouf4
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,sig0
  logical, intent(in) :: tans
  integer, intent(in) :: nsig
  integer, intent(in), optional :: ilam0, genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr
  
  integer :: ierr,my_id,nthreads
  character(len=100) :: fm1,fm2

  real(WP), dimension(:), allocatable :: lams
  real(WP), dimension(:,:), allocatable :: err_all
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar,iu_out
  character(len=8) :: ouf
  character(len=200) :: iomsg_buf
  
   my_id=0
  nthreads=1
  ! output formats
  if(prec < 10) then
    write(fm1,10) prec+10,prec
    if(nsig < 9) then
      write(fm2,11) nsig+1,prec+10,prec
    else
      write(fm2,12) nsig+1,prec+10,prec
    end if
   else
    write(fm1,13) prec+10,prec
    if(nsig < 9) then
      write(fm2,14) nsig+1,prec+10,prec
    else
      write(fm2,15) nsig+1,prec+10,prec
    end if
   end if
10 format('(2G',I2,'.',I1,')')
11 format('(',I1,'G',I2,'.',I1,')')
12 format('(',I2,'G',I2,'.',I1,')')
13 format('(2G',I2,'.',I2,')')
14 format('(',I1,'G',I2,'.',I2,')')
15 format('(',I2,'G',I2,'.',I2,')')
 
  ! read the eigenvalues from the given file
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task4: Cannot open ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  nlam = 0
  do
    read(99,*,iostat=iovar,iomsg=iomsg_buf)
    if(iovar < 0) exit
    if(iovar > 0) then
      close(99)
      call fatal_error('Error in task4: Failed scanning ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
    nlam = nlam+1
  end do
  close(99)
  if(nlam <= 0) then
    call fatal_error('Error in task4: No eigenvalues found in ' // trim(infile) // '.')
  end if
  allocate(lams(nlam))
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task4: Cannot reopen ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    read(99,*,iostat=iovar,iomsg=iomsg_buf) lams(ilam)
    if(iovar /= 0) then
      close(99)
      call fatal_error('Error in task4: Failed reading eigenvalue from ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
  end do
  close(99)

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  i0 = 0
  if(present(ilam0)) then
    i0 = ilam0-1
  end if
  allocate(err_all(nsig, nlam))

!$omp parallel do default(shared) private(ilam) schedule(dynamic, 1)
  do ilam = 1, nlam
    call compute_error(lams(ilam), nsig, err_all(:, ilam))
  end do
!$omp end parallel do

  open(99,file=ouf4,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task4: Cannot open ' // trim(ouf4) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    write(99,fm2) lams(ilam), err_all(:, ilam)
  end do
  close(99)
  deallocate(lams, err_all)
  return
end subroutine task4


subroutine task5(infile,dataoutfile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nsig,nr, &
  rtol,atol,dl,sig0,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)

  !--------------------------------------------------------------!
  ! This routine can be called from the main routine. It takes a !
  ! set of eigenvalues as input and calculates the corresponding !
  ! eigenfunctions at grid-points defined by dl. The eigenvectors !
  ! are real and normalized. The input parameters are a          !
  ! subset of those given to task1. Normally this routine is     !
  ! called after running task1, task3 or task4. 
  !--------------------------------------------------------------!

  use params
  use surface, only : init, init_general, plot
  implicit none

  character(len=*) :: infile, dataoutfile
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: nsig, N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,dl,sig0
  logical, intent(in) :: tans
  integer, intent(in), optional :: genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  real(WP), dimension(:), allocatable :: lams
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar
  character(len=13) :: ouf
  character(len=200) :: iomsg_buf
  
  ! read the eigenvalues from the given file
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task5: Cannot open ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  nlam = 0
  do
    read(99,*,iostat=iovar,iomsg=iomsg_buf)
    if(iovar < 0) exit
    if(iovar > 0) then
      close(99)
      call fatal_error('Error in task5: Failed scanning ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
    nlam = nlam+1
  end do
  close(99)
  if(nlam <= 0) then
    call fatal_error('Error in task5: No eigenvalues found in ' // trim(infile) // '.')
  end if
  allocate(lams(nlam))
  open(99,file=infile,status='old',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task5: Cannot reopen ' // trim(infile) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    read(99,*,iostat=iovar,iomsg=iomsg_buf) lams(ilam)
    if(iovar /= 0) then
      close(99)
      call fatal_error('Error in task5: Failed reading eigenvalue from ' // trim(infile) // ': ' // trim(iomsg_buf))
    end if
  end do
  close(99)

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  open(98,file=dataoutfile,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task5: Cannot open ' // trim(dataoutfile) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
     lam = lams(ilam)
     write(*,*) 'lambda = ',lam,'file-extension = ',ilam
     write(ouf,'("psi.",I4.4)') ilam
     open(99,file=ouf,status='unknown',iostat=iovar,iomsg=iomsg_buf)
     if(iovar /= 0) then
       close(98)
       call fatal_error('Error in task5: Cannot open ' // trim(ouf) // ': ' // trim(iomsg_buf))
     end if
      ! plot the eigenfunctions into a file
      call plot(lam,nsig,99,dl,sig0)
      !say which file corresponds to which eigenvalue
      write(98,*) ouf, lam
     close(99)
   end do
   close(98)
  return
end subroutine task5


subroutine refine_minimum(x1, x2, x3, y1, y2, y3, nbi, ns, lam_best, sigs_best, have_sigs, verbose, fm1)
  ! Refine a bracketed local minimum x1 < x2 < x3 (y2 < y1, y3) by safeguarded
  ! parabolic interpolation (Brent's method) on f(lam) = sigma_1(lam)^2.
  use params
  use util, only : brent_min_step, free_memory
  use surface, only : getrelsingval
  real(WP), intent(in) :: x1, x2, x3, y1, y2, y3
  integer, intent(in) :: nbi, ns
  real(WP), intent(out) :: lam_best
  real(WP), dimension(ns), intent(inout) :: sigs_best
  logical, intent(inout) :: have_sigs
  logical, intent(in) :: verbose
  character(len=*), intent(in) :: fm1

  real(WP) :: a, b, x, fx, w, fw, v, fv, d_step, e_step, tol1, u, fu, f1, f3
  real(WP) :: cur_sigs(ns)
  logical :: converged
  integer :: it

  a = x1
  b = x3
  x = x2
  fx = y2 * y2
  f1 = y1 * y1
  f3 = y3 * y3
  if(f1 <= f3) then
    w = x1; fw = f1
    v = x3; fv = f3
  else
    w = x3; fw = f3
    v = x1; fv = f1
  end if
  e_step = two * (b - a)
  d_step = b - a

  do it = 1, nbi
    tol1 = 4.0_wp * eps * max(one, abs(x))
    call brent_min_step(a, b, x, fx, w, fw, v, fv, d_step, e_step, tol1, u, converged)
    if(converged) then
      if(verbose) then
        write(*,'(2A,I3,A)') 'Algorithm reached the highest possible ', &
          'precision after ', it, ' iterations.'
      end if
      exit
    end if

    call getrelsingval(u, cur_sigs)
    call free_memory
    fu = cur_sigs(1) * cur_sigs(1)
    if(verbose) write(*, fm1) u, cur_sigs(1)

    if(fu <= fx) then
      if(u < x) then
        b = x
      else
        a = x
      end if
      v = w; fv = fw
      w = x; fw = fx
      x = u; fx = fu
      sigs_best = cur_sigs
      have_sigs = .true.
    else
      if(u < x) then
        a = u
      else
        b = u
      end if
      if(fu <= fw .or. w == x) then
        v = w; fv = fw
        w = u; fw = fu
      else if(fu <= fv .or. v == x .or. v == w) then
        v = u; fv = fu
      end if
    end if
  end do

  if(.not. have_sigs) then
    call getrelsingval(x, sigs_best)
    call free_memory
    have_sigs = .true.
  end if
  lam_best = x
  return
end subroutine refine_minimum

subroutine grow_scan_chunk(chunk, cap)
  ! Double the capacity of a scan chunk buffer if adaptive scan exceeds estimate.
  type(scan_chunk_t), intent(inout) :: chunk
  integer, intent(inout) :: cap
  real(WP), dimension(:), allocatable :: new_lam
  real(WP), dimension(:,:), allocatable :: new_sigs
  integer :: new_cap, ns

  ns = size(chunk%sigs, 1)
  new_cap = 2 * cap
  allocate(new_lam(new_cap), new_sigs(ns, new_cap))
  new_lam(1:cap) = chunk%lam(1:cap)
  new_sigs(:, 1:cap) = chunk%sigs(:, 1:cap)
  call move_alloc(new_lam, chunk%lam)
  call move_alloc(new_sigs, chunk%sigs)
  cap = new_cap
  return
end subroutine grow_scan_chunk

end module tasks
