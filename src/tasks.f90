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

use, intrinsic :: iso_fortran_env, only : error_unit
use params
!$ use omp_lib
implicit none
public
private :: refine_minimum, grow_scan_chunk, scan_chunk_t, &
           resolve_eig_input, read_eigenvalues_file, read_spectrum_file, &
           count_line_tokens, write_col_header, write_error_estimates_file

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
    nsig,bisec,nbi,sig0,ouf2,nr,rtol,atol,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode,ncand_out)
  ! This routine can be called from the main routine. It searches for
  ! the eigenvalues of the Laplace operator on a hyperbolic surface
  ! given by MW - Fenchel-Nielsen parameters.

  use params
  use surface, only : init, init_general, getrelsingval, count_cluster_multiplicity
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
  integer, intent(out), optional :: ncand_out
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
  real(WP) :: weyl_est
  integer :: i,j,k,ns,ic,jc,np,cap,ntot,offset,nchunks,nthreads,ncand,iovar,g_eff,mult_j,nmodes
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
  call write_col_header(99, 'sigma_', ns)
  do i = 1, ntot
    write(*,fm1) all_lam(i), all_sigs(1, i)
    write(99,fm2) all_lam(i), all_sigs(1:ns, i)
  end do
  close(99)

  ! search for eigenvalues, if requested
  if(present(ncand_out)) ncand_out = 0
  if(bisec) then
    ncand = 0
    do i = 2, ntot - 1
      if(all_sigs(1, i) < sig0 .and. all_sigs(1, i) < all_sigs(1, i-1) .and. &
         all_sigs(1, i) < all_sigs(1, i+1)) then
        ncand = ncand + 1
      end if
    end do
    if(present(ncand_out)) ncand_out = ncand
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
    call write_col_header(99, 'sigma_', ns)
    g_eff = 2
    if(present(genus)) g_eff = genus
    nmodes = 0
    do j = 1, ncand
      write(*,'(A,I3,A1)',advance='no') 'Estimated eigenvalue n:o',j,':'
      write(*,fm1) cand_lam(j), cand_sigs(1, j)
      write(99,fm2) cand_lam(j), cand_sigs(1:ns, j)
      mult_j = count_cluster_multiplicity(cand_sigs(1:ns, j), sig0, rtol)
      nmodes = nmodes + max(1, mult_j)
      if(mult_j >= ns) then
        write(error_unit, '(A,I0,A,G14.6,A)') &
          'Warning in task1: All ', ns, ' singular values < sig0 at lam = ', &
          cand_lam(j), ' (multiplicity may exceed nsig).'
      end if
    end do
    close(99)
    weyl_est = real(g_eff - 1, wp) * max(zero, lam1 - lam0)
    write(*, '(A,I0,A,I0,A,G10.3,A,F8.1,A)') &
      'Weyl check: found ', ncand, ' distinct eigenvalues (', nmodes, &
      ' modes < sig0 ', sig0, '), leading Weyl estimate ~ ', weyl_est, ' modes.'
    if(weyl_est >= 5.0_wp .and. real(nmodes, wp) < 0.75_wp * weyl_est - 2.0_wp) then
      write(error_unit, '(A)') &
        'Warning in task1: Found fewer modes than Weyl leading estimate; consider smaller dlam1 or larger nsig.'
    end if
    deallocate(cand_idx, cand_lam, cand_sigs)
  end if
  deallocate(all_lam, all_sigs)
  return
end subroutine task1



subroutine task2(infile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig,ouf4,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode,alt_infile)

  !-----------------------------------------------------------------------------!
  ! This task  writes the eigenvectors obtained                                 !
  ! These vectors give the coefficients for each mode when the eigenfunction is !
  ! expanded in them, and optionally writes a posteriori error estimates (ouf4).!
  !-----------------------------------------------------------------------------!

  use params
  use surface, only : init, init_general, writeevec, init_error_test_grid, err_cert_t
  implicit none

  character(len=*) :: infile
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,sig0
  logical, intent(in) :: tans
  integer, intent(in) :: nsig
  character(len=*), intent(in), optional :: ouf4, alt_infile
  integer, intent(in), optional :: genus, chart_mode, svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr, twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  real(WP), dimension(:), allocatable :: lams
  real(WP), dimension(:,:), allocatable :: err_all
  type(err_cert_t), dimension(:), allocatable :: cert_all
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar,iu_out
  character(len=8) :: ouf
  character(len=200) :: iomsg_buf, resolved_in, primary_in
  logical :: found

  ! read the eigenvalues from the given file (or fallback eig2.000 / eig.000)
  call resolve_eig_input(infile, resolved_in, .false., found, primary_in, alt_infile)
  if(.not. found) then
    call fatal_error('Error in task2: Cannot open ' // trim(primary_in) // ': file not found.')
  end if
  call read_eigenvalues_file(resolved_in, 'task2', lams)
  nlam = size(lams)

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
    call init_error_test_grid()
    allocate(err_all(nsig, nlam), cert_all(nlam))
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
      call writeevec(lam,sig0,nsig,iu_out,err_out=err_all(:, ilam),cert_out=cert_all(ilam))
    else
      call writeevec(lam,sig0,nsig,iu_out)
    end if
    close(iu_out)
  end do
!$omp end parallel do

  if(present(ouf4)) then
    call write_error_estimates_file(ouf4, lams, err_all, cert_all, nsig, 'task2')
    deallocate(err_all, cert_all)
  end if
  deallocate(lams)

  return
end subroutine task2



subroutine task3(ell1,ell2,ell3,t1,t2,t3,dlam,N,nb1,rc, &
    nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)

  ! this routine takes previously calculated eigenvalues, and tries to refine
  ! them.

  use params
  use surface, only : init, init_general, getrelsingval, count_cluster_multiplicity
  use util, only : free_memory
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
  integer :: ilam,i0,nlam,iovar,k_exp,dir
  real(WP) :: x1,x2,x3,lam,lam_in,step,x_try,x_best
  real(WP), dimension(nsig) :: s1,s2,s3,s_try,s_best
  real(WP), dimension(:,:), allocatable :: out_sigs
  real(WP), dimension(:), allocatable :: out_lam
  logical, dimension(:), allocatable :: refined
  character(len=100) :: fm1,fm2,my_ouf3
  character(len=200) :: iomsg_buf, my_ouf2, primary_in
  integer :: i
  logical :: have_sigs, bracketed, found
  integer :: my_id
  character(len=3) :: cid

  if(nsig < 1 .or. dlam <= zero .or. nbi < 1) then
    call fatal_error('Error in task3: Invalid nsig, dlam, or nbi.')
  end if
  my_id=0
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
  
  ! read the eigenvalues from the given file (or fallback from eig.000 to eig)
  write(cid,'(I3.3)') my_id
  my_ouf3 = trim(ouf3) // '.' // cid
  call resolve_eig_input(ouf2, my_ouf2, .true., found, primary_in)
  if(.not. found) then
    call fatal_error('Error in task3: Cannot open ' // trim(primary_in) // ': file not found.')
  end if
  call read_eigenvalues_file(my_ouf2, 'task3', lams)
  nlam = size(lams)
  write(*,*) 'Thread ',my_id,' original eigenvalues:'
  do ilam = 1,nlam
    write(*,'(G20.10)') lams(ilam)
  end do

  ! initialize the surface
  if(present(genus)) then
    call init_general(genus, ell_arr, twist_arr, pants_arr, N, nb1, nr, rc, rtol, atol, tans, chart_mode, svd_mode)
  else
    call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)
  end if

  allocate(out_lam(nlam), out_sigs(nsig, nlam), refined(nlam))
  write(*,*) 'Improving the eigenvalues...'

!$omp parallel do default(shared) private(i, lam_in, x1, x2, x3, s1, s2, s3, &
!$omp& step, dir, k_exp, x_try, s_try, x_best, s_best, bracketed, lam, have_sigs) schedule(dynamic, 1)
  do i = 1,nlam
    lam_in = lams(i)
    x1 = max(zero, lam_in - dlam)
    x2 = lam_in
    x3 = lam_in + dlam
    if(x1 == x2) x3 = x2 + dlam

    call getrelsingval(x1, s1)
    call free_memory
    call getrelsingval(x2, s2)
    call free_memory
    call getrelsingval(x3, s3)
    call free_memory

    if(s2(1) <= s1(1) .and. s2(1) <= s3(1)) then
      x_best = x2; s_best = s2
    else if(s1(1) <= s3(1)) then
      x_best = x1; s_best = s1
    else
      x_best = x3; s_best = s3
    end if

    bracketed = (x1 < x2 .and. x2 < x3 .and. s2(1) < s1(1) .and. s2(1) < s3(1))
    if(.not. bracketed) then
      step = dlam
      dir = merge(1, -1, s3(1) < s1(1))
      do k_exp = 1, 8
        step = 1.5_wp * step
        if(dir > 0) then
          x_try = x3 + step
          call getrelsingval(x_try, s_try)
          call free_memory
          if(s_try(1) < s_best(1)) then
            x_best = x_try; s_best = s_try
          end if
          x1 = x2; s1 = s2
          x2 = x3; s2 = s3
          x3 = x_try; s3 = s_try
        else
          if(x1 <= zero) exit
          x_try = max(zero, x1 - step)
          call getrelsingval(x_try, s_try)
          call free_memory
          if(s_try(1) < s_best(1)) then
            x_best = x_try; s_best = s_try
          end if
          x3 = x2; s3 = s2
          x2 = x1; s2 = s1
          x1 = x_try; s1 = s_try
        end if
        if(x1 < x2 .and. x2 < x3 .and. s2(1) < s1(1) .and. s2(1) < s3(1)) then
          bracketed = .true.
          exit
        end if
      end do
    end if

    if(bracketed) then
      have_sigs = .true.
      call refine_minimum(x1, x2, x3, s1(1), s2(1), s3(1), nbi, nsig, lam, s2, have_sigs, .false., fm1)
      refined(i) = .true.
      out_lam(i) = lam
      out_sigs(1:nsig, i) = s2(1:nsig)
    else
      refined(i) = .false.
      out_lam(i) = x_best
      out_sigs(1:nsig, i) = s_best(1:nsig)
    end if
  end do
!$omp end parallel do

  ! write refined eigenvalues
  open(99,file=my_ouf3,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task3: Cannot open ' // trim(my_ouf3) // ': ' // trim(iomsg_buf))
  end if
  call write_col_header(99, 'sigma_', nsig)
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
  deallocate(lams, out_lam, out_sigs, refined)

  return
end subroutine task3


subroutine task4(infile,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig,ilam0,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode,alt_infile)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !This gives an error estimate for a given list of eigenvalues!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use params
  use surface, only : init, init_general, compute_error, init_error_test_grid, err_cert_t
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
  character(len=*), intent(in), optional :: alt_infile
  
  real(WP), dimension(:), allocatable :: lams
  real(WP), dimension(:,:), allocatable :: err_all
  type(err_cert_t), dimension(:), allocatable :: cert_all
  integer :: ilam,i0,nlam
  character(len=200) :: resolved_in, primary_in
  logical :: found
 
  ! read the eigenvalues from the given file (or fallback eig2.000 / eig.000)
  call resolve_eig_input(infile, resolved_in, .false., found, primary_in, alt_infile)
  if(.not. found) then
    call fatal_error('Error in task4: Cannot open ' // trim(primary_in) // ': file not found.')
  end if
  call read_eigenvalues_file(resolved_in, 'task4', lams)
  nlam = size(lams)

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
  call init_error_test_grid()
  allocate(err_all(nsig, nlam), cert_all(nlam))

!$omp parallel do default(shared) private(ilam) schedule(dynamic, 1)
  do ilam = 1, nlam
    call compute_error(lams(ilam), nsig, err_all(:, ilam), sig0_in=sig0, cert_out=cert_all(ilam))
  end do
!$omp end parallel do

  call write_error_estimates_file(ouf4, lams, err_all, cert_all, nsig, 'task4')
  deallocate(lams, err_all, cert_all)
  return
end subroutine task4


subroutine task5(infile,dataoutfile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nsig,nr, &
  rtol,atol,dl,sig0,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode,alt_infile)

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
  character(len=*), intent(in), optional :: alt_infile

  real(WP), dimension(:), allocatable :: lams
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar
  character(len=13) :: ouf
  character(len=200) :: iomsg_buf, resolved_in, primary_in
  logical :: found
  
  ! read the eigenvalues from the given file (or fallback eig2.000 / eig.000)
  call resolve_eig_input(infile, resolved_in, .false., found, primary_in, alt_infile)
  if(.not. found) then
    call fatal_error('Error in task5: Cannot open ' // trim(primary_in) // ': file not found.')
  end if
  call read_eigenvalues_file(resolved_in, 'task5', lams)
  nlam = size(lams)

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


subroutine task6(ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf,rc, &
    nsig,nbi,sig0,ouf2,ouf3,ouf4,nr,rtol,atol,tans,genus,ell_arr,twist_arr,pants_arr,chart_mode,svd_mode)
  !-----------------------------------------------------------------------------!
  ! One-shot eigenvalue workflow:                                               !
  !   1. Coarse adaptive scan (reduced N, nb1, nr, nbi) to locate brackets.     !
  !   2. High-accuracy Brent refinement at target N/nb1 (writing ouf3.000).     !
  !   3. Full-L^2 Green's-formula error certification on refined eigenvalues.   !
  !-----------------------------------------------------------------------------!
  use params
  implicit none
  real(WP), intent(in) :: ell1,ell2,ell3,t1,t2,t3,lam0,lam1,dlam1,dlam2,rc,sig0,rtol,atol
  integer, intent(in) :: N,nb1,nsig,nbi,nr
  character(len=*), intent(in) :: ouf,ouf2,ouf3,ouf4
  logical, intent(in) :: tans
  integer, intent(in), optional :: genus,chart_mode,svd_mode
  real(WP), dimension(:), intent(in), optional :: ell_arr,twist_arr
  integer, dimension(:,:), intent(in), optional :: pants_arr

  integer :: n_c, nb1_c, nr_c, nbi_c, ncand, iunit, iovar, k
  real(WP) :: rtol_c, atol_c, dlam_ref
  character(len=200) :: sigf, eigf, refined_file, iomsg_buf

  if(dlam1 <= zero .or. lam1 < lam0 .or. dlam2 < zero .or. nbi < 1 .or. nsig < 1) then
    call fatal_error('Error in task6: Invalid lambda range, step, nbi, or nsig parameters.')
  end if

  if(N <= 14) then
    n_c = N
    nb1_c = nb1
  else
    n_c = max(12, min(N - 4, ceiling(0.60_wp * real(N, wp))))
    n_c = max(n_c, min(N, 12 + int(0.8_wp * sqrt(max(zero, lam1)))))
    if(present(genus) .and. present(chart_mode)) then
      if(chart_mode == 1) then
        nb1_c = min(nb1, max(12, ceiling(1.25_wp * real(n_c, wp))))
      else
        nb1_c = min(nb1, max(10, ceiling(0.85_wp * real(n_c, wp))))
      end if
    else
      nb1_c = min(nb1, max(10, ceiling(0.85_wp * real(n_c, wp))))
    end if
  end if
  nr_c = min(nr, 10)
  nbi_c = min(nbi, 5)
  rtol_c = max(rtol, 1.0e-9_wp)
  atol_c = max(atol, 1.0e-9_wp)

  sigf = trim(ouf) // '.000'
  eigf = trim(ouf2) // '.000'
  write(*, '(A,I0,A,I0,A,I0,A,I0)') '[task6 1/3] Coarse scan: N=', n_c, &
    '  nb1=', nb1_c, '  nr=', nr_c, '  nbi=', nbi_c
  if(present(genus)) then
    call task1(ell1,ell2,ell3,t1,t2,t3,n_c,lam0,lam1,dlam1,dlam2,nb1_c,sigf,rc, &
      nsig,.true.,nbi_c,sig0,eigf,nr_c,rtol_c,atol_c,tans, &
      genus=genus,ell_arr=ell_arr,twist_arr=twist_arr, &
      pants_arr=pants_arr,chart_mode=chart_mode,svd_mode=svd_mode,ncand_out=ncand)
  else
    call task1(ell1,ell2,ell3,t1,t2,t3,n_c,lam0,lam1,dlam1,dlam2,nb1_c,sigf,rc, &
      nsig,.true.,nbi_c,sig0,eigf,nr_c,rtol_c,atol_c,tans,ncand_out=ncand)
  end if

  refined_file = trim(ouf3) // '.000'
  if(ncand == 0) then
    write(*, '(A)') 'task6: No candidate eigenvalues found in [lam0, lam1]; skipping refinement and certification.'
    open(newunit=iunit, file=refined_file, status='unknown', iostat=iovar, iomsg=iomsg_buf)
    if(iovar /= 0) call fatal_error('Error in task6: Cannot open ' // trim(refined_file) // ': ' // trim(iomsg_buf))
    call write_col_header(iunit, 'sigma_', min(max(1, nsig), 64))
    close(iunit)

    open(newunit=iunit, file=ouf4, status='unknown', iostat=iovar, iomsg=iomsg_buf)
    if(iovar /= 0) call fatal_error('Error in task6: Cannot open ' // trim(ouf4) // ': ' // trim(iomsg_buf))
    write(iunit, '(A)', advance='no') '# lambda'
    do k = 1, nsig
      write(iunit, '(A,I0)', advance='no') '  err_', k
    end do
    write(iunit, '(A)') '  mult  gap_ratio  gram_min  fine_ratio'
    close(iunit)
    return
  end if

  dlam_ref = min(dlam1, max(2.0e-4_wp, 0.2_wp * dlam1))
  dlam_ref = min(dlam_ref, 5.0e-3_wp)
  write(*, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,G10.3)') '[task6 2/3] Refining ', ncand, &
    ' candidates at target N=', N, '  nb1=', nb1, '  nr=', nr, '  nbi=', nbi, '  dlam=', dlam_ref
  if(present(genus)) then
    call task3(ell1,ell2,ell3,t1,t2,t3,dlam_ref,N,nb1,rc,nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans, &
      genus=genus,ell_arr=ell_arr,twist_arr=twist_arr, &
      pants_arr=pants_arr,chart_mode=chart_mode,svd_mode=svd_mode)
  else
    call task3(ell1,ell2,ell3,t1,t2,t3,dlam_ref,N,nb1,rc,nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans)
  end if

  write(*, '(4A)') '[task6 3/3] Computing certified error bounds (in=', trim(refined_file), &
    ', out=', trim(ouf4) // ')'
  if(present(genus)) then
    call task4(refined_file,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol,tans,sig0,nsig, &
      genus=genus,ell_arr=ell_arr,twist_arr=twist_arr, &
      pants_arr=pants_arr,chart_mode=chart_mode,svd_mode=svd_mode)
  else
    call task4(refined_file,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol,tans,sig0,nsig)
  end if
end subroutine task6


subroutine task7(infile, ouf6, genus, sig0, rtol, s_list, zeta_t0, alt_infile)
  !-----------------------------------------------------------------------------!
  ! Compute the spectral zeta function zeta_Delta(s) from previously computed   !
  ! Laplace-Beltrami eigenvalues across s_list via the Strohmaier-Uski Selberg  !
  ! heat-trace splitting, saving values and per-s truncation error estimates    !
  ! (spectral Weyl tail + omitted closed-geodesic hyperbolic term) to ouf6.     !
  !-----------------------------------------------------------------------------!
  use params
  use zeta, only : find_optimal_t0, estimate_hyperbolic_params, eval_spectral_zeta
  implicit none

  character(len=*), intent(in) :: infile, ouf6
  integer, intent(in) :: genus
  real(WP), intent(in) :: sig0, rtol, zeta_t0
  real(WP), dimension(:), intent(in) :: s_list
  character(len=*), intent(in), optional :: alt_infile

  real(WP), dimension(:), allocatable :: lams
  integer, dimension(:), allocatable :: mults
  character(len=200) :: resolved_in, primary_in, iomsg_buf
  real(WP) :: t0_star, t0_use, b_hyp, log_c_hyp, l_eff, lam_min, lam_max
  real(WP) :: s_val, z_val, err_trunc, err_tail, err_hyp
  integer :: i, ns_pts, n_eval, n_distinct, n_modes, iunit, iovar
  logical :: found

  if(genus < 2) then
    call fatal_error('Error in task7: genus must be >= 2.')
  end if
  ns_pts = size(s_list)
  if(ns_pts < 1) then
    call fatal_error('Error in task7: No s values provided.')
  end if
  if(zeta_t0 < zero) then
    call fatal_error('Error in task7: zeta_t0 must be >= 0 (0 = auto).')
  end if

  call resolve_eig_input(infile, resolved_in, .false., found, primary_in, alt_infile)
  if(.not. found) then
    call fatal_error('Error in task7: Cannot open ' // trim(primary_in) // ': file not found.')
  end if
  call read_spectrum_file(resolved_in, sig0, rtol, 'task7', lams, mults)

  n_distinct = size(lams)
  n_modes = sum(mults)
  lam_min = lams(1)
  lam_max = lams(n_distinct)

  call find_optimal_t0(lams, mults, genus, t0_star)
  call estimate_hyperbolic_params(lams, mults, genus, t0_star, b_hyp, log_c_hyp)
  l_eff = two * sqrt(b_hyp)
  if(zeta_t0 > zero) then
    t0_use = zeta_t0
  else
    t0_use = t0_star
  end if

  n_eval = 0
  do i = 1, ns_pts
    if(abs(s_list(i) - one) > 1.0e-12_wp) n_eval = n_eval + 1
  end do
  if(n_eval == 0) then
    deallocate(lams, mults)
    call fatal_error('Error in task7: Spectral zeta function has a simple pole at s = 1 (residue = g - 1).')
  end if

  write(*, '(A,I0,A,I0,A,A,A,I0,A,F10.5,A,F10.5,A)') &
    'Loaded ', n_distinct, ' distinct eigenvalues (', n_modes, ' modes) from ', &
    trim(resolved_in), ' (g=', genus, ', lam in [', lam_min, ', ', lam_max, '])'
  if(zeta_t0 > zero) then
    write(*, '(A,F10.6,A,F10.6,A,F8.4,A)') &
      'Selberg heat-trace splitting: explicit t0 = ', t0_use, &
      ' (auto t0* = ', t0_star, ', inferred L_eff ~ ', l_eff, ')'
  else
    write(*, '(A,F10.6,A,F8.4,A)') &
      'Selberg heat-trace splitting: auto t0* = ', t0_use, &
      ' (inferred L_eff ~ ', l_eff, ')'
  end if

  open(newunit=iunit, file=trim(ouf6), status='unknown', iostat=iovar, iomsg=iomsg_buf)
  if(iovar /= 0) then
    deallocate(lams, mults)
    call fatal_error('Error in task7: Cannot open ' // trim(ouf6) // ': ' // trim(iomsg_buf))
  end if

  write(iunit, '(A)') '# Spectral zeta function zeta_Delta(s) via Selberg heat-trace splitting'
  write(iunit, '(A,A,A,I0,A,I0,A,I0,A,G16.8,A,G16.8,A,G16.8,A,G16.8,A,G14.6)') &
    '# input=', trim(resolved_in), '  genus=', genus, '  distinct=', n_distinct, &
    '  modes=', n_modes, '  lam_min=', lam_min, '  lam_max=', lam_max, &
    '  t0=', t0_use, '  t0_opt=', t0_star, '  L_eff=', l_eff
  write(iunit, '(A)') '# s  zeta(s)  err_trunc  err_tail  err_hyp  t0'

  write(*, '(A)') '         s               zeta(s)        err_trunc     err_tail      err_hyp'
  do i = 1, ns_pts
    s_val = s_list(i)
    if(abs(s_val - one) <= 1.0e-12_wp) then
      write(*, '(A,I0,A)') '  Skipping s = 1.0 (simple pole of zeta_Delta(s) with residue g - 1 = ', genus - 1, ').'
      cycle
    end if
    call eval_spectral_zeta(lams, mults, genus, s_val, t0_use, b_hyp, log_c_hyp, &
                            z_val, err_trunc, err_tail, err_hyp)
    write(iunit, '(G22.14,1X,G24.16,1X,3(ES16.8,1X),G16.8)') &
      s_val, z_val, err_trunc, err_tail, err_hyp, t0_use
    write(*, '(F11.4,2X,F20.12,2X,3(ES12.4,2X))') &
      s_val, z_val, err_trunc, err_tail, err_hyp
  end do

  close(iunit)
  write(*, '(A,A)') 'Saved spectral zeta values and truncation error estimates to: ', trim(ouf6)
  deallocate(lams, mults)
end subroutine task7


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

subroutine write_col_header(unit_no, col_prefix, ncols)
  ! Write a #-commented header row naming lambda and following columns.
  integer, intent(in) :: unit_no, ncols
  character(len=*), intent(in) :: col_prefix
  integer :: k

  write(unit_no, '(A)', advance='no') '# lambda'
  do k = 1, ncols
    write(unit_no, '(2A,I0)', advance='no') '  ', trim(col_prefix), k
  end do
  write(unit_no, *)
end subroutine write_col_header

subroutine write_error_estimates_file(ouf4, lams, err_all, cert_all, nsig, caller)
  ! Write error_estimates with certification diagnostics, print summary, and emit quality warnings.
  use surface, only : err_cert_t
  character(len=*), intent(in) :: ouf4, caller
  real(WP), dimension(:), intent(in) :: lams
  real(WP), dimension(:,:), intent(in) :: err_all
  type(err_cert_t), dimension(:), intent(in) :: cert_all
  integer, intent(in) :: nsig

  character(len=100) :: fm_row
  character(len=200) :: iomsg_buf
  integer :: nlam, ilam, iovar, iu, k
  real(WP) :: err_disp

  nlam = size(lams)
  write(fm_row, '(A,I0,A,I0,A,I0,A)') '(', nsig + 1, 'G', prec + 10, '.', prec, ',I6,3G14.6)'

  open(newunit=iu, file=ouf4, status='unknown', iostat=iovar, iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in ' // trim(caller) // ': Cannot open ' // trim(ouf4) // ': ' // trim(iomsg_buf))
  end if

  write(iu, '(A)', advance='no') '# lambda'
  do k = 1, nsig
    write(iu, '(A,I0)', advance='no') '  err_', k
  end do
  write(iu, '(A)') '  mult  gap_ratio  gram_min  fine_ratio'

  do ilam = 1, nlam
    write(iu, fm_row) lams(ilam), err_all(1:nsig, ilam), cert_all(ilam)%mult, &
      cert_all(ilam)%gap_ratio, cert_all(ilam)%gram_min, cert_all(ilam)%fine_ratio

    err_disp = merge(maxval(err_all(1:max(1, cert_all(ilam)%mult), ilam)), err_all(1, ilam), cert_all(ilam)%mult >= 1)
    write(*, '(A,G18.10,A,I0,A,G11.3,A,G11.3,A,G10.3,A,G10.3)') &
      'Certification: lam=', lams(ilam), '  mult=', cert_all(ilam)%mult, &
      '  err<=', err_disp, '  gap=', cert_all(ilam)%gap_ratio, &
      '  gram_min=', cert_all(ilam)%gram_min, '  fine/colloc=', cert_all(ilam)%fine_ratio

    if(cert_all(ilam)%nsig_saturated) then
      write(error_unit, '(A,A,A,I0,A,G14.6,A)') &
        'Warning in ', trim(caller), ': All ', nsig, ' singular values < sig0 at lam = ', &
        lams(ilam), ' (multiplicity may exceed nsig).'
    end if
    if(cert_all(ilam)%under_resolved_nb1) then
      write(error_unit, '(A,A,A,G10.3,A,G14.6,A)') &
        'Warning in ', trim(caller), ': Interleaved fine-grid residual exceeds collocation residual by ', &
        cert_all(ilam)%fine_ratio, 'x at lam = ', lams(ilam), '; increase nb1.'
    end if
    if(cert_all(ilam)%ill_conditioned_gram) then
      write(error_unit, '(A,A,A,G10.3,A,G14.6,A)') &
        'Warning in ', trim(caller), ': Degenerate L^2 Gram matrix ill-conditioned (gram_min = ', &
        cert_all(ilam)%gram_min, ') at lam = ', lams(ilam), '.'
    end if
  end do
  close(iu)
end subroutine write_error_estimates_file

subroutine resolve_eig_input(base_name, resolved_path, prefer_dot000, found, primary_path, alt_refined)
  ! Resolve eigenvalue input filename with fallback between eig, eig2.000, and eig.000.
  character(len=*), intent(in) :: base_name
  character(len=*), intent(out) :: resolved_path, primary_path
  logical, intent(in) :: prefer_dot000
  logical, intent(out) :: found
  character(len=*), intent(in), optional :: alt_refined

  character(len=200) :: candidate

  if(prefer_dot000) then
    primary_path = trim(base_name) // '.000'
  else
    primary_path = trim(base_name)
  end if

  inquire(file=trim(primary_path), exist=found)
  if(found) then
    resolved_path = primary_path
    return
  end if

  if(prefer_dot000) then
    candidate = trim(base_name)
    inquire(file=trim(candidate), exist=found)
    if(found) then
      resolved_path = candidate
      write(*, '(5A)') 'Using eigenvalue file: ', trim(resolved_path), ' (fallback for ', trim(primary_path), ')'
      return
    end if
  else
    if(present(alt_refined) .and. trim(base_name) == 'eig') then
      candidate = trim(alt_refined) // '.000'
      inquire(file=trim(candidate), exist=found)
      if(found) then
        resolved_path = candidate
        write(*, '(5A)') 'Using eigenvalue file: ', trim(resolved_path), ' (fallback for ', trim(primary_path), ')'
        return
      end if
    end if
    candidate = trim(base_name) // '.000'
    inquire(file=trim(candidate), exist=found)
    if(found) then
      resolved_path = candidate
      write(*, '(5A)') 'Using eigenvalue file: ', trim(resolved_path), ' (fallback for ', trim(primary_path), ')'
      return
    end if
  end if

  resolved_path = primary_path
end subroutine resolve_eig_input

subroutine read_eigenvalues_file(filepath, caller, lams)
  ! Read first-column eigenvalues from filepath, skipping blank and #-commented lines.
  character(len=*), intent(in) :: filepath, caller
  real(WP), dimension(:), allocatable, intent(out) :: lams

  character(len=4096) :: line
  character(len=200) :: iomsg_buf
  integer :: iunit, iovar, nlam, idx
  real(WP) :: val

  open(newunit=iunit, file=trim(filepath), status='old', iostat=iovar, iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in ' // trim(caller) // ': Cannot open ' // trim(filepath) // ': ' // trim(iomsg_buf))
  end if

  nlam = 0
  do
    read(iunit, '(A)', iostat=iovar, iomsg=iomsg_buf) line
    if(is_iostat_end(iovar)) exit
    if(iovar /= 0) then
      close(iunit)
      call fatal_error('Error in ' // trim(caller) // ': Failed scanning ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if
    line = adjustl(line)
    if(len_trim(line) == 0 .or. line(1:1) == '#') cycle
    nlam = nlam + 1
  end do

  if(nlam <= 0) then
    close(iunit)
    call fatal_error('Error in ' // trim(caller) // ': No eigenvalues found in ' // trim(filepath) // '.')
  end if

  allocate(lams(nlam))
  rewind(iunit)
  idx = 0
  do
    read(iunit, '(A)', iostat=iovar, iomsg=iomsg_buf) line
    if(is_iostat_end(iovar)) exit
    if(iovar /= 0) then
      close(iunit)
      call fatal_error('Error in ' // trim(caller) // ': Failed reading ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if
    line = adjustl(line)
    if(len_trim(line) == 0 .or. line(1:1) == '#') cycle
    read(line, *, iostat=iovar, iomsg=iomsg_buf) val
    if(iovar /= 0) then
      close(iunit)
      call fatal_error('Error in ' // trim(caller) // ': Failed reading eigenvalue from ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if
    idx = idx + 1
    lams(idx) = val
  end do
  close(iunit)
end subroutine read_eigenvalues_file

pure integer function count_line_tokens(line) result(ntok)
  ! Count whitespace-separated tokens in a single line.
  character(len=*), intent(in) :: line
  integer :: i, nch
  logical :: in_tok

  ntok = 0
  in_tok = .false.
  nch = len_trim(line)
  do i = 1, nch
    if(line(i:i) == ' ' .or. line(i:i) == achar(9)) then
      in_tok = .false.
    else if(.not. in_tok) then
      ntok = ntok + 1
      in_tok = .true.
    end if
  end do
end function count_line_tokens

subroutine read_spectrum_file(filepath, sig0, rtol, caller, lams, mults)
  ! Read positive eigenvalues and multiplicities from a hypermodes eig/eig2 file,
  ! an error_estimates file, a 2-column (lambda, mult) file, or a 1-column list.
  ! Returns arrays sorted in ascending order of lambda.
  use surface, only : count_cluster_multiplicity
  use util, only : sort
  character(len=*), intent(in) :: filepath, caller
  real(WP), intent(in) :: sig0, rtol
  real(WP), dimension(:), allocatable, intent(out) :: lams
  integer, dimension(:), allocatable, intent(out) :: mults

  character(len=4096) :: line
  character(len=200) :: iomsg_buf
  integer :: iunit, iovar, nrows, nvalid, ntok, mult_i, k
  real(WP), dimension(:), allocatable :: row_vals, tmp_lams, sorted_lams
  integer, dimension(:), allocatable :: tmp_mults, order_idx
  real(WP) :: lam_i
  logical :: is_err_file, has_sigma_hdr

  open(newunit=iunit, file=trim(filepath), status='old', iostat=iovar, iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in ' // trim(caller) // ': Cannot open ' // trim(filepath) // ': ' // trim(iomsg_buf))
  end if

  nrows = 0
  is_err_file = .false.
  has_sigma_hdr = .false.
  do
    read(iunit, '(A)', iostat=iovar, iomsg=iomsg_buf) line
    if(is_iostat_end(iovar)) exit
    if(iovar /= 0) then
      close(iunit)
      call fatal_error('Error in ' // trim(caller) // ': Failed scanning ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if
    line = adjustl(line)
    if(len_trim(line) == 0) cycle
    if(line(1:1) == '#') then
      if(index(line, 'mult') > 0 .and. index(line, 'gap_ratio') > 0) is_err_file = .true.
      if(index(line, 'sigma_') > 0) has_sigma_hdr = .true.
      cycle
    end if
    nrows = nrows + 1
  end do

  if(nrows <= 0) then
    close(iunit)
    call fatal_error('Error in ' // trim(caller) // ': No eigenvalues found in ' // trim(filepath) // '.')
  end if

  allocate(tmp_lams(nrows), tmp_mults(nrows))
  rewind(iunit)
  nvalid = 0
  do
    read(iunit, '(A)', iostat=iovar, iomsg=iomsg_buf) line
    if(is_iostat_end(iovar)) exit
    if(iovar /= 0) then
      close(iunit)
      deallocate(tmp_lams, tmp_mults)
      call fatal_error('Error in ' // trim(caller) // ': Failed reading ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if
    line = adjustl(line)
    if(len_trim(line) == 0 .or. line(1:1) == '#') cycle

    ntok = count_line_tokens(line)
    if(ntok < 1) cycle
    allocate(row_vals(ntok))
    read(line, *, iostat=iovar, iomsg=iomsg_buf) row_vals(1:ntok)
    if(iovar /= 0) then
      deallocate(row_vals, tmp_lams, tmp_mults)
      close(iunit)
      call fatal_error('Error in ' // trim(caller) // ': Failed parsing row in ' // trim(filepath) // ': ' // trim(iomsg_buf))
    end if

    lam_i = row_vals(1)
    if(lam_i <= zero) then
      deallocate(row_vals)
      cycle
    end if

    if(is_err_file .and. ntok >= 6) then
      mult_i = nint(row_vals(ntok - 3))
      if(mult_i <= 0) then
        write(error_unit, '(A,A,A,G14.6,A)') &
          'Warning in ', trim(caller), ': Skipping lam = ', lam_i, ' with non-positive multiplicity.'
        deallocate(row_vals)
        cycle
      end if
    else if(ntok == 1) then
      mult_i = 1
    else if(ntok == 2 .and. .not. has_sigma_hdr .and. &
            row_vals(2) >= one .and. abs(row_vals(2) - real(nint(row_vals(2)), wp)) <= 1.0e-9_wp) then
      mult_i = nint(row_vals(2))
    else
      if(row_vals(2) >= sig0) then
        write(error_unit, '(A,A,A,G14.6,A,ES10.3,A,ES10.3)') &
          'Warning in ', trim(caller), ': Skipping candidate lam = ', lam_i, &
          ' with sigma_1 = ', row_vals(2), ' >= sig0 = ', sig0
        deallocate(row_vals)
        cycle
      end if
      mult_i = count_cluster_multiplicity(row_vals(2:ntok), sig0, rtol)
      if(mult_i == ntok - 1 .and. ntok - 1 > 1) then
        write(error_unit, '(A,A,A,I0,A,G14.6,A)') &
          'Warning in ', trim(caller), ': All ', ntok - 1, &
          ' singular values < sig0 at lam = ', lam_i, ' (multiplicity may exceed nsig).'
      end if
    end if

    nvalid = nvalid + 1
    tmp_lams(nvalid) = lam_i
    tmp_mults(nvalid) = mult_i
    deallocate(row_vals)
  end do
  close(iunit)

  if(nvalid <= 0) then
    deallocate(tmp_lams, tmp_mults)
    call fatal_error('Error in ' // trim(caller) // ': No valid positive eigenvalues found in ' // trim(filepath) // '.')
  end if

  allocate(sorted_lams(nvalid), order_idx(nvalid), lams(nvalid), mults(nvalid))
  call sort(tmp_lams(1:nvalid), sorted_lams, order_idx, dir=1)
  do k = 1, nvalid
    lams(k) = sorted_lams(k)
    mults(k) = tmp_mults(order_idx(k))
  end do
  deallocate(tmp_lams, tmp_mults, sorted_lams, order_idx)
end subroutine read_spectrum_file

end module tasks
