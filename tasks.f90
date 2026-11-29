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
implicit none
public
private :: refine_minimum

integer, dimension(20), private :: isav
real(WP), dimension(20), private :: rsav
logical, dimension(20), private :: lsav
character(len=100), dimension(20), private :: csav
real(WP), dimension(6), private :: pcom,xicom
integer, private :: ncom

contains

subroutine task1(ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf,rc, &
    nsig,bisec,nbi,sig0,ouf2,nr,rtol,atol,tans)
  ! This routine can be called from the main routine. It searches for
  ! the eigenvalues of the Laplace operator on a hyperbolic surface
  ! given by MW - Fenchel-Nielsen parameters.

  use params
  use surface, only : init, getrelsingval
  use util, only : free_memory
  implicit none
  integer, parameter :: nsmax = 9 ! max number of singular values given

  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nsig, nbi, nr
  real(WP), intent(in) :: lam0,lam1,dlam1,dlam2,rc,sig0,rtol,atol
  character(len=*), intent(in) :: ouf,ouf2
  logical, intent(in) :: bisec,tans

  real(WP) :: x1,x2,x3,y1,y2,y3,dlam,lam
  real(WP), dimension(nsmax) :: sigs
  real(WP), dimension(:,:), allocatable :: s0
  character(len=100) :: fm1,fm2
  character(len=200) :: iomsg_buf
  integer :: i,j,ns,nlam,iovar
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

  ! initialize the surface
  !call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol, &
  !  ni,tans,lam1)
  call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol, &
    tans)

  !----------------------------------------------------------------!
  ! Compute the smallest singular value for various values of the           !
  ! eigenvalue lambda.  The sought eigenvalues are zeros of this   !
  ! function.                                                      !
  !----------------------------------------------------------------!

  ! create an array for the data
  if(bisec) then
    dlam = dlam1
    nlam = ceiling((lam1-lam0)/dlam)+2
    allocate(s0(nlam,2))
  end if
    
  open(99,file=ouf,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task1: Cannot open ' // trim(ouf) // ': ' // trim(iomsg_buf))
  end if
  lam = lam0
  nlam = 0
  do while(lam <= lam1)
    call getrelsingval(lam,sigs(1:ns))
    call free_memory
    write(*,fm1) lam,sigs(1)
    write(99,fm2) lam,sigs(1:ns)
    if(bisec) then
      nlam = nlam+1
      if(nlam > size(s0,1)) then
        close(99)
        call fatal_error('Error in task1: Scan buffer overflow (nlam exceeded allocation).')
      end if
      s0(nlam,1) = lam
      s0(nlam,2) = sigs(1)
    end if
    dlam = max(dlam1,sqrt(lam+1)*sigs(1)*dlam2)
    lam = lam +  dlam
  end do
  close(99)

  ! search for eigenvalues, if requested
  if(bisec) then
    !write(*,*) 'Searching for eigenvalues...'
    open(99,file=ouf2,status='unknown',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in task1: Cannot open ' // trim(ouf2) // ': ' // trim(iomsg_buf))
    end if
    j = 0
    do i = 2,nlam-1
      if(s0(i,2)<sig0 .and. s0(i,2)<s0(i-1,2) .and. s0(i,2)<s0(i+1,2)) then
        x1 = s0(i-1,1)
        x2 = s0(i,1)
        x3 = s0(i+1,1)
        y1 = s0(i-1,2)
        y2 = s0(i,2)
        y3 = s0(i+1,2)
        have_sigs = .false.
        call refine_minimum(x1, x2, x3, y1, y2, y3, nbi, ns, lam, sigs(1:ns), have_sigs, .true., fm1)
        j = j+1
        write(*,'(A,I3,A1)',advance='no') 'Estimated eigenvalue n:o',j,':'
        write(*,fm1) lam,sigs(1)
        write(99,fm2) lam,sigs(1:ns)
      end if
    end do
    close(99)
    deallocate(s0)
  end if
  return
end subroutine task1



subroutine task2(infile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig)

  !-----------------------------------------------------------------------------!
  ! This task  writes the eigenvectors obtained                                 !
  ! These vectors give the coefficients for each mode when the eigenfunction is !
  ! expanded in them.                                                           !
  !-----------------------------------------------------------------------------!

  use params
  use surface, only : init, writeevec
  implicit none

  character(len=*) :: infile
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,sig0
  logical, intent(in) :: tans
  integer, intent(in) :: nsig

  real(WP), dimension(:), allocatable :: lams
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar
  character(len=8) :: ouf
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
  call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)

  do ilam = 1,nlam
    lam = lams(ilam)
    write(*,*) 'lambda = ',lam
    write(ouf,'("v.",I4.4)') ilam
    ! use unformatted output
    open(99,file=ouf,status='unknown',iostat=iovar,iomsg=iomsg_buf) ! formatted output
    if(iovar /= 0) then
      call fatal_error('Error in task2: Cannot open ' // trim(ouf) // ': ' // trim(iomsg_buf))
    end if
    !open(99,file=ouf,status='unknown',form='unformatted')
    ! write the eigenvector(s) into a file
    call writeevec(lam,sig0,nsig,99)
    close(99)
  end do

  return
end subroutine task2



subroutine task3(ell1,ell2,ell3,t1,t2,t3,dlam,N,nb1,rc, &
    nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans)

  ! this routine takes previously calculated eigenvalues, and tries to refine
  ! them.

  use params
  use surface, only : init, getrelsingval
  implicit none

  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: nsig, N, nb1, nr, nbi
  character(len=*), intent(in) :: ouf2,ouf3
  real(WP), intent(in) :: rc,rtol,atol,dlam
  logical, intent(in) :: tans

  real(WP), dimension(:), allocatable :: lams
  integer :: ilam,i0,nlam,iovar
  real(WP) :: x1,x2,x3,y1,y2,y3,lam
  real(WP), dimension(nsig) :: sigs
  real(WP), dimension(:,:), allocatable :: s0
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
  call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)

  ! refine the previous eigenvalues
  open(99,file=my_ouf3,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task3: Cannot open ' // trim(my_ouf3) // ': ' // trim(iomsg_buf))
  end if
  write(*,*) 'Improving the eigenvalues...'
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
      call refine_minimum(x1, x2, x3, y1, y2, y3, nbi, nsig, lam, sigs(1:nsig), have_sigs, .true., fm1)
      write(*,'(A,I3,A1)',advance='no') 'Estimated eigenvalue n:o',i,':'
      write(*,fm1) lam,sigs(1)
      write(99,fm2) lam,sigs(1:nsig)
    else
      write(*,*) 'Could not refine eigenvalue n:o',i
      write(99,fm2) s0(3*i-1,1),s0(3*i-1,2:2+nsig-1)
      cycle
    end if
  end do
  close(99)
  deallocate(s0)

  return
end subroutine task3


subroutine task4(infile,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr, &
  rtol,atol,tans,sig0,nsig,ilam0)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !This gives an error estimate for a given list of eigenvalues!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  use params
  use surface, only : init, writeerror
  implicit none

  character(len=*) :: infile
  character(len=*), intent(in) :: ouf4
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,sig0
  logical, intent(in) :: tans
  integer, intent(in) :: nsig
  integer, intent(in), optional :: ilam0
  
  integer :: ierr,my_id,nthreads
  character(len=100) :: fm1,fm2

  real(WP), dimension(:), allocatable :: lams
  real(WP) :: lam
  integer :: ilam,i0,nlam,iovar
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
  call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)

  i0 = 0
  if(present(ilam0)) then
    i0 = ilam0-1
  end if
  open(99,file=ouf4,status='unknown',iostat=iovar,iomsg=iomsg_buf)
  if(iovar /= 0) then
    call fatal_error('Error in task4: Cannot open ' // trim(ouf4) // ': ' // trim(iomsg_buf))
  end if
  do ilam = 1,nlam
    lam = lams(ilam)
    ! write the errors into the file
    call writeerror(lam,sig0,nsig,99,fm2)
  end do
  close(99)
  return
end subroutine task4


subroutine task5(infile,dataoutfile,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nsig,nr, &
  rtol,atol,dl,sig0,tans)

  !--------------------------------------------------------------!
  ! This routine can be called from the main routine. It takes a !
  ! set of eigenvalues as input and calculates the corresponding !
  ! eigenfunctions at grid-points defined by dl. The eigenvectors !
  ! are real and normalized. The input parameters are a          !
  ! subset of those given to task1. Normally this routine is     !
  ! called after running task1, task3 or task4. 
  !--------------------------------------------------------------!

  use params
  use surface, only : init, plot
  implicit none

  character(len=*) :: infile, dataoutfile
  real(WP), intent(in) :: ell1,ell2,ell3 ! length parameters
  real(WP), intent(in) :: t1,t2,t3 ! twisting parameters
  integer, intent(in) :: nsig, N, nb1, nr
  real(WP), intent(in) :: rc,rtol,atol,dl,sig0
  logical, intent(in) :: tans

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
  call init(ell1,ell2,ell3,t1,t2,t3,N,nb1,nr,rc,rtol,atol,tans)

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

end module tasks
