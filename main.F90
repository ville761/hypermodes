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



program emodes
  !
  ! Calculate the eigenmodes of the Laplace operator on a Riemann
  ! surface of signature (2,0) given its MW-Fenchel Nielsen coordinates. 
  ! The surface is modelled as two symmetric
  ! octagons lying on both sides of the imaginary axis in the Poincare
  ! half-plane.
  !
  ! For reference of the numerical method used, see A. Strohmaier and V. Uski,
  ! "An Algorithm for the Computation of Eigenvalues, Spectral Zeta Functions and 
  ! Zeta-Determinants on Hyperbolic Surfaces", arXiv:1110.2150.
  !
  ! This program will real the input file input.dat in its directory and will produce
  ! a couple of other files in its directory.
  ! For documentation on the input file and usage please have a look at documentation.txt


#if MPI==1
  use mpi
#endif
!$ use omp_lib
  use params
  use tasks
  use util, only : acosh
  implicit none
  real(WP), parameter :: UNSET_DLAM1 = -huge(one)
  real(WP) :: ell1,ell2,ell3 ! length parameters
  real(WP) :: t1,t2,t3 ! twisting parameters
  real(WP) :: dl ! size of unit cell for plotting
  integer :: N, nb1, nsig, nbi, ns, nr, task, iovar
  integer :: ierr,my_id,nthreads,omp_threads
  integer :: genus, chart_mode, svd_mode, npants, ncuffs, nargs, arg_len, arg_stat
  real(WP) :: ell(MAX_CUFFS), twist(MAX_CUFFS)
  integer :: pants(3, MAX_PANTS)
  real(WP) :: lam0,lam1,dlam1,dlam2,rc,sig0,rtol,atol,lam02,lam12,d,ld,p(6),Lp
  logical :: thereis,bisec,tans,use_general,explicit_input
  character(len=24) :: mode_str, svd_str
  character(len=100) :: ouf,ouf2,ouf3,ouf4,ouf5,sigf,eigf
  character(len=200) :: iomsg_buf
  character(len=512) :: input_file
  character(len=3) :: cid
  ! input parameters
  namelist /input/ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf, &
    nsig,bisec,nbi,sig0,ouf2,nr,rtol,atol,dl,task,tans, &
    ouf3,Lp, ouf4, genus, ell, twist, pants, chart_mode, svd_mode

#if MPI==1
  call MPI_INIT(ierr)
#endif

  ! Set the default input parameters.
  !
  ! Fenchel-Nielsen coordinates
  ! (Bolza surface)
  !ell1 = two*acosh((one+sqrt(two))**2)
  !ell2 = two*acosh(one+sqrt(two))
  ell1 = 4.8969048953561515800106198272717_wp
  ell2 = 3.0571418389619963225449123695873_wp
  ell3 = ell2 
  t1 = 0.5_wp
  t2 = 0.0_wp
  t3 = 0.0_wp

  ! (the 2nd example of Buser and Silhol)
  !ell1 = 2.0_wp*acosh(2.0_wp)
  !ell2 = ell1
  !ell3 = ell1
  !t1 = 0.0_wp
  !t2 = 0.0_wp
  !t3 = 0.0_wp

  ! (the 3rd example of Buser and Silhol)
  !ell1 = 2.0_wp*acosh(1.5_wp+sqrt(5.0_wp)/2.0_wp)
  !ell2 = 2.0_wp*acosh(1.0_wp+sqrt(5.0_wp)/2.0_wp)
  !ell3 = 2.0_wp*acosh(9.0_wp/4.0_wp+3.0_wp*sqrt(5.0_wp)/4.0_wp)
  !t1 = 0.0_wp
  !t2 = 0.5_wp
  !t3 = 0.5_wp

  
  ! accuracy parameter. The total number of basis functions = 2*(2*N+1)
  N = 40
  ! lower boundary of the lambda range
  lam0 = 0.0_wp
  ! upper boundary
  lam1 = 20.0_wp
  ! number of boundary points on the shortest side of the octagon
  nb1 = 25
  ! output file for the singular values, without extension of '000', '001', etc.
  ouf = 'sig'
  ! name of the output file for the eigenvalues if bisec = .true.
  ouf2 = 'eig'
  ! name of the output file for the improved eigenvalues
  ouf3 = 'eig2'
  ! length of the cylinder covering the surface, needed for rough normalisation
  ! if this is negative, then the actual value will be calculated
  ! later on.
  ouf4 = 'error_estimates'
  ouf5 = 'psi-data'
  rc = -0.8_wp
  ! minimum dlam (sentinel resolved after reading genus; defaults to 1e-3 for g=2
  ! and min(5e-3, 0.05/(g-1)) for higher genus)
  dlam1 = UNSET_DLAM1
  ! maximum dlam 
  dlam2 = 0.1_wp
  ! number of singular values requested
  nsig = 6
  ! whether to use the bisection search
  bisec = .true.
  ! number of iterations in the bisection search
  nbi = 7
  ! if the singular values gets lower than sig0, search algorithm is launched
  ! this is now also used to choose those singular values which are
  ! deemed to indicate an eigenvalue
  sig0 = 0.1
  ! number of radial points used in the calculation of the normalisation
  ! Use higher numbers for the error estimate
  nr = 50
  ! relative and absolute tolerances used in the calculation of the basis functions
  rtol = 1.0e-10_wp
  atol = 1.0e-10_wp
  ! whether to impose the tangential derivative continuity
  tans = .true.
  ! 'task' number
  task = 1
  ! width of standard cell for plotting as listplot
  dl = 0.1_wp
  ! higher-genus multi-chart defaults (inactive when kept at defaults on g=2)
  genus = 2
  chart_mode = 0
  svd_mode = 0
  ell = -one
  twist = zero
  pants = 0
 
 
 

  input_file = 'input.dat'
  explicit_input = .false.
  nargs = command_argument_count()
  if(nargs > 1) then
    call fatal_error('Error in main: Expected at most one command-line argument (input filename).')
  end if
  if(nargs == 1) then
    call get_command_argument(1, input_file, length=arg_len, status=arg_stat)
    if(arg_stat /= 0 .or. arg_len <= 0 .or. arg_len > len(input_file)) then
      call fatal_error('Error in main: Invalid or overly long input filename argument.')
    end if
    explicit_input = .true.
  end if

  ! read possible other values, if the input file exists
  inquire(file=trim(input_file),exist=thereis)
  if(explicit_input .and. .not. thereis) then
    call fatal_error('Error in main: Input file not found: ' // trim(input_file))
  end if
  if(thereis) then
    open(98,file=trim(input_file),status='old',iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      call fatal_error('Error in main: Cannot open ' // trim(input_file) // ': ' // trim(iomsg_buf))
    end if
    read(98,nml=input,iostat=iovar,iomsg=iomsg_buf)
    if(iovar /= 0) then
      close(98)
      call fatal_error('Error in main: Failed reading namelist from ' // trim(input_file) // ': ' // trim(iomsg_buf))
    end if
    close(98)
  end if
  if(N < 0 .or. nb1 < 2 .or. nr < 2) then
    call fatal_error('Error in input.dat: Invalid N (< 0), nb1 (< 2), or nr (< 2).')
  end if
  if(rtol <= zero .or. atol < zero) then
    call fatal_error('Error in input.dat: rtol must be > 0 and atol >= 0.')
  end if
  if(nsig < 1) then
    call fatal_error('Error in input.dat: nsig must be >= 1.')
  end if

  use_general = (genus /= 2 .or. any(pants /= 0) .or. any(ell > zero) .or. chart_mode /= 0 .or. svd_mode /= 0)

  if(use_general) then
    if(genus < 2 .or. genus > MAX_GENUS) then
      call fatal_error('Error in input.dat: genus must be between 2 and MAX_GENUS.')
    end if
    npants = 2 * genus - 2
    ncuffs = 3 * genus - 3
    if(genus == 2 .and. all(pants(:, 1:2) == 0)) then
      pants(:, 1) = [1, 3, 2]
      pants(:, 2) = [1, 2, 3]
      if(all(ell(1:3) <= zero)) then
        ell(1:3) = [ell1, ell2, ell3]
        twist(1:3) = [t1, t2, t3]
      end if
    else if(all(pants(:, 1:npants) == 0)) then
      call fatal_error('Error in input.dat: pants connectivity must be specified for genus > 2.')
    end if
    if(any(ell(1:ncuffs) <= zero)) then
      call fatal_error('Error in input.dat: All cuff lengths ell(1:3g-3) must be > 0.')
    end if
  else
    if(ell1 <= zero .or. ell2 <= zero .or. ell3 <= zero) then
      call fatal_error('Error in input.dat: Lengths ell1, ell2, ell3 must be > 0.')
    end if
    !for compatibility with Peter Buser's convention flip t2 -> 1-t2, t3 -> 1-t3
    t2 = 1.0_wp - t2
    t3 = 1.0_wp - t3
  end if

  if(dlam1 == UNSET_DLAM1) then
    if(task == 1 .and. genus > 2) then
      dlam1 = min(5.0e-3_wp, 0.05_wp / real(genus - 1, wp))
    else
      dlam1 = 1.0e-3_wp
    end if
  end if

  if(task == 1 .and. (dlam1 <= zero .or. lam1 < lam0 .or. dlam2 < zero)) then
    call fatal_error('Error in input.dat: Invalid lambda range or step parameters for task 1.')
  end if
  if(task == 5 .and. dl <= zero) then
    call fatal_error('Error in input.dat: dl must be > 0 for task 5.')
  end if

  omp_threads = 1
  !$ omp_threads = omp_get_max_threads()
  if(.not. use_general) then
    mode_str = 'legacy'
  else if(chart_mode == 1) then
    mode_str = 'chart_mode=1'
  else if(chart_mode == 2) then
    mode_str = 'chart_mode=2'
  else
    mode_str = 'chart_mode=auto'
  end if
  if(.not. use_general .or. svd_mode == 1) then
    svd_str = 'dense'
  else if(svd_mode == 2) then
    svd_str = 'sparse'
  else
    svd_str = 'auto'
  end if
  if(task >= 1 .and. task <= 5) then
    write(*,'(A,I1,A,I0,5A,I0)') 'hypermodes: task=', task, '  genus=', genus, &
      '  mode=', trim(mode_str), '  svd=', trim(svd_str), '  threads=', omp_threads
    write(*,'(A,I0,A,I0,A,I0,A,I0,A,G10.3,A,L1,A,G10.3)') &
      'discretization: N=', N, '  nb1=', nb1, '  nr=', nr, '  nsig=', nsig, &
      '  sig0=', sig0, '  tans=', tans, '  rtol=', rtol
    select case(task)
      case(1)
        write(*,'(A,G11.4,A,G11.4,A,G11.4,A,G11.4,A,L1,A,I0)') &
          'scan: lam=[', lam0, ', ', lam1, ']  dlam1=', dlam1, '  dlam2=', dlam2, &
          '  bisec=', bisec, '  nbi=', nbi
      case(2, 4)
        write(*,'(4A)') 'input: eig=', trim(ouf2), '  out=', trim(ouf4)
      case(3)
        write(*,'(A,G11.4,A,I0,4A)') 'refine: dlam1=', dlam1, '  nbi=', nbi, &
          '  in=', trim(ouf2), '  out=', trim(ouf3)
      case(5)
        write(*,'(3A,G11.4)') 'input: eig=', trim(ouf2), '  dl=', dl
    end select
  end if

  select case(task)
    case(1)
      ! MPI parallelism is just here
      ! The interval [lam1,lam2] is split into nthreads subintervals, and each
      ! subinterval is given to one thread.
      my_id=0
      nthreads=1
#if MPI==1
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nthreads,ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD,my_id,ierr)
#endif
      write(cid,'(I3.3)') my_id
      d = (lam1-lam0)/real(nthreads,wp)
      lam02 = lam0 + real(my_id,wp)*d
      lam12 = lam02 + d
      sigf = trim(ouf) // '.' // cid
      eigf = trim(ouf2) // '.' // cid
      write(*,'(A,I2,A,G10.5,A,G10.5,A)') 'Thread ',my_id, &
        ' working on the interval [',lam02,',',lam12,'].'
      if(use_general) then
        call task1(ell1,ell2,ell3,t1,t2,t3,N,lam02,lam12,dlam1,dlam2,nb1,sigf,rc, &
          nsig,bisec,nbi,sig0,eigf,nr,rtol,atol,tans, &
          genus=genus,ell_arr=ell(1:ncuffs),twist_arr=twist(1:ncuffs), &
          pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task1(ell1,ell2,ell3,t1,t2,t3,N,lam02,lam12,dlam1,dlam2,nb1,sigf,rc, &
          nsig,bisec,nbi,sig0,eigf,nr,rtol,atol,tans)
      end if
      ! MPI parallelism ends
#if MPI==1
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
#endif
    case(2)
      if(use_general) then
        call task2(ouf2,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol, &
          tans,sig0,nsig,ouf4=ouf4,alt_infile=ouf3,genus=genus,ell_arr=ell(1:ncuffs), &
          twist_arr=twist(1:ncuffs),pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task2(ouf2,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol, &
          tans,sig0,nsig,ouf4=ouf4,alt_infile=ouf3)
      end if
    case(3)
      if(use_general) then
        call task3(ell1,ell2,ell3,t1,t2,t3,dlam1,N,nb1,rc, &
          nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans,genus=genus,ell_arr=ell(1:ncuffs), &
          twist_arr=twist(1:ncuffs),pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task3(ell1,ell2,ell3,t1,t2,t3,dlam1,N,nb1,rc, &
          nsig,nbi,ouf2,ouf3,nr,rtol,atol,tans)
      end if
    case(4)
      if(use_general) then
        call task4(ouf2,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol, &
          tans,sig0,nsig,alt_infile=ouf3,genus=genus,ell_arr=ell(1:ncuffs), &
          twist_arr=twist(1:ncuffs),pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task4(ouf2,ouf4,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nr,rtol,atol, &
          tans,sig0,nsig,alt_infile=ouf3)
      end if
    case(5)
      if(use_general) then
        call task5(ouf2,ouf5,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nsig,nr,rtol,atol, &
          dl,sig0,tans,alt_infile=ouf3,genus=genus,ell_arr=ell(1:ncuffs), &
          twist_arr=twist(1:ncuffs),pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task5(ouf2,ouf5,ell1,ell2,ell3,t1,t2,t3,N,nb1,rc,nsig,nr,rtol,atol, &
          dl,sig0,tans,alt_infile=ouf3)
      end if
    case default
      call fatal_error('Error: Unknown task.')
  end select
#if MPI==1
  call MPI_finalize(ierr)
#endif
  stop
end program emodes
