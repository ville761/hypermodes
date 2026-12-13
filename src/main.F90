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
  real(WP), parameter :: UNSET_REAL = -huge(one)
  integer, parameter :: UNSET_INT = -huge(0)
  real(WP) :: ell1,ell2,ell3 ! length parameters
  real(WP) :: t1,t2,t3 ! twisting parameters
  real(WP) :: dl ! size of unit cell for plotting
  integer :: N, nb1, nsig, nbi, ns, nr, task, iovar, n_preset
  integer :: ierr,my_id,nthreads,omp_threads
  integer :: genus, chart_mode, svd_mode, npants, ncuffs, nargs, arg_len, arg_stat, ns_pts, k_s
  real(WP) :: ell(MAX_CUFFS), twist(MAX_CUFFS)
  integer :: pants(3, MAX_PANTS)
  real(WP) :: lam0,lam1,dlam1,dlam2,rc,sig0,rtol,atol,lam02,lam12,d,ld,p(6),Lp
  real(WP) :: target_err, p_acc, nb_fac
  real(WP) :: s0, s1, ds, zeta_t0, s_vals(MAX_SVALS)
  real(WP), dimension(:), allocatable :: s_list
  logical :: thereis,bisec,tans,use_general,explicit_input
  character(len=24) :: mode_str, svd_str
  character(len=100) :: ouf,ouf2,ouf3,ouf4,ouf5,ouf6,sigf,eigf
  character(len=200) :: iomsg_buf
  character(len=512) :: input_file
  character(len=3) :: cid
  logical :: show_help, show_version
  ! input parameters
  namelist /input/ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf, &
    nsig,bisec,nbi,sig0,ouf2,nr,rtol,atol,dl,task,tans, &
    ouf3,Lp, ouf4, ouf6, genus, ell, twist, pants, chart_mode, svd_mode, target_err, &
    s0, s1, ds, s_vals, zeta_t0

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
  N = UNSET_INT
  ! optional accuracy target preset (resolved if set in namelist or --target-err)
  target_err = UNSET_REAL
  ! lower boundary of the lambda range
  lam0 = 0.0_wp
  ! upper boundary
  lam1 = 20.0_wp
  ! number of boundary points on the shortest side of the octagon
  nb1 = UNSET_INT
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
  ouf6 = 'zeta.dat'
  ! spectral zeta function defaults (task = 7)
  s0 = -2.0_wp
  s1 = 4.0_wp
  ds = 0.5_wp
  s_vals = UNSET_REAL
  zeta_t0 = zero
  rc = -0.8_wp
  ! minimum dlam (sentinel resolved after reading genus / target_err)
  dlam1 = UNSET_REAL
  ! maximum dlam 
  dlam2 = 0.1_wp
  ! number of singular values requested
  nsig = 6
  ! whether to use the bisection search
  bisec = .true.
  ! number of iterations in the bisection search
  nbi = UNSET_INT
  ! if the singular values gets lower than sig0, search algorithm is launched
  ! this is now also used to choose those singular values which are
  ! deemed to indicate an eigenvalue
  sig0 = 0.1
  ! number of radial points used in the calculation of the normalisation
  ! Use higher numbers for the error estimate
  nr = UNSET_INT
  ! relative and absolute tolerances used in the calculation of the basis functions
  rtol = UNSET_REAL
  atol = UNSET_REAL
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
  show_help = .false.
  show_version = .false.
  call walk_cli_args(input_file, explicit_input, show_help, show_version, apply=.false.)
  if(show_help) then
    call print_cli_help()
#if MPI==1
    call MPI_finalize(ierr)
#endif
    stop
  end if
  if(show_version) then
    write(*, '(A)') 'hypermodes ' // HYPERMODES_VERSION
#if MPI==1
    call MPI_finalize(ierr)
#endif
    stop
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
  call walk_cli_args(input_file, explicit_input, show_help, show_version, apply=.true.)

  use_general = (genus /= 2 .or. any(pants /= 0) .or. any(ell > zero) .or. chart_mode /= 0 .or. svd_mode /= 0)

  if(target_err /= UNSET_REAL) then
    if(target_err <= zero .or. target_err >= one) then
      call fatal_error('Error in input.dat: target_err must be strictly between 0 and 1.')
    end if
    p_acc = min(13.0_wp, max(3.0_wp, -log10(target_err)))
    if(N == UNSET_INT) then
      n_preset = max(12, ceiling(3.5_wp * p_acc - 4.0_wp))
      if((task == 1 .or. task == 6) .and. lam1 > 10.0_wp) then
        n_preset = n_preset + nint(0.8_wp * (sqrt(lam1) - sqrt(10.0_wp)))
      end if
      N = n_preset
    end if
    if(nb1 == UNSET_INT) then
      if(use_general .and. chart_mode == 1) then
        nb_fac = merge(1.35_wp, 1.25_wp, task == 2 .or. task == 4 .or. task == 6)
        nb1 = max(14, ceiling(nb_fac * real(max(1, N), wp)))
      else
        nb_fac = merge(0.95_wp, 0.85_wp, task == 2 .or. task == 4 .or. task == 6)
        nb1 = max(10, ceiling(nb_fac * real(max(1, N), wp)))
      end if
    end if
    if(nr == UNSET_INT) nr = max(10, min(40, ceiling(2.0_wp * p_acc)))
    if(nbi == UNSET_INT) nbi = max(5, min(22, ceiling(1.5_wp * p_acc)))
    if(rtol == UNSET_REAL) rtol = max(1.0e-14_wp, min(1.0e-6_wp, target_err * 1.0e-3_wp))
    if(atol == UNSET_REAL) atol = rtol
    if(dlam1 == UNSET_REAL) then
      if(task == 1 .or. task == 6) then
        if(genus > 2) then
          if(p_acc >= 10.0_wp) then
            dlam1 = min(3.0e-3_wp, 0.03_wp / real(genus - 1, wp))
          else
            dlam1 = min(5.0e-3_wp, 0.05_wp / real(genus - 1, wp))
          end if
        else
          dlam1 = merge(2.0e-3_wp, 5.0e-3_wp, p_acc >= 10.0_wp)
        end if
      else if(task == 3) then
        dlam1 = max(1.0e-5_wp, min(1.0e-2_wp, sqrt(target_err)))
      else
        dlam1 = 1.0e-3_wp
      end if
    end if
  end if

  if(N == UNSET_INT) N = 40
  if(nb1 == UNSET_INT) nb1 = 25
  if(nr == UNSET_INT) nr = 50
  if(nbi == UNSET_INT) nbi = 7
  if(rtol == UNSET_REAL) rtol = 1.0e-10_wp
  if(atol == UNSET_REAL) atol = 1.0e-10_wp

  if(N < 0 .or. nb1 < 2 .or. nr < 2) then
    call fatal_error('Error in input.dat: Invalid N (< 0), nb1 (< 2), or nr (< 2).')
  end if
  if(rtol <= zero .or. atol < zero) then
    call fatal_error('Error in input.dat: rtol must be > 0 and atol >= 0.')
  end if
  if(nsig < 1) then
    call fatal_error('Error in input.dat: nsig must be >= 1.')
  end if

  if(task == 7) then
    if(genus < 2) then
      call fatal_error('Error in input.dat: genus must be >= 2 for task 7.')
    end if
    if(zeta_t0 < zero) then
      call fatal_error('Error in input.dat: zeta_t0 must be >= 0 (0 = auto) for task 7.')
    end if
    if(any(s_vals /= UNSET_REAL)) then
      ns_pts = count(s_vals /= UNSET_REAL)
      allocate(s_list(ns_pts))
      ns_pts = 0
      do k_s = 1, MAX_SVALS
        if(s_vals(k_s) /= UNSET_REAL) then
          ns_pts = ns_pts + 1
          s_list(ns_pts) = s_vals(k_s)
        end if
      end do
    else
      if(s1 < s0) then
        call fatal_error('Error in input.dat: s1 must be >= s0 for task 7.')
      end if
      if(s1 == s0) then
        ns_pts = 1
        allocate(s_list(1))
        s_list(1) = s0
      else
        if(ds <= zero) then
          call fatal_error('Error in input.dat: ds must be > 0 for task 7.')
        end if
        ns_pts = floor((s1 - s0) / ds + 1.0e-9_wp) + 1
        allocate(s_list(ns_pts))
        do k_s = 1, ns_pts
          s_list(k_s) = s0 + real(k_s - 1, wp) * ds
        end do
      end if
    end if
  else if(use_general) then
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

  if(dlam1 == UNSET_REAL) then
    if((task == 1 .or. task == 6) .and. genus > 2) then
      dlam1 = min(5.0e-3_wp, 0.05_wp / real(genus - 1, wp))
    else
      dlam1 = 1.0e-3_wp
    end if
  end if

  if((task == 1 .or. task == 6) .and. (dlam1 <= zero .or. lam1 < lam0 .or. dlam2 < zero)) then
    call fatal_error('Error in input.dat: Invalid lambda range or step parameters for task 1/6.')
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
  if(task >= 1 .and. task <= 6) then
    write(*,'(A,I1,A,I0,5A,I0)') 'hypermodes: task=', task, '  genus=', genus, &
      '  mode=', trim(mode_str), '  svd=', trim(svd_str), '  threads=', omp_threads
    if(target_err /= UNSET_REAL) then
      write(*,'(A,G10.3)') 'preset: target_err=', target_err
    end if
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
      case(6)
        write(*,'(A,G11.4,A,G11.4,A,G11.4,A,I0,5A)') &
          'pipeline: lam=[', lam0, ', ', lam1, ']  dlam1=', dlam1, '  nbi=', nbi, &
          '  out=', trim(ouf3), '.000, ', trim(ouf4)
    end select
  else if(task == 7) then
    write(*,'(A,I1,A,I0,4A)') 'hypermodes: task=', task, '  genus=', genus, &
      '  in=', trim(ouf2), '  out=', trim(ouf6)
    if(zeta_t0 > zero) then
      write(*,'(A,I0,A,G11.4,A,G11.4,A,G11.4)') &
        'zeta: n_s=', size(s_list), '  s=[', minval(s_list), ', ', maxval(s_list), &
        ']  t0=', zeta_t0
    else
      write(*,'(A,I0,A,G11.4,A,G11.4,A)') &
        'zeta: n_s=', size(s_list), '  s=[', minval(s_list), ', ', maxval(s_list), &
        ']  t0=auto'
    end if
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
    case(6)
      if(use_general) then
        call task6(ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf,rc, &
          nsig,nbi,sig0,ouf2,ouf3,ouf4,nr,rtol,atol,tans, &
          genus=genus,ell_arr=ell(1:ncuffs),twist_arr=twist(1:ncuffs), &
          pants_arr=pants(:,1:npants),chart_mode=chart_mode,svd_mode=svd_mode)
      else
        call task6(ell1,ell2,ell3,t1,t2,t3,N,lam0,lam1,dlam1,dlam2,nb1,ouf,rc, &
          nsig,nbi,sig0,ouf2,ouf3,ouf4,nr,rtol,atol,tans)
      end if
    case(7)
      call task7(ouf2, ouf6, genus, sig0, rtol, s_list, zeta_t0, alt_infile=ouf3)
      if(allocated(s_list)) deallocate(s_list)
    case default
      call fatal_error('Error: Unknown task.')
  end select
#if MPI==1
  call MPI_finalize(ierr)
#endif
  stop

contains

  pure function normalize_opt_name(raw) result(norm)
    character(len=*), intent(in) :: raw
    character(len=len(raw)) :: norm
    integer :: k, ic
    do k = 1, len(raw)
      ic = iachar(raw(k:k))
      if(ic >= iachar('A') .and. ic <= iachar('Z')) then
        norm(k:k) = achar(ic + 32)
      else if(raw(k:k) == '_') then
        norm(k:k) = '-'
      else
        norm(k:k) = raw(k:k)
      end if
    end do
  end function normalize_opt_name

  pure function to_lower_str(raw) result(low)
    character(len=*), intent(in) :: raw
    character(len=len(raw)) :: low
    integer :: k, ic
    do k = 1, len(raw)
      ic = iachar(raw(k:k))
      if(ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(k:k) = achar(ic + 32)
      else
        low(k:k) = raw(k:k)
      end if
    end do
  end function to_lower_str

  subroutine parse_int_opt(flag, val, out_val)
    character(len=*), intent(in) :: flag, val
    integer, intent(out) :: out_val
    character(len=512) :: s
    integer :: k, nch, start_idx, ios

    s = adjustl(val)
    nch = len_trim(s)
    if(nch == 0) call fatal_error('Error in main: Empty integer value for ' // trim(flag) // '.')
    start_idx = 1
    if(s(1:1) == '+' .or. s(1:1) == '-') start_idx = 2
    if(start_idx > nch) call fatal_error('Error in main: Invalid integer "' // trim(val) // '" for ' // trim(flag) // '.')
    do k = start_idx, nch
      if(s(k:k) < '0' .or. s(k:k) > '9') then
        call fatal_error('Error in main: Invalid integer "' // trim(val) // '" for ' // trim(flag) // '.')
      end if
    end do
    read(s(1:nch), *, iostat=ios) out_val
    if(ios /= 0) call fatal_error('Error in main: Failed parsing integer "' // trim(val) // '" for ' // trim(flag) // '.')
  end subroutine parse_int_opt

  subroutine parse_real_opt(flag, val, out_val)
    character(len=*), intent(in) :: flag, val
    real(WP), intent(out) :: out_val
    character(len=512) :: s
    integer :: ios

    s = adjustl(val)
    if(len_trim(s) == 0 .or. index(trim(s), ',') > 0 .or. index(trim(s), '/') > 0) then
      call fatal_error('Error in main: Invalid real value "' // trim(val) // '" for ' // trim(flag) // '.')
    end if
    read(s, *, iostat=ios) out_val
    if(ios /= 0) then
      call fatal_error('Error in main: Invalid real value "' // trim(val) // '" for ' // trim(flag) // '.')
    end if
  end subroutine parse_real_opt

  subroutine parse_bool_opt(flag, val, out_val)
    character(len=*), intent(in) :: flag, val
    logical, intent(out) :: out_val
    character(len=32) :: s

    s = to_lower_str(adjustl(val))
    select case(trim(s))
      case('true', '.true.', 't', '1', 'yes')
        out_val = .true.
      case('false', '.false.', 'f', '0', 'no')
        out_val = .false.
      case default
        call fatal_error('Error in main: Invalid logical value "' // trim(val) // '" for ' // trim(flag) // '.')
    end select
  end subroutine parse_bool_opt

  subroutine handle_cli_option(flag_raw, opt_name, val, apply, matched)
    character(len=*), intent(in) :: flag_raw, opt_name, val
    logical, intent(in) :: apply
    logical, intent(out) :: matched
    integer :: tmp_i
    real(WP) :: tmp_r
    logical :: tmp_l

    matched = .true.
    select case(trim(opt_name))
      case('--task')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) task = tmp_i
      case('--n')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) N = tmp_i
      case('--nb1')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) nb1 = tmp_i
      case('--nr')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) nr = tmp_i
      case('--nsig')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) nsig = tmp_i
      case('--nbi')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) nbi = tmp_i
      case('--genus')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) genus = tmp_i
      case('--chart-mode')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) chart_mode = tmp_i
      case('--svd-mode')
        call parse_int_opt(flag_raw, val, tmp_i); if(apply) svd_mode = tmp_i
      case('--lam0')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) lam0 = tmp_r
      case('--lam1')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) lam1 = tmp_r
      case('--dlam1')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) dlam1 = tmp_r
      case('--dlam2')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) dlam2 = tmp_r
      case('--sig0')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) sig0 = tmp_r
      case('--target-err')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) target_err = tmp_r
      case('--rtol')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) rtol = tmp_r
      case('--atol')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) atol = tmp_r
      case('--dl')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) dl = tmp_r
      case('--ell1')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) ell1 = tmp_r
      case('--ell2')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) ell2 = tmp_r
      case('--ell3')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) ell3 = tmp_r
      case('--t1')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) t1 = tmp_r
      case('--t2')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) t2 = tmp_r
      case('--t3')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) t3 = tmp_r
      case('--rc')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) rc = tmp_r
      case('--s0')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) s0 = tmp_r
      case('--s1')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) s1 = tmp_r
      case('--ds')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) ds = tmp_r
      case('--zeta-t0', '--t0')
        call parse_real_opt(flag_raw, val, tmp_r); if(apply) zeta_t0 = tmp_r
      case('--bisec')
        call parse_bool_opt(flag_raw, val, tmp_l); if(apply) bisec = tmp_l
      case('--tans')
        call parse_bool_opt(flag_raw, val, tmp_l); if(apply) tans = tmp_l
      case('--ouf')
        if(len_trim(val) > len(ouf)) call fatal_error('Error in main: Value too long for --ouf.')
        if(apply) ouf = trim(val)
      case('--ouf2')
        if(len_trim(val) > len(ouf2)) call fatal_error('Error in main: Value too long for --ouf2.')
        if(apply) ouf2 = trim(val)
      case('--ouf3')
        if(len_trim(val) > len(ouf3)) call fatal_error('Error in main: Value too long for --ouf3.')
        if(apply) ouf3 = trim(val)
      case('--ouf4')
        if(len_trim(val) > len(ouf4)) call fatal_error('Error in main: Value too long for --ouf4.')
        if(apply) ouf4 = trim(val)
      case('--ouf6')
        if(len_trim(val) > len(ouf6)) call fatal_error('Error in main: Value too long for --ouf6.')
        if(apply) ouf6 = trim(val)
      case default
        matched = .false.
    end select
  end subroutine handle_cli_option

  subroutine walk_cli_args(in_file, has_explicit_in, help_requested, version_requested, apply)
    character(len=*), intent(inout) :: in_file
    logical, intent(inout) :: has_explicit_in, help_requested, version_requested
    logical, intent(in) :: apply

    integer :: i, total_args, alen, astat, eq_pos
    character(len=512) :: arg, flag_raw, opt_name, val
    logical :: seen_pos, matched

    total_args = command_argument_count()
    seen_pos = .false.
    i = 1
    do while(i <= total_args)
      call get_command_argument(i, arg, length=alen, status=astat)
      if(astat /= 0 .or. alen <= 0 .or. alen > len(arg)) then
        call fatal_error('Error in main: Invalid or overly long command-line argument.')
      end if

      if(trim(arg) == '-h' .or. trim(arg) == '--help') then
        help_requested = .true.
        return
      end if
      if(trim(arg) == '-V' .or. trim(arg) == '--version') then
        version_requested = .true.
        return
      end if

      if(len_trim(arg) >= 2 .and. arg(1:2) == '--') then
        eq_pos = index(arg, '=')
        if(eq_pos > 0) then
          flag_raw = arg(1:eq_pos-1)
          opt_name = normalize_opt_name(trim(flag_raw))
          val = arg(eq_pos+1:)
          if(len_trim(val) == 0) then
            call fatal_error('Error in main: Missing value for option: ' // trim(flag_raw))
          end if
          call handle_cli_option(flag_raw, opt_name, val, apply, matched)
          if(.not. matched) then
            call fatal_error('Error in main: Unknown command-line option: ' // trim(flag_raw))
          end if
          i = i + 1
        else
          flag_raw = trim(arg)
          opt_name = normalize_opt_name(trim(flag_raw))
          call handle_cli_option(flag_raw, opt_name, '0', .false., matched)
          if(.not. matched) then
            ! Non-numeric/non-bool flags (strings like --ouf) reject '0' in integer check?
            ! Wait: '0' is valid for int, real, bool, and string!
            call fatal_error('Error in main: Unknown command-line option: ' // trim(flag_raw))
          end if
          if(i + 1 > total_args) then
            call fatal_error('Error in main: Missing value for option: ' // trim(flag_raw))
          end if
          call get_command_argument(i + 1, val, length=alen, status=astat)
          if(astat /= 0 .or. alen <= 0 .or. alen > len(val)) then
            call fatal_error('Error in main: Invalid or overly long value for ' // trim(flag_raw))
          end if
          call handle_cli_option(flag_raw, opt_name, val, apply, matched)
          i = i + 2
        end if
      else if(arg(1:1) == '-') then
        call fatal_error('Error in main: Unknown command-line option: ' // trim(arg))
      else
        if(seen_pos) then
          call fatal_error('Error in main: Expected at most one positional input file argument.')
        end if
        if(.not. apply) then
          in_file = trim(arg)
          has_explicit_in = .true.
        end if
        seen_pos = .true.
        i = i + 1
      end if
    end do
  end subroutine walk_cli_args

  subroutine print_cli_help()
    write(*, '(A)') 'Usage: hypermodes [input_file] [--option value ...]'
    write(*, '(A)') '  Reads Fortran &input namelist from input_file (default: input.dat),'
    write(*, '(A)') '  then applies any CLI flag overrides (--flag val or --flag=val).'
    write(*, '(A)') ''
    write(*, '(A)') 'Common options:'
    write(*, '(A)') '  --task <1..7>           1=scan, 2=eigvecs, 3=refine, 4=error, 5=plot, 6=pipeline, 7=zeta'
    write(*, '(A)') '  --genus <int>           Surface genus (2..20; >= 2 for task=7)'
    write(*, '(A)') '  --chart-mode <0|1|2>    Chart mode: 0=auto/legacy, 1=Option A, 2=Option B'
    write(*, '(A)') '  --svd-mode <0|1|2>      SVD backend: 0=auto, 1=dense, 2=sparse LOBPCG'
    write(*, '(A)') '  --N <int> --nb1 <int>   Fourier cutoff N and boundary GL points nb1'
    write(*, '(A)') '  --nr <int> --nbi <int>  Collar GL points nr and Brent refinement steps nbi'
    write(*, '(A)') '  --target-err <r>        Auto-select coupled N, nb1, nr, nbi, rtol, dlam1'
    write(*, '(A)') '  --lam0 <r> --lam1 <r>   Eigenvalue search interval [lam0, lam1]'
    write(*, '(A)') '  --dlam1 <r> --dlam2 <r> Minimum and adaptive lambda step sizes'
    write(*, '(A)') '  --nsig <int> --sig0 <r> Tracked singular values and detection threshold'
    write(*, '(A)') '  --rtol <r> --atol <r>   Radial ODE Taylor tolerances'
    write(*, '(A)') '  --bisec <bool> --tans <bool>  Refinement and tangential continuity flags'
    write(*, '(A)') '  --ell1..3 <r> --t1..3 <r> --rc <r>  Genus-2 lengths, twists, collar cutoff'
    write(*, '(A)') '  --dl <r>                Plot grid spacing (task=5)'
    write(*, '(A)') '  --s0 <r> --s1 <r> --ds <r>  Spectral zeta argument grid [s0, s1] step ds (task=7)'
    write(*, '(A)') '  --zeta-t0 <r> (--t0)    Heat-trace splitting t0 (0 = auto plateau, task=7)'
    write(*, '(A)') '  --ouf/--ouf2/--ouf3/--ouf4/--ouf6 <name>  Output/input basenames'
    write(*, '(A)') '  -h, --help              Show this help message and exit'
    write(*, '(A)') '  -V, --version           Show version information and exit'
  end subroutine print_cli_help

end program emodes
