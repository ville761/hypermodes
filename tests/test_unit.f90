program test_unit
  ! Automated unit test suite for core hypermodes modules.
  use params
  use test_harness
  implicit none

  call test_util_gauss_legendre()
  call test_util_sort()
  call test_util_brent_min_step()
  call test_fermi_coordinates()
  call test_basis_analytic_and_wronskian()
  call test_basis_real_vs_complex()
  call test_basis_chart_modes()
  call test_linalg_qr_and_rlinsolve()
  call test_linalg_subspace_svd()
  call test_linalg_complex_lapack()
  call test_surface_bolza_ground_state()
  call test_surface_multichart_bolza_and_dumbbell()
  call test_surface_sparse_vs_dense_svd()
  call test_surface_error_certification()
  call test_zeta_special_functions()
  call test_zeta_identities_and_truncation()

  call test_summary()

contains

  subroutine test_util_gauss_legendre()
    use util, only : gauss_legendre
    integer, parameter :: n_cases(5) = [1, 2, 5, 16, 32]
    integer :: ic, n, i, k
    real(WP), dimension(:), allocatable :: x, w
    real(WP) :: approx, exact

    call begin_test('util: gauss_legendre weights, symmetry, ordering, and exactness')
    do ic = 1, size(n_cases)
      n = n_cases(ic)
      allocate(x(n), w(n))
      call gauss_legendre(n, x, w)

      call assert_near_real(sum(w), two, 1.0e-13_wp, 'weight sum /= 2')
      do i = 1, n
        call assert_near_real(x(i), -x(n + 1 - i), 1.0e-14_wp, 'node symmetry failed')
        call assert_near_real(w(i), w(n + 1 - i), 1.0e-14_wp, 'weight symmetry failed')
        if(i < n) then
          call assert_true(x(i) < x(i + 1), 'nodes not strictly ascending')
        end if
      end do

      do k = 0, n - 1
        approx = sum(w * (x**(2*k)))
        exact = two / real(2*k + 1, wp)
        call assert_near_real(approx, exact, 1.0e-13_wp, 'even monomial integral mismatch')
      end do

      if(n == 16) then
        approx = sum(w * exp(x))
        exact = exp(one) - exp(-one)
        call assert_near_real(approx, exact, 1.0e-14_wp, 'exp(x) integral mismatch')
      end if

      deallocate(x, w)
    end do
    call end_test()
  end subroutine test_util_gauss_legendre

  subroutine test_util_sort()
    use util, only : sort
    integer, parameter :: n = 7
    real(WP) :: x(n), y(n)
    integer :: ix(n), i

    call begin_test('util: sort ascending and descending index tables')
    x = [3.5_wp, -1.2_wp, 7.0_wp, 0.0_wp, 2.1_wp, -4.4_wp, 2.1_wp]

    call sort(x, y, ix)
    do i = 1, n
      call assert_near_real(x(ix(i)), y(i), 1.0e-15_wp, 'ascending index table mismatch')
      if(i < n) call assert_true(y(i) <= y(i + 1), 'ascending sort order violated')
    end do

    call sort(x, y, ix, dir=-1)
    do i = 1, n
      call assert_near_real(x(ix(i)), y(i), 1.0e-15_wp, 'descending index table mismatch')
      if(i < n) call assert_true(y(i) >= y(i + 1), 'descending sort order violated')
    end do
    call end_test()
  end subroutine test_util_sort

  subroutine run_brent_test_case(a0, x0, b0, x_star, floor_val, cubic_coeff, max_evals, tol_x, label)
    use util, only : brent_min_step
    real(WP), intent(in) :: a0, x0, b0, x_star, floor_val, cubic_coeff, tol_x
    integer, intent(in) :: max_evals
    character(len=*), intent(in) :: label
    real(WP) :: a, b, x, fx, w, fw, v, fv, d_step, e_step, tol1, u, fu, f_a0, f_b0
    logical :: converged
    integer :: it, evals

    a = a0
    b = b0
    x = x0
    fx = (x - x_star)**2 + floor_val + cubic_coeff * (x - x_star)**3
    f_a0 = (a0 - x_star)**2 + floor_val + cubic_coeff * (a0 - x_star)**3
    f_b0 = (b0 - x_star)**2 + floor_val + cubic_coeff * (b0 - x_star)**3
    if(f_a0 <= f_b0) then
      w = a0; fw = f_a0; v = b0; fv = f_b0
    else
      w = b0; fw = f_b0; v = a0; fv = f_a0
    end if
    e_step = two * (b - a)
    d_step = b - a
    evals = 0

    do it = 1, max_evals
      tol1 = 4.0_wp * eps * max(one, abs(x))
      call brent_min_step(a, b, x, fx, w, fw, v, fv, d_step, e_step, tol1, u, converged)
      if(converged) exit
      evals = evals + 1
      fu = (u - x_star)**2 + floor_val + cubic_coeff * (u - x_star)**3
      if(fu <= fx) then
        if(u < x) then
          b = x
        else
          a = x
        end if
        v = w; fv = fw; w = x; fw = fx; x = u; fx = fu
      else
        if(u < x) then
          a = u
        else
          b = u
        end if
        if(fu <= fw .or. w == x) then
          v = w; fv = fw; w = u; fw = fu
        else if(fu <= fv .or. v == x .or. v == w) then
          v = u; fv = fu
        end if
      end if
      if(abs(x - x_star) <= tol_x) exit
    end do

    call assert_near_real(x, x_star, tol_x, trim(label) // ': minimum mismatch')
    call assert_true(evals <= max_evals, trim(label) // ': exceeded max evals')
  end subroutine run_brent_test_case

  subroutine test_util_brent_min_step()
    call begin_test('util: brent_min_step quadratic and floored skewed convergence')
    call run_brent_test_case(3.81_wp, 3.83_wp, 3.87_wp, 3.83888725884306_wp, zero, zero, 4, 1.0e-13_wp, 'quadratic')
    call run_brent_test_case(5.32_wp, 5.36_wp, 5.39_wp, 5.35360134118940_wp, 1.0e-20_wp, 0.05_wp, 7, 1.0e-11_wp, 'skewed')
    call end_test()
  end subroutine test_util_brent_min_step

  subroutine test_fermi_coordinates()
    use fermi, only : fermi2rect, rect2fermi, dist, project, unproject
    integer, parameter :: n = 5
    real(WP) :: r_in(n), t_in(n), r_out(n), t_out(n), r_vec(n), t_vec(n)
    complex(WP) :: z(n), z0, z1, zproj
    real(WP) :: dval
    integer :: i

    call begin_test('fermi: coordinate round-trips, hyperbolic distance, and project/unproject')
    r_in = [-1.8_wp, -0.35_wp, 0.0_wp, 0.42_wp, 2.3_wp]
    t_in = [-0.9_wp, 1.2_wp, 0.0_wp, -0.4_wp, 1.7_wp]

    do i = 1, n
      call fermi2rect(r_in(i), t_in(i), z(i))
      call rect2fermi(z(i), r_out(i), t_out(i))
      call assert_near_real(r_out(i), r_in(i), 1.0e-13_wp, 'scalar r round-trip failed')
      call assert_near_real(t_out(i), t_in(i), 1.0e-13_wp, 'scalar t round-trip failed')
    end do

    call rect2fermi(z, r_vec, t_vec)
    do i = 1, n
      call assert_near_real(r_vec(i), r_in(i), 1.0e-13_wp, 'vector r round-trip failed')
      call assert_near_real(t_vec(i), t_in(i), 1.0e-13_wp, 'vector t round-trip failed')
    end do

    call assert_near_real( &
      dist(cmplx(zero, exp(-0.7_wp), wp), cmplx(zero, exp(1.3_wp), wp)), &
      2.0_wp, 1.0e-13_wp, 'vertical geodesic distance mismatch')
    call assert_near_real(dist(z(1), z(5)), dist(z(5), z(1)), 1.0e-13_wp, 'distance symmetry failed')

    z0 = cmplx(cos(0.7_wp), sin(0.7_wp), wp)
    do i = 1, 2
      dval = merge(0.45_wp, -0.30_wp, i == 1)
      z1 = unproject(z0, zero, one, dval)
      call assert_near_real(dist(z1, z0), abs(dval), 1.0e-12_wp, 'unproject distance mismatch')
      zproj = project(z1, zero, one)
      call assert_near_complex(zproj, z0, 1.0e-12_wp, 'project(unproject(z0)) mismatch')
    end do
    call end_test()
  end subroutine test_fermi_coordinates

  subroutine test_basis_analytic_and_wronskian()
    use basis, only : rfun_both_sorted
    integer, parameter :: nr = 5
    real(WP) :: rs(nr), p0(nr), dp0(nr), p1(nr), dp1(nr), ell, rtol, atol, wr, wscale
    integer :: ix(nr), i, k, ierr
    integer, parameter :: m_cases(4) = [0, 5, 20, 35]
    real(WP), parameter :: lam_cases(4) = [15.0_wp, 3.83888725884306_wp, 18.6588196272474_wp, 20.0_wp]

    call begin_test('basis: analytic m=0,lam=0 solution, Wronskian invariant, and ierr guard')
    rs = [0.0_wp, 0.25_wp, 0.7_wp, 1.5_wp, 2.5_wp]
    ix = [1, 2, 3, 4, 5]
    ell = 4.896904895356152_wp
    rtol = 1.0e-13_wp
    atol = 1.0e-13_wp

    call rfun_both_sorted(0, ell, zero, rs, ix, rtol, atol, p0, dp0, p1, dp1, ierr)
    call assert_eq_int(ierr, 0, 'unexpected ierr at m=0, lam=0')
    do i = 1, nr
      call assert_near_real(p0(i), atan(rs(i)), 1.0e-12_wp, 'atan(r) mismatch')
      call assert_near_real(dp0(i), one / (one + rs(i)**2), 1.0e-12_wp, '1/(1+r^2) mismatch')
      call assert_near_real(p1(i), one, 1.0e-12_wp, 'p1 constant mismatch')
      call assert_near_real(dp1(i), zero, 1.0e-12_wp, 'dp1 zero mismatch')
    end do

    do k = 1, size(m_cases)
      call rfun_both_sorted(m_cases(k), ell, lam_cases(k), rs, ix, rtol, atol, p0, dp0, p1, dp1, ierr)
      call assert_eq_int(ierr, 0, 'unexpected ierr in Wronskian check')
      do i = 1, nr
        wr = (one + rs(i)**2) * (p1(i) * dp0(i) - p0(i) * dp1(i))
        wscale = max(one, (one + rs(i)**2) * (abs(p1(i) * dp0(i)) + abs(p0(i) * dp1(i))))
        call assert_near_real(wr / wscale, one / wscale, 1.0e-10_wp, 'Wronskian invariant violated')
      end do
    end do

    call rfun_both_sorted(0, -one, zero, rs, ix, rtol, atol, p0, dp0, p1, dp1, ierr)
    call assert_eq_int(ierr, 1, 'expected ierr=1 for negative ell')
    call rfun_both_sorted(0, ell, zero, rs, ix, -one, atol, p0, dp0, p1, dp1, ierr)
    call assert_eq_int(ierr, 1, 'expected ierr=1 for negative rtol')
    call end_test()
  end subroutine test_basis_analytic_and_wronskian

  subroutine test_basis_real_vs_complex()
    use basis, only : fz_both, fz_both_real
    integer, parameter :: N = 6, nz = 5, nm = 2*(2*N+1)
    real(WP) :: r(nz), t(nz), ell, lam, rtol, atol
    real(WP) :: fr(nz, nm), dfr_r(nz, nm), dft_r(nz, nm)
    complex(WP) :: fc(nz, nm), dfr_c(nz, nm), dft_c(nz, nm)
    complex(WP) :: c_plus, c_minus
    integer :: i, m, c0, c1, c

    call begin_test('basis: fz_both_real matches real/imag transformation of fz_both')
    r = [-1.1_wp, -0.2_wp, 0.0_wp, 0.45_wp, 1.8_wp]
    t = [0.1_wp, -0.7_wp, 0.0_wp, 1.3_wp, 2.4_wp]
    ell = 4.8969_wp
    lam = 5.3536_wp
    rtol = 1.0e-13_wp
    atol = 1.0e-13_wp

    call fz_both(ell, lam, N, r, t, rtol, atol, fc, dfr_c, dft_c)
    call fz_both_real(ell, lam, N, r, t, rtol, atol, fr, dfr_r, dft_r)

    c0 = N + 1
    c1 = 3*N + 2
    do i = 1, nz
      call assert_near_real(fr(i, c0), real(fc(i, c0), wp), 1.0e-12_wp, 'm=0 f antisym mismatch')
      call assert_near_real(dfr_r(i, c0), real(dfr_c(i, c0), wp), 1.0e-12_wp, 'm=0 dfr antisym mismatch')
      call assert_near_real(dft_r(i, c0), real(dft_c(i, c0), wp), 1.0e-12_wp, 'm=0 dft antisym mismatch')
      call assert_near_real(fr(i, c1), real(fc(i, c1), wp), 1.0e-12_wp, 'm=0 f sym mismatch')
      call assert_near_real(dfr_r(i, c1), real(dfr_c(i, c1), wp), 1.0e-12_wp, 'm=0 dfr sym mismatch')
      call assert_near_real(dft_r(i, c1), real(dft_c(i, c1), wp), 1.0e-12_wp, 'm=0 dft sym mismatch')

      do m = 1, N
        do c = c0, c1, c1 - c0
          c_plus  = (fc(i, c + m) + fc(i, c - m)) / roottwo
          c_minus = (fc(i, c + m) - fc(i, c - m)) / (iu * roottwo)
          call assert_near_real(fr(i, c + m), real(c_plus, wp), 1.0e-12_wp, 'f real cos mode mismatch')
          call assert_near_real(fr(i, c - m), real(c_minus, wp), 1.0e-12_wp, 'f real sin mode mismatch')

          c_plus  = (dfr_c(i, c + m) + dfr_c(i, c - m)) / roottwo
          c_minus = (dfr_c(i, c + m) - dfr_c(i, c - m)) / (iu * roottwo)
          call assert_near_real(dfr_r(i, c + m), real(c_plus, wp), 1.0e-12_wp, 'dfr real cos mode mismatch')
          call assert_near_real(dfr_r(i, c - m), real(c_minus, wp), 1.0e-12_wp, 'dfr real sin mode mismatch')

          c_plus  = (dft_c(i, c + m) + dft_c(i, c - m)) / roottwo
          c_minus = (dft_c(i, c + m) - dft_c(i, c - m)) / (iu * roottwo)
          call assert_near_real(dft_r(i, c + m), real(c_plus, wp), &
            1.0e-12_wp * max(one, abs(real(c_plus, wp))), 'dft real cos mode mismatch')
          call assert_near_real(dft_r(i, c - m), real(c_minus, wp), &
            1.0e-12_wp * max(one, abs(real(c_minus, wp))), 'dft real sin mode mismatch')
        end do
      end do
    end do
    call end_test()
  end subroutine test_basis_real_vs_complex

  subroutine test_linalg_qr_and_rlinsolve()
    use linalg, only : qr0, qr_r, rlinsolve
    integer, parameter :: m = 10, n = 5
    real(WP) :: A(m, n), Q(m, n), R(n, n), R2(n, n), eye(n, n)
    real(WP) :: wr(n), vr(n)
    complex(WP) :: Rc(n, n), wc(n), vc(n)
    integer :: i, j

    call begin_test('linalg: qr0, qr_r, and real/complex rlinsolve')
    do j = 1, n
      do i = 1, m
        A(i, j) = sin(real(i * j, wp)) + 0.1_wp * real(i, wp)
        if(i == j) A(i, j) = A(i, j) + two
      end do
    end do

    call qr0(A, Q, R)
    eye = zero
    do i = 1, n
      eye(i, i) = one
    end do
    call assert_near_real(maxval(abs(matmul(transpose(Q), Q) - eye)), zero, 1.0e-13_wp, 'Q not orthonormal')
    call assert_near_real(maxval(abs(matmul(Q, R) - A)), zero, 1.0e-13_wp, 'QR reconstruction failed')

    call qr_r(A, R2)
    call assert_near_real( &
      maxval(abs(matmul(transpose(R2), R2) - matmul(transpose(A), A))), &
      zero, 1.0e-12_wp, 'qr_r Gram matrix mismatch')
    do j = 1, n
      do i = j + 1, n
        call assert_near_real(R2(i, j), zero, 1.0e-15_wp, 'qr_r not upper triangular')
      end do
    end do

    do j = 1, n
      vr(j) = real(j, wp) - 0.5_wp
    end do
    call rlinsolve(R, vr, wr)
    call assert_near_real(maxval(abs(matmul(R, wr) - vr)), zero, 1.0e-13_wp, 'real rlinsolve residual too large')

    Rc = zero
    do i = 1, n
      do j = i, n
        Rc(i, j) = cmplx(R(i, j), 0.25_wp * real(j - i + 1, wp), wp)
      end do
      vc(i) = cmplx(real(i, wp), -0.5_wp * real(i, wp), wp)
    end do
    call rlinsolve(Rc, vc, wc)
    call assert_near_real(maxval(abs(matmul(Rc, wc) - vc)), zero, 1.0e-13_wp, 'complex rlinsolve residual too large')
    call end_test()
  end subroutine test_linalg_qr_and_rlinsolve

  subroutine check_subspace_svd_case(m1, m2, n, ns, label)
    use linalg, only : qr0, qr_r, rlinsolve, rsvddcmp, subspace_svd, subspace_svd_rb, norm
    integer, intent(in) :: m1, m2, n, ns
    character(len=*), intent(in) :: label
    real(WP), dimension(:,:), allocatable :: A, B, AB, Q_ref, R_ref, v_ref, v, Rmat, RB, v_rb, Rmat_rb
    real(WP), dimension(:), allocatable :: s_ref, s, s_rb, w_rb
    integer :: i, j, nb

    allocate(A(m1, n), B(m2, n), AB(m1 + m2, n), Q_ref(m1 + m2, n), R_ref(n, n), RB(n, n))
    do j = 1, n
      do i = 1, m1
        A(i, j) = cos(0.7_wp * real(i + 2*j, wp)) + 0.1_wp * real(i, wp)
        if(i == j) A(i, j) = A(i, j) + 1.5_wp
      end do
      do i = 1, m2
        B(i, j) = sin(0.5_wp * real(2*i + j, wp)) + 0.05_wp * real(i, wp)
        if(i == j) B(i, j) = B(i, j) + 2.0_wp
      end do
    end do

    AB(1:m1, :) = A
    AB(m1+1:m1+m2, :) = B
    call qr0(AB, Q_ref, R_ref)

    nb = min(m1, n)
    allocate(s_ref(nb), v_ref(n, nb), s(ns), v(n, ns), Rmat(n, n), &
             s_rb(ns), v_rb(n, ns), Rmat_rb(n, n), w_rb(n))
    call rsvddcmp(Q_ref(1:m1, :), s_ref, v_ref)
    call subspace_svd(A, B, s, ns, v, Rmat)
    call qr_r(B, RB)
    call subspace_svd_rb(A, RB, s_rb, ns, v_rb, Rmat_rb)

    do j = 1, ns
      call assert_near_real(s(j), s_ref(j), 1.0e-12_wp, trim(label) // ': singular value mismatch')
      call assert_near_real(norm(matmul(Q_ref(1:m1, :), v(:, j))), s(j), 1.0e-12_wp, &
        trim(label) // ': right singular vector residual mismatch')
      call assert_near_real(s_rb(j), s_ref(j), 1.0e-12_wp, trim(label) // ': RB singular value mismatch')
      call rlinsolve(Rmat_rb, v_rb(:, j), w_rb)
      call assert_near_real(norm(matmul(A, w_rb)), s_rb(j), 1.0e-12_wp, &
        trim(label) // ': RB recovered ||A w|| mismatch')
      call assert_near_real(norm(matmul(B, w_rb))**2 + s_rb(j)**2, one, 1.0e-12_wp, &
        trim(label) // ': RB normalization ||A w||^2 + ||B w||^2 /= 1')
    end do
    call assert_near_real( &
      maxval(abs(matmul(transpose(Rmat), Rmat) - (matmul(transpose(A), A) + matmul(transpose(B), B)))), &
      zero, 1.0e-11_wp, trim(label) // ': Rmat Gram matrix mismatch')
    call assert_near_real( &
      maxval(abs(matmul(transpose(Rmat_rb), Rmat_rb) - (matmul(transpose(A), A) + matmul(transpose(B), B)))), &
      zero, 1.0e-11_wp, trim(label) // ': Rmat_rb Gram matrix mismatch')

    deallocate(A, B, AB, Q_ref, R_ref, RB, s_ref, v_ref, s, v, Rmat, s_rb, v_rb, Rmat_rb, w_rb)
  end subroutine check_subspace_svd_case

  subroutine test_linalg_subspace_svd()
    call begin_test('linalg: subspace_svd fast path and m1 < n fallback path')
    call check_subspace_svd_case(10, 12, 5, 5, 'fast-path')
    call check_subspace_svd_case(4, 10, 6, 4, 'fallback-path')
    call end_test()
  end subroutine test_linalg_subspace_svd

  subroutine test_linalg_complex_lapack()
    use linalg, only : qr0, rsvddcmp, eigval, invmul, dagger, idmat, diag, norm
    integer, parameter :: m = 6, n = 4, k = 3
    complex(WP) :: A(m, n), Q(m, n), R(n, n), v(n, n)
    complex(WP) :: U0(k, k), U(k, k), Ru(k, k), H(k, k), B(k, k), X(k, k)
    real(WP) :: s(n), eigs(k)
    real(WP), parameter :: exact_eigs(k) = [-2.0_wp, 1.5_wp, 4.25_wp]
    integer :: i, j

    call begin_test('linalg: complex LAPACK wrappers qr0, rsvddcmp, eigval, invmul')
    do j = 1, n
      do i = 1, m
        A(i, j) = cmplx(cos(0.4_wp * real(i + j, wp)), sin(0.7_wp * real(i * j, wp)), wp)
        if(i == j) A(i, j) = A(i, j) + cmplx(two, one, wp)
      end do
    end do

    call qr0(A, Q, R)
    call assert_near_real(maxval(abs(matmul(dagger(Q), Q) - idmat(n))), zero, 1.0e-12_wp, &
      'complex Q^H Q /= I')
    call assert_near_real(maxval(abs(matmul(Q, R) - A)), zero, 1.0e-12_wp, &
      'complex QR /= A')

    call rsvddcmp(A, s, v)
    call assert_near_real(maxval(abs(matmul(dagger(v), v) - idmat(n))), zero, 1.0e-12_wp, &
      'complex V^H V /= I')
    do j = 1, n
      call assert_near_real(norm(matmul(A, v(:, j))), s(j), 1.0e-12_wp, &
        'complex rsvddcmp ||A v_j|| /= s_j')
    end do

    do j = 1, k
      do i = 1, k
        U0(i, j) = cmplx(real(i + j, wp) * 0.2_wp, -0.3_wp * real(i * j, wp), wp)
        B(i, j) = cmplx(sin(real(i + 2*j, wp)), cos(real(2*i - j, wp)), wp)
      end do
      U0(j, j) = U0(j, j) + cmplx(3.0_wp, -one, wp)
    end do
    call qr0(U0, U, Ru)
    H = matmul(U, matmul(diag([1.5_wp, -2.0_wp, 4.25_wp]), dagger(U)))
    H = half * (H + dagger(H))
    eigs = eigval(H)
    do i = 1, k
      call assert_near_real(eigs(i), exact_eigs(i), 1.0e-12_wp, 'eigval Hermitian spectrum mismatch')
    end do

    X = invmul(U0, B)
    call assert_near_real(maxval(abs(matmul(U0, X) - B)), zero, 1.0e-12_wp, &
      'invmul residual too large')
    call end_test()
  end subroutine test_linalg_complex_lapack

  subroutine test_surface_bolza_ground_state()
    use surface, only : init, getrelsingval, getrelsingval_sector, get_num_sectors
    real(WP), parameter :: ell1 = 4.8969048953561515800106198272717_wp
    real(WP), parameter :: ell2 = 3.0571418389619963225449123695873_wp
    real(WP) :: sigs(5), sig_full(5), sig_sec(5), s_ser(5, 8), s_par(5, 8)
    real(WP), parameter :: lam_pts(8) = [ &
      3.5_wp, 3.83888725884306_wp, 4.2_wp, 5.35360134118940_wp, &
      6.5_wp, 8.24955481520689_wp, 10.0_wp, 12.5_wp ]
    real(WP), parameter :: lam_cmp(3) = [3.83888725884306_wp, 5.35360134118940_wp, 3.5_wp]
    integer :: k, j, mult_cnt

    call begin_test('surface: Bolza symmetry sectors, exactness vs full SVD, and OpenMP safety')
    call init(ell1, ell2, ell2, 0.5_wp, one, one, 35, 20, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true.)

    call assert_eq_int(get_num_sectors(), 4, 'Bolza should have 4 symmetry sectors')

    call getrelsingval(3.83888725884306_wp, sigs)
    call assert_true(sigs(1) < 1.0e-8_wp, 'sigs(1) not small at lambda_1')
    call assert_true(sigs(2) < 1.0e-8_wp, 'sigs(2) not small at lambda_1')
    call assert_true(sigs(3) < 1.0e-8_wp, 'sigs(3) not small at lambda_1')
    call assert_true(sigs(4) > 0.1_wp, 'sigs(4) unexpectedly small at multiplicity-3 eigenvalue')

    do j = 1, size(lam_cmp)
      call getrelsingval(lam_cmp(j), sigs, use_sym=.true.)
      call getrelsingval(lam_cmp(j), sig_full, use_sym=.false.)
      call assert_near_real(maxval(abs(sigs - sig_full)), zero, 1.0e-11_wp, &
        'symmetry sector singular values disagree with full SVD')
    end do

    mult_cnt = 0
    do k = 1, 4
      call getrelsingval_sector(3.83888725884306_wp, k, sig_sec)
      do j = 1, 5
        if(sig_sec(j) < 1.0e-8_wp) mult_cnt = mult_cnt + 1
      end do
    end do
    call assert_eq_int(mult_cnt, 3, 'sector ground-state eigenvalue count /= 3')

    call getrelsingval(3.5_wp, sigs)
    call assert_true(sigs(1) > 0.05_wp, 'non-eigenvalue lambda=3.5 yielded small singular value')

    do k = 1, size(lam_pts)
      call getrelsingval(lam_pts(k), s_ser(:, k))
    end do
!$omp parallel do default(shared) private(k) schedule(dynamic, 1)
    do k = 1, size(lam_pts)
      call getrelsingval(lam_pts(k), s_par(:, k))
    end do
!$omp end parallel do
    call assert_near_real(maxval(abs(s_par - s_ser)), zero, 1.0e-13_wp, &
      'OpenMP parallel getrelsingval disagrees with serial')
    call end_test()
  end subroutine test_surface_bolza_ground_state

  subroutine test_basis_chart_modes()
    use basis, only : rfun_chart_modes
    use util, only : gauss_legendre, sort
    use linalg, only : norm
    integer, parameter :: n_eval = 5, nr_gl = 16
    integer, parameter :: nall1 = n_eval + nr_gl, nall2 = n_eval + 2 * nr_gl
    integer, parameter :: m_one(4) = [0, 5, 25, 45]
    integer, parameter :: m_two(2) = [0, 25]
    real(WP) :: ell, lam, rc, rmin, rmax, rtol, atol
    real(WP) :: xg(nr_gl), wg(nr_gl), col1(4), col2(4)
    real(WP) :: r1_raw(nall1), rs1(nall1), wrp1(nr_gl), p1_1(nall1), dp1_1(nall1), p2_1(nall1), dp2_1(nall1)
    real(WP) :: r2_raw(nall2), rs2(nall2), wrp2(2*nr_gl), p1_2(nall2), dp1_2(nall2), p2_2(nall2), dp2_2(nall2)
    real(WP) :: wval(n_eval), g11, g22, g12, wref, wscale
    integer :: ix1(nall1), ix2(nall2), k, i, ierr

    call begin_test('basis: rfun_chart_modes orthonormality, Wronskian, and m=45 conditioning')
    ell = 3.0571418389619963_wp
    lam = 5.3536_wp
    rc = 0.8_wp
    rtol = 1.0e-13_wp
    atol = 1.0e-13_wp

    call gauss_legendre(nr_gl, xg, wg)

    ! 1. One-sided chart [0.0, 2.0] with collar [0.0, 0.8]
    rmin = zero
    rmax = two
    r1_raw(1:n_eval) = [0.0_wp, 0.25_wp, 0.8_wp, 1.4_wp, 2.0_wp]
    r1_raw(n_eval+1:nall1) = half * rc * (xg + one)
    wrp1 = half * rc * wg
    call sort(r1_raw, rs1, ix1)

    do k = 1, size(m_one)
      call rfun_chart_modes(m_one(k), ell, lam, rmin, rmax, rs1, ix1, n_eval, wrp1, &
        rtol, atol, p1_1, dp1_1, p2_1, dp2_1, ierr)
      call assert_eq_int(ierr, 0, 'one-sided rfun_chart_modes returned nonzero ierr')

      g11 = ell * dot_product(wrp1, p1_1(n_eval+1:nall1)**2)
      g22 = ell * dot_product(wrp1, p2_1(n_eval+1:nall1)**2)
      g12 = ell * dot_product(wrp1, p1_1(n_eval+1:nall1) * p2_1(n_eval+1:nall1))
      call assert_near_real(g11, one, 1.0e-13_wp, 'one-sided mode 1 not unit normalized')
      call assert_near_real(g22, one, 1.0e-13_wp, 'one-sided mode 2 not unit normalized')
      call assert_near_real(g12, zero, 1.0e-13_wp, 'one-sided modes not orthogonal')

      do i = 1, n_eval
        wval(i) = (one + r1_raw(i)**2) * (p1_1(i) * dp2_1(i) - p2_1(i) * dp1_1(i))
      end do
      wref = wval(1)
      wscale = max(one, maxval(abs(wval)))
      do i = 2, n_eval
        call assert_near_real(wval(i) / wscale, wref / wscale, 1.0e-10_wp, &
          'one-sided Wronskian invariant violated')
      end do

      if(m_one(k) >= 25) then
        col1 = [p1_1(1), dp1_1(1), p1_1(5), dp1_1(5)]
        col2 = [p2_1(1), dp2_1(1), p2_1(5), dp2_1(5)]
        col1 = col1 / norm(col1)
        col2 = col2 / norm(col2)
        call assert_true(abs(dot_product(col1, col2)) < 0.1_wp, &
          'one-sided boundary trace vectors lost linear independence at high m')
      end if
    end do

    ! 2. Asymmetric two-sided chart [-1.1, 2.0] with collar [-0.7, 0.7]
    rmin = -1.1_wp
    rmax = two
    r2_raw(1:n_eval) = [-1.1_wp, -0.35_wp, 0.0_wp, 0.9_wp, 2.0_wp]
    r2_raw(n_eval+1:n_eval+nr_gl) = half * 0.7_wp * (xg - one)
    r2_raw(n_eval+nr_gl+1:nall2) = half * 0.7_wp * (xg + one)
    wrp2(1:nr_gl) = half * 0.7_wp * wg
    wrp2(nr_gl+1:2*nr_gl) = half * 0.7_wp * wg
    call sort(r2_raw, rs2, ix2)

    do k = 1, size(m_two)
      call rfun_chart_modes(m_two(k), ell, lam, rmin, rmax, rs2, ix2, n_eval, wrp2, &
        rtol, atol, p1_2, dp1_2, p2_2, dp2_2, ierr)
      call assert_eq_int(ierr, 0, 'two-sided rfun_chart_modes returned nonzero ierr')

      g11 = ell * dot_product(wrp2, p1_2(n_eval+1:nall2)**2)
      g22 = ell * dot_product(wrp2, p2_2(n_eval+1:nall2)**2)
      g12 = ell * dot_product(wrp2, p1_2(n_eval+1:nall2) * p2_2(n_eval+1:nall2))
      call assert_near_real(g11, one, 1.0e-13_wp, 'two-sided mode 1 not unit normalized')
      call assert_near_real(g22, one, 1.0e-13_wp, 'two-sided mode 2 not unit normalized')
      call assert_near_real(g12, zero, 1.0e-13_wp, 'two-sided modes not orthogonal')

      do i = 1, n_eval
        wval(i) = (one + r2_raw(i)**2) * (p1_2(i) * dp2_2(i) - p2_2(i) * dp1_2(i))
      end do
      wref = wval(3)
      wscale = max(one, maxval(abs(wval)))
      do i = 1, n_eval
        call assert_near_real(wval(i) / wscale, wref / wscale, 1.0e-10_wp, &
          'two-sided Wronskian invariant violated')
      end do
    end do

    call end_test()
  end subroutine test_basis_chart_modes

  subroutine test_surface_multichart_bolza_and_dumbbell()
    use surface, only : init_general, getrelsingval, get_num_sectors
    use util, only : brent_min_step
    real(WP), parameter :: ell_bolza(3) = [ &
      4.8969048953561515800106198272717_wp, &
      3.0571418389619963225449123695873_wp, &
      3.0571418389619963225449123695873_wp ]
    real(WP), parameter :: tw_bolza(3) = [0.5_wp, zero, zero]
    integer, parameter :: p_theta(3, 2) = reshape([1, 3, 2, 1, 2, 3], [3, 2])
    integer, parameter :: p_dumb(3, 2)  = reshape([1, 2, 2, 1, 3, 3], [3, 2])
    real(WP), parameter :: ell_th(3)   = [5.0_wp, 3.0_wp, 3.0_wp]
    real(WP), parameter :: ell_db(3)   = [4.70863671144199_wp, 3.0_wp, 3.0_wp]
    real(WP), parameter :: tw_zero(3)  = [zero, zero, zero]
    real(WP), parameter :: lam_cmp(3) = [3.83888725884306_wp, 5.35360134118940_wp, 3.5_wp]
    real(WP) :: sigs(5), s_ser(5, 3), s_par(5, 3)
    real(WP) :: grid_lam(25), grid_sig(25), ax, bx, xx, fx, wx, fw, vx, fv, d_st, e_st, tol1, u, fu
    integer :: k, idx_min
    logical :: conv

    call begin_test('surface: Option A & B multi-chart Bolza consistency and Dumbbell isometry')

    ! 1. Two-chart Option A Bolza reproduces exact eigenvalues and multiplicities
    call init_general(2, ell_bolza, tw_bolza, p_theta, 35, 40, 12, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 1)
    call assert_eq_int(get_num_sectors(), 1, 'general mode should report 1 global sector')

    call getrelsingval(3.83888725884306_wp, sigs)
    call assert_true(sigs(1) < 1.0e-8_wp, 'Option A sigs(1) not small at Bolza lambda_1')
    call assert_true(sigs(3) < 1.0e-8_wp, 'Option A sigs(3) not small at Bolza lambda_1')
    call assert_true(sigs(4) > 0.1_wp, 'Option A sigs(4) unexpectedly small at Bolza lambda_1')

    call getrelsingval(5.35360134118940_wp, sigs)
    call assert_true(sigs(1) < 1.0e-8_wp, 'Option A sigs(1) not small at Bolza lambda_2')
    call assert_true(sigs(4) < 1.0e-8_wp, 'Option A sigs(4) not small at Bolza lambda_2')
    call assert_true(sigs(5) > 0.1_wp, 'Option A sigs(5) unexpectedly small at Bolza lambda_2')

    do k = 1, 3
      call getrelsingval(lam_cmp(k), s_ser(:, k))
    end do
!$omp parallel do default(shared) private(k) schedule(dynamic, 1)
    do k = 1, 3
      call getrelsingval(lam_cmp(k), s_par(:, k))
    end do
!$omp end parallel do
    call assert_near_real(maxval(abs(s_par - s_ser)), zero, 1.0e-12_wp, &
      'OpenMP parallel Option A getrelsingval disagrees with serial')

    ! 1b. Single-chart Option B (chart_mode=2) Bolza matches exact eigenvalues and OpenMP determinism
    call init_general(2, ell_bolza, tw_bolza, p_theta, 35, 40, 12, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2)
    call assert_eq_int(get_num_sectors(), 1, 'Option B general mode should report 1 global sector')

    call getrelsingval(3.83888725884306_wp, sigs)
    call assert_true(sigs(1) < 1.0e-8_wp, 'Option B sigs(1) not small at Bolza lambda_1')
    call assert_true(sigs(3) < 1.0e-8_wp, 'Option B sigs(3) not small at Bolza lambda_1')
    call assert_true(sigs(4) > 0.1_wp, 'Option B sigs(4) unexpectedly small at Bolza lambda_1')

    call getrelsingval(5.35360134118940_wp, sigs)
    call assert_true(sigs(1) < 1.0e-8_wp, 'Option B sigs(1) not small at Bolza lambda_2')
    call assert_true(sigs(4) < 1.0e-8_wp, 'Option B sigs(4) not small at Bolza lambda_2')
    call assert_true(sigs(5) > 0.1_wp, 'Option B sigs(5) unexpectedly small at Bolza lambda_2')

    do k = 1, 3
      call getrelsingval(lam_cmp(k), s_ser(:, k))
    end do
!$omp parallel do default(shared) private(k) schedule(dynamic, 1)
    do k = 1, 3
      call getrelsingval(lam_cmp(k), s_par(:, k))
    end do
!$omp end parallel do
    call assert_near_real(maxval(abs(s_par - s_ser)), zero, 1.0e-12_wp, &
      'OpenMP parallel Option B getrelsingval disagrees with serial')

    ! 2. Locate first eigenvalue on Theta(5, 3, 3) then check isometric Dumbbell(4.70863671144199, 3, 3)
    call init_general(2, ell_th, tw_zero, p_theta, 24, 28, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 1)
    do k = 1, 25
      grid_lam(k) = 0.5_wp + 0.12_wp * real(k - 1, wp)
      call getrelsingval(grid_lam(k), sigs)
      grid_sig(k) = sigs(1)
    end do
    idx_min = minloc(grid_sig, dim=1)
    call assert_true(idx_min > 1 .and. idx_min < 25, 'failed to bracket first Theta eigenvalue')
    ax = grid_lam(idx_min - 1)
    xx = grid_lam(idx_min)
    bx = grid_lam(idx_min + 1)
    fx = grid_sig(idx_min)**2
    if(grid_sig(idx_min - 1)**2 <= grid_sig(idx_min + 1)**2) then
      wx = ax; fw = grid_sig(idx_min - 1)**2; vx = bx; fv = grid_sig(idx_min + 1)**2
    else
      wx = bx; fw = grid_sig(idx_min + 1)**2; vx = ax; fv = grid_sig(idx_min - 1)**2
    end if
    e_st = two * (bx - ax); d_st = bx - ax
    do k = 1, 10
      tol1 = 4.0_wp * eps * max(one, abs(xx))
      call brent_min_step(ax, bx, xx, fx, wx, fw, vx, fv, d_st, e_st, tol1, u, conv)
      if(conv) exit
      call getrelsingval(u, sigs)
      fu = sigs(1)**2
      if(fu <= fx) then
        if(u < xx) then
          bx = xx
        else
          ax = xx
        end if
        vx = wx; fv = fw; wx = xx; fw = fx; xx = u; fx = fu
      else
        if(u < xx) then
          ax = u
        else
          bx = u
        end if
        if(fu <= fw .or. wx == xx) then
          vx = wx; fv = fw; wx = u; fw = fu
        else if(fu <= fv .or. vx == xx .or. vx == wx) then
          vx = u; fv = fu
        end if
      end if
    end do
    call getrelsingval(xx, sigs)
    call assert_true(sigs(1) < 1.0e-7_wp, 'Theta first eigenvalue did not converge')

    call init_general(2, ell_db, tw_zero, p_dumb, 24, 28, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 1)
    call getrelsingval(xx, sigs)
    call assert_true(sigs(1) < 1.0e-7_wp, 'Dumbbell failed to vanish at Theta eigenvalue')
    call assert_true(sigs(2) > 0.05_wp, 'Dumbbell multiplicity mismatch at simple first eigenvalue')

    call init_general(2, ell_th, tw_zero, p_theta, 24, 28, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2)
    call getrelsingval(xx, sigs)
    call assert_true(sigs(1) < 1.0e-7_wp, 'Option B Theta failed to vanish at first eigenvalue')
    call assert_true(sigs(2) > 0.05_wp, 'Option B Theta multiplicity mismatch at simple first eigenvalue')

    call init_general(2, ell_db, tw_zero, p_dumb, 24, 28, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2)
    call getrelsingval(xx, sigs)
    call assert_true(sigs(1) < 1.0e-7_wp, 'Option B Dumbbell failed to vanish at first eigenvalue')
    call assert_true(sigs(2) > 0.05_wp, 'Option B Dumbbell multiplicity mismatch at simple first eigenvalue')

    call end_test()
  end subroutine test_surface_multichart_bolza_and_dumbbell

  subroutine test_surface_sparse_vs_dense_svd()
    use surface, only : init_general, getrelsingval, compute_error
    real(WP), parameter :: ell_bolza(3) = [ &
      4.8969048953561515800106198272717_wp, &
      3.0571418389619963225449123695873_wp, &
      3.0571418389619963225449123695873_wp ]
    real(WP), parameter :: tw_bolza(3) = [0.5_wp, zero, zero]
    integer, parameter :: p_theta(3, 2) = reshape([1, 3, 2, 1, 2, 3], [3, 2])
    real(WP), parameter :: ell_klein(6) = [ &
      3.93594624883033_wp, 3.93594624883033_wp, 3.93594624883033_wp, &
      3.93594624883033_wp, 3.93594624883033_wp, 3.93594624883033_wp ]
    real(WP), parameter :: tw_klein(6)  = [0.375_wp, 0.375_wp, 0.375_wp, 0.375_wp, 0.375_wp, 0.375_wp]
    integer, parameter :: p_k4(3, 4) = reshape([1, 2, 3, 1, 5, 4, 2, 4, 6, 3, 6, 5], [3, 4])
    real(WP) :: sd(6), ss(6), ed(6), es(6), sdk(10), ssk(10)

    call begin_test('surface: block-sparse preconditioned LOBPCG matches dense SVD')

    ! Bolza Option A (lam off-eigenvalue and on lam_1)
    call init_general(2, ell_bolza, tw_bolza, p_theta, 28, 32, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 1, 1)
    call getrelsingval(4.1_wp, sd)
    call init_general(2, ell_bolza, tw_bolza, p_theta, 28, 32, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 1, 2)
    call getrelsingval(4.1_wp, ss)
    call assert_near_real(maxval(abs(ss - sd)), zero, 1.0e-9_wp, 'Option A sparse vs dense mismatch at lam=4.1')

    ! Bolza Option B (eigenvalue lam_1 = 3.83888725884306, mult 3, plus compute_error)
    call init_general(2, ell_bolza, tw_bolza, p_theta, 28, 32, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2, 1)
    call getrelsingval(3.83888725884306_wp, sd)
    call compute_error(3.83888725884306_wp, 6, ed)
    call init_general(2, ell_bolza, tw_bolza, p_theta, 28, 32, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2, 2)
    call getrelsingval(3.83888725884306_wp, ss)
    call compute_error(3.83888725884306_wp, 6, es)
    call assert_near_real(maxval(abs(ss - sd)), zero, 1.0e-9_wp, 'Option B sparse vs dense mismatch at Bolza lam_1')
    call assert_true(all(es(1:3) < 1.0e-5_wp) .and. es(4) > one, 'Sparse compute_error multiplicity gap failed')
    call assert_near_real(abs(es(4) - ed(4)) / max(one, ed(4)), zero, 1.0e-5_wp, 'Sparse vs dense error estimate mismatch')

    ! Klein quartic Option B (multiplicity 8 at lam_1 = 2.677932966863)
    call init_general(3, ell_klein, tw_klein, p_k4, 22, 20, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2, 1)
    call getrelsingval(2.677932966863_wp, sdk)
    call init_general(3, ell_klein, tw_klein, p_k4, 22, 20, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2, 2)
    call getrelsingval(2.677932966863_wp, ssk)
    call assert_near_real(maxval(abs(ssk - sdk)), zero, 1.0e-8_wp, 'Klein quartic sparse vs dense mismatch')

    call end_test()
  end subroutine test_surface_sparse_vs_dense_svd

  subroutine test_surface_error_certification()
    use surface, only : init, init_general, init_error_test_grid, compute_error, &
                        err_cert_t, count_cluster_multiplicity
    real(WP), parameter :: ell1 = 4.8969048953561515800106198272717_wp
    real(WP), parameter :: ell2 = 3.0571418389619963225449123695873_wp
    real(WP), parameter :: ell_bolza(3) = [ell1, ell2, ell2]
    real(WP), parameter :: tw_bolza(3) = [0.5_wp, zero, zero]
    integer, parameter :: p_theta(3, 2) = reshape([1, 3, 2, 1, 2, 3], [3, 2])
    real(WP), parameter :: lam_b1 = 3.83888725884306_wp
    real(WP) :: err_leg(5), err_mul(5)
    type(err_cert_t) :: cert_leg, cert_mul

    call begin_test('surface: error certification (fine grid, Green norm, multiplicity, gap, Gram)')

    ! Legacy Bolza at lam_1 (multiplicity 3)
    call init(ell1, ell2, ell2, 0.5_wp, one, one, 35, 20, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true.)
    call init_error_test_grid()
    call compute_error(lam_b1, 5, err_leg, sig0_in=0.1_wp, cert_out=cert_leg)

    call assert_eq_int(cert_leg%mult, 3, 'legacy Bolza cert mult /= 3')
    call assert_true(cert_leg%gap_ratio > 1.0e5_wp, 'legacy Bolza gap_ratio too small')
    call assert_true(cert_leg%gram_min > 0.99_wp, 'legacy Bolza gram_min too small')
    call assert_true(cert_leg%fine_ratio > zero .and. cert_leg%fine_ratio < 5.0_wp, &
      'legacy Bolza fine_ratio out of expected range')
    call assert_true(.not. cert_leg%nsig_saturated, 'legacy Bolza unexpectedly flagged nsig_saturated')
    call assert_true(.not. cert_leg%under_resolved_nb1, 'legacy Bolza unexpectedly flagged under_resolved_nb1')
    call assert_true(.not. cert_leg%ill_conditioned_gram, 'legacy Bolza unexpectedly flagged ill_conditioned_gram')
    call assert_true(all(err_leg(1:3) < 1.0e-5_wp) .and. all(err_leg(4:5) > one), &
      'legacy Bolza error estimates failed multiplicity split')
    call assert_true(cert_leg%res_dt_max < 1.0e-5_wp, 'legacy Bolza tangential jump unexpectedly large')
    call assert_true(cert_leg%err_fine_max > zero, 'legacy Bolza err_fine_max should be positive')

    ! Multi-chart Option B Bolza at lam_1 (multiplicity 3)
    call init_general(2, ell_bolza, tw_bolza, p_theta, 35, 20, 10, -0.8_wp, 1.0e-12_wp, 1.0e-12_wp, .true., 2, 1)
    call init_error_test_grid()
    call compute_error(lam_b1, 5, err_mul, sig0_in=0.1_wp, cert_out=cert_mul)

    call assert_eq_int(cert_mul%mult, 3, 'multi-chart Option B Bolza cert mult /= 3')
    call assert_true(cert_mul%gap_ratio > 1.0e5_wp, 'multi-chart Option B gap_ratio too small')
    call assert_true(cert_mul%gram_min > 0.99_wp, 'multi-chart Option B gram_min too small')
    call assert_true(cert_mul%fine_ratio > zero .and. cert_mul%fine_ratio < 5.0_wp, &
      'multi-chart Option B fine_ratio out of expected range')
    call assert_true(.not. cert_mul%nsig_saturated, 'multi-chart Option B unexpectedly flagged nsig_saturated')
    call assert_true(.not. cert_mul%under_resolved_nb1, 'multi-chart Option B unexpectedly flagged under_resolved_nb1')
    call assert_true(.not. cert_mul%ill_conditioned_gram, 'multi-chart Option B unexpectedly flagged ill_conditioned_gram')
    call assert_true(all(err_mul(1:3) < 1.0e-5_wp) .and. all(err_mul(4:5) > one), &
      'multi-chart Option B error estimates failed multiplicity split')
    call assert_true(cert_mul%res_dt_max < 1.0e-5_wp, 'multi-chart Option B tangential jump unexpectedly large')
    call assert_true(cert_mul%err_fine_max > zero, 'multi-chart Option B err_fine_max should be positive')

    ! Gap-aware multiplicity detection prevents neighbor clusters from merging
    call assert_eq_int(count_cluster_multiplicity( &
      [1.5e-7_wp, 1.9e-7_wp, 2.1e-7_wp, 2.1e-7_wp, 3.1e-7_wp, 4.8e-7_wp, 4.8e-7_wp, 5.8e-7_wp, &
       3.7e-2_wp, 4.1e-2_wp, 4.1e-2_wp, 4.7e-2_wp], 0.05_wp, 1.0e-12_wp), 8, &
      'Klein 36.4555 gap-aware multiplicity /= 8')
    call assert_eq_int(count_cluster_multiplicity( &
      [1.0e-9_wp, 1.0e-9_wp, 1.6e-9_wp, 1.8e-9_wp, 2.5e-9_wp, 2.5e-9_wp, 4.8e-9_wp, 9.5e-9_wp, &
       9.3e-4_wp, 9.3e-4_wp, 1.4e-3_wp, 1.4e-3_wp, 1.6e-3_wp, 1.7e-3_wp, 2.3e-3_wp, 0.12_wp], &
      0.05_wp, 1.0e-12_wp), 8, 'Klein 57.812 ultra-close pair multiplicity /= 8')
    call assert_eq_int(count_cluster_multiplicity( &
      [3.8e-13_wp, 9.1e-13_wp], 0.1_wp, 1.0e-12_wp), 2, &
      'saturated nsig=2 multiplicity /= 2')
    call assert_eq_int(count_cluster_multiplicity( &
      [1.0e-12_wp, 1.0e-9_wp, 1.0e-9_wp, 0.2_wp], 0.1_wp, 1.0e-12_wp), 3, &
      'Brent-polished triple split below floor unexpectedly')
    call assert_eq_int(count_cluster_multiplicity( &
      [0.2_wp, 0.3_wp], 0.1_wp, 1.0e-12_wp), 0, &
      'non-eigenvalue multiplicity /= 0')

    call end_test()
  end subroutine test_surface_error_certification

  subroutine test_zeta_special_functions()
    use zeta, only : inv_gamma, expint_e1, gamma_star, q_reg_gamma, u_upper_gamma
    real(WP), parameter :: s_grid(13) = [-5.5_wp, -3.5_wp, -1.5_wp, -1.0_wp, -0.5_wp, &
      -1.0e-2_wp, zero, 1.0e-2_wp, 0.5_wp, 1.5_wp, 2.0_wp, 4.0_wp, 8.0_wp]
    real(WP), parameter :: x_grid(6) = [0.01_wp, 0.3_wp, 1.49_wp, 1.51_wp, 5.0_wp, 20.0_wp]
    real(WP), parameter :: u_a_grid(10) = [-3.5_wp, -2.0_wp, -1.0_wp, -0.5_wp, -1.0e-6_wp, &
      zero, 1.0e-6_wp, 0.5_wp, 2.5_wp, 5.5_wp]
    integer :: is, ix
    real(WP) :: s, x, qv, gs, gs1, rhs, u0, u1, u_m, u_0, u_p, scale_v

    call begin_test('zeta: inv_gamma, expint_e1, gamma_star, q_reg_gamma, u_upper_gamma')

    call assert_near_real(inv_gamma(zero), zero, 1.0e-15_wp, 'inv_gamma(0) /= 0')
    call assert_near_real(inv_gamma(-1.0_wp), zero, 1.0e-15_wp, 'inv_gamma(-1) /= 0')
    call assert_near_real(inv_gamma(-5.0_wp), zero, 1.0e-15_wp, 'inv_gamma(-5) /= 0')
    call assert_near_real(inv_gamma(one), one, 1.0e-15_wp, 'inv_gamma(1) /= 1')
    call assert_near_real(inv_gamma(5.0_wp), one / 24.0_wp, 1.0e-15_wp, 'inv_gamma(5) /= 1/24')
    call assert_near_real(inv_gamma(half), one / sqrt(pi), 1.0e-14_wp, 'inv_gamma(1/2) mismatch')
    call assert_near_real(inv_gamma(-half), -one / (two * sqrt(pi)), 1.0e-14_wp, 'inv_gamma(-1/2) mismatch')

    ! Known E1(x) benchmarks (Abramowitz & Stegun)
    call assert_near_real(expint_e1(0.1_wp), 1.8229239584193907_wp, 1.0e-13_wp, 'E1(0.1) mismatch')
    call assert_near_real(expint_e1(1.0_wp), 0.2193839343955203_wp, 1.0e-13_wp, 'E1(1.0) mismatch')
    call assert_near_real(expint_e1(5.0_wp), 0.001148295591275326_wp, 1.0e-14_wp, 'E1(5.0) mismatch')

    ! Identity Q(s, x) + x^s * gamma*(s, x) = 1 and recurrence for gamma*
    do is = 1, size(s_grid)
      s = s_grid(is)
      do ix = 1, size(x_grid)
        x = x_grid(ix)
        qv = q_reg_gamma(s, x)
        gs = gamma_star(s, x)
        gs1 = gamma_star(s + one, x)
        scale_v = max(one, abs(qv), abs(exp(s * log(x)) * gs))
        call assert_near_real(qv + exp(s * log(x)) * gs, one, 1.0e-12_wp * scale_v, &
          'Q(s,x) + x^s gamma*(s,x) /= 1')
        rhs = x * gs1 + exp(-x) * inv_gamma(s + one)
        scale_v = max(one, abs(gs), abs(rhs))
        call assert_near_real(gs, rhs, 1.0e-12_wp * scale_v, 'gamma* recurrence mismatch')
      end do
    end do

    ! Recurrence x * U(a + 1, x) = a * U(a, x) + 1 and smoothness across a = 0
    do is = 1, size(u_a_grid)
      s = u_a_grid(is)
      do ix = 1, size(x_grid)
        x = x_grid(ix)
        u0 = u_upper_gamma(s, x)
        u1 = u_upper_gamma(s + one, x)
        call assert_true(u0 > zero, 'U(a, x) must be strictly positive')
        scale_v = max(one, abs(x * u1), abs(s * u0 + one))
        call assert_near_real(x * u1, s * u0 + one, 1.0e-11_wp * scale_v, 'U(a,x) recurrence mismatch')
      end do
    end do

    u_m = u_upper_gamma(-1.0e-6_wp, 0.4_wp)
    u_0 = u_upper_gamma(zero, 0.4_wp)
    u_p = u_upper_gamma(1.0e-6_wp, 0.4_wp)
    call assert_near_real(half * (u_m + u_p), u_0, 1.0e-10_wp, 'U(a, 0.4) discontinuous near a = 0')

    call end_test()
  end subroutine test_zeta_special_functions

  subroutine test_zeta_identities_and_truncation()
    use zeta, only : zeta_identity_term, find_optimal_t0, estimate_hyperbolic_params, eval_spectral_zeta
    real(WP), parameter :: bolza_lams(6) = [ &
      3.83888725884306_wp, 5.35360134118940_wp, 8.24955481520689_wp, &
      14.7262167878228_wp, 15.0489161332720_wp, 18.6588196272474_wp]
    integer, parameter :: bolza_mults(6) = [3, 4, 2, 4, 3, 3]
    integer :: g
    real(WP) :: z0a, z0b, z1, z2, t0_6, b6, lc6, t0_3, b3, lc3
    real(WP) :: zv6, etr6, eta6, ehy6, zv3, etr3, eta3, ehy3
    real(WP) :: direct_s4, weyl_s4, zv_s4, etr_s4, eta_s4, ehy_s4

    call begin_test('zeta: exact local invariants, Bolza spectrum, and truncation error estimates')

    ! Exact local invariants zeta(0) = -(g+2)/3, zeta(-1) = -(g-1)/15, zeta(-2) = -8(g-1)/315
    do g = 2, 4
      z0a = zeta_identity_term(zero, 0.15_wp, g)
      z0b = zeta_identity_term(zero, 0.35_wp, g)
      z1 = zeta_identity_term(-1.0_wp, 0.25_wp, g)
      z2 = zeta_identity_term(-2.0_wp, 0.25_wp, g)
      call assert_near_real(z0a, -real(g + 2, wp) / 3.0_wp, 1.0e-13_wp, 'zeta(0) exact mismatch')
      call assert_near_real(z0a, z0b, 1.0e-14_wp, 'zeta(0) depends on t0')
      call assert_near_real(z1, -real(g - 1, wp) / 15.0_wp, 1.0e-13_wp, 'zeta(-1) exact mismatch')
      call assert_near_real(z2, -8.0_wp * real(g - 1, wp) / 315.0_wp, 1.0e-12_wp, 'zeta(-2) exact mismatch')
    end do

    ! Bolza first 6 distinct eigenvalues (19 modes, lam <= 18.66)
    call find_optimal_t0(bolza_lams, bolza_mults, 2, t0_6)
    call assert_true(t0_6 > 0.2_wp .and. t0_6 < 0.5_wp, 'Bolza 6-eig t0* out of range')
    call estimate_hyperbolic_params(bolza_lams, bolza_mults, 2, t0_6, b6, lc6)
    call assert_true(two * sqrt(b6) > 2.5_wp .and. two * sqrt(b6) < 3.6_wp, &
      'Bolza inferred systole L_eff out of expected range around 3.057')

    ! At s = 0, truncation error must vanish identically
    call eval_spectral_zeta(bolza_lams, bolza_mults, 2, zero, t0_6, b6, lc6, zv6, etr6, eta6, ehy6)
    call assert_near_real(zv6, -4.0_wp / 3.0_wp, 1.0e-13_wp, 'Bolza zeta(0) /= -4/3')
    call assert_near_real(etr6, zero, 1.0e-15_wp, 'zeta(0) truncation error /= 0')

    ! At s = -0.5 (Casimir energy), matches Bolza benchmark ~ -0.6500 within reported truncation error
    call eval_spectral_zeta(bolza_lams, bolza_mults, 2, -half, t0_6, b6, lc6, zv6, etr6, eta6, ehy6)
    call assert_true(eta6 > zero .and. ehy6 > zero, 'non-integer s error components must be positive')
    call assert_near_real(etr6, eta6 + ehy6, 1.0e-15_wp, 'err_trunc /= err_tail + err_hyp')
    call assert_near_real(zv6, -0.6500062_wp, 2.0_wp * etr6, &
      'Bolza zeta(-1/2) outside 2x truncation error of benchmark')

    ! At s = 4.0, agrees closely with direct sum + classical Weyl tail
    call eval_spectral_zeta(bolza_lams, bolza_mults, 2, 4.0_wp, t0_6, b6, lc6, zv_s4, etr_s4, eta_s4, ehy_s4)
    direct_s4 = sum(real(bolza_mults, wp) / (bolza_lams**4))
    weyl_s4 = one / (3.0_wp * bolza_lams(6)**3)
    call assert_near_real(zv_s4, direct_s4 + weyl_s4, 1.0e-4_wp, 'zeta(4) mismatch vs direct + Weyl')
    call assert_true(etr_s4 < 1.0e-5_wp, 'Bolza zeta(4) truncation error unexpectedly large')

    ! Truncating to 3 eigenvalues increases truncation error and stays consistent with shift
    call find_optimal_t0(bolza_lams(1:3), bolza_mults(1:3), 2, t0_3)
    call estimate_hyperbolic_params(bolza_lams(1:3), bolza_mults(1:3), 2, t0_3, b3, lc3)
    call eval_spectral_zeta(bolza_lams(1:3), bolza_mults(1:3), 2, -half, t0_3, b3, lc3, zv3, etr3, eta3, ehy3)
    call assert_true(etr3 > etr6, 'fewer eigenvalues should yield larger truncation error')
    call assert_true(abs(zv3 - zv6) < 3.0_wp * etr3, 'actual truncation shift exceeds 3x estimate')

    call end_test()
  end subroutine test_zeta_identities_and_truncation

end program test_unit
