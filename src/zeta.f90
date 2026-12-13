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

module zeta
  !-----------------------------------------------------------------------------!
  ! Spectral zeta function zeta_Delta(s) for closed hyperbolic surfaces of      !
  ! genus g >= 2 via the Strohmaier-Uski Selberg heat-trace splitting           !
  ! (arXiv:1110.2150):                                                          !
  !                                                                             !
  !   zeta_Delta(s) = sum_{lambda_k <= Lambda} m_k * lambda_k^{-s} *            !
  !                     Q(s, lambda_k * t0) + zeta_id(s; t0)                    !
  !                   + R_tail(s; Lambda, t0) + R_hyp(s; t0),                   !
  !                                                                             !
  ! valid across the entire real line s /= 1 (including analytic continuation   !
  ! to s <= 1, Casimir energy s = -1/2, and exact local invariants at           !
  ! s = 0, -1, -2, ...).                                                        !
  !-----------------------------------------------------------------------------!
  use params
  use util, only : gauss_legendre
  implicit none
  private

  real(WP), parameter :: EULER_GAMMA = 0.5772156649015328606065120900824024310422_wp
  integer, parameter :: GL_ORDER = 16

  public :: EULER_GAMMA, inv_gamma, expint_e1, gamma_star, q_reg_gamma, &
            u_upper_gamma, heat_trace_id, heat_trace_discrepancy, &
            find_optimal_t0, estimate_hyperbolic_params, zeta_identity_term, &
            eval_spectral_zeta

contains

  pure logical function is_nonpos_int(x)
    ! Check whether x <= 0 is an integer (within floating-point tolerance).
    real(WP), intent(in) :: x
    real(WP) :: xn

    is_nonpos_int = .false.
    if(x > 0.5_wp) return
    xn = real(nint(x), wp)
    if(xn <= zero .and. abs(x - xn) <= 64.0_wp * eps * max(one, abs(x))) then
      is_nonpos_int = .true.
    end if
  end function is_nonpos_int

  pure real(WP) function inv_gamma(s) result(val)
    ! Compute 1 / Gamma(s) for all real s (entire function; exact 0 at s = 0, -1, -2, ...).
    real(WP), intent(in) :: s
    real(WP) :: lg

    if(is_nonpos_int(s)) then
      val = zero
      return
    end if

    if(s >= half) then
      lg = log_gamma(s)
      if(lg > 700.0_wp) then
        val = zero
      else
        val = exp(-lg)
      end if
    else
      ! Euler reflection: 1 / Gamma(s) = sin(pi * s) * Gamma(1 - s) / pi
      lg = log_gamma(one - s)
      if(lg > 700.0_wp) then
        val = sign(inf, sin(pi * s))
      else
        val = (sin(pi * s) / pi) * exp(lg)
      end if
    end if
  end function inv_gamma

  pure real(WP) function expint_e1(x) result(val)
    ! Compute the exponential integral E_1(x) = int_x^inf (exp(-u) / u) du for x > 0.
    real(WP), intent(in) :: x
    integer :: k, depth
    real(WP) :: term, delta, cf

    if(x <= zero) then
      val = inf
      return
    end if
    if(x < one) then
      val = -EULER_GAMMA - log(x)
      term = one
      do k = 1, 100
        term = -term * x / real(k, wp)
        delta = -term / real(k, wp)
        val = val + delta
        if(abs(delta) <= eps * max(abs(val), one)) exit
      end do
      return
    end if
    if(x > 740.0_wp) then
      val = zero
      return
    end if
    depth = merge(100, 60, x < 5.0_wp)
    cf = zero
    do k = depth, 1, -1
      cf = real(k * k, wp) / (x + real(2 * k + 1, wp) - cf)
    end do
    val = exp(-x) / (x + one - cf)
  end function expint_e1

  pure real(WP) function legendre_cf(a, x) result(h)
    ! Evaluate U(a, x) = exp(x) * x^{-a} * Gamma(a, x) via Legendre's continued
    ! fraction (Modified Lentz algorithm). Fast when x >= max(1.5, a + 1).
    real(WP), intent(in) :: a, x
    real(WP), parameter :: tiny_val = 1.0e-300_wp
    real(WP) :: b, c, d, an, delta
    integer :: k

    b = x + one - a
    c = one / tiny_val
    if(abs(b) < tiny_val) then
      d = one / tiny_val
    else
      d = one / b
    end if
    h = d
    do k = 1, 600
      an = -real(k, wp) * (real(k, wp) - a)
      b = b + two
      d = an * d + b
      if(abs(d) < tiny_val) d = tiny_val
      c = b + an / c
      if(abs(c) < tiny_val) c = tiny_val
      d = one / d
      delta = d * c
      h = h * delta
      if(abs(delta - one) <= 2.0_wp * eps) exit
    end do
  end function legendre_cf

  pure real(WP) function gamma_star_series(a, x) result(val)
    ! Tricomi's entire incomplete gamma function via power series:
    !   gamma*(a, x) = exp(-x) * sum_{k=0}^inf x^k / Gamma(a + k + 1).
    real(WP), intent(in) :: a, x
    integer :: n_neg, k, k_min
    real(WP) :: term, total

    if(is_nonpos_int(a)) then
      n_neg = -nint(a)
      if(n_neg == 0) then
        val = one
      else
        val = x**n_neg
      end if
      return
    end if

    term = inv_gamma(a + one)
    total = term
    k_min = max(2, int(max(zero, -a)) + 2)
    do k = 1, 400
      term = term * x / (a + real(k, wp))
      total = total + term
      if(k >= k_min .and. abs(term) <= eps * max(abs(total), beta)) exit
    end do
    val = exp(-x) * total
  end function gamma_star_series

  pure real(WP) function q_reg_gamma(s, x) result(val)
    ! Regularized upper incomplete gamma Q(s, x) = Gamma(s, x) / Gamma(s)
    ! for all real s and x > 0 (entire in s; exact 0 at s = 0, -1, -2, ...).
    real(WP), intent(in) :: s, x
    real(WP) :: h, log_mag, sin_ps

    if(is_nonpos_int(s)) then
      val = zero
      return
    end if
    if(x <= zero) then
      val = merge(one, zero, s > zero)
      return
    end if

    if(x < max(1.5_wp, s + one)) then
      val = one - exp(s * log(x)) * gamma_star_series(s, x)
      return
    end if

    h = legendre_cf(s, x)
    if(s > zero) then
      log_mag = -x + s * log(x) - log_gamma(s)
      if(log_mag < -740.0_wp) then
        val = zero
      else
        val = exp(log_mag) * h
      end if
    else
      sin_ps = sin(pi * s)
      log_mag = -x + s * log(x) + log_gamma(one - s) - log(pi)
      if(log_mag < -740.0_wp) then
        val = zero
      else
        val = sin_ps * exp(log_mag) * h
      end if
    end if
  end function q_reg_gamma

  pure real(WP) function gamma_star(a, x) result(val)
    ! Stable evaluation of Tricomi's entire incomplete gamma function gamma*(a, x)
    ! for all real a and x > 0.
    real(WP), intent(in) :: a, x
    integer :: n_neg

    if(is_nonpos_int(a)) then
      n_neg = -nint(a)
      if(n_neg == 0) then
        val = one
      else
        val = x**n_neg
      end if
      return
    end if

    if(x < max(1.5_wp, a + one) .and. (a > -one .or. x < 1.5_wp)) then
      val = gamma_star_series(a, x)
    else
      val = exp(-a * log(x)) * (one - q_reg_gamma(a, x))
    end if
  end function gamma_star

  pure real(WP) function u_upper_gamma(a, x) result(val)
    ! Overflow-safe evaluation of U(a, x) = exp(x) * x^{-a} * Gamma(a, x) > 0
    ! for all real a and x > 0.
    real(WP), intent(in) :: a, x
    integer :: m_shift, k
    real(WP) :: a_base, u_cur

    if(x <= zero) then
      val = inf
      return
    end if

    if(x >= max(1.5_wp, a + one)) then
      val = legendre_cf(a, x)
      return
    end if

    ! For a < -0.5 and small x < 1.5, shift up into a_base in [-0.5, 0.5) and step down via
    !   U(b, x) = (1 - x * U(b + 1, x)) / (-b),
    ! where -b >= 0.5 and x * U(b + 1, x) < 0.85 for x < 1.5 (zero cancellation).
    if(a < -half) then
      m_shift = floor(-a + half)
      a_base = a + real(m_shift, wp)
      u_cur = u_small_x_base(a_base, x)
      do k = 1, m_shift
        a_base = a_base - one
        u_cur = (one - x * u_cur) / (-a_base)
      end do
      val = u_cur
      return
    end if

    val = u_small_x_base(a, x)
  end function u_upper_gamma

  pure real(WP) function u_small_x_base(a, x) result(val)
    ! Evaluate U(a, x) = exp(x) * x^{-a} * Gamma(a, x) for a >= -0.5 and x < max(1.5, a + 1).
    real(WP), intent(in) :: a, x
    real(WP), parameter :: ZETA3 = 1.202056903159594285399738161511449990765_wp
    real(WP), parameter :: C2_GAM = half * (EULER_GAMMA * EULER_GAMMA + pi * pi / 6.0_wp)
    real(WP), parameter :: C3_GAM = -(EULER_GAMMA**3 + half * EULER_GAMMA * pi * pi + two * ZETA3) / 6.0_wp
    real(WP), parameter :: C4_GAM = 0.981728086834400187336280445759337205_wp
    real(WP), parameter :: C5_GAM = -0.981995068903145269062467048926525202_wp
    real(WP) :: q_val, log_pref, term, s_sum, gam_diff, x_diff, lnx, u_arg, gam_a
    integer :: k

    if(abs(a) < 0.05_wp) then
      ! Avoid 0/0 cancellation around a = 0:
      !   Gamma(a, x) = (Gamma(1 + a) - 1)/a - (x^a - 1)/a - x^a * sum_{k=1}^inf (-x)^k / (k!*(a + k))
      lnx = log(x)
      if(abs(a) < 1.0e-3_wp) then
        gam_diff = -EULER_GAMMA + a * (C2_GAM + a * (C3_GAM + a * (C4_GAM + a * C5_GAM)))
      else
        gam_diff = (gamma(one + a) - one) / a
      end if
      u_arg = a * lnx
      if(abs(u_arg) < 1.0e-3_wp) then
        x_diff = lnx * (one + u_arg * (half + u_arg * ((one / 6.0_wp) + &
                 u_arg * ((one / 24.0_wp) + u_arg * (one / 120.0_wp)))))
      else
        x_diff = (exp(u_arg) - one) / a
      end if
      s_sum = zero
      term = one
      do k = 1, 80
        term = -term * x / real(k, wp)
        s_sum = s_sum + term / (a + real(k, wp))
        if(abs(term) <= eps * max(one, abs(s_sum))) exit
      end do
      gam_a = (gam_diff - x_diff) - exp(u_arg) * s_sum
      val = exp(x - u_arg) * gam_a
      return
    end if

    q_val = q_reg_gamma(a, x)
    if(a > zero) then
      log_pref = x - a * log(x) + log_gamma(a)
      if(log_pref > 700.0_wp) then
        val = inf
      else
        val = exp(log_pref) * q_val
      end if
    else
      ! a in [-0.5, -0.05]: Gamma(a) = pi / (sin(pi * a) * Gamma(1 - a))
      log_pref = x - a * log(x) - log_gamma(one - a)
      val = exp(log_pref) * (pi / sin(pi * a)) * q_val
    end if
  end function u_small_x_base

  subroutine get_gl16(gl_x, gl_w)
    ! Cached 16-point Gauss-Legendre nodes and weights on [-1, 1].
    real(WP), dimension(GL_ORDER), intent(out) :: gl_x, gl_w
    real(WP), dimension(GL_ORDER), save :: cached_x, cached_w
    logical, save :: initialized = .false.

    if(.not. initialized) then
      call gauss_legendre(GL_ORDER, cached_x, cached_w)
      initialized = .true.
    end if
    gl_x = cached_x
    gl_w = cached_w
  end subroutine get_gl16

  real(WP) function heat_trace_id(t, genus) result(val)
    ! Exact Selberg identity heat-trace contribution for a closed genus-g surface:
    !   K_id(t) = (g - 1) * (exp(-t/4)/t - 4 * int_0^inf r * exp(-t*(r^2 + 1/4)) / (exp(2*pi*r) + 1) dr).
    real(WP), intent(in) :: t
    integer, intent(in) :: genus
    real(WP), dimension(GL_ORDER) :: gl_x, gl_w
    integer, parameter :: n_panels = 20
    real(WP), parameter :: u_max = 42.0_wp
    real(WP) :: panel_w, half_w, inv_2pi, mid, u, r, alpha, total, ta
    integer :: p, j

    if(t <= zero) call fatal_error('Error in heat_trace_id: t must be > 0.')
    if(genus < 2) call fatal_error('Error in heat_trace_id: genus must be >= 2.')

    call get_gl16(gl_x, gl_w)
    panel_w = u_max / real(n_panels, wp)
    half_w = half * panel_w
    inv_2pi = one / twopi

    total = zero
    do p = 1, n_panels
      mid = (real(p, wp) - half) * panel_w
      do j = 1, GL_ORDER
        u = mid + half_w * gl_x(j)
        r = u * inv_2pi
        alpha = r * r + 0.25_wp
        ta = t * alpha
        if(ta < 700.0_wp) then
          total = total + gl_w(j) * half_w * u * exp(-ta) / (exp(u) + one)
        end if
      end do
    end do

    val = real(genus - 1, wp) * (exp(-0.25_wp * t) / t - total / (pi * pi))
  end function heat_trace_id

  real(WP) function heat_trace_discrepancy(lams, mults, genus, t) result(dk)
    ! Trace discrepancy Delta K(t) = 1 + sum_{k} m_k * exp(-lam_k * t) - K_id(t)
    !                              = K_hyp(t) - T_tail(t).
    real(WP), dimension(:), intent(in) :: lams
    integer, dimension(:), intent(in) :: mults
    integer, intent(in) :: genus
    real(WP), intent(in) :: t
    real(WP) :: k_spec, x
    integer :: k

    k_spec = one
    do k = 1, size(lams)
      if(lams(k) <= zero .or. mults(k) <= 0) cycle
      x = lams(k) * t
      if(x < 740.0_wp) then
        k_spec = k_spec + real(mults(k), wp) * exp(-x)
      end if
    end do
    dk = k_spec - heat_trace_id(t, genus)
  end function heat_trace_discrepancy

  subroutine find_optimal_t0(lams, mults, genus, t0_star)
    ! Select optimal heat-trace splitting t0* balancing spectral tail and hyperbolic
    ! geodesic remainders by finding the root Delta K(t0*) = 0 (K_hyp(t0*) = T_tail(t0*)).
    real(WP), dimension(:), intent(in) :: lams
    integer, dimension(:), intent(in) :: mults
    integer, intent(in) :: genus
    real(WP), intent(out) :: t0_star

    integer, parameter :: n_grid = 200
    real(WP) :: lam_max, t_lo, t_hi, ratio, t_grid(0:n_grid), dk_grid(0:n_grid)
    real(WP) :: a, b, m, fm, best_abs
    integer :: i, cross_idx, best_idx, iter

    lam_max = maxval(lams)
    if(lam_max <= zero) call fatal_error('Error in find_optimal_t0: No positive eigenvalues.')

    t_lo = max(1.0e-4_wp, 0.5_wp / lam_max)
    t_hi = max(2.0_wp, 10.0_wp / lam_max)
    ratio = t_hi / t_lo

    do i = 0, n_grid
      t_grid(i) = t_lo * ratio**(real(i, wp) / real(n_grid, wp))
      dk_grid(i) = heat_trace_discrepancy(lams, mults, genus, t_grid(i))
    end do

    ! Prefer the last crossing from negative (tail-dominated) to positive (hyperbolic-dominated).
    cross_idx = -1
    do i = 0, n_grid - 1
      if(dk_grid(i) <= zero .and. dk_grid(i + 1) >= zero) then
        cross_idx = i
      end if
    end do

    if(cross_idx >= 0) then
      a = t_grid(cross_idx)
      b = t_grid(cross_idx + 1)
      do iter = 1, 60
        m = half * (a + b)
        fm = heat_trace_discrepancy(lams, mults, genus, m)
        if(fm <= zero) then
          a = m
        else
          b = m
        end if
        if(b - a <= 16.0_wp * eps * max(one, m)) exit
      end do
      t0_star = half * (a + b)
      return
    end if

    ! Fallback if no sign change occurs (e.g. very short or noisy spectrum): minimize |Delta K(t)|.
    best_idx = 0
    best_abs = abs(dk_grid(0))
    do i = 1, n_grid
      if(abs(dk_grid(i)) < best_abs) then
        best_abs = abs(dk_grid(i))
        best_idx = i
      end if
    end do
    t0_star = t_grid(best_idx)
  end subroutine find_optimal_t0

  subroutine estimate_hyperbolic_params(lams, mults, genus, t0_star, b_hyp, log_c_hyp)
    ! Estimate effective leading closed-geodesic parameters (B ~ L_sys^2 / 4, log C)
    ! in K_hyp(t) ~ C * t^{-1/2} * exp(-B / t) from Delta K(t) + T_tail^Weyl(t)
    ! just above t0* (where K_hyp dominates T_tail).
    real(WP), dimension(:), intent(in) :: lams
    integer, dimension(:), intent(in) :: mults
    integer, intent(in) :: genus
    real(WP), intent(in) :: t0_star
    real(WP), intent(out) :: b_hyp, log_c_hyp

    real(WP) :: lam_max, t1, t2, wt1, wt2, wt0, k1, k2, k0, b_fallback, x

    lam_max = maxval(lams)
    b_fallback = max(0.25_wp, lam_max * t0_star * t0_star)

    t1 = 1.15_wp * t0_star
    t2 = 1.35_wp * t0_star
    x = lam_max * t1
    wt1 = merge(zero, real(genus - 1, wp) * exp(-x) / t1, x > 740.0_wp)
    x = lam_max * t2
    wt2 = merge(zero, real(genus - 1, wp) * exp(-x) / t2, x > 740.0_wp)

    k1 = heat_trace_discrepancy(lams, mults, genus, t1) + wt1
    k2 = heat_trace_discrepancy(lams, mults, genus, t2) + wt2

    if(k1 > zero .and. k2 > k1 * sqrt(t1 / t2)) then
      b_hyp = (log(sqrt(t2) * k2) - log(sqrt(t1) * k1)) / (one / t1 - one / t2)
      b_hyp = max(0.25_wp, min(b_hyp, 10.0_wp * b_fallback))
      log_c_hyp = log(sqrt(t1) * k1) + b_hyp / t1
    else
      b_hyp = b_fallback
      x = lam_max * t0_star
      wt0 = merge(zero, real(genus - 1, wp) * exp(-x) / t0_star, x > 740.0_wp)
      k0 = max(wt0, heat_trace_discrepancy(lams, mults, genus, t0_star) + wt0)
      k0 = max(k0, 1.0e-300_wp)
      log_c_hyp = log(sqrt(t0_star) * k0) + b_hyp / t0_star
    end if
  end subroutine estimate_hyperbolic_params

  real(WP) function zeta_identity_term(s, t0, genus) result(val)
    ! Exact analytic continuation of the small-t Selberg identity Mellin integral:
    !   (1 / Gamma(s)) * int_0^{t0} t^{s-1} * (K_id(t) - 1) dt
    !   = -t0^s / Gamma(s + 1)
    !     + (g - 1) * t0^{s - 1} / (s - 1) * gamma*(s - 1, t0 / 4)
    !     - 4 * (g - 1) * t0^s * int_0^inf r * gamma*(s, t0 * (r^2 + 1/4)) / (exp(2*pi*r) + 1) dr.
    real(WP), intent(in) :: s, t0
    integer, intent(in) :: genus
    real(WP), dimension(GL_ORDER) :: gl_x, gl_w
    real(WP) :: term_a, term_b, term_c, u_max, panel_w, half_w, inv_2pi
    real(WP) :: mid, u, r, alpha, total, t0s
    integer :: n_panels, p, j

    if(t0 <= zero) call fatal_error('Error in zeta_identity_term: t0 must be > 0.')
    if(genus < 2) call fatal_error('Error in zeta_identity_term: genus must be >= 2.')
    if(abs(s - one) <= 1.0e-12_wp) then
      call fatal_error('Error in zeta_identity_term: spectral zeta function has a simple pole at s = 1.')
    end if

    t0s = exp(s * log(t0))
    term_a = -t0s * inv_gamma(s + one)
    term_b = real(genus - 1, wp) * (t0s / t0) / (s - one) * gamma_star(s - one, 0.25_wp * t0)

    call get_gl16(gl_x, gl_w)
    ! Integrand decays as u^{1 - 2s} * exp(-u); expand u_max cleanly for negative s.
    u_max = 42.0_wp + max(zero, -6.0_wp * s)
    n_panels = max(20, ceiling(half * u_max))
    panel_w = u_max / real(n_panels, wp)
    half_w = half * panel_w
    inv_2pi = one / twopi

    total = zero
    do p = 1, n_panels
      mid = (real(p, wp) - half) * panel_w
      do j = 1, GL_ORDER
        u = mid + half_w * gl_x(j)
        r = u * inv_2pi
        alpha = r * r + 0.25_wp
        if(u < 700.0_wp) then
          total = total + gl_w(j) * half_w * u * gamma_star(s, t0 * alpha) / (exp(u) + one)
        end if
      end do
    end do
    term_c = -real(genus - 1, wp) * t0s * total / (pi * pi)

    val = term_a + term_b + term_c
  end function zeta_identity_term

  subroutine eval_spectral_zeta(lams, mults, genus, s, t0, b_hyp, log_c_hyp, &
                                z_val, err_trunc, err_tail, err_hyp)
    ! Evaluate zeta_Delta(s) from computed eigenvalues (lams, mults) at splitting t0,
    ! together with per-s truncation error estimates:
    !   err_tail  : Weyl spectral-tail estimate for omitted eigenvalues lam > lam_max
    !   err_hyp   : omitted small-t closed-geodesic hyperbolic contribution estimate
    !   err_trunc : err_tail + err_hyp (constructive total truncation error estimate)
    real(WP), dimension(:), intent(in) :: lams
    integer, dimension(:), intent(in) :: mults
    integer, intent(in) :: genus
    real(WP), intent(in) :: s, t0, b_hyp, log_c_hyp
    real(WP), intent(out) :: z_val, err_trunc, err_tail, err_hyp

    real(WP) :: z_sum, z_id, lam_max, ig_abs, x, wt0, dk0, log_km, k_model, k_eff
    integer :: k, n_neg

    if(abs(s - one) <= 1.0e-12_wp) then
      call fatal_error('Error in eval_spectral_zeta: spectral zeta function has a simple pole at s = 1.')
    end if
    if(t0 <= zero) call fatal_error('Error in eval_spectral_zeta: t0 must be > 0.')

    z_id = zeta_identity_term(s, t0, genus)

    ! At non-positive integers s = 0, -1, -2, ..., 1/Gamma(s) = 0 identically, so
    ! zeta_Delta(s) is an exact local invariant independent of the spectrum and t0.
    if(is_nonpos_int(s)) then
      z_val = z_id
      err_tail = zero
      err_hyp = zero
      err_trunc = zero
      return
    end if

    z_sum = zero
    lam_max = zero
    do k = 1, size(lams)
      if(lams(k) <= zero .or. mults(k) <= 0) cycle
      if(lams(k) > lam_max) lam_max = lams(k)
      z_sum = z_sum + real(mults(k), wp) * exp(-s * log(lams(k))) * q_reg_gamma(s, lams(k) * t0)
    end do
    z_val = z_sum + z_id

    ! 1. Spectral tail truncation error estimate (leading Weyl density (g - 1) d(lambda)):
    !    |R_tail^Weyl(s; Lambda, t0)| = (g - 1) / |s - 1| * Lambda^{1 - s} * |Q(s - 1, Lambda * t0)|
    if(lam_max > zero) then
      err_tail = real(genus - 1, wp) / abs(s - one) * exp((one - s) * log(lam_max)) * &
                 abs(q_reg_gamma(s - one, lam_max * t0))
    else
      err_tail = zero
    end if

    ! 2. Omitted small-t hyperbolic (closed-geodesic) error estimate:
    !    |R_hyp(s; t0)| ~ |1 / Gamma(s)| * t0^s * K_hyp(t0) * U(1/2 - s, B / t0)
    ig_abs = abs(inv_gamma(s))
    if(ig_abs == zero) then
      err_hyp = zero
    else
      x = lam_max * t0
      wt0 = merge(zero, real(genus - 1, wp) * exp(-x) / t0, x > 740.0_wp)
      dk0 = heat_trace_discrepancy(lams, mults, genus, t0)
      log_km = log_c_hyp - half * log(t0) - b_hyp / t0
      if(log_km < -740.0_wp) then
        k_model = zero
      else if(log_km > 700.0_wp) then
        k_model = inf
      else
        k_model = exp(log_km)
      end if
      if(dk0 > zero) then
        k_eff = max(dk0 + wt0, k_model)
      else
        k_eff = k_model
      end if
      if(k_eff <= zero) then
        err_hyp = zero
      else
        err_hyp = ig_abs * exp(s * log(t0)) * k_eff * u_upper_gamma(half - s, b_hyp / t0)
      end if
    end if

    err_trunc = err_tail + err_hyp
  end subroutine eval_spectral_zeta

end module zeta
