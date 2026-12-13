module test_harness
  ! Lightweight zero-dependency Fortran test harness for hypermodes unit tests.
  use params
  use, intrinsic :: iso_fortran_env, only : error_unit
  implicit none

  private
  public :: begin_test, end_test, assert_true, assert_eq_int, &
            assert_near_real, assert_near_complex, test_summary

  integer :: n_total = 0
  integer :: n_passed = 0
  integer :: n_failed = 0
  logical :: current_failed = .false.
  character(len=128) :: current_name = ''

  contains

  subroutine begin_test(name)
    ! Start a named unit test case.
    character(len=*), intent(in) :: name
    current_failed = .false.
    current_name = trim(name)
  end subroutine begin_test

  subroutine end_test()
    ! Record completion status for the active unit test case.
    n_total = n_total + 1
    if(current_failed) then
      n_failed = n_failed + 1
      write(*, '(A,A)') '[FAIL] ', trim(current_name)
    else
      n_passed = n_passed + 1
      write(*, '(A,A)') '[PASS] ', trim(current_name)
    end if
  end subroutine end_test

  subroutine assert_true(cond, msg)
    ! Assert that condition is true; otherwise mark test failed and log to stderr.
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if(.not. cond) then
      current_failed = .true.
      write(error_unit, '(A,A,A,A)') '  Assertion failed in ', trim(current_name), ': ', trim(msg)
    end if
  end subroutine assert_true

  subroutine assert_eq_int(actual, expected, msg)
    ! Assert integer equality.
    integer, intent(in) :: actual, expected
    character(len=*), intent(in) :: msg
    if(actual /= expected) then
      current_failed = .true.
      write(error_unit, '(A,A,A,A,A,I0,A,I0)') '  Assertion failed in ', trim(current_name), &
        ': ', trim(msg), ' expected=', expected, ' actual=', actual
    end if
  end subroutine assert_eq_int

  subroutine assert_near_real(actual, expected, tol, msg)
    ! Assert |actual - expected| <= tol (also fails on NaN).
    real(WP), intent(in) :: actual, expected, tol
    character(len=*), intent(in) :: msg
    real(WP) :: diff
    diff = abs(actual - expected)
    if(.not. (diff <= tol)) then
      current_failed = .true.
      write(error_unit, '(A,A,A,A,A,ES14.6,A,ES14.6,A,ES12.4)') &
        '  Assertion failed in ', trim(current_name), ': ', trim(msg), &
        ' expected=', expected, ' actual=', actual, ' tol=', tol
    end if
  end subroutine assert_near_real

  subroutine assert_near_complex(actual, expected, tol, msg)
    ! Assert |actual - expected| <= tol for complex scalars (also fails on NaN).
    complex(WP), intent(in) :: actual, expected
    real(WP), intent(in) :: tol
    character(len=*), intent(in) :: msg
    real(WP) :: diff
    diff = abs(actual - expected)
    if(.not. (diff <= tol)) then
      current_failed = .true.
      write(error_unit, '(A,A,A,A,A,ES12.4,A,ES12.4)') &
        '  Assertion failed in ', trim(current_name), ': ', trim(msg), &
        ' |diff|=', diff, ' tol=', tol
    end if
  end subroutine assert_near_complex

  subroutine test_summary()
    ! Print summary and terminate with nonzero exit code if any test failed.
    write(*, '(A,I0,A,I0,A)') 'Passed ', n_passed, ' / ', n_total, ' tests.'
    if(n_failed > 0) then
      error stop 1
    end if
  end subroutine test_summary

end module test_harness
