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

module params
  character(len=*), parameter :: HYPERMODES_VERSION = '2.1.0'
  integer, parameter :: WP = kind(1.0D0)
  ! 32-bit integer kind for standard LP64 LAPACK/BLAS; change to selected_int_kind(18) for ILP64 MKL
  integer, parameter :: LAPACK_INT = selected_int_kind(9)
  integer, parameter :: MAX_GENUS = 20
  integer, parameter :: MAX_PANTS = 2 * MAX_GENUS - 2
  integer, parameter :: MAX_CUFFS = 3 * MAX_GENUS - 3
  integer, parameter :: MAX_SVALS = 256
  real(WP), parameter :: pi = 3.1415926535897932384626433832795028841968_wp
  real(WP), parameter :: twopi = 6.2831853071795864769252867665590057683936_wp
  real(WP), parameter :: roottwo = 1.4142135623730950488016887242096980786_wp
  real(WP), parameter :: two = 2.0_wp, one = 1.0_wp, zero = 0.0_wp, half = 0.5_wp
  complex(WP), parameter :: one_c = (1.0_wp,0.0_wp)
  complex(WP), parameter :: iu = (0.0_wp,1.0_wp)
  real(WP), parameter :: eps = epsilon(1.0_wp)
  real(WP), parameter :: beta = tiny(1.0_wp)
  real(WP), parameter :: inf = huge(1.0_wp)
  integer, parameter :: prec = precision(1.0_wp)

  contains

  subroutine fatal_error(msg)
    ! Print error message to standard error and terminate with nonzero exit code.
    use, intrinsic :: iso_fortran_env, only : error_unit
    character(len=*), intent(in) :: msg
    write(error_unit, '(A)') trim(msg)
    error stop 1
  end subroutine fatal_error
end module params
