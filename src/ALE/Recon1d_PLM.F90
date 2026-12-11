! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The parent class for the piecewise linear 1D reconstructions
!!
!! This holds the edge values, the evaluation, average and derivative, and the consistency checks that are
!! common to all the piecewise linear reconstructions. The checks that a particular reconstruction does not pass are
!! switched off by setting the corresponding check_* flag to false in its init().
module Recon1d_PLM

use Recon1d_type, only : Recon1d

implicit none ; private

public PLM, check_reconstruction, bounded_edges

!> The parent class for the piecewise linear reconstructions, which are described by the cell
!! means and the values at the left and right edges of each cell
!!
!! The check_* flags select which of the checks in check_reconstruction() are applied. They
!! default to true and are set to false, in its init(), by a reconstruction that is known not
!! to pass the check.
type, abstract, extends (Recon1d) :: PLM

  real, allocatable :: ul(:) !< Left edge value [A]
  real, allocatable :: ur(:) !< Right edge value [A]

  logical :: check_mean_of_edges = .true. !< True if the mean of the edge values of each cell is
                                          !! the cell mean, to within round-off
  logical :: check_edges_bounded = .true. !< True if each edge value is bounded by the means of
                                          !! the two cells sharing the edge
  logical :: check_edges_ordered = .true. !< True if the cell mean, the edge value and the
                                          !! neighboring edge value, are ordered at each edge,
                                          !! i.e. the reconstruction is monotonic across the edge
  logical :: check_end_cells = .true. !< True if the first and last cells, and the edges they
                                      !! share with their neighbors, are checked. This is false
                                      !! for reconstructions with round-off level inconsistencies
                                      !! in the first and last cells, e.g. from extrapolation.

contains
  !> Value of the PLM reconstruction at a point [A]
  procedure :: f => f
  !> Average of the PLM reconstruction over an interval [A]
  procedure :: average => average
  !> Derivative of the PLM reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Checks the edge values for consistency with the cell means, as selected by the check_* flags
  procedure :: check_reconstruction => check_reconstruction

end type PLM

contains

!> Checks the PLM reconstruction for consistency and returns True if a check fails, False otherwise
!!
!! The cell means must equal u. Each cell must be monotonic. The other checks are applied as
!! selected by the check_* flags.
logical function check_reconstruction(this, h, u)
  class(PLM), intent(in) :: this !< This reconstruction
  real,       intent(in) :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in) :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k, k1, kn

  check_reconstruction = .false.

  ! Simply checks the internal copy of "u" is exactly equal to "u"
  do k = 1, this%n
    if ( abs( this%u_mean(k) - u(k) ) > 0. ) check_reconstruction = .true.
  enddo

  ! The range of cells checked, k1 to kn, and of the edges between them
  k1 = 1 ; kn = this%n
  if (.not. this%check_end_cells) then
    k1 = 2 ; kn = this%n - 1
  endif

  ! Check the cell reconstruction is monotonic within each cell (it should be as a straight line)
  do k = k1, kn
    if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ur(k) - this%u_mean(k) ) < 0. ) check_reconstruction = .true.
  enddo

  ! Check the cell is a straight line (to within machine precision)
  if (this%check_mean_of_edges) then
    do k = k1, kn
      if ( abs(2. * this%u_mean(k) - ( this%ul(k) + this%ur(k) )) > epsilon(this%u_mean(1)) * &
           max(abs(2. * this%u_mean(k)), abs(this%ul(k)), abs(this%ur(k))) ) check_reconstruction = .true.
    enddo
  endif

  if (this%check_edges_bounded) then
    ! Check bounding of right edges, w.r.t. the cell means
    do K = k1, kn-1
      if ( ( this%ur(k) - this%u_mean(k) ) * ( this%u_mean(k+1) - this%ur(k) ) < 0. ) check_reconstruction = .true.
    enddo

    ! Check bounding of left edges, w.r.t. the cell means
    do K = k1+1, kn
      if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ul(k) - this%u_mean(k-1) ) < 0. ) check_reconstruction = .true.
    enddo
  endif

  if (this%check_edges_ordered) then
    ! Check bounding of right edges, w.r.t. this cell mean and the next cell left edge
    do K = k1, kn-1
      if ( ( this%ur(k) - this%u_mean(k) ) * ( this%ul(k+1) - this%ur(k) ) < 0. ) check_reconstruction = .true.
    enddo

    ! Check bounding of left edges, w.r.t. this cell mean and the previous cell right edge
    do K = k1+1, kn
      if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ul(k) - this%ur(k-1) ) < 0. ) check_reconstruction = .true.
    enddo
  endif

end function check_reconstruction

!> Returns the edge values u_c -/+ half_slp, with the left edge bounded by u_c and bnd_l, and the
!! right edge by u_c and bnd_r, without changing their mean beyond round-off.
!!
!! A limited slope already bounds the edges in exact arithmetic, so the bounds only correct
!! round-off. Clipping each edge separately would change the mean of the edges, so the clipped
!! edge nearer to u_c is kept and the other edge is its reflection about u_c, 2 u_c - edge. That
!! reflection is rounded relative to the edge values, not the possibly much larger slope, and
!! cannot cross u_c. It is clipped again in case round-off in choosing the nearer edge put it
!! past its own bound.
pure subroutine bounded_edges(u_c, half_slp, bnd_l, bnd_r, u_left, u_right)
  real, intent(in)  :: u_c      !< Cell mean value [A]
  real, intent(in)  :: half_slp !< Half of the limited slope (difference across the cell) [A]
  real, intent(in)  :: bnd_l    !< The value that the left edge must not pass [A]
  real, intent(in)  :: bnd_r    !< The value that the right edge must not pass [A]
  real, intent(out) :: u_left   !< Bounded left edge value [A]
  real, intent(out) :: u_right  !< Bounded right edge value [A]
  ! Local variables
  real :: e_l, e_r ! Unbounded left and right edge values [A]
  real :: c_l, c_r ! Left and right edge values, each clipped to its bounds [A]
  real :: d_l, d_r ! Distances of the clipped edges from u_c [A]

  e_l = ( u_c - half_slp )
  e_r = ( u_c + half_slp )
  c_l = max( min( e_l, max( u_c, bnd_l ) ), min( u_c, bnd_l ) )
  c_r = max( min( e_r, max( u_c, bnd_r ) ), min( u_c, bnd_r ) )
  if ((c_l == e_l) .and. (c_r == e_r)) then ! Neither edge was out of bounds
    u_left = e_l
    u_right = e_r
  else
    d_l = abs( c_l - u_c )
    d_r = abs( c_r - u_c )
    if (d_l < d_r) then ! Keep the left edge and reflect it
      u_left = c_l
      u_right = max( min( ( 2.0 * u_c ) - c_l, max( u_c, c_r ) ), min( u_c, c_r ) )
    elseif (d_r < d_l) then ! Keep the right edge and reflect it
      u_right = c_r
      u_left = max( min( ( 2.0 * u_c ) - c_r, max( u_c, c_l ) ), min( u_c, c_l ) )
    else ! Equally distant, so both edges are kept, preserving reflection symmetry
      u_left = c_l
      u_right = c_r
    endif
  endif

end subroutine bounded_edges

!> Average between xa and xb for cell k of a 1D PLM reconstruction [A]
real function average(this, k, xa, xb)
  class(PLM),    intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,          intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: xmab ! Mid-point between xa and xb (0 to 1) [nondim]
  real :: u_a, u_b ! Values at xa and xb [A]
  real :: p_a, p_b ! Changes from the edge values to u_a and u_b [A]

  ! This form is not guaranteed to be bounded by {ul,ur}
! u_a = this%ul(k) * ( 1. - xa ) + this%ur(k) * xa
! u_b = this%ul(k) * ( 1. - xb ) + this%ur(k) * xb
! average = 0.5 * ( u_a + u_b )

  ! Mid-point between xa and xb
  xmab = ( 0.5 * ( xa + xb ) )

  ! The following expression is exact at xmab=0 and xmab=1,
  ! i.e. gives the numerically correct values.
  ! It is not obvious that the expression is monotonic but according to
  ! https://math.stackexchange.com/questions/907329/accurate-floating-point-linear-interpolation
  ! it will be for the default rounding behavior. Otherwise, is it
  ! possible this expression can be outside the range of ul and ur?
! average = this%ul(k) * ( 1. - xmab ) + this%ur(k) * xmab
  ! Empirically it fails the uniform value test

  ! The following is more complicated but seems to ensure being within bounds.
  ! This expression for u_a can overshoot u_r but is good for xmab<<1
  ! The products are in separate statements from the sums so that they are not contracted
  ! into fused multiply-adds, which some compilers do despite parentheses
  p_a = ( ( this%ur(k)  - this%ul(k) ) * xmab )
  u_a = ( this%ul(k) + p_a )
  ! This expression for u_b can overshoot u_l but is good for 1-xmab<<1
  p_b = ( ( this%ul(k)  - this%ur(k) ) * ( 1. - xmab ) )
  u_b = ( this%ur(k) + p_b )
  ! Replace xmab with -1 for xmab<0.5, 1 for xmab>=0.5
! xmab = sign(1., xmab-0.5)
  ! Select either u_a or u_b, depending whether mid-point of xa, xb is smaller/larger than 0.5
! average = xmab * u_b + ( 1. - xmab ) * u_a

  ! Since u_a and u_b are both bounded, this will preserve uniformity but will the
  ! sum be bounded? Empirically it seems to work...
  average = ( 0.5 * ( u_a + u_b ) )

end function average

!> Value of a PLM reconstruction at a point in cell k [A]
real function f(this, k, x)
  class(PLM),    intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: u_a, u_b ! Two estimates of f [A]
  real :: um ! Mid-cell value, symmetric in the two estimates [A]
  real :: lmx ! 1 - x [nondim]
  real :: wb ! Weight based on x [nondim]
  real :: p_a, p_b ! Changes from the edge values to u_a and u_b [A]

  du = ( this%ur(k) - this%ul(k) )
  xc = max( 0., min( 1., x ) )
  lmx = ( 1.0 - xc )

  ! The two estimates at x=1/2 can differ in the last bit, so um is their average
  um = ( 0.5 * ( ( this%ul(k) + ( 0.5 * du ) ) + ( this%ur(k) - ( 0.5 * du ) ) ) )

  ! This expression for u_a is exact at x=0 and good for x<<1, bounded between ul and um.
  ! The products are in separate statements from the sums so that they are not contracted
  ! into fused multiply-adds, which some compilers do despite parentheses
  p_a = ( xc * du )
  u_a = ( this%ul(k) + p_a )
  u_a = max( min( this%ul(k), um ), min( max( this%ul(k), um ), u_a ) )
  ! This expression for u_b is exact at x=1 and good for 1-x<<1, bounded between um and ur
  p_b = ( lmx * du )
  u_b = ( this%ur(k) - p_b )
  u_b = max( min( this%ur(k), um ), min( max( this%ur(k), um ), u_b ) )

  ! The weight is 0 for x<1/2, 1 for x>1/2, and 1/2 at x=1/2 so that f is reflection symmetric
  ! and f(k,0.) and f(k,1.) are bitwise equal to the edge values.
  wb = ( 0.5 + ( 0.25 * ( sign(1., xc - 0.5) - sign(1., 0.5 - xc) ) ) )
  f = ( ( ( 1. - wb ) * u_a ) + ( wb * u_b ) )

end function f

!> Derivative of a PLM reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PLM),    intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]

  dfdx = ( this%ur(k) - this%ul(k) )

end function dfdx

end module Recon1d_PLM
