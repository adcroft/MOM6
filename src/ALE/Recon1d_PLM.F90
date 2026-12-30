! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The parent class for the piecewise linear 1D reconstructions
!!
!! This holds the edge values, the evaluation, average, derivative and inverse, the replacement with PCM
!! in indicated cells, the deallocation, and the consistency checks that are common to all the
!! piecewise linear reconstructions. The checks that a particular reconstruction does not pass are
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
  !> Position in a cell at which the PLM reconstruction has a given value [nondim]
  procedure :: x => x
  !> Replaces the PLM reconstruction with PCM in indicated cells
  procedure :: set_PCM_cells => set_PCM_cells
  !> Deallocates the PLM reconstruction
  procedure :: destroy => destroy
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
!! round-off.
pure subroutine bounded_edges(u_c, half_slp, bnd_l, bnd_r, u_left, u_right)
  real, intent(in)  :: u_c      !< Cell mean value [A]
  real, intent(in)  :: half_slp !< Half the limited difference across the cell [A]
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
    ! Clipping each edge separately would change the mean of the edges, so the clipped edge nearer
    ! to u_c is kept and the other edge is its reflection about u_c, 2 u_c - edge. That reflection
    ! is rounded relative to the edge values, not the possibly much larger slope, and cannot cross
    ! u_c. It is clipped again in case round-off in choosing the nearer edge put it past its own
    ! bound.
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
!!
!! The following hold bitwise, without any allowance for round-off. The averages over consecutive
!! intervals, including intervals of zero width, are in the order of the edge values, and of the values,
!! f(), at the ends of the intervals. The average over an interval of zero width is f(). The average over
!! the whole cell is the cell mean, and the averages are reflection symmetric.
real function average(this, k, xa, xb)
  class(PLM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,       intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: d_L ! The change from the left edge value to the cell mean, u - ul [A]
  real :: d_R ! The change from the cell mean to the right edge value, ur - u [A]
  real :: s_a ! Twice the distance from the left edge to the mid-point of xa and xb (0 to 2) [nondim]
  real :: s_b ! Twice the distance from the mid-point of xa and xb to the right edge (0 to 2) [nondim]
  real :: r_a ! The rise from the left edge value to the average [A]
  real :: r_b ! The rise from the average to the right edge value [A]
  real :: w_L, w_R, w_C ! Weights that select one of the three expressions, each 0 or 1 [nondim]

  ! The average is the value at the mid-point of the interval. It is found from the edge value nearer
  ! to the mid-point, as
  !   ul + d_L s_a  or  ur - d_R s_b
  ! where s_a and s_b are twice the distances of the mid-point from the left and right edges, so
  ! that s_a + s_b = 2, and is the cell mean where s_a = s_b. This is a simplification of the average
  ! of the PPM class. Each distance is found from the positions relative to that edge, rather than one
  ! from the other, so that exchanging left and right exchanges s_a and s_b, bitwise.
  !
  ! Every operation on the positions is monotonic, and rounding does not change the order of the
  ! results of a monotonic operation, so the averages on the same side of the center are ordered
  ! exactly, and are not outside of the edge value. For s_a < s_b, s_a <= 1 - epsilon/2, so r_a is
  ! rounded to a smaller magnitude than d_L, and is therefore smaller in magnitude than u - ul even
  ! before that was rounded. Hence ul + r_a does not pass the cell mean, and neither does ur - r_b, so
  ! the averages on opposite sides of the center are also ordered exactly.
  !
  ! The inexact products are in separate statements from the sums so that they are not contracted
  ! into fused multiply-adds, which some compilers do despite parentheses.
  d_L = ( this%u_mean(k) - this%ul(k) )
  d_R = ( this%ur(k) - this%u_mean(k) )
  s_a = ( xa + xb )
  s_b = ( ( 1. - xa ) + ( 1. - xb ) )
  r_a = ( d_L * s_a )
  r_b = ( d_R * s_b )

  ! The weights are each 0 or 1, so the products and sums with them are exact
  w_L = ( 0.5 - sign(0.5, s_a - s_b) ) ! 1 if nearer the left edge, otherwise 0
  w_R = ( 0.5 - sign(0.5, s_b - s_a) ) ! 1 if nearer the right edge, otherwise 0
  w_C = ( 1. - ( w_L + w_R ) )         ! 1 if at the center, otherwise 0
  average = ( ( ( w_L * ( this%ul(k) + r_a ) ) + ( w_R * ( this%ur(k) - r_b ) ) ) + ( w_C * this%u_mean(k) ) )

end function average

!> Value of a PLM reconstruction at a point in cell k [A]
!!
!! The values at x = 0 and x = 1 are the edge values bitwise, the values are monotonic and
!! reflection symmetric, and the value is the same bitwise as the average() over an interval of
!! zero width. This is only valid for 0 <= x <= 1. The value is not bounded to the edge values
!! outside of the cell.
real function f(this, k, x)
  class(PLM),    intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: d_L ! The change from the left edge value to the cell mean, u - ul [A]
  real :: d_R ! The change from the cell mean to the right edge value, ur - u [A]
  real :: r_a ! The rise from the left edge value to the value at x [A]
  real :: r_b ! The rise from the value at x to the right edge value [A]
  real :: w_L, w_R, w_C ! Weights that select one of the three expressions, each 0 or 1 [nondim]

  ! These are the expressions of average() with xa = xb = x, where they are explained
  d_L = ( this%u_mean(k) - this%ul(k) )
  d_R = ( this%ur(k) - this%u_mean(k) )
  r_a = ( d_L * ( 2. * x ) )
  r_b = ( d_R * ( 2. * ( 1. - x ) ) )

  ! The weights are each 0 or 1, so the products and sums with them are exact
  w_L = ( 0.5 - sign(0.5, x - 0.5) ) ! 1 if x < 1/2, otherwise 0
  w_R = ( 0.5 - sign(0.5, 0.5 - x) ) ! 1 if x > 1/2, otherwise 0
  w_C = ( 1. - ( w_L + w_R ) )       ! 1 if x = 1/2, otherwise 0
  f = ( ( ( w_L * ( this%ul(k) + r_a ) ) + ( w_R * ( this%ur(k) - r_b ) ) ) + ( w_C * this%u_mean(k) ) )

end function f

!> Derivative of a PLM reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PLM),    intent(in) :: this !< This reconstruction
  integer,       intent(in) :: k    !< Cell number
  real,          intent(in) :: x    !< Non-dimensional position within element [nondim]

  dfdx = ( this%ur(k) - this%ul(k) )

end function dfdx

!> Solver for x such that f(x)=t
real function x(this, k, t)
  class(PLM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: t    !< Value to solve for [A]
  real :: slp ! Difference across cell [A]

  slp = ( this%ur(k) - this%ul(k) )
  if ( abs(slp) > 0. ) then
    ! A division, not a reciprocal, so that x is exact at the edges
    x = ( ( t - this%ul(k) ) / slp )
    x = max( 0., min( x, 1. ) )
  else
    slp = ( this%ul(min(k+1,this%n)) - this%ur(max(k-1,1)) )
    if ( abs(slp) > 0. ) slp = sign(1., slp)
    x = 0.5 ! Fall back if t==u_mean
    ! if t>u_mean & slp=1 then x=1
    ! if t<u_mean & slp=1 then x=0
    ! if t>u_mean & slp=-1 then x=0
    ! if t<u_mean & slp=-1 then x=1
    ! if t=u_mean then slp=0
    ! if slp=0 then x=0.5
    if ( abs(t - this%u_mean(k)) > 0. ) x = ( 0.5 + ( slp * sign(0.5, t - this%u_mean(k)) ) )
  endif
end function x

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(PLM), intent(inout) :: this        !< This reconstruction
  logical,    intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell
  ! Local variables
  integer :: k

  do k = 1, this%n
    if (PCM_cell(k)) then
      this%ul(k) = this%u_mean(k)
      this%ur(k) = this%u_mean(k)
    endif
  enddo

end subroutine set_PCM_cells

!> Deallocate the PLM reconstruction
subroutine destroy(this)
  class(PLM), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean, this%ul, this%ur )

end subroutine destroy

!> \namespace recon1d_plm
!!
!! In each cell, with \f$ x \f$ the position scaled to run from 0 at the left edge to 1 at the
!! right edge, the piecewise linear reconstruction of van Leer, 1977 \cite van_leer_1977, is
!! \f[
!!   u(x) = u_L + \Delta u \, x , \qquad \Delta u = u_R - u_L ,
!! \f]
!! where \f$ u_L \f$ and \f$ u_R \f$ are the values at the left and right edges (ul and ur), and
!! the slope, \f$ \Delta u \f$, is expressed as the difference across the cell. The average over
!! the cell is \f$ (u_L + u_R)/2 \f$, which should equal the cell mean, \f$ \bar{u} \f$ (u_mean),
!! since
!! \f[
!!   u_L = \bar{u} - \frac{\Delta u}{2} , \qquad u_R = \bar{u} + \frac{\Delta u}{2} .
!! \f]
!! In most papers, the scheme is expressed only in terms of \f$ \bar{u} \f$ and \f$ \Delta u \f$ but
!! for the purposes of ensuring precise properties, such as monotonicity at cell boundaries, we use
!! the edge values, which over-describe the reconstruction (with one extra degree of freedom). In
!! short, the reconstruction is stored as the cell mean and the two edge values. The changes from
!! the left edge to the mean, \f$ d_L = \bar{u} - u_L \f$, and from the mean to the right edge,
!! \f$ d_R = u_R - \bar{u} \f$ (d_L and d_R), are both \f$ \Delta u / 2 \f$, though with round-off
!! they can differ in the last bit.
!!
!! The value, its derivative with respect to \f$ x \f$, and the average over \f$ a \le x \le b \f$,
!! are
!! \f[
!!   f(x) = u_L + \Delta u \, x = u_R - \Delta u \, (1 - x) , \qquad
!!   \frac{df}{dx} = \Delta u , \qquad
!!   \frac{1}{b - a} \int_a^b u(x) \, dx = \bar{u} + \Delta u \left( \frac{a + b}{2} - \frac{1}{2} \right) ,
!! \f]
!! and, where \f$ \Delta u \ne 0 \f$, the position at which the reconstruction has the value
!! \f$ t \f$ is \f$ x = (t - u_L) / \Delta u \f$. How these are evaluated so that they are exact at
!! the edges and do not depend on the compiler is described with the code of
!! [f()](\ref recon1d_plm::f) and [average()](\ref recon1d_plm::average).
!!
!! The classes differ in how they estimate the slope. Except in
!! [PLM_WLS](\ref recon1d_plm_wls::PLM_WLS), the slope is then limited so that, in exact
!! arithmetic, each edge value lies between the cell mean and the mean of the neighboring cell that
!! shares the edge, i.e. for cell k
!! \f[
!!   |\Delta u_k| \le 2 \min \left( |\bar{u}_k - \bar{u}_{k-1}| , |\bar{u}_{k+1} - \bar{u}_k| \right) ,
!! \f]
!! and the slope is zero (PCM) where \f$ \bar{u}_k \f$ is an extremum of the three cell means, so
!! that the reconstruction does not extend beyond the range of the neighboring cell means.
!!
!! In summary, the classes differ as follows, and each is described in more detail in its module:
!! - [PLM_CW](\ref recon1d_plm_cw): the slope of Colella and Woodward, 1984 \cite colella1984, which
!!   depends on the cell thicknesses;
!! - [PLM_CWK](\ref recon1d_plm_cwk): the same slope with uniform thicknesses, i.e. in index space;
!! - [MPLM_CWK](\ref recon1d_mplm_cwk): [PLM_CWK](\ref recon1d_plm_cwk::PLM_CWK) followed by a
!!   second limiting pass that makes the column monotonic, and [EMPLM_CWK](\ref recon1d_emplm_cwk),
!!   which also extrapolates into the first and last cells;
!! - [PLM_hybgen](\ref recon1d_plm_hybgen): the slope of the hybgen module of Hycom;
!! - [MPLM_WA](\ref recon1d_mplm_wa): the slope of White and Adcroft, 2008 \cite white2008,
!!   monotonized across the edges, and [EMPLM_WA](\ref recon1d_emplm_wa), which also extrapolates
!!   into the first and last cells;
!! - [PLM_WLS](\ref recon1d_plm_wls): a weighted least squares slope, which is not limited.

end module Recon1d_PLM
