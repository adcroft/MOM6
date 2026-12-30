! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> The parent class for the piecewise parabolic 1D reconstructions
!!
!! This holds the edge values, the initialization and deallocation, the evaluation, average and
!! derivative, the replacement with PCM, and the consistency checks that are common to all the
!! piecewise parabolic reconstructions. The checks that a particular reconstruction does not pass are
!! switched off by setting the corresponding check_* flag to false in its init().
module Recon1d_PPM

use Recon1d_type, only : Recon1d

implicit none ; private

public PPM, PPM_init, PPM_destroy

!> The parent class for the piecewise parabolic reconstructions, which are described by the cell
!! means and the values at the left and right edges of each cell
!!
!! The check_* flags select which of the checks in check_reconstruction() are applied. They
!! default to true and are set to false, in its init(), by a reconstruction that is known not
!! to pass the check.
type, abstract, extends (Recon1d) :: PPM

  real, allocatable :: ul(:) !< Left edge value [A]
  real, allocatable :: ur(:) !< Right edge value [A]

  logical :: check_cell_interiors = .true. !< True if there is no extremum within a cell, i.e. the
                                          !! parabola is monotonic within the cell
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
  !> Implementation of the PPM initialization
  procedure :: init => PPM_init
  !> Implementation of the PPM average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PPM reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of the derivative of the PPM reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Implementation of deallocation for PPM
  procedure :: destroy => PPM_destroy
  !> Implementation of setting PCM in indicated cells of the PPM reconstruction
  procedure :: set_PCM_cells => set_PCM_cells
  !> Checks the edge values for consistency with the cell means, as selected by the check_* flags
  procedure :: check_reconstruction => check_reconstruction

  !> Duplicate interface to init()
  procedure :: init_parent => PPM_init

end type PPM

contains

!> Initialize a 1D PPM reconstruction for n cells
!!
!! This is public so that the init() of a child that owns other reconstructions can call it.
subroutine PPM_init(this, n, h_neglect, check)
  class(PPM),        intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  this%n = n

  allocate( this%u_mean(n) )
  allocate( this%ul(n) )
  allocate( this%ur(n) )

  this%h_neglect = tiny( this%u_mean(1) )
  if (present(h_neglect)) this%h_neglect = h_neglect
  this%check = .false.
  if (present(check)) this%check = check

  this%is_initialized = .true.

end subroutine PPM_init

!> Value of PPM reconstruction at a point in cell k [A]
!!
!! The values at x = 0 and x = 1 are the edge values bitwise, the values are monotonic, if the
!! reconstruction is monotonic within the cell, and reflection symmetric, and the value is the same
!! bitwise as the average() over an interval of zero width. This is only valid for 0 <= x <= 1.
!! Outside of the cell the value is not bounded to the edge values, and need not follow the parabola.
real function f(this, k, x)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: d_L        ! The change from the left edge value to the cell mean, u - ul [A]
  real :: d_R        ! The change from the cell mean to the right edge value, ur - u [A]
  real :: sgn        ! The sign of ur - ul, 1 or -1 [nondim]
  real :: s_L, s_R   ! Half the slopes, df/dx, at the left and right edges [A]
  real :: t_L, t_R   ! One third of s_L and s_R [A]
  real :: y          ! Distance from the right edge [nondim]
  real :: q          ! A squared position [nondim]
  real :: X3, Y3     ! Three times x**2 and y**2 (0 to 3) [nondim]
  real :: p_L, p_R   ! The contributions of the slopes at the left and right edges [A]
  real :: r_a        ! The rise from the left edge value to the value at x [A]
  real :: r_b        ! The rise from the value at x to the right edge value [A]
  real :: r0_a, r0_b ! The values of r_a and r_b for the average over the whole cell [A]
  real :: w_L, w_R, w_C ! Weights that select one of the three expressions, each 0 or 1 [nondim]
  real, parameter :: I3 = 1. / 3. ! One third [nondim]

  ! These are the expressions of average() with xa = xb = x, where they are explained
  d_L = ( this%u_mean(k) - this%ul(k) )
  d_R = ( this%ur(k) - this%u_mean(k) )
  s_L = ( d_L + ( d_L - d_R ) )
  s_R = ( d_R + ( d_R - d_L ) )
  sgn = sign( 1., ( d_R + d_L ) )
  s_L = sgn * max( 0., sgn * s_L )
  s_R = sgn * max( 0., sgn * s_R )
  t_L = ( I3 * s_L )
  t_R = ( I3 * s_R )

  q = ( x * x )
  X3 = ( ( q + q ) + q )
  y = ( 1. - x )
  q = ( y * y )
  Y3 = ( ( q + q ) + q )

  p_L = ( t_L * ( 3. - Y3 ) )
  p_R = ( t_R * X3 )
  r_a = ( p_L + p_R )
  p_L = ( t_L * Y3 )
  p_R = ( t_R * ( 3. - X3 ) )
  r_b = ( p_R + p_L )
  r0_a = ( ( 2. * t_L ) + t_R )
  r0_b = ( ( 2. * t_R ) + t_L )

  w_L = ( 0.5 - sign(0.5, abs(r_a) - min( abs(r0_a), abs(d_L) )) )
  w_R = ( 0.5 - sign(0.5, abs(r_b) - min( abs(r0_b), abs(d_R) )) )
  w_C = ( w_L * w_R ) ! 1 if both are 1, when neither is used
  w_L = ( w_L - w_C )
  w_R = ( w_R - w_C )
  w_C = ( 1. - ( w_L + w_R ) )
  f = ( ( ( w_L * ( this%ul(k) + r_a ) ) + ( w_R * ( this%ur(k) - r_b ) ) ) + ( w_C * this%u_mean(k) ) )

end function f

!> Derivative of PPM reconstruction at a point in cell k [A]
!!
!! This is only valid for 0 <= x <= 1.
real function dfdx(this, k, x)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: du ! Difference across cell [A]
  real :: a6 ! Colella and Woodward curvature parameter [A]
  real :: p6 ! The curvature contribution to the derivative [A]

  du = ( this%ur(k) - this%ul(k) )
  a6 = ( 3.0 * ( ( this%u_mean(k) - this%ul(k) ) + ( this%u_mean(k) - this%ur(k) ) ) )

  ! The product, p6, is in a separate statement from the sum so that it is not contracted into a
  ! fused multiply-add, which some compilers do despite parentheses
  p6 = ( a6 * ( 1.0 - ( 2.0 * x ) ) )
  dfdx = ( du + p6 )

end function dfdx

!> Average between xa and xb for cell k of a 1D PPM reconstruction [A]
!!
!! The following hold bitwise, without any allowance for round-off, if the reconstruction is
!! monotonic within the cell. The averages over consecutive intervals, including intervals of zero
!! width, are in the order of the edge values, and of the values, f(), at the ends of the intervals. The
!! average over an interval of zero width is f(). The average over the whole cell is the cell mean,
!! and the averages are reflection symmetric.
real function average(this, k, xa, xb)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,       intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: d_L        ! The change from the left edge value to the cell mean, u - ul [A]
  real :: d_R        ! The change from the cell mean to the right edge value, ur - u [A]
  real :: sgn        ! The sign of ur - ul, 1 or -1 [nondim]
  real :: s_L, s_R   ! Half the slopes, df/dx, at the left and right edges [A]
  real :: t_L, t_R   ! One third of s_L and s_R [A]
  real :: ya, yb     ! Distances of xa and xb from the right edge [nondim]
  real :: q_a, q_b, q_ab ! Products of positions [nondim]
  real :: X3, Y3     ! Three times the averages of x**2 and (1-x)**2 over the interval (0 to 3) [nondim]
  real :: p_L, p_R   ! The contributions of the slopes at the left and right edges [A]
  real :: r_a        ! The rise from the left edge value to the average [A]
  real :: r_b        ! The rise from the average to the right edge value [A]
  real :: r0_a, r0_b ! The values of r_a and r_b for the average over the whole cell [A]
  real :: w_L, w_R, w_C ! Weights that select one of the three expressions, each 0 or 1 [nondim]
  real, parameter :: I3 = 1. / 3. ! One third [nondim]

  ! In terms of half the slopes at the edges, s_L = 2 d_L - d_R and s_R = 2 d_R - d_L, and with
  ! y = 1 - x, the parabola is
  !   u(x) = ul + ( s_L (1 - y^2) + s_R x^2 ) = ur - ( s_R (1 - x^2) + s_L y^2 )
  ! In a monotonic cell s_L and s_R both have the sign of ur - ul, so neither term opposes the
  ! other, unlike the slope and curvature terms of the usual form. The averages are found by
  ! replacing x^2 and y^2 by their averages over the interval, X3/3 and Y3/3, and the factor of 1/3 is
  ! applied to the slopes.
  !
  ! Every operation on the positions is then monotonic, and rounding does not change the order of the
  ! results of a monotonic operation, so ul + r_a are ordered exactly, and are not outside of ul, as
  ! are ur - r_b and ur.
  !
  ! The inexact products are in separate statements from the sums so that they are not contracted
  ! into fused multiply-adds, which some compilers do despite parentheses.
  d_L = ( this%u_mean(k) - this%ul(k) )
  d_R = ( this%ur(k) - this%u_mean(k) )
  s_L = ( d_L + ( d_L - d_R ) )
  s_R = ( d_R + ( d_R - d_L ) )
  ! A slope that is zero in exact arithmetic can have the wrong sign by round-off
  sgn = sign( 1., ( d_R + d_L ) )
  s_L = sgn * max( 0., sgn * s_L )
  s_R = sgn * max( 0., sgn * s_R )
  t_L = ( I3 * s_L )
  t_R = ( I3 * s_R )

  q_a = ( xa * xa )
  q_b = ( xb * xb )
  q_ab = ( xa * xb )
  X3 = ( ( q_a + q_b ) + q_ab )
  ya = ( 1. - xa )
  yb = ( 1. - xb )
  q_a = ( ya * ya )
  q_b = ( yb * yb )
  q_ab = ( ya * yb )
  Y3 = ( ( q_a + q_b ) + q_ab )

  p_L = ( t_L * ( 3. - Y3 ) )
  p_R = ( t_R * X3 )
  r_a = ( p_L + p_R )
  p_L = ( t_L * Y3 )
  p_R = ( t_R * ( 3. - X3 ) )
  r_b = ( p_R + p_L )
  r0_a = ( ( 2. * t_L ) + t_R ) ! For the whole cell X3 = Y3 = 1
  r0_b = ( ( 2. * t_R ) + t_L )

  ! The average is ul + r_a where the rise from the left edge is less than for the whole cell,
  ! ur - r_b where the rise to the right edge is less than for the whole cell, and the cell mean
  ! where neither is, which includes the whole cell. In exact arithmetic one and only one of these is
  ! true, and r0_a = d_L and r0_b = d_R. With round-off, a magnitude of r_a that is less than that of
  ! d_L is also less than that of u - ul before it was rounded, so ul + r_a does not pass the cell
  ! mean, and neither does ur - r_b, so the averages found by the different expressions are also
  ! ordered exactly. The weights are each 0 or 1, so the products and sums with them are exact.
  w_L = ( 0.5 - sign(0.5, abs(r_a) - min( abs(r0_a), abs(d_L) )) )
  w_R = ( 0.5 - sign(0.5, abs(r_b) - min( abs(r0_b), abs(d_R) )) )
  w_C = ( w_L * w_R ) ! 1 if both are 1, when neither is used
  w_L = ( w_L - w_C )
  w_R = ( w_R - w_C )
  w_C = ( 1. - ( w_L + w_R ) )
  average = ( ( ( w_L * ( this%ul(k) + r_a ) ) + ( w_R * ( this%ur(k) - r_b ) ) ) + ( w_C * this%u_mean(k) ) )

end function average

!> Deallocate the PPM reconstruction
!!
!! This is public so that the destroy() of a child that owns other reconstructions can call it.
subroutine PPM_destroy(this)
  class(PPM), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean, this%ul, this%ur )

end subroutine PPM_destroy

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(PPM), intent(inout) :: this        !< This reconstruction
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

!> Checks the PPM reconstruction for consistency and returns True if a check fails, False otherwise
!!
!! The cell means must equal u, and must be between the edge values. The other checks are applied as
!! selected by the check_* flags.
!!
!! If the cell mean is between the edge values, there is no extremum within the cell if the mean is no
!! more than twice as far from one edge value as from the other. This is the condition in the limiter of
!! Colella and Woodward, 1984 \cite colella1984, which otherwise resets the further edge value so
!! that the extremum is at the other edge. A reset edge value might not quite satisfy the condition,
!! because it is rounded, so the value that the limiter gives, bitwise, is also accepted. There is no
!! other allowance for round-off.
logical function check_reconstruction(this, h, u)
  class(PPM), intent(in) :: this !< This reconstruction
  real,       intent(in) :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in) :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: d_L ! The change from the left edge value to the cell mean, u - ul [A]
  real :: d_R ! The change from the cell mean to the right edge value, ur - u [A]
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

  ! Check the cell mean is between the edge values. Otherwise the cell has an interior extremum.
  do k = k1, kn
    if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ur(k) - this%u_mean(k) ) < 0. ) check_reconstruction = .true.
  enddo

  if (this%check_cell_interiors) then
    ! Check there is no extremum within each cell when the cell mean is between the edge values
    do k = k1, kn
      d_L = ( this%u_mean(k) - this%ul(k) )
      d_R = ( this%ur(k) - this%u_mean(k) )
      if ( abs( d_L ) > 2. * abs( d_R ) ) then ! Extremum near the right edge
        ! This is only due to rounding if ul is the value set by the limiter
        if ( this%ul(k) /= ( this%u_mean(k) - ( 2. * d_R ) ) ) check_reconstruction = .true.
      elseif ( abs( d_R ) > 2. * abs( d_L ) ) then ! Extremum near the left edge
        ! This is only due to rounding if ur is the value set by the limiter
        if ( this%ur(k) /= ( this%u_mean(k) + ( 2. * d_L ) ) ) check_reconstruction = .true.
      endif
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

!> \namespace recon1d_ppm
!!
!! In each cell, with \f$ x \f$ the position scaled to run from 0 at the left edge to 1 at the
!! right edge, the piecewise parabolic reconstruction of Colella and Woodward, 1984
!! \cite colella1984, is
!! \f[
!!   u(x) = u_L + \Delta u \, x + a_6 \, x (1 - x) , \qquad \Delta u = u_R - u_L ,
!! \f]
!! where \f$ u_L \f$ and \f$ u_R \f$ are the values at the left and right edges (ul and ur). The
!! average over the cell is \f$ (u_L + u_R)/2 + a_6/6 \f$, which must equal the cell mean,
!! \f$ \bar{u} \f$ (u_mean), so the curvature parameter (a6) is
!! \f[
!!   a_6 = 6 \bar{u} - 3 (u_L + u_R) = 3 (d_L - d_R) ,
!! \f]
!! with \f$ d_L = \bar{u} - u_L \f$ and \f$ d_R = u_R - \bar{u} \f$ (d_L and d_R). The
!! reconstruction is therefore determined by the cell mean and the two edge values, which is how it
!! is stored. Written from the right edge, it is
!! \f[
!!   u(x) = u_R - \Delta u \, (1 - x) + a_6 \, x (1 - x) .
!! \f]
!!
!! The derivative with respect to \f$ x \f$, and the average over \f$ a \le x \le b \f$, are
!! \f[
!!   \frac{df}{dx} = \Delta u + a_6 (1 - 2 x) , \qquad
!!   \frac{1}{b - a} \int_a^b u(x) \, dx = u_L + \Delta u \, m + a_6 (m - s) ,
!! \f]
!! where \f$ m = (a + b)/2 \f$ and \f$ s = (a^2 + a b + b^2)/3 \f$ are the averages of \f$ x \f$
!! and \f$ x^2 \f$ over the interval. The value and average are evaluated from the equivalent form
!! \f[
!!   u(x) = u_L + s_L \left( 1 - (1 - x)^2 \right) + s_R \, x^2 , \qquad
!!   s_L = 2 d_L - d_R , \qquad s_R = 2 d_R - d_L ,
!! \f]
!! where \f$ s_L \f$ and \f$ s_R \f$ are half the derivatives at the left and right edges. In a
!! monotonic cell both have the sign of \f$ \Delta u \f$, so both terms change in the same direction,
!! and the values, and the averages over consecutive intervals, are in order exactly, i.e. even after
!! round-off. They are found from \f$ u_L \f$, or in the same way from \f$ u_R \f$, whichever is on
!! the same side of \f$ \bar{u} \f$ as the result, so that they are exact at the edges. How
!! these are evaluated so that they do not depend on the compiler is described with the code of
!! [f()](\ref recon1d_ppm::f) and [average()](\ref recon1d_ppm::average).
!!
!! The parabola has its extremum at \f$ x = 1/2 + \Delta u / (2 a_6) \f$, which is within the cell
!! when \f$ |\Delta u| < |a_6| \f$. The classes differ in how they estimate the edge values.
!! [PPM_CW](\ref recon1d_ppm_cw::PPM_CW), [PPM_CWK](\ref recon1d_ppm_cwk::PPM_CWK) and
!! [PPM_H4](\ref recon1d_ppm_h4::PPM_H4) then limit them as Colella and Woodward, 1984, so that each
!! cell is monotonic: where the cell mean is an extremum of it and its neighbors the reconstruction is PCM,
!! \f$ u_L = u_R = \bar{u} \f$; otherwise, if \f$ \Delta u \, a_6 > \Delta u^2 \f$, the left edge
!! value is reset to \f$ u_L = 3 \bar{u} - 2 u_R \f$, which moves the extremum to the right edge
!! (\f$ df/dx = 0 \f$ at \f$ x = 1 \f$), and if \f$ \Delta u \, a_6 < -\Delta u^2 \f$, the right
!! edge value is reset to \f$ u_R = 3 \bar{u} - 2 u_L \f$, which moves it to the left edge.
!!
!! In summary, the classes differ as follows, and each is described in more detail in its module:
!! - [PPM_CW](\ref recon1d_ppm_cw): the edge values of equation 1.6 of Colella and Woodward, 1984,
!!   from the limited slopes of [PLM_CW](\ref recon1d_plm_cw), which depend on the cell thicknesses;
!! - [PPM_CWK](\ref recon1d_ppm_cwk): the same edge values with uniform thicknesses, i.e. in index
!!   space, and [EPPM_CWK](\ref recon1d_eppm_cwk), which also extrapolates linearly into the first
!!   and last cells;
!! - [PPM_H4](\ref recon1d_ppm_h4): the explicit fourth order edge values of White and Adcroft, 2008
!!   \cite white2008;
!! - [PPM_hybgen](\ref recon1d_ppm_hybgen): [PPM_CW](\ref recon1d_ppm_cw::PPM_CW) with PCM in vanished
!!   layers.

end module Recon1d_PPM
