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
!! The products are in separate statements from the sums so that they are not contracted
!! into fused multiply-adds, which some compilers do despite parentheses.
real function f(this, k, x)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: a6 ! Colella and Woodward curvature parameter [A]
  real :: u_a, u_b ! Two estimates of f [A]
  real :: lmx ! 1 - x [nondim]
  real :: wb ! Weight based on x [nondim]
  real :: p_a, p_b ! Products that are added to other terms [A]

  du = ( this%ur(k) - this%ul(k) )
  a6 = ( 3.0 * ( ( this%u_mean(k) - this%ul(k) ) + ( this%u_mean(k) - this%ur(k) ) ) )
  xc = max( 0., min( 1., x ) )
  lmx = ( 1.0 - xc )

  ! This expression for u_a, ul + x * ( du + a6 * ( 1 - x ) ), is good for x<<1.
  ! The edge values and a6 are bounded by reconstruct() so u_a needs no further bounding.
  p_a = ( a6 * lmx )
  p_a = ( xc * ( du + p_a ) )
  u_a = ( this%ul(k) + p_a )
  ! This expression for u_b, ur + ( 1 - x ) * ( - du + a6 * x ), is good for 1-x<<1.
  p_b = ( a6 * xc )
  p_b = ( lmx * ( - du + p_b ) )
  u_b = ( this%ur(k) + p_b )

  ! The weight is 0 for x<1/2, 1 for x>1/2, and 1/2 at x=1/2 so that f is reflection symmetric.
  wb = ( 0.5 + ( 0.25 * ( sign(1., xc - 0.5) - sign(1., 0.5 - xc) ) ) )
  f = ( ( ( 1. - wb ) * u_a ) + ( wb * u_b ) )

end function f

!> Derivative of PPM reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]
  real :: xc ! Bounded version of x [nondim]
  real :: du ! Difference across cell [A]
  real :: a6 ! Colella and Woodward curvature parameter [A]
  real :: p6 ! The curvature contribution to the derivative [A]

  du = ( this%ur(k) - this%ul(k) )
  a6 = ( 3.0 * ( ( this%u_mean(k) - this%ul(k) ) + ( this%u_mean(k) - this%ur(k) ) ) )
  xc = max( 0., min( 1., x ) )

  ! The product is in a separate statement from the sum so that it is not contracted into a
  ! fused multiply-add, which some compilers do despite parentheses
  p6 = ( a6 * ( ( 2.0 * xc ) - 1.0 ) )
  dfdx = ( du + p6 )

end function dfdx

!> Average between xa and xb for cell k of a 1D PPM reconstruction [A]
!!
!! The products are in separate statements from the sums so that they are not contracted
!! into fused multiply-adds, which some compilers do despite parentheses.
real function average(this, k, xa, xb)
  class(PPM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,       intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  real :: mx, Ya, Yb, my             ! Various fractional positions [nondim]
  real :: xa2b2ab, Ya2b2ab           ! Sums of squared fractional positions [nondim]
  real :: q_a, q_b, q_ab             ! Products of fractional positions [nondim]
  real :: q_3                        ! Three times a sum of fractional positions [nondim]
  real :: a_L, a_R, u_c, a_c         ! Values of the polynomial at various locations [A]
  real :: p_s, p_c                   ! Slope and curvature contributions to the average [A]
  real :: u_L, u_R                   ! Averages expressed from the left and right edges [A]
  real :: w_R                        ! Weight of u_R [nondim]

  mx = ( 0.5 * ( xa + xb ) )
  a_L = this%ul(k)
  a_R = this%ur(k)
  u_c = this%u_mean(k)
  a_c = ( 0.5 * ( ( u_c - a_L ) + ( u_c - a_R ) ) ) ! a_6 / 6
  ! Both forms are evaluated and weighted 1 and 0, or 1/2 and 1/2 for intervals centered on
  ! x=1/2, so that the average is reflection symmetric
  ! This integration of the PPM reconstruction is expressed in distances from the left edge,
  ! as a_L + ( a_R - a_L ) * mx + a_c * ( 3 ( xb + xa ) - 2 ( xa^2 + xb^2 + xa xb ) )
  q_a = ( xa * xa )
  q_b = ( xb * xb )
  q_ab = ( xa * xb )
  xa2b2ab = ( ( q_a + q_b ) + q_ab )
  q_3 = ( 3. * ( xb + xa ) )
  p_s = ( ( a_R - a_L ) * mx )
  p_c = ( a_c * ( q_3 - ( 2. * xa2b2ab ) ) )
  u_L = ( a_L + ( p_s + p_c ) )
  ! This integration of the PPM reconstruction is expressed in distances from the right edge
  Ya = ( 1. - xa )
  Yb = ( 1. - xb )
  my = ( 0.5 * ( Ya + Yb ) )
  q_a = ( Ya * Ya )
  q_b = ( Yb * Yb )
  q_ab = ( Ya * Yb )
  Ya2b2ab = ( ( q_a + q_b ) + q_ab )
  q_3 = ( 3. * ( Yb + Ya ) )
  p_s = ( ( a_L - a_R ) * my )
  p_c = ( a_c * ( q_3 - ( 2. * Ya2b2ab ) ) )
  u_R = ( a_R + ( p_s + p_c ) )
  ! The weight of u_R is 0 for mx<1/2, 1 for mx>1/2, and 1/2 at mx=1/2
  w_R = ( 0.5 + ( 0.25 * ( sign(1., mx - 0.5) - sign(1., 0.5 - mx) ) ) )
  average = ( ( ( 1. - w_R ) * u_L ) + ( w_R * u_R ) )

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
!! The cell means must equal u. Each cell must be monotonic, i.e. have no interior extremum.
!! The other checks are applied as selected by the check_* flags.
logical function check_reconstruction(this, h, u)
  class(PPM), intent(in) :: this !< This reconstruction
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

  ! If (u - ul) has the opposite sign from (ur - u), then this cell has an interior extremum
  do k = k1, kn
    if ( ( this%u_mean(k) - this%ul(k) ) * ( this%ur(k) - this%u_mean(k) ) < 0. ) check_reconstruction = .true.
  enddo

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

end module Recon1d_PPM
