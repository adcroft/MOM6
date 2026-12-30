! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Extrapolated-Monotonized Piecewise Linear Method 1D reconstruction
!!
!! This extends MPLM_WA, following White and Adcroft, 2008 \cite white2008, by extrapolating for the slopes of the
!! first and last cells. This extrapolation is used by White et al., 2009, during grid-generation.
module Recon1d_EMPLM_WA

use numerical_testing_type, only : testing
use Recon1d_MPLM_WA, only : MPLM_WA

implicit none ; private

public EMPLM_WA

!> Extrapolated Monotonic PLM reconstruction of White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_mplm_wa           -> recon1d_plm_cw -> recon1d_plm.average()
!! - f()                    -> recon1d_mplm_wa           -> recon1d_plm_cw -> recon1d_plm.f()
!! - dfdx()                 -> recon1d_mplm_wa           -> recon1d_plm_cw -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_mplm_wa           -> recon1d_plm_cw        -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_mplm_wa           -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> recon1d_mplm_wa.reconstruct()
type, extends (MPLM_WA) :: EMPLM_WA

contains
  !> Implementation of the EMPLM_WA initialization
  procedure :: init => init
  !> Implementation of the EMPLM_WA reconstruction with boundary extrapolation
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EMPLM_WA reconstruction
  procedure :: unit_tests => unit_tests

end type EMPLM_WA

contains

!> Initialize a 1D EMPLM_WA reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(EMPLM_WA),   intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell
                                              !! reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  call this%MPLM_WA%init( n, h_neglect=h_neglect, check=check )

  ! The extrapolated first and last cells are only ordered with their neighbors to within
  ! round-off, e.g. in a column of two cells, which are both extrapolated
  this%check_end_cells = .false.

end subroutine init

!> Calculate a 1D EMPLM_WA reconstruction based on h(:) and u(:)
!!
!! The MPLM_WA reconstruction is used for all cells, after which the first and last cells (which are
!! PCM in MPLM_WA) are given a slope. For the first cell, the slope is the smaller in magnitude of
!! twice the difference between the cell mean and (a) the thickness-weighted linear interpolation of
!! the two cell means to the shared interface, or (b) the left edge value of the second cell, and takes
!! the sign of u(2)-u(1). The last cell is treated in the same way using cell n-1. A single cell
!! (n=1) is PCM.
subroutine reconstruct(this, h, u)
  class(EMPLM_WA), intent(inout) :: this !< This reconstruction
  real,            intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,            intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: n
  real :: slope ! Difference of u across cell [A]
  real :: edge_h2 ! Edge value found by linear interpolation [A]
  real :: slope_h2 ! Twice the difference between cell center and 2nd order edge value [A]
  real :: slope_e ! Twice the difference between cell center and neighbor edge value [A]
  real :: hn, hc ! Neighbor and central cell thicknesses, at least h_neglect [H]
  real :: uh_n, uh_c ! Neighbor and central cell means times the other cell's thickness [A H]
  real :: u_min, u_max ! Working values for bounding edge values [A]
  real :: ul_2, ur_nm1 ! The parent's edge values of the neighbors of the first and last cells [A]

  ! Use parent (MPLM_WA) reconstruction
  call this%reconstruct_parent(h, u)

  n = this%n
  if (n == 1) return ! A single cell is PCM

  ! Both boundary cells use the parent's edge values of their neighbors, which are saved before
  ! either is changed because, for two cells, the neighbor of each is the other boundary cell
  ul_2 = this%ul(2)
  ur_nm1 = this%ur(n-1)

  ! Fix reconstruction for first cell
  ! Avoid division by zero for vanished cells
  hn = max( h(2), this%h_neglect )
  hc = max( h(1), this%h_neglect )
  ! The products are in separate statements from their sum so that they are not contracted
  ! into a fused multiply-add, which some compilers do despite parentheses
  uh_n = ( u(2) * hc )
  uh_c = ( u(1) * hn )
  edge_h2 = ( ( uh_n + uh_c ) * ( 1.0 / ( hn + hc ) ) )
  slope_h2 = ( 2.0 * ( edge_h2 - u(1) ) )
  slope_e = ( 2.0 * ( ul_2 - u(1) ) )
  slope = sign( min( abs(slope_h2), abs(slope_e) ), u(2) - u(1) )
  ! The interior edge value is bounded by u(1) and ul(2) to correct round-off, while the outer
  ! edge value is not bounded
  edge_h2 = ( u(1) + ( 0.5 * slope ) )
  u_min = min( ul_2, u(1) )
  u_max = max( ul_2, u(1) )
  this%ur(1) = max( u_min, min( u_max, edge_h2 ) )
  this%ul(1) = ( u(1) - ( 0.5 * slope ) )
  ! The following earlier algorithm, using PLM_extrapolate_slope(), is no longer used
! slope = - PLM_extrapolate_slope( h(2), h(1), this%h_neglect, this%ul(2), u(1) )
! this%ul(1) = u(1) - 0.5 * slope
! this%ur(1) = u(1) + 0.5 * slope

  ! Fix reconstruction for last cell
  ! Avoid division by zero for vanished cells
  hn = max( h(n-1), this%h_neglect )
  hc = max( h(n), this%h_neglect )
  uh_n = ( u(n-1) * hc )
  uh_c = ( u(n) * hn )
  edge_h2 = ( ( uh_n + uh_c ) * ( 1.0 / ( hn + hc ) ) )
  slope_h2 = ( 2.0 * ( u(n) - edge_h2 ) )
  slope_e = ( 2.0 * ( u(n) - ur_nm1 ) )
  slope = sign( min( abs(slope_h2), abs(slope_e) ), u(n) - u(n-1) )
  ! The interior edge value is bounded by u(n) and ur(n-1), as for the first cell
  edge_h2 = ( u(n) - ( 0.5 * slope ) )
  u_min = min( ur_nm1, u(n) )
  u_max = max( ur_nm1, u(n) )
  this%ul(n) = max( u_min, min( u_max, edge_h2 ) )
  this%ur(n) = ( u(n) + ( 0.5 * slope ) )
  ! The following earlier algorithm, using PLM_extrapolate_slope(), is no longer used
! slope = PLM_extrapolate_slope( h(n-1), h(n), this%h_neglect, this%ur(n-1), u(n) )
! this%ul(n) = u(n) - 0.5 * slope
! this%ur(n) = u(n) + 0.5 * slope

end subroutine reconstruct

!> Returns a PLM slope using h2 extrapolation from a cell to the left, in the same
!! arbitrary units as the input values [A].
!! Use the negative to extrapolate from the cell to the right.
!! This function is not currently used (see the commented-out code in reconstruct()).
real elemental pure function PLM_extrapolate_slope(h_l, h_c, h_neglect, u_l, u_c)
  real, intent(in) :: h_l !< Thickness of left cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_c !< Thickness of center cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_neglect !< A negligible thickness [H]
  real, intent(in) :: u_l !< Value of left cell in arbitrary units [A]
  real, intent(in) :: u_c !< Value of center cell in arbitrary units [A]
  ! Local variables
  real :: left_edge ! Left edge value [A]
  real :: hl, hc ! Left and central cell thicknesses [H]

  ! Avoid division by zero for vanished cells
  hl = max( h_l, h_neglect )
  hc = max( h_c, h_neglect )

  ! The h2 scheme is used to compute the left edge value
  left_edge = ( (( u_l*hc ) + ( u_c*hl )) / (hl + hc) )

  PLM_extrapolate_slope = ( 2.0 * ( u_c - left_edge ) )

end function PLM_extrapolate_slope

!> Runs EMPLM_WA reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EMPLM_WA), intent(inout) :: this    !< This reconstruction
  logical,         intent(in)    :: verbose !< True, if verbose
  integer,         intent(in)    :: stdout  !< I/O channel for stdout
  integer,         intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  call this%init(3)
  call test%test( this%n /= 3, 'Setting number of levels')
  allocate( um(3), ul(3), ur(3), ull(3), urr(3) )

  call this%reconstruct( (/2.,2.,2./), (/1.,3.,5./) )
  call test%real_arr(3, this%u_mean, (/1.,3.,5./), 'Setting cell values')

  do k = 1, 3
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(3, ul, (/0.,2.,4./), 'Evaluation on left edge')
  call test%real_arr(3, um, (/1.,3.,5./), 'Evaluation in center')
  call test%real_arr(3, ur, (/2.,4.,6./), 'Evaluation on right edge')

  do k = 1, 3
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(3, ul, (/2.,2.,2./), 'dfdx on left edge')
  call test%real_arr(3, um, (/2.,2.,2./), 'dfdx in center')
  call test%real_arr(3, ur, (/2.,2.,2./), 'dfdx on right edge')

  do k = 1, 3
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.25,3.25,5.25/), 'Return interval average')

  unit_tests = test%summarize('EMPLM_WA:unit_tests')

end function unit_tests

!> \namespace recon1d_emplm_wa
!!
!! The interior cells are those of \ref recon1d_mplm_wa. The first and last cells, which are PCM there,
!! are given a slope. For the first cell, with
!! \f[
!!   u_{h2} = \frac{h_2 \bar{u}_1 + h_1 \bar{u}_2}{h_1 + h_2}
!! \f]
!! the thickness-weighted linear interpolation of the two cell means to their shared edge, the
!! slope is
!! \f[
!!   \Delta u_1 = \mathrm{sgn}(\bar{u}_2 - \bar{u}_1) \min \left( 2 |u_{h2} - \bar{u}_1| ,
!!     2 |u_{L,2} - \bar{u}_1| \right) ,
!! \f]
!! where \f$ u_{L,2} \f$ is the left edge value of the second cell, and the last cell is treated in
!! the same way using cell n-1. The edge value shared with the interior neighbor is bounded by
!! \f$ \bar{u}_1 \f$ and \f$ u_{L,2} \f$, but the outer edge value is not bounded. This
!! extrapolation is used by White et al., 2009 \cite white2009, during grid generation.

end module Recon1d_EMPLM_WA
