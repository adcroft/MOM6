! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Monotonized Piecewise Linear Method 1D reconstruction
!!
!! This implementation of PLM follows White and Adcroft, 2008 \cite white2008.
!! The PLM slopes are first limited following Colella and Woodward, 1984, but are then
!! further limited to ensure the edge values moving across cell boundaries are monotone.
!! The first and last cells are always limited to PCM.
!!
!! This differs from recon1d_mplm_wa_poly in that internally no polynomial representations
!! are referred to.
module Recon1d_MPLM_WA

use numerical_testing_type, only : testing
use Recon1d_PLM_CW, only : PLM_CW
use Recon1d_PLM, only : bounded_edges

implicit none ; private

public MPLM_WA

!> Limited Monotonic PLM reconstruction following White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_plm_cw -> recon1d_plm.average()
!! - f()                    -> recon1d_plm_cw -> recon1d_plm.f()
!! - dfdx()                 -> recon1d_plm_cw -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_plm_cw           -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM_CW) :: MPLM_WA

contains
  !> Implementation of the MPLM_WA initialization
  procedure :: init => init
  !> Implementation of the MPLM_WA reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the MPLM_WA reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type MPLM_WA

contains

!> Initialize a 1D MPLM_WA reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(MPLM_WA),    intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  call this%PLM_CW%init( n, h_neglect=h_neglect, check=check )

  ! The monotonized slopes order the edge values across edges
  this%check_edges_ordered = .true.

end subroutine init

!> Calculate a 1D MPLM_WA reconstruction based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(MPLM_WA), intent(inout) :: this !< This reconstruction
  real,           intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,           intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp(this%n) ! The PLM slopes (difference across cell) [A]
  real :: mslp(this%n) ! The monotonized PLM slopes [A]
  integer :: k, n

  n = this%n

  ! Loop over all cells
  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

  ! Loop on interior cells
  do k = 2, n-1
    slp(k) = PLM_slope_wa(h(k-1), h(k), h(k+1), this%h_neglect, u(k-1), u(k), u(k+1))
  enddo ! end loop on interior cells

  ! Boundary cells use PCM.
  slp(1) = 0.
  slp(n) = 0.

  ! This loop adjusts the slope so that edge values are monotonic.
  do k = 2, n-1
    mslp(k) = PLM_monotonized_slope( u(k-1), u(k), u(k+1), slp(k-1), slp(k), slp(k+1) )
  enddo ! end loop on interior cells
  mslp(1) = 0.
  mslp(n) = 0.

  ! Store edge values
  this%ul(1) = u(1)
  this%ur(1) = u(1)
  do k = 2, n-1
    ! The edges are bounded by the neighboring edges to correct round-off
    call bounded_edges( u(k), 0.5 * mslp(k), ( u(k-1) + ( 0.5 * mslp(k-1) ) ), &
                        ( u(k+1) - ( 0.5 * mslp(k+1) ) ), this%ul(k), this%ur(k) )
  enddo
  this%ul(n) = u(n)
  this%ur(n) = u(n)

end subroutine reconstruct

!> Returns a limited PLM slope following White and Adcroft, 2008, in the same arbitrary
!! units [A] as the input values.
!! Note that this is not the same as the Colella and Woodward method.
real elemental pure function PLM_slope_wa(h_l, h_c, h_r, h_neglect, u_l, u_c, u_r)
  real, intent(in) :: h_l !< Thickness of left cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_c !< Thickness of center cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_r !< Thickness of right cell in arbitrary grid thickness units [H]
  real, intent(in) :: h_neglect !< A negligible thickness [H]
  real, intent(in) :: u_l !< Value of left cell in arbitrary units [A]
  real, intent(in) :: u_c !< Value of center cell in arbitrary units [A]
  real, intent(in) :: u_r !< Value of right cell in arbitrary units [A]
  ! Local variables
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]

  ! Side differences
  sigma_r = ( u_r - u_c )
  sigma_l = ( u_c - u_l )

  ! Quasi-second order difference
  ! The sum of thicknesses is ordered so that it is unchanged by reflection, which exchanges h_l and h_r
  sigma_c = ( ( 2.0 * ( u_r - u_l ) ) * ( h_c * ( 1.0 / max( ( 2.0*h_c ) + ( h_l + h_r ), h_neglect ) ) ) )

  ! Limit slope so that reconstructions are bounded by neighbors
  u_min = min( u_l, u_c, u_r )
  u_max = max( u_l, u_c, u_r )
  if ( (sigma_l * sigma_r) > 0.0 ) then
    ! This limits the slope so that the edge values are bounded by the
    ! two cell averages spanning the edge.
    PLM_slope_wa = sign( min( abs(sigma_c), 2.*min( u_c - u_min, u_max - u_c ) ), sigma_c )
  else
    ! Extrema in the mean values require a PCM reconstruction to avoid generating
    ! larger extreme values.
    PLM_slope_wa = 0.0
  endif

end function PLM_slope_wa

!> Returns a monotonized PLM slope following White and Adcroft, 2008, in the same
!! arbitrary units as the input values [A].
real elemental pure function PLM_monotonized_slope(u_l, u_c, u_r, s_l, s_c, s_r)
  real, intent(in) :: u_l !< Value of left cell in arbitrary units [A]
  real, intent(in) :: u_c !< Value of center cell in arbitrary units [A]
  real, intent(in) :: u_r !< Value of right cell in arbitrary units [A]
  real, intent(in) :: s_l !< PLM slope of left cell [A]
  real, intent(in) :: s_c !< PLM slope of center cell [A]
  real, intent(in) :: s_r !< PLM slope of right cell [A]
  ! Local variables
  real :: neighbor_edge ! Edge value of neighbor cell [A]
  real :: this_edge ! Edge value of this cell [A]
  real :: slp ! Magnitude of PLM central slope [A]

  ! Comparisons are made assuming +ve slopes
  slp = abs(s_c)

  ! Check that left edge is between right edge of cell to the left and this cell mean
  neighbor_edge = ( u_l + ( 0.5 * s_l ) )
  this_edge = ( u_c - ( 0.5 * s_c ) )
  if ( ( this_edge - neighbor_edge ) * ( u_c - this_edge ) < 0. ) then
    ! Using the midpoint works because the neighbor is similarly adjusted
    this_edge = ( 0.5 * ( this_edge + neighbor_edge ) )
    slp = min( slp, abs( this_edge - u_c ) * 2. )
  endif

  ! Check that right edge is between left edge of cell to the right and this cell mean
  neighbor_edge = ( u_r - ( 0.5 * s_r ) )
  this_edge = ( u_c + ( 0.5 * s_c ) )
  if ( ( this_edge - u_c ) * ( neighbor_edge - this_edge ) < 0. ) then
    ! Using the midpoint works because the neighbor is similarly adjusted
    this_edge = ( 0.5 * ( this_edge + neighbor_edge ) )
    slp = min( slp, abs( this_edge - u_c ) * 2. )
  endif

  PLM_monotonized_slope = sign( slp, s_c )

end function PLM_monotonized_slope

!> Runs MPLM_WA reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(MPLM_WA), intent(inout) :: this    !< This reconstruction
  logical,        intent(in)    :: verbose !< True, if verbose
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  integer,        intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
  real :: u5(5), um5(5) ! cell means and reconstructed cell averages for the conservation test [A]
  real :: h7(7), u7(7) ! Thicknesses [H] and cell means [A] of a polynomial on a non-uniform grid
  real :: ul7(7), ur7(7) ! Edge values of the polynomial [A]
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
  call test%real_arr(3, ul, (/1.,2.,5./), 'Evaluation on left edge')
  call test%real_arr(3, um, (/1.,3.,5./), 'Evaluation in center')
  call test%real_arr(3, ur, (/1.,4.,5./), 'Evaluation on right edge')

  do k = 1, 3
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(3, ul, (/0.,2.,0./), 'dfdx on left edge')
  call test%real_arr(3, um, (/0.,2.,0./), 'dfdx in center')
  call test%real_arr(3, ur, (/0.,2.,0./), 'dfdx on right edge')

  do k = 1, 3
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.,3.25,5./), 'Return interval average')

  ! The average of the reconstruction over each cell must equal the cell mean (conservation).
  ! In this column the slopes of the neighbours of cell 3 differ, so the bounds on its edge
  ! values are active (see https://github.com/NOAA-GFDL/MOM6/issues/1239)
  call this%destroy()
  call this%init(5)
  u5 = (/ 0., 1., 3., 4., 4. /)
  call this%reconstruct( (/1.,1.,1.,1.,1./), u5 )
  do k = 1, 5
    um5(k) = this%average(k, 0., 1.)
  enddo
  call test%real_arr(5, um5, u5, 'Cell averages equal cell means', robits=4)

  call this%destroy()
  ! A straight line, f(z) = 1 + 2 z, is reproduced on a non-uniform grid, except in the boundary cells
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/1.,2./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(5, (/ (this%f(k, 0.), k=2,6) /), ul7(2:6), 'Linear left edges, non-uniform grid')
  call test%real_arr(5, (/ (this%f(k, 1.), k=2,6) /), ur7(2:6), 'Linear right edges, non-uniform grid')
  call this%destroy()

  unit_tests = test%summarize('MPLM_WA:unit_tests')

end function unit_tests

!> \namespace recon1d_mplm_wa
!!
!! The slope before limiting is that of White and Adcroft, 2008 \cite white2008,
!! \f[
!!   \delta u_k = \frac{2 h_k}{2 h_k + h_{k-1} + h_{k+1}} \left( \bar{u}_{k+1} - \bar{u}_{k-1} \right) ,
!! \f]
!! which is limited as in \ref recon1d_plm_cw, giving \f$ \Delta u^{(1)}_k \f$, with PCM in the first and
!! last cells. The slopes are then monotonized across the edges: if the left edge value of cell k,
!! \f$ \bar{u}_k - \Delta u^{(1)}_k/2 \f$, is not between the right edge value of cell k-1,
!! \f$ \bar{u}_{k-1} + \Delta u^{(1)}_{k-1}/2 \f$, and \f$ \bar{u}_k \f$, the magnitude of the slope
!! is reduced to at most twice the distance from \f$ \bar{u}_k \f$ to the mean of those two edge
!! values, and likewise at the right edge. Both cells that share an edge are adjusted towards the
!! same value, so the reconstruction is monotonic across the column.

end module Recon1d_MPLM_WA
