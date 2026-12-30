! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction ported from "hybgen" module in Hycom.
!!
!! This implementation of PLM uses the hybgen estimate of the slope, h_c / ( h_c + (h_l + h_r)/2 ) * (u_r - u_l),
!! which equals the second order slope of Colella and Woodward, 1984, only for uniform resolution.
!! Cells resort to PCM for extrema including first and last cells in column. The cell-wise reconstructions are
!! limited so that the edge values (which are also the extrema in a cell) are bounded by the neighbors. The
!! limiter yields monotonicity for the CFL<1 transport problem where parts of a cell can only move
!! to a neighboring cell, but does not yield monotonic profiles for the general remapping problem.
!! The first and last cells are always limited to PCM.
!!
!! The mom_hybgen_remap.hybgen_plm_coefs() function calculates PLM coefficients numerically
!! equivalent to the recon1d_plm_hybgen module (this implementation).
module Recon1d_PLM_hybgen

use numerical_testing_type, only : testing
use Recon1d_PLM, only : bounded_edges
use Recon1d_PLM_CW, only : PLM_CW

implicit none ; private

public PLM_hybgen

!> PLM reconstruction following "hybgen".
!!
!! This implementation is a refactor of hybgen_plm_coefs() from mom_hybgen_remap.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_plm_cw.init()
!! - reconstruct()             *locally defined
!! - average()            -> recon1d_plm.average()
!! - f()                  -> recon1d_plm.f()
!! - dfdx()               -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM_CW) :: PLM_hybgen

contains
  !> Implementation of the PLM_hybgen reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PLM_hybgen reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PLM_hybgen

contains

!> Calculate a 1D PLM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PLM_hybgen), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: h_l, h_c, h_r ! Thickness of left, center and right cells [H]
  integer :: k, n

  n = this%n

  ! Loop over all cells
  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

  ! Boundary cells use PCM
  this%ul(1) = u(1)
  this%ur(1) = u(1)

  ! Loop over interior cells
  do k = 2, n-1
    u_l = u(k-1)
    u_c = u(k)
    u_r = u(k+1)

    ! Side differences
    sigma_r = ( u_r - u_c )
    sigma_l = ( u_c - u_l )

    h_l = h(k-1)
    h_c = h(k)
    h_r = h(k+1)

    ! The hybgen slope. For uniform resolution it simplifies to ( u_r - u_l )/2, the same as
    ! the second order slope given by equation 1.7 of Piecewise Parabolic Method, Colella and
    ! Woodward (1984), http://dx.doi.org/10.1016/0021-9991(84)90143-8.
    if (h_c <= this%h_neglect) then
      sigma_c = 0.
    else
      sigma_c = ( ( h_c * ( 1.0 / ( h_c + ( 0.5 * ( h_l + h_r ) ) ) ) ) * ( u_r - u_l ) )
    endif

    ! Limit slope so that reconstructions are bounded by neighbors
    u_min = min( u_l, u_c, u_r )
    u_max = max( u_l, u_c, u_r )

    if ( (sigma_l * sigma_r) > 0.0 ) then
      ! This limits the slope so that the edge values are bounded by the two cell averages spanning the edge
      slp = sign( min( abs(sigma_c), 2.*min( u_c - u_min, u_max - u_c ) ), sigma_c )
      ! Since the cell means are monotonic here, this is the same as the limiter of hybgen_plm_coefs(),
      !   min( |sigma_c|, 2 |u_c - u_l|, 2 |u_r - u_c| )
    else
      ! Extrema in the mean values require a PCM reconstruction
      slp = 0.0
    endif

    ! Edge values are u_c -/+ slp/2, bounded by the neighboring means to correct round-off
    call bounded_edges( u_c, 0.5 * slp, u_l, u_r, this%ul(k), this%ur(k) )
  enddo

  ! Boundary cells use PCM
  this%ul(n) = u(n)
  this%ur(n) = u(n)

end subroutine reconstruct

!> Runs PLM_hybgen reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PLM_hybgen), intent(inout) :: this    !< This reconstruction
  logical,       intent(in)    :: verbose !< True, if verbose
  integer,       intent(in)    :: stdout  !< I/O channel for stdout
  integer,       intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real, allocatable :: ull(:), urr(:) ! test values [A]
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

  call test%real_scalar( this%x(1,0.), 0., 'f-1(1,0)=0')
  call test%real_scalar( this%x(1,1.), 0.5, 'f-1(1,1)=0.5')
  call test%real_scalar( this%x(1,3.), 1., 'f-1(1,3)=1')
  call test%real_scalar( this%x(2,1.), 0., 'f-1(2,1)=0')
  call test%real_scalar( this%x(2,3.), 0.5, 'f-1(2,3)=0.5')
  call test%real_scalar( this%x(2,5.), 1., 'f-1(2,5)=1')
  call test%real_scalar( this%x(3,3.), 0., 'f-1(3,3)=0')
  call test%real_scalar( this%x(3,5.), 0.5, 'f-1(3,5)=0.5')
  call test%real_scalar( this%x(3,7.), 1., 'f-1(3,7)=1')

  do k = 1, 3
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.,3.25,5./), 'Return interval average')

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  allocate( um(4), ul(4), ur(4) )
  call this%init(4)

  ! These values lead to non-monotonic reconstructions which are
  ! valid for transport problems but not always appropriate for
  ! remapping to arbitrary resolution grids.
  ! The unlimited slopes are -, 2, 2, - and the limited
  ! slopes are 0, 2, 2, 0 so everywhere the reconstructions
  ! are bounded by neighbors but ur(2)=4 and ul(3)=3 are out-of-order.
  call this%reconstruct( (/1.,1.,1.,1./), (/0.,3.,4.,7./) )
  do k = 1, 4
    ul(k) = this%f(k, 0.)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(4, ul, (/0.,2.,3.,7./), 'Evaluation on left edge')
  call test%real_arr(4, ur, (/0.,4.,5.,7./), 'Evaluation on right edge')

  deallocate( um, ul, ur )

  ! A straight line, f(z) = 1 + 2 z, is reproduced on a non-uniform grid, except in the boundary cells
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/1.,2./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(5, (/ (this%f(k, 0.), k=2,6) /), ul7(2:6), 'Linear left edges, non-uniform grid')
  call test%real_arr(5, (/ (this%f(k, 1.), k=2,6) /), ur7(2:6), 'Linear right edges, non-uniform grid')
  call this%destroy()

  unit_tests = test%summarize('PLM_hybgen:unit_tests')

end function unit_tests

!> \namespace recon1d_plm_hybgen
!!
!! The slope before limiting is that of
!! [hybgen_plm_coefs()](\ref mom_hybgen_remap::hybgen_plm_coefs),
!! \f[
!!   \delta u_k = \frac{h_k}{h_k + (h_{k-1} + h_{k+1})/2} \left( \bar{u}_{k+1} - \bar{u}_{k-1} \right) ,
!! \f]
!! which equals the slope of Colella and Woodward, 1984, only for uniform thicknesses, and is zero
!! in a vanished cell, \f$ h_k \le h_{neglect} \f$. It is limited as in \ref recon1d_plm_cw, which
!! in the cells where the limiter applies is the same as the limiter of
!! [hybgen_plm_coefs()](\ref mom_hybgen_remap::hybgen_plm_coefs). The first and last cells use
!! PCM. As in \ref recon1d_plm_cw, the reconstruction is not monotonic across the column.

end module Recon1d_PLM_hybgen
