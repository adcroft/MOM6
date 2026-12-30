! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction
!!
!! This implementation of PLM follows Colella and Woodward, 1984, except for assuming
!! uniform cell thicknesses. Cells resort to PCM for extrema including first and last cells in column.
!! The cell-wise reconstructions are limited so that the edge values (which are also the
!! extrema in a cell) are bounded by the neighbor cell means. However, this does not yield
!! monotonic profiles for the whole column.
!!
!! Note that internally the edge values, rather than the PLM slope, are stored to ensure
!! resulting calculations are properly bounded.
module Recon1d_PLM_CWK

use Recon1d_PLM_CW, only : PLM_CW
use numerical_testing_type, only : testing

implicit none ; private

public PLM_CWK

!> PLM reconstruction following Colella and Woodward, 1984
!!
!! Implemented by extending recon1d_plm_cw.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_plm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_plm_cw -> recon1d_plm.average()
!! - f()                    -> recon1d_plm_cw -> recon1d_plm.f()
!! - dfdx()                 -> recon1d_plm_cw -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> recon1d_plm_cw.reconstruct()
type, extends (PLM_CW) :: PLM_CWK

contains
  !> Implementation of the PLM_CWK reconstruction
  procedure :: reconstruct => reconstruct
  !> Runs PLM_CWK reconstruction unit tests and returns True for any fails, False otherwise
  procedure :: unit_tests => unit_tests

end type PLM_CWK

contains

!> Calculate a 1D PLM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PLM_CWK), intent(inout) :: this !< This reconstruction
  real,           intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,           intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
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

    ! This is the second order slope given by equation 1.7 of
    ! Piecewise Parabolic Method, Colella and Woodward (1984),
    ! but for uniform resolution.
    sigma_c = ( 0.5 * ( u_r - u_l ) )

    ! Limit slope so that reconstructions are bounded by neighbors
    u_min = min( u_l, u_c, u_r )
    u_max = max( u_l, u_c, u_r )

    if ( (sigma_l * sigma_r) > 0.0 ) then
      ! This limits the slope so that the edge values are bounded by the two cell averages spanning the edge
      slp = sign( min( abs(sigma_c), 2.*min( u_c - u_min, u_max - u_c ) ), sigma_c )
    else
      ! Extrema in the mean values require a PCM reconstruction
      slp = 0.0
    endif

    ! Left edge
    u_min = min( u_c, u_l )
    u_max = max( u_c, u_l )
    u_l = ( u_c - ( 0.5 * slp ) )
    this%ul(k) = max( min( u_l, u_max), u_min )

    ! Right edge
    u_min = min( u_c, u_r )
    u_max = max( u_c, u_r )
    u_r = ( u_c + ( 0.5 * slp ) )
    this%ur(k) = max( min( u_r, u_max), u_min )
  enddo

  ! Boundary cells use PCM
  this%ul(n) = u(n)
  this%ur(n) = u(n)

end subroutine reconstruct

!> Runs PLM_CWK reconstruction unit tests and returns True for any fails, False otherwise
!!
!! These test reconstruct(). The other methods are inherited, and tested by the parent, PLM_CW.
logical function unit_tests(this, verbose, stdout, stderr)
  class(PLM_CWK), intent(inout) :: this    !< This reconstruction
  logical,        intent(in)    :: verbose !< True, if verbose
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  integer,        intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  call this%init(4)
  call test%test( this%n /= 4, 'Setting number of levels')

  ! A straight line, except in the boundary cells which are PCM
  call this%reconstruct( (/2.,2.,2.,2./), (/1.,3.,5.,7./) )
  call test%real_arr(4, this%u_mean, (/1.,3.,5.,7./), 'Setting cell values')
  call test%real_arr(4, (/ (this%f(k, 0.), k=1,4) /), (/1.,2.,4.,7./), 'Linear left edges')
  call test%real_arr(4, (/ (this%f(k, 1.), k=1,4) /), (/1.,4.,6.,7./), 'Linear right edges')

  ! The central differences are -, 2, 2, - and the limited slopes are 0, 2, 2, 0 so everywhere the
  ! reconstructions are bounded by neighbors but ur(2)=4 and ul(3)=3 are out-of-order.
  call this%reconstruct( (/1.,1.,1.,1./), (/0.,3.,4.,7./) )
  call test%real_arr(4, (/ (this%f(k, 0.), k=1,4) /), (/0.,2.,3.,7./), 'Limited left edges')
  call test%real_arr(4, (/ (this%f(k, 1.), k=1,4) /), (/0.,4.,5.,7./), 'Limited right edges')

  ! The reconstruction does not depend on the thicknesses, so is the same on a non-uniform grid
  call this%reconstruct( (/1.,2.,0.5,1.5/), (/0.,3.,4.,7./) )
  call test%real_arr(4, (/ (this%f(k, 0.), k=1,4) /), (/0.,2.,3.,7./), 'Left edges, non-uniform grid')
  call test%real_arr(4, (/ (this%f(k, 1.), k=1,4) /), (/0.,4.,5.,7./), 'Right edges, non-uniform grid')
  call this%destroy()

  unit_tests = test%summarize('PLM_CWK:unit_tests')

end function unit_tests

!> \namespace recon1d_plm_cwk
!!
!! This is \ref recon1d_plm_cw with the cell thicknesses taken to be uniform, i.e. in index space,
!! so that the slope before limiting is
!! \f[
!!   \delta u_k = \frac{1}{2} \left( \bar{u}_{k+1} - \bar{u}_{k-1} \right) ,
!! \f]
!! which is limited in the same way. The reconstruction does not depend on the thicknesses, and
!! has the accuracy of [PLM_CW](\ref recon1d_plm_cw::PLM_CW) only where they are uniform.

end module Recon1d_PLM_CWK
