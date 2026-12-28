! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction following Colella and Woodward, 1984, with PCM
!! in vanished layers
!!
!! This scheme is named for the hybgen_ppm_coefs() function ported from Hycom to the mom_hybgen_remap
!! module (reached with "PPM_HYBGEN"), which uses PCM for vanished layers. This implementation
!! (reached with "C_PPM_HYBGEN") is the recon1d_ppm_cw reconstruction (reached with "C_PPM_CW") with
!! PCM then used in vanished layers, i.e. layers with h <= h_neglect. It differs from "PPM_HYBGEN"
!! beyond round off in the second and penultimate cells, because recon1d_ppm_cw extrapolates the
!! slopes of the boundary cells from the interior whereas hybgen_ppm_coefs() uses zero slopes, and
!! next to vanished layers, because hybgen_ppm_coefs() also uses zero slopes in vanished layers when
!! estimating the edge values of their neighbors.
!!
!! The first version, recon1d_ppm_hybgen_v1 (reached with "C_PPM_HYBGEN_V1"), retains the
!! algorithm and expressions of "PPM_HYBGEN" so as to reproduce it bitwise.
module Recon1d_PPM_hybgen

use numerical_testing_type, only : testing
use Recon1d_PPM_CW, only : PPM_CW

implicit none ; private

public PPM_hybgen

!> PPM reconstruction following Colella and Woodward, 1984, with PCM in vanished layers
!!
!! Implemented by extending recon1d_ppm_cw.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm_cw -> recon1d_ppm.average()
!! - f()                    -> recon1d_ppm_cw -> recon1d_ppm.f()
!! - dfdx()                 -> recon1d_ppm_cw -> recon1d_ppm.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm_cw.destroy()
!! - set_PCM_cells()       -> recon1d_ppm_cw -> recon1d_ppm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm_cw.init()
!! - reconstruct_parent()   -> recon1d_ppm_cw.reconstruct()
type, extends (PPM_CW) :: PPM_hybgen

contains
  !> Implementation of the PPM_hybgen reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PPM_hybgen reconstruction
  procedure :: unit_tests => unit_tests

end type PPM_hybgen

contains

!> Calculate a 1D PPM_hybgen reconstruction based on h(:) and u(:)
!!
!! This is the PPM_CW reconstruction with PCM used in vanished layers (h <= h_neglect).
subroutine reconstruct(this, h, u)
  class(PPM_hybgen), intent(inout) :: this !< This reconstruction
  real,              intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,              intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  call this%reconstruct_parent(h, u)

  do k = 1, this%n
    if (h(k) <= this%h_neglect) then ! Vanished layers use PCM
      this%ul(k) = u(k)
      this%ur(k) = u(k)
    endif
  enddo

end subroutine reconstruct

!> Runs PPM_hybgen reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_hybgen), intent(inout) :: this    !< This reconstruction
  logical,           intent(in)    :: verbose !< True, if verbose
  integer,           intent(in)    :: stdout  !< I/O channel for stdout
  integer,           intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: um(:) ! test values [A]
  real :: h7(7), u7(7) ! Thicknesses [H] and cell means [A] of a polynomial on a non-uniform grid
  real :: ul7(7), ur7(7) ! Edge values of the polynomial [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5) )

  ! Straight line, f(x) = (3x-1)/2 , or  f(K) = 3*K - 1/2
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_arr(5, this%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  ! Without vanished layers this is the PPM_CW reconstruction, with PCM in the boundary cells
  call test%real_arr(5, this%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  call test%real_arr(5, um, (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with a vanished layer'

  ! The straight line above with the middle layer vanished, which is then PCM
  call this%reconstruct( (/2.,2.,0.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_scalar( this%ul(3), 7., 'Left edge of vanished layer')
  call test%real_scalar( this%ur(3), 7., 'Right edge of vanished layer')

  call this%destroy()

  if (verbose) write(stdout,'(a)') 'PPM_hybgen:unit_tests testing with cubic on a non-uniform grid'
  ! The edge values of a cubic, f(z) = 4 z^3, are reproduced on a non-uniform grid, except in the two
  ! cells at each end, because the slopes in the boundary cells, which are PCM, are zero
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/0.,0.,0.,4./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(3, (/ (this%f(k, 0.), k=3,5) /), ul7(3:5), 'Cubic left edges, non-uniform grid')
  call test%real_arr(3, (/ (this%f(k, 1.), k=3,5) /), ur7(3:5), 'Cubic right edges, non-uniform grid')
  call this%destroy()
  deallocate( um )

  unit_tests = test%summarize('PPM_hybgen:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_hybgen
!!
!! The edge values are those of \ref recon1d_ppm_cw, after which a vanished cell,
!! \f$ h_k \le h_{neglect} \f$, uses PCM, \f$ u_{L,k} = u_{R,k} = \bar{u}_k \f$.

end module Recon1d_PPM_hybgen
