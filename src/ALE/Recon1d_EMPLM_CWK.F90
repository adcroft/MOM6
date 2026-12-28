! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Monotonized Piecewise Linear Method 1D reconstruction in index space and boundary extrapolation
!!
!! This implementation of PLM follows Colella and Woodward, 1984 \cite colella1984, except for assuming
!! uniform resolution so that the method is independent of grid spacing. The interior cells are
!! reconstructed as in recon1d_mplm_cwk: the cell-wise reconstructions are limited so that the edge values
!! (which are also the extrema in a cell) are bounded by the neighboring cell means, and then a monotonizing
!! pass repeats the limiting using the averaged edge values at each interface in place of the cell means.
!! The slopes of the first and last cells are then set so that their interior edge values match the
!! adjacent edge values of the neighboring interior cells (i.e. extrapolates from the interior). The
!! outer edge values of the first and last cells are therefore not bounded by the cell means.
!! For n=1 the single cell is PCM, and for n=2 the two cells form a straight line (in index space)
!! through the two cell means, with the interface value being the average of the two means.
module Recon1d_EMPLM_CWK

use numerical_testing_type, only : testing
use Recon1d_MPLM_CWK, only : MPLM_CWK

implicit none ; private

public EMPLM_CWK

!> Monotonized PLM reconstruction following Colella and Woodward, 1984, with extrapolated boundary cells
!!
!! Implemented by extending recon1d_mplm_cwk.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_mplm_cwk -> recon1d_plm_cw.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_mplm_cwk -> recon1d_plm_cw -> recon1d_plm.average()
!! - f()                    -> recon1d_mplm_cwk -> recon1d_plm_cw -> recon1d_plm.f()
!! - dfdx()                 -> recon1d_mplm_cwk -> recon1d_plm_cw -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_mplm_cwk -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> recon1d_mplm_cwk.reconstruct()
type, extends (MPLM_CWK) :: EMPLM_CWK

contains
  !> Implementation of the EMPLM_CWK reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the EMPLM_CWK reconstruction
  procedure :: unit_tests => unit_tests

end type EMPLM_CWK

contains

!> Calculate a 1D EMPLM_CWK reconstruction based on h(:) and u(:)
!!
!! The MPLM_CWK reconstruction is followed by extrapolation of the slopes of the first and last cells.
!! For n=1 the result is PCM, and for n=2 a straight line through the two cell means.
subroutine reconstruct(this, h, u)
  class(EMPLM_CWK), intent(inout) :: this !< This reconstruction
  real,             intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,             intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: n

  n = this%n

  call this%reconstruct_parent(h, u)

  if (n == 1) return ! A single cell is PCM
  if (n == 2) then ! The interface value of a straight line through the two means
    this%ur(1) = ( 0.5 * ( u(1) + u(2) ) )
    this%ul(2) = this%ur(1)
  endif

  this%ur(1) = this%ul(2)
  this%ul(1) = ( u(1) + ( u(1) - this%ur(1) ) )

  this%ul(n) = this%ur(n-1)
  this%ur(n) = ( u(n) + ( u(n) - this%ul(n) ) )

end subroutine reconstruct

!> Runs EMPLM_CWK reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(EMPLM_CWK), intent(inout) :: this    !< This reconstruction
  logical,          intent(in)    :: verbose !< True, if verbose
  integer,          intent(in)    :: stdout  !< I/O channel for stdout
  integer,          intent(in)    :: stderr  !< I/O channel for stderr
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
    um(k) = this%average(k, 0.25, 0.75) ! Average from x=0.25 to 0.75 in each cell
  enddo
  call test%real_arr(3, um, (/1.,3.,5./), 'Return interval average')

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  allocate( um(4), ul(4), ur(4) )
  call this%init(4)

  ! The interior cells are as for MPLM_CWK, with slopes 1, 1 and
  ! edge values 2.5, 3.5 and 3.5, 4.5. The extrapolated boundary cells
  ! then have slopes 5 and 5, so the slopes are 5, 1, 1, 5 and all the
  ! edge values are in order (the reconstruction is monotonic), but the
  ! outer edge values, ul(1)=-2.5 and ur(4)=9.5, are not bounded by the cell means.
  call this%reconstruct( (/1.,1.,1.,1./), (/0.,3.,4.,7./) )
  do k = 1, 4
    ul(k) = this%f(k, 0.)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(4, ul, (/-2.5,2.5,3.5,4.5/), 'Evaluation on left edge')
  call test%real_arr(4, ur, (/2.5,3.5,4.5,9.5/), 'Evaluation on right edge')

  call this%destroy()
  deallocate( um, ul, ur )

  allocate( ul(2), ur(2) )
  call this%init(2)

  ! Two cells are reconstructed by a straight line through the two means
  call this%reconstruct( (/1.,1./), (/1.,3./) )
  do k = 1, 2
    ul(k) = this%f(k, 0.)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(2, ul, (/0.,2./), 'Evaluation on left edge, n=2')
  call test%real_arr(2, ur, (/2.,4./), 'Evaluation on right edge, n=2')

  deallocate( ul, ur )

  unit_tests = test%summarize('EMPLM_CWK:unit_tests')

end function unit_tests

!> \namespace recon1d_emplm_cwk
!!
!! The interior cells are those of \ref recon1d_mplm_cwk. The first and last cells, which are PCM there,
!! are given the slope that matches the edge value of their interior neighbor,
!! \f[
!!   u_{R,1} = u_{L,2} , \quad u_{L,1} = 2 \bar{u}_1 - u_{R,1} , \qquad
!!   u_{L,n} = u_{R,n-1} , \quad u_{R,n} = 2 \bar{u}_n - u_{L,n} ,
!! \f]
!! so the outer edge values are not bounded by the cell means. For \f$ n = 1 \f$ the cell is PCM,
!! and for \f$ n = 2 \f$ the shared edge value is \f$ (\bar{u}_1 + \bar{u}_2)/2 \f$, so the two cells
!! form the straight line (in index space) through the two means.

end module Recon1d_EMPLM_CWK
