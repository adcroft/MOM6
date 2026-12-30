! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> 1D reconstructions using the Piecewise Constant Method (PCM)
module Recon1d_PCM

use numerical_testing_type, only : testing
use Recon1d_type, only : Recon1d

implicit none ; private

public PCM

!> PCM (piecewise constant) reconstruction
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()                 *locally defined
!! - f()                       *locally defined
!! - dfdx()                    *locally defined
!! - x()                       *locally defined
!! - check_reconstruction()    *locally defined
!! - unit_tests()              *locally defined
!! - destroy()                 *locally defined
!! - set_PCM_cells()           *locally defined
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (Recon1d) :: PCM

contains
  !> Implementation of the PCM initialization
  procedure :: init => init
  !> Implementation of the PCM reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of the PCM average over an interval [A]
  procedure :: average => average
  !> Implementation of evaluating the PCM reconstruction at a point [A]
  procedure :: f => f
  !> Implementation of the derivative of the PCM reconstruction at a point [A]
  procedure :: dfdx => dfdx
  !> Implementation of solver for x: f(x)=t
  procedure :: x => x
  !> Implementation of deallocation for PCM
  procedure :: destroy => destroy
  !> Implementation of setting PCM in indicated cells of the PCM reconstruction
  procedure :: set_PCM_cells => set_PCM_cells
  !> Implementation of check reconstruction for the PCM reconstruction
  procedure :: check_reconstruction => check_reconstruction
  !> Implementation of unit tests for the PCM reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PCM

contains

!> Initialize a 1D PCM reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PCM),        intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H].
                                              !! Not used by PCM.
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  if (present(h_neglect)) this%n = n ! no-op to avoid compiler warning about unused dummy argument
  if (present(check)) this%check = check

  this%n = n

  allocate( this%u_mean(n) )

  this%is_initialized = .true.

  ! Each cell is independent of the others
  this%claims_vanished_ends = .true.

end subroutine init

!> Calculate a 1D PCM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PCM), intent(inout) :: this !< This reconstruction
  real,       intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  this%u_mean(1) = h(1) ! no-op to avoid compiler warning about unused dummy argument

  do k = 1, this%n
    this%u_mean(k) = u(k)
  enddo

end subroutine reconstruct

!> Value of PCM reconstruction at a point in cell k [A]
real function f(this, k, x)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]

  f = this%u_mean(k)

end function f

!> Derivative of PCM reconstruction at a point in cell k [A]
real function dfdx(this, k, x)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: x    !< Non-dimensional position within element [nondim]

  dfdx = 0.

end function dfdx

!> Position in cell k at which the PCM reconstruction reaches the value t [nondim]
!!
!! The reconstruction is constant, so a value other than the cell mean is reached only at a jump
!! at an edge. The result is the edge on the side toward which the cell means move toward t,
!! judged from the means of cells k-1 and k+1: 1 (the right edge) if t is above the cell mean and
!! the means increase, or t is below it and they decrease, and 0 (the left edge) otherwise. It is
!! 1/2 if t equals the cell mean or the means of cells k-1 and k+1 are equal. The first and last
!! cells use their own mean in place of the missing neighbor.
real function x(this, k, t)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: t    !< Value to solve for [A]
  real :: slp  ! Difference across cell [A]

  slp = this%u_mean(min(k+1,this%n)) - this%u_mean(max(k-1,1))
  if ( abs(slp) > 0. ) slp = sign(1., slp)
  x = 0.5 ! Fall back if t==u_mean
  ! if t>u_mean & slp=1 then x=1
  ! if t<u_mean & slp=1 then x=0
  ! if t>u_mean & slp=-1 then x=0
  ! if t<u_mean & slp=-1 then x=1
  ! if slp=0 then x=0.5
  if ( abs(t - this%u_mean(k)) > 0. ) x = 0.5 + slp * sign(0.5, t - this%u_mean(k))
end function x

!> Average between xa and xb for cell k of a 1D PCM reconstruction [A]
real function average(this, k, xa, xb)
  class(PCM), intent(in) :: this !< This reconstruction
  integer,    intent(in) :: k    !< Cell number
  real,       intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
  real,       intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]

  average = xb + xa ! no-op to avoid compiler warnings about unused dummy argument
  average = this%u_mean(k)

end function average

!> Deallocate the PCM reconstruction
subroutine destroy(this)
  class(PCM), intent(inout) :: this !< This reconstruction

  deallocate( this%u_mean )

end subroutine destroy

!> Replace the reconstruction with PCM in the cells where PCM_cell is true
subroutine set_PCM_cells(this, PCM_cell)
  class(PCM), intent(inout) :: this        !< This reconstruction
  logical,    intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell

  ! PCM is already the reconstruction in every cell, so there is nothing to change
  if (PCM_cell(1)) this%u_mean(1) = this%u_mean(1) ! no-op to avoid compiler warnings about unused arguments

end subroutine set_PCM_cells

!> Checks the PCM reconstruction for consistency
logical function check_reconstruction(this, h, u)
  class(PCM), intent(in) :: this !< This reconstruction
  real,       intent(in) :: h(*) !< Grid spacing (thickness) [typically H]
  real,       intent(in) :: u(*) !< Cell mean values [A]
  ! Local variables
  integer :: k

  check_reconstruction = .false.

  do k = 1, this%n
    if ( abs( this%u_mean(k) - u(k) ) > 0. ) check_reconstruction = .true.
  enddo

end function check_reconstruction

!> Runs PCM reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PCM), intent(inout) :: this    !< This reconstruction
  logical,    intent(in)    :: verbose !< True, if verbose
  integer,    intent(in)    :: stdout  !< I/O channel for stdout
  integer,    intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real :: u3(3), ul3(3), ur3(3) ! Cell means and edge values of a polynomial [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  call this%init(3)
  call test%test( this%n /= 3, 'Setting number of levels')
  allocate( um(3), ul(3), ur(3) )

  call this%reconstruct( (/2.,2.,2./), (/1.,3.,5./) )
  call test%real_arr(3, this%u_mean, (/1.,3.,5./), 'Setting cell values')

  do k = 1, 3
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(3, ul, (/1.,3.,5./), 'Evaluation on left edge')
  call test%real_arr(3, um, (/1.,3.,5./), 'Evaluation in center')
  call test%real_arr(3, ur, (/1.,3.,5./), 'Evaluation on right edge')

  do k = 1, 3
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(3, ul, (/0.,0.,0./), 'dfdx on left edge')
  call test%real_arr(3, um, (/0.,0.,0./), 'dfdx in center')
  call test%real_arr(3, ur, (/0.,0.,0./), 'dfdx on right edge')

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
    um(k) = this%average(k, 0.5, 0.75)
  enddo
  call test%real_arr(3, um, (/1.,3.,5./), 'Return interval average')

  ! polynomial_column() is used by the unit tests of other classes. This tests it for
  ! f(z) = 1 - 2 z + 3 z^2 + 4 z^3 with cell edges at z = -1, 1, 1 and 3.
  call this%polynomial_column( (/2.,0.,2./), -1., (/1.,-2.,3.,4./), u3, ul3, ur3 )
  call test%real_arr(3, u3, (/2.,6.,50./), 'Cell means of polynomial')
  call test%real_arr(3, ul3, (/2.,6.,6./), 'Left edge values of polynomial')
  call test%real_arr(3, ur3, (/6.,6.,130./), 'Right edge values of polynomial')

  unit_tests = test%summarize('PCM:unit_tests')

end function unit_tests

!> \namespace recon1d_pcm
!!
!! The reconstruction is the cell mean throughout each cell, \f$ u(x) = \bar{u} \f$, so the value
!! anywhere in the cell, and the average over any interval, are the cell mean, and the derivative is
!! zero. It is first order accurate and, as the basis of remapping, the most diffusive of the
!! reconstructions, but it is exactly conservative and never takes values outside the range of the
!! cell means. It is the representation implicit in the traditional layered mode of the model.
!!
!! Each edge value is the mean of its own cell, so the reconstruction jumps at every edge between
!! cells with different means. The only check made by
!! [check_reconstruction()](\ref recon1d_pcm::check_reconstruction) is therefore that the stored
!! cell means are those given.
!!
!! PCM is also what the other reconstructions reduce to in some cells. The PLM and PPM classes,
!! described in \ref recon1d_plm and \ref recon1d_ppm, use PCM where a cell mean is an extremum of
!! it and its neighbors, and most of them also use it in the first and last cells. Any
!! reconstruction can be replaced with PCM in selected cells by its set_PCM_cells() method, e.g.
!! [recon1d_ppm::set_PCM_cells()](\ref recon1d_ppm::set_PCM_cells), which
!! [remapping_core_h()](\ref mom_remapping::remapping_core_h) uses in the cells its caller marks.
!! For PCM itself, [set_PCM_cells()](\ref recon1d_pcm::set_PCM_cells) has nothing to change.
!!
!! How the position at which the reconstruction reaches a value is chosen, when it is reached only
!! at a jump, is described with [x()](\ref recon1d_pcm::x).

end module Recon1d_PCM
