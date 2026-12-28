! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Linear Method 1D reconstruction
!!
!! This implementation of PLM follows Colella and Woodward, 1984 \cite colella1984, with cells
!! resorting to PCM for extrema including the first and last cells in column.
!! The cell-wise reconstructions are limited so that the edge values (which are also the extrema
!! in a cell) are bounded by the neighboring cell means.
!! This does not yield monotonic profiles for the general remapping problem.
module Recon1d_PLM_CW

use numerical_testing_type, only : testing
use Recon1d_PLM, only : PLM

implicit none ; private

public PLM_CW

!> PLM reconstruction following Colella and Woodward, 1984
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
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
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM) :: PLM_CW

contains
  !> Implementation of the PLM_CW initialization
  procedure :: init => init
  !> Implementation of the PLM_CW reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PLM_CW reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PLM_CW

contains

!> Initialize a 1D PLM reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PLM_CW),     intent(out) :: this      !< This reconstruction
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

  ! PLM is not globally monotonic, so the edge values are not ordered across edges
  this%check_edges_ordered = .false.

end subroutine init

!> Calculate a 1D PLM reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PLM_CW), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: wsig_l, wsig_r ! Weighted left and right differences used in sigma_c [H2 A]
  real :: h_lc0, h_rc0 ! Sums of the left or right and center thicknesses [H]
  real :: I_den ! Reciprocal of the product of the denominators of sigma_c [H-3]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: h_l, h_c, h_r ! Thickness of left, center and right cells [H]
  real :: h_c0 ! Thickness of center, at least h_neglect [H]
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
    ! Avoids division by zero
    h_c0 = max( h_c, this%h_neglect )

    ! This is the second order slope given by equation 1.7 of
    ! Piecewise Parabolic Method, Colella and Woodward (1984),
    ! http://dx.doi.org/10.1016/0021-9991(84)90143-8.
    ! For uniform resolution it simplifies to ( u_r - u_l )/2 .
    ! Its three denominators are combined into one reciprocal, so that there is one division
    ! per cell. The two weighted differences are evaluated in separate statements so that
    ! neither product can be fused with the sum (FMA), which would make the slope of a reflected
    ! column differ from the negated slope. Some compilers fuse products with sums despite
    ! parentheses. Each right-hand side is also enclosed in parentheses so that compilers that
    ! inline statements into later expressions keep them intact.
    h_lc0 = ( h_l + h_c0 )
    h_rc0 = ( h_r + h_c0 )
    I_den = ( 1.0 / ( ( h_rc0 * h_lc0 ) * ( h_c0 + ( h_l + h_r ) ) ) )
    wsig_r = ( ( ( ( 2.*h_l ) + h_c ) * h_lc0 ) * sigma_r )
    wsig_l = ( ( ( ( 2.*h_r ) + h_c ) * h_rc0 ) * sigma_l )
    sigma_c = ( ( h_c * I_den ) * ( wsig_r + wsig_l ) )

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

    ! The limited slope bounds the edge values by the neighboring cell means in exact arithmetic,
    ! so clipping each edge to its bounds only corrects round-off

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

!> Runs PLM_CW reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PLM_CW), intent(inout) :: this    !< This reconstruction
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
  ! The O(h^2) slopes are -, 2, 2, - and the limited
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

  ! The slope of a parabola, f(z) = 3 z^2, is the difference between its edge values. This tests the
  ! dependence of the slope on the thicknesses more fully than a straight line does.
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/0.,0.,3./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(5, (/ (this%dfdx(k, 0.5), k=2,6) /), ur7(2:6) - ul7(2:6), &
                     'Slopes of parabola, non-uniform grid')
  call this%destroy()

  unit_tests = test%summarize('PLM_CW:unit_tests')

end function unit_tests

!> \namespace recon1d_plm_cw
!!
!! This describes how [PLM_CW](\ref recon1d_plm_cw::PLM_CW) differs from the reconstruction common
!! to the PLM classes, described in \ref recon1d_plm.
!!
!! The slope, \f$ \Delta u_k \f$, is the second order estimate of equation 1.7 of Colella and
!! Woodward, 1984 \cite colella1984, which for cell thicknesses \f$ h \f$ is
!! \f[
!!   \delta u_k = \frac{h_k}{h_{k-1} + h_k + h_{k+1}} \left(
!!     \frac{2 h_{k-1} + h_k}{h_k + h_{k+1}} \left( \bar{u}_{k+1} - \bar{u}_k \right)
!!   + \frac{h_k + 2 h_{k+1}}{h_{k-1} + h_k} \left( \bar{u}_k - \bar{u}_{k-1} \right) \right) ,
!! \f]
!! and is \f$ (\bar{u}_{k+1} - \bar{u}_{k-1})/2 \f$ for uniform thicknesses. It is limited as in
!! their equation 1.8,
!! \f[
!!   \Delta u_k = \mathrm{sgn}(\delta u_k) \min \left( |\delta u_k| ,
!!     2 |\bar{u}_k - \bar{u}_{k-1}| , 2 |\bar{u}_{k+1} - \bar{u}_k| \right)
!! \f]
!! where \f$ (\bar{u}_{k+1} - \bar{u}_k)(\bar{u}_k - \bar{u}_{k-1}) > 0 \f$, and
!! \f$ \Delta u_k = 0 \f$ otherwise. The first and last cells use PCM.
!!
!! Each edge value is bounded by the means of the two cells that share the edge, but the edge
!! values of neighboring cells are not ordered across the edge, so the reconstruction is not
!! monotonic across the column.

end module Recon1d_PLM_CW
