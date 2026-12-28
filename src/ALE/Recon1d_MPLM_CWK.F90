! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Monotonized Piecewise Linear Method 1D reconstruction in index space
!!
!! This implementation of PLM follows Colella and Woodward, 1984 \cite colella1984, except for assuming
!! uniform resolution so that the method is independent of grid spacing. A first pass is the same as
!! recon1d_plm_cwk: the cell-wise reconstructions are limited so that the edge values (which are also the
!! extrema in a cell) are bounded by the neighboring cell means. A second, monotonizing, pass then
!! averages the two edge values at each interior interface and repeats the limiting of each interior cell
!! using these averaged edge values in place of the neighboring cell means, starting from the first-pass
!! slope. The resulting edge values are bounded by the cell mean and the averaged edge values, so the
!! profile is monotonic across the whole column.
!! The first and last cells are always limited to PCM.
module Recon1d_MPLM_CWK

use numerical_testing_type, only : testing
use Recon1d_PLM_CWK, only : PLM_CWK

implicit none ; private

public MPLM_CWK

!> Monotonized PLM reconstruction following Colella and Woodward, 1984
!!
!! Implemented by extending recon1d_plm_cwk, adding a monotonizing second pass.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_plm_cwk -> recon1d_plm_cw -> recon1d_plm.average()
!! - f()                    -> recon1d_plm_cwk -> recon1d_plm_cw -> recon1d_plm.f()
!! - dfdx()                 -> recon1d_plm_cwk -> recon1d_plm_cw -> recon1d_plm.dfdx()
!! - x()                    -> recon1d_plm.x()
!! - check_reconstruction() -> recon1d_plm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_plm.destroy()
!! - set_PCM_cells()        -> recon1d_plm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - min_cells()            -> recon1d_type.one_cell()
!! - init_parent()          -> recon1d_plm_cwk -> recon1d_plm_cw.init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PLM_CWK) :: MPLM_CWK

contains
  !> Implementation of the MPLM_CWK initialization
  procedure :: init => init
  !> Implementation of the MPLM_CWK reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the MPLM_CWK reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct
end type MPLM_CWK

contains

!> Initialize a 1D MPLM_CWK reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(MPLM_CWK),   intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  call this%PLM_CWK%init( n, h_neglect=h_neglect, check=check )

  ! The monotonized slopes order the edge values across edges
  this%check_edges_ordered = .true.

end subroutine init

!> Calculate a 1D MPLM_CWK reconstruction based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(MPLM_CWK), intent(inout) :: this !< This reconstruction
  real,            intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,            intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: slp ! The PLM slopes (difference across cell) [A]
  real :: sigma_l, sigma_c, sigma_r ! Left, central and right slope estimates as
                                    ! differences across the cell [A]
  real :: u_min, u_max ! Minimum and maximum value across cell [A]
  real :: u_l, u_r, u_c ! Left, right, and center values [A]
  real :: u_e(this%n+1) ! Average of edge values [A]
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
    ! http://dx.doi.org/10.1016/0021-9991(84)90143-8.
    ! For uniform resolution it simplifies to ( u_r - u_l )/2 .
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

  ! Average edge values
  u_e(1) = this%ul(1)
  do K = 2, n
    u_e(K) = ( 0.5 * ( this%ur(k-1) + this%ul(k) ) )
  enddo
  u_e(n+1) = this%ur(n)

  ! Loop over interior cells, redo PLM slope limiting using average edge as neighbor cell values
  do k = 2, n-1
    u_l = u_e(k)
    u_c = u(k)
    u_r = u_e(k+1)

    ! Side differences
    sigma_r = ( u_r - u_c )
    sigma_l = ( u_c - u_l )

    ! The initial estimate of the slope is the limited slope from the first pass
    sigma_c = ( this%ur(k) - this%ul(k) )

    ! Limit slope so that reconstructions are bounded by the averaged edge values
    u_min = min( u_l, u_c, u_r )
    u_max = max( u_l, u_c, u_r )

    if ( (sigma_l * sigma_r) > 0.0 ) then
      ! This limits the slope so that the edge values are bounded by the cell mean and the averaged edge value
      slp = sign( min( abs(sigma_c), 2.*min( u_c - u_min, u_max - u_c ) ), sigma_c )
    else
      ! Extrema in the mean and averaged edge values require a PCM reconstruction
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

end subroutine reconstruct

!> Runs MPLM_CWK reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(MPLM_CWK), intent(inout) :: this    !< This reconstruction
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

  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  allocate( um(4), ul(4), ur(4) )
  call this%init(4)

  ! For PLM_CWK these values lead to non-monotonic reconstructions:
  ! the O(h^2) slopes are -, 2, 2, - and the first-pass limited slopes
  ! are 0, 2, 2, 0, with ur(2)=4 and ul(3)=3 out-of-order.
  ! The averaged edge values are then 0, 1, 3.5, 6, 7 and the monotonizing
  ! pass limits the slopes to 0, 1, 1, 0, so that ur(2)=ul(3)=3.5
  ! and the reconstruction is monotonic.
  call this%reconstruct( (/1.,1.,1.,1./), (/0.,3.,4.,7./) )
  do k = 1, 4
    ul(k) = this%f(k, 0.)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(4, ul, (/0.,2.5,3.5,7./), 'Evaluation on left edge')
  call test%real_arr(4, ur, (/0.,3.5,4.5,7./), 'Evaluation on right edge')

  deallocate( um, ul, ur )

  unit_tests = test%summarize('MPLM_CWK:unit_tests')

end function unit_tests

!> \namespace recon1d_mplm_cwk
!!
!! A first pass gives the limited slopes, \f$ \Delta u^{(1)}_k \f$, and edge values of
!! \ref recon1d_plm_cwk. The two edge values at each interior interface are then averaged,
!! \f[
!!   \hat{u}_{k-1/2} = \frac{1}{2} \left( u_{R,k-1} + u_{L,k} \right) ,
!! \f]
!! and the slope of each interior cell is limited again, with these averages in place of the
!! neighboring cell means,
!! \f[
!!   \Delta u_k = \mathrm{sgn}(\Delta u^{(1)}_k) \min \left( |\Delta u^{(1)}_k| ,
!!     2 |\bar{u}_k - \hat{u}_{k-1/2}| , 2 |\hat{u}_{k+1/2} - \bar{u}_k| \right)
!! \f]
!! where \f$ (\hat{u}_{k+1/2} - \bar{u}_k)(\bar{u}_k - \hat{u}_{k-1/2}) > 0 \f$, and
!! \f$ \Delta u_k = 0 \f$ otherwise. Each edge value then lies between its cell mean and the
!! averaged value at that edge, which the two cells sharing the edge have in common, so the edge
!! values are ordered across each edge and the reconstruction is monotonic across the column. The
!! first and last cells use PCM.

end module Recon1d_MPLM_CWK
