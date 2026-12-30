! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction following Colella and Woodward, 1984
!!
!! This is a near faithful implementation of PPM following Colella and Woodward, 1984, with
!! cells resorting to PCM for extrema including first and last cells in column. The
!! only exception is that the PLM slopes used for edge interpolation are not set to zero
!! for the first and last cells, but are extrapolated from the interior. This improves accuracy of edge
!! values near boundaries and reduces the adverse influence of the boundaries on the
!! interior reconstructions. The final PPM reconstruction in the first and last cells are
!! set to PCM. The reconstructions are grid-spacing dependent, and so quasi-fourth order in h.
module Recon1d_PPM_CW

use numerical_testing_type, only : testing
use Recon1d_PPM, only : PPM, PPM_init, PPM_destroy
use Recon1d_PLM_CW, only : PLM_CW

implicit none ; private

public PPM_CW

!> PPM reconstruction following Colella and Woodward, 1984.
!!
!! The source for the methods ultimately used by this class are:
!! - init()                    *locally defined
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm.average()
!! - f()                    -> recon1d_ppm.f()
!! - dfdx()                 -> recon1d_ppm.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()                 *locally defined
!! - set_PCM_cells()        -> recon1d_ppm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PPM) :: PPM_CW

  type(PLM_CW) :: PLM !< The PLM reconstruction used to estimate edge values

contains
  !> Implementation of the PPM_CW initialization
  procedure :: init => init
  !> Implementation of the PPM_CW reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of solver for x: f(x)=t
! procedure :: x => x
  !> Implementation of deallocation for PPM_CW
  procedure :: destroy => destroy
  !> Implementation of unit tests for the PPM_CW reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to init()
  procedure :: init_parent => init
  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PPM_CW

contains

!> Initialize a 1D PPM_CW reconstruction for n cells
subroutine init(this, n, h_neglect, check)
  class(PPM_CW),     intent(out) :: this      !< This reconstruction
  integer,           intent(in)  :: n         !< Number of cells in this column
  real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
  logical, optional, intent(in)  :: check     !< If true, enable some consistency checking

  call PPM_init( this, n, h_neglect=h_neglect, check=check )

  ! This incurs an extra store of u_mean but by using PLM_CW
  ! we avoid duplicating and testing more code
  call this%PLM%init( n, h_neglect=h_neglect, check=check )

end subroutine init

!> Calculate a 1D PPM_CW reconstructions based on h(:) and u(:)
subroutine reconstruct(this, h, u)
  class(PPM_CW), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables
  real :: h0, h1, h2, h3 ! Cell thickness h(k-2), h(k-1), h(k), h(k+1) in K loop [H]
  real :: d12 ! h1 + h2, but used in the denominator so at least h_neglect [H]
  real :: h01_h112, h23_h122 ! Approximately 2/3 [nondim]
  real :: ddh ! Approximately 0 [nondim]
  real :: h112, h122 ! h1 + d12 and d12 + h2 [H]
  real :: h0123 ! d12 + h0 + h3 [H]
  real :: hh12 ! The product of h112 and h122 [H2]
  real :: hd0123 ! The product of d12 and h0123 [H2]
  real :: I_prod ! Reciprocal of the product of hh12 and hd0123 [H-4]
  real :: I_h12(this%n), I_h0123(this%n) ! Reciprocals of d12 and sum(h) at interface K [H-1]
  real :: h2u1(this%n), h1u2(this%n) ! Thickness weighted cell values at interface K [H A]
  real :: ddh_term(this%n), dul_term(this%n), dur_term(this%n) ! Terms of the correction to the
                         ! mean of the two cell values at interface K [H A]
  real :: edge_m(this%n), edge_c(this%n) ! The mean of the two cell values, and the correction
                         ! to it, at interface K [A]
  real :: dul, dur ! Left and right cell PLM slopes [A]
  real :: u0, u1, u2 ! Far left, left, and right cell values [A]
  real :: edge ! Edge value between cell k-1 and k [A]
  real :: u_min, u_max ! Minimum and maximum value across edge [A]
  real :: slp(this%n) ! PLM slope [A]
  integer :: k, n

  n = this%n

  ! First populate the PLM reconstructions
  call this%PLM%reconstruct( h, u )
  do k = 1, n
    slp(k) = ( this%PLM%ur(k) - this%PLM%ul(k) )
  enddo
  ! Extrapolate from interior for boundary PLM slopes
  ! Note: this is not conventional but helps retain accuracy near top/bottom
  ! boundaries and reduces the adverse influence of the boundaries in the interior
  ! reconstructions. The final PPM reconstruction is still bounded to PCM.
  slp(1) = ( 2.0 * ( this%PLM%ul(min(2,n)) - u(1) ) )
  slp(n) = ( 2.0 * ( u(n) - this%PLM%ur(max(1,n-1)) ) )

  ! The edge values are a sum of products of sums of products. Each stage is in a separate loop
  ! so that no sum within a loop has a product as an operand, and so none can be contracted into
  ! a fused multiply-add, even by compilers that vectorize the loops.
  do K = 2, n ! K=2 is interface between cells 1 and 2
    h0 = h( max( 1, k-2 ) ) ! This treatment implies a virtual mirror cell at k=0
    h1 = h(k-1)
    h2 = h(k)
    h3 = h( min( n, k+1 ) ) ! This treatment implies a virtual mirror cell at k=n+1
    d12 = max( h1 + h2, this%h_neglect )      ! d12 is only ever used in the denominator
    ! The four denominators are combined into one reciprocal, so that there is one division
    ! per interface. The expressions are symmetric under reflection, which exchanges h0 and h3,
    ! and h1 and h2, and so h112 and h122, and h01_h112 and h23_h122.
    h112 = ( h1 + d12 )                       ! When uniform -> 3h
    h122 = ( d12 + h2 )                       ! When uniform -> 3h
    h0123 = ( d12 + ( h0 + h3 ) )             ! When uniform -> 4h
    hh12 = ( h112 * h122 )
    hd0123 = ( d12 * h0123 )
    I_prod = ( 1.0 / ( hh12 * hd0123 ) )
    h01_h112 = ( ( h0 + h1 ) * ( ( h122 * hd0123 ) * I_prod ) ) ! When uniform -> 2/3
    h23_h122 = ( ( h2 + h3 ) * ( ( h112 * hd0123 ) * I_prod ) ) ! When uniform -> 2/3
    ddh = ( h01_h112 - h23_h122 )             ! When uniform -> 0, exactly
    I_h12(K) = ( ( hh12 * h0123 ) * I_prod )  ! When uniform -> 1/(2h)
    I_h0123(K) = ( ( hh12 * d12 ) * I_prod )  ! When uniform -> 1/(4h)
    dul = slp(k-1)
    dur = slp(k)
    u2 = u(k)
    u1 = u(k-1)
    h2u1(K) = ( h2 * u1 )
    h1u2(K) = ( h1 * u2 )
    ddh_term(K) = ( ( ( ( ( 2.0 * h1 ) * h2 ) * I_h12(K) ) * ddh ) * ( u2 - u1 ) )
    dul_term(K) = ( ( h2 * h23_h122 ) * dul )
    dur_term(K) = ( ( h1 * h01_h112 ) * dur )
  enddo
  do K = 2, n
    edge_m(K) = ( I_h12(K) * ( h2u1(K) + h1u2(K) ) ) ! 1/2 u1 + 1/2 u2
    edge_c(K) = ( I_h0123(K) * ( ddh_term(K) + ( dul_term(K) - dur_term(K) ) ) ) ! 0 + 1/6 dul - 1/6 dur
  enddo
  do K = 2, n
    u2 = u(k)
    u1 = u(k-1)
    edge = ( edge_m(K) + edge_c(K) )
    u_min = min( u1, u2 )
    u_max = max( u1, u2 )
    edge = max( min( edge, u_max), u_min ) ! Unclear if we need this bounding in the interior
    this%ur(k-1) = edge
    this%ul(k) = edge
  enddo
  this%ul(1) = u(1) ! PCM
  this%ur(1) = u(1) ! PCM
  this%ur(n) = u(n) ! PCM
  this%ul(n) = u(n) ! PCM

  ! The standard limiter of Colella and Woodward, 1984. Other than at extrema of the cell means,
  ! an edge value is reset if the parabola would otherwise have an extremum within the cell. The
  ! conditions are the same as du*a6 > du**2 and du*a6 < -du**2, with du and a6 as defined in
  ! recon1d_ppm, but compare the same quantity that is then added to the mean, so that even with
  ! round-off the edge value only moves towards the mean, and stays bounded by the neighboring cell mean.
  do k = 2, n-1 ! Loop over interior cells
    u0 = u(k-1)
    u1 = u(k)
    u2 = u(k+1)
    if ( ( u2 - u1 ) * ( u1 - u0 ) <= 0.0 ) then ! Large scale extrema
      this%ul(k) = u1
      this%ur(k) = u1
    elseif ( 2.0 * abs( u1 - this%ur(k) ) < abs( u1 - this%ul(k) ) ) then ! Extrema on right
      this%ul(k) = ( u1 + ( 2.0 * ( u1 - this%ur(k) ) ) )
    elseif ( 2.0 * abs( u1 - this%ul(k) ) < abs( u1 - this%ur(k) ) ) then ! Extrema on left
      this%ur(k) = ( u1 + ( 2.0 * ( u1 - this%ul(k) ) ) )
    endif
  enddo

  ! Store mean
  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

end subroutine reconstruct

!> Deallocate the PPM_CW reconstruction
subroutine destroy(this)
  class(PPM_CW), intent(inout) :: this !< This reconstruction

  call PPM_destroy( this )
  call this%PLM%destroy()

end subroutine destroy

!> Runs PPM_CW reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_CW), intent(inout) :: this    !< This reconstruction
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

  if (verbose) write(stdout,'(a)') 'PPM_CW:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5), ull(5), urr(5) )

  ! Straight line, f(x) = (3x-1)/2 , or  f(K) = 3*K - 1/2
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,4.,7.,10.,13./) )
  call test%real_arr(5, this%u_mean, (/1.,4.,7.,10.,13./), 'Setting cell values')
  !   Without PLM extrapolation we get l(2)=2 and r(4)=12 due to PLM=0 in boundary cells. -AJA
  call test%real_arr(5, this%ul, (/1.,2.5,5.5,8.5,13./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,5.5,8.5,11.5,13./), 'Right edge values')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, this%ul, 'Evaluation on left edge')
  call test%real_arr(5, um, (/1.,4.,7.,10.,13./), 'Evaluation in center')
  call test%real_arr(5, ur, this%ur, 'Evaluation on right edge')

  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  ! The first and last cells are PCM, so have zero slope
  call test%real_arr(5, ul, (/0.,3.,3.,3.,0./), 'dfdx on left edge')
  call test%real_arr(5, um, (/0.,3.,3.,3.,0./), 'dfdx in center')
  call test%real_arr(5, ur, (/0.,3.,3.,3.,0./), 'dfdx on right edge')

  call test%real_scalar( this%x(2,1.), 0., 'f-1(2,1)=0')
  call test%real_scalar( this%x(2,4.), 0.5, 'f-1(2,4)=0.5')
  call test%real_scalar( this%x(2,5.5), 1., 'f-1(2,5.5)=1')

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  ! The first and last cells are PCM, so return the cell mean
  call test%real_arr(5, um, (/1.,4.375,7.375,10.375,13./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_CW:unit_tests testing with parabola'

  ! x = 2 i   i=0 at origin
  ! f(x) = 3/4 x^2    = 3 i^2
  ! f[i] = 3/4 ( 2 i - 1 )^2 on centers
  ! f[I] = 3/4 ( 2 I )^2 on edges
  ! f[i] = 1/8 [ x^3 ] for means
  ! edges:        0,  3, 12, 27, 48, 75
  ! means:          1,  7, 19, 37, 61
  ! centers:      0.75, 6.75, 18.75, 36.75, 60.75
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,7.,19.,37.,61./) )
  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, (/1.,3.,12.,27.,61./), 'Return left edge')
  call test%real_arr(5, um, (/1.,6.75,18.75,36.75,61./), 'Return center')
  call test%real_arr(5, ur, (/1.,12.,27.,48.,61./), 'Return right edge')

  ! df/dx = 3/2 x = 3 i, so the slope in cell k, in units of the non-dimensional position, is
  ! 6 (k-1) on the left edge, 6 (k-1/2) in the center and 6 k on the right edge
  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  call test%real_arr(5, ul, (/0.,6.,12.,18.,0./), 'dfdx of parabola on left edge')
  call test%real_arr(5, um, (/0.,9.,15.,21.,0./), 'dfdx of parabola in center')
  call test%real_arr(5, ur, (/0.,12.,18.,24.,0./), 'dfdx of parabola on right edge')

  call test%real_scalar( this%x(3,12.), 0., 'f-1(3,12)=0')
  call test%real_scalar( this%x(3,18.75), 0.5, 'f-1(3,18.75)=0.5', robits=1)
  call test%real_scalar( this%x(3,27.), 1., 'f-1(3,27)=1')

  call this%destroy()

  if (verbose) write(stdout,'(a)') 'PPM_CW:unit_tests testing check_reconstruction() for extrema within a cell'
  ! Parabolas in a single cell, without the limiter
  call this%init(1)
  this%u_mean(1) = 2.
  this%ul(1) = 1. ; this%ur(1) = 3.
  call test%test( this%check_reconstruction((/1./), (/2./)), 'No extremum' )
  this%ul(1) = 0. ; this%ur(1) = 3.
  call test%test( this%check_reconstruction((/1./), (/2./)), 'Extremum at right edge' )
  this%ul(1) = -0.5 ; this%ur(1) = 3.
  call test%test( .not. this%check_reconstruction((/1./), (/2./)), 'Extremum near right edge' )
  this%ul(1) = 1. ; this%ur(1) = 4.5
  call test%test( .not. this%check_reconstruction((/1./), (/2./)), 'Extremum near left edge' )
  this%ul(1) = 4.5 ; this%ur(1) = 1.
  call test%test( .not. this%check_reconstruction((/1./), (/2./)), 'Extremum near right edge, decreasing' )
  this%ul(1) = 3. ; this%ur(1) = 4.
  call test%test( .not. this%check_reconstruction((/1./), (/2./)), 'Mean not between edge values' )
  call this%destroy()

  if (verbose) write(stdout,'(a)') 'PPM_CW:unit_tests testing with cubic on a non-uniform grid'
  ! The edge values of a cubic, f(z) = 4 z^3, are reproduced on a non-uniform grid, except in the two
  ! cells at each end, because the slopes in the boundary cells, which are PCM, are zero
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/0.,0.,0.,4./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(3, (/ (this%f(k, 0.), k=3,5) /), ul7(3:5), 'Cubic left edges, non-uniform grid')
  call test%real_arr(3, (/ (this%f(k, 1.), k=3,5) /), ur7(3:5), 'Cubic right edges, non-uniform grid')
  call this%destroy()
  deallocate( um, ul, ur, ull, urr )

  unit_tests = test%summarize('PPM_CW:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_cw
!!
!! The edge value between cells k-1 and k is that of equation 1.6 of Colella and Woodward, 1984
!! \cite colella1984,
!! \f{align*}{
!!   u_{k-1/2} = {} & \frac{h_k \bar{u}_{k-1} + h_{k-1} \bar{u}_k}{h_{k-1} + h_k}
!!     + \frac{1}{h_{k-2} + h_{k-1} + h_k + h_{k+1}} \left(
!!     \frac{2 h_{k-1} h_k}{h_{k-1} + h_k} \left( \frac{h_{k-2} + h_{k-1}}{2 h_{k-1} + h_k}
!!       - \frac{h_k + h_{k+1}}{h_{k-1} + 2 h_k} \right) \left( \bar{u}_k - \bar{u}_{k-1} \right)
!!   \right. \\\\
!!   & \left. + \frac{h_k (h_k + h_{k+1})}{h_{k-1} + 2 h_k} \Delta u_{k-1}
!!     - \frac{h_{k-1} (h_{k-2} + h_{k-1})}{2 h_{k-1} + h_k} \Delta u_k \right) ,
!! \f}
!! which is \f$ (\bar{u}_{k-1} + \bar{u}_k)/2 + (\Delta u_{k-1} - \Delta u_k)/6 \f$ for uniform
!! thicknesses, where the \f$ \Delta u \f$ are the limited slopes of \ref recon1d_plm_cw. Unlike
!! Colella and Woodward, who set the slopes of the first and last cells to zero, those slopes are
!! extrapolated from the interior,
!! \f[
!!   \Delta u_1 = 2 \left( u^{PLM}_{L,2} - \bar{u}_1 \right) , \qquad
!!   \Delta u_n = 2 \left( \bar{u}_n - u^{PLM}_{R,n-1} \right) ,
!! \f]
!! and cells beyond the ends of the column are taken to mirror the end cells,
!! \f$ h_0 = h_1 \f$ and \f$ h_{n+1} = h_n \f$. This improves the accuracy of the edge values near the
!! boundaries. Each edge value is bounded by the means of the two cells that share it, and the
!! limiter of \ref recon1d_ppm is then applied to the interior cells. The first and last cells use PCM.

end module Recon1d_PPM_CW
