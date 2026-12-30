! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Piecewise Parabolic Method 1D reconstruction with explicit fourth order edge values
!!
!! This follows White and Adcroft, 2008 \cite white2008, as does the OM4-era PPM_H4 scheme, but
!! is written to have all the properties tested by recon1d_properties::check_properties() and to
!! pass all of the consistency checks of recon1d_ppm::check_reconstruction().
!!
!! The edge values are those of the quartic primitive function that fits the cell means of the
!! four nearest cells, i.e. the explicit fourth order (h4) edge values, which at interior edges
!! are also those of equation 1.6 of Colella and Woodward, 1984 \cite colella1984, with the
!! unlimited slopes of their equation 1.7. The edges next to the first and last cells use the four
!! cells at the end of the column. The h4 edge values are calculated as weighted means of the
!! edge values of the parabolas that fit three successive cells (h3), as described at the end of
!! this module. With three cells, the edge values are those of the parabola.
!!
!! An edge value outside the range of the cell means on either side is then replaced by the nearer
!! of the two means. Finally the standard limiter of Colella and Woodward, 1984, is applied, and
!! the first and last cells use PCM.
!!
!! Equations 19 and 20 of White and Adcroft, 2008, used by the OM4-era PPM_H4, instead replace an
!! edge value that is out of range using a limited slope. The result can be far from an edge value
!! that is only just out of range, as round-off can make it next to a vanished cell, so a change in
!! the last digit of a cell mean could change the reconstruction by a large amount.
!!
!! This also differs from the OM4-era PPM_H4 by being reflection symmetric, by having no thresholds
!! other than h_neglect, by its handling of vanished cells, and by having no minimum number of
!! cells. It is the parent of the classes that reproduce PPM_H4, recon1d_ppm_h4_2019::ppm_h4_2019
!! and its children, which replace all of its methods.
module Recon1d_PPM_H4

use numerical_testing_type, only : testing
use Recon1d_PPM, only : PPM

implicit none ; private

public PPM_H4

!> PPM reconstruction with explicit fourth order edge values, following White and Adcroft, 2008
!!
!! The source for the methods ultimately used by this class are:
!! - init()                 -> recon1d_ppm.init()
!! - reconstruct()             *locally defined
!! - average()              -> recon1d_ppm.average()
!! - f()                    -> recon1d_ppm.f()
!! - dfdx()                 -> recon1d_ppm.dfdx()
!! - x()                    -> recon1d_type.x()
!! - check_reconstruction() -> recon1d_ppm.check_reconstruction()
!! - unit_tests()              *locally defined
!! - destroy()              -> recon1d_ppm.destroy()
!! - set_PCM_cells()        -> recon1d_ppm.set_PCM_cells()
!! - remap_to_sub_grid()    -> recon1d_type.remap_to_sub_grid()
!! - init_parent()          -> recon1d_ppm.init()
!! - reconstruct_parent()   -> reconstruct()
type, extends (PPM) :: PPM_H4

contains
  !> Implementation of the PPM_H4 reconstruction
  procedure :: reconstruct => reconstruct
  !> Implementation of unit tests for the PPM_H4 reconstruction
  procedure :: unit_tests => unit_tests

  !> Duplicate interface to reconstruct()
  procedure :: reconstruct_parent => reconstruct

end type PPM_H4

contains

!> Calculate a 1D PPM_H4 reconstruction based on h(:) and u(:)
!!
!! The edge values are the explicit fourth order (h4) edge values, bounded and limited as described
!! for the module. The reconstruction of a reflected column is the reflection of the
!! reconstruction, and is the same with and without optimization.
subroutine reconstruct(this, h, u)
  class(PPM_H4), intent(inout) :: this !< This reconstruction
  real,          intent(in)    :: h(*) !< Grid spacing (thickness) [typically H]
  real,          intent(in)    :: u(*) !< Cell mean values [A]
  ! Local variables, for the parabola that fits the left (k-1), center (k) and right (k+1) cells
  real :: h_lc, h_cr ! Sums of the thicknesses of two adjacent cells [H]
  real :: hl, hc, hr ! Thicknesses of the left, center and right cells [H]
  real :: ul, uc, ur ! Means of the left, center and right cells [A]
  real :: h_lr ! Sum of the thicknesses of the left and right cells [H]
  real :: h_lcr ! Sum of the thicknesses of the three cells [H]
  real :: dl, dr ! Differences of the cell means, uc-ul and ur-uc [A]
  real :: n2a, n2c ! 2 hl + hc and 2 hr + hc [H]
  real :: n3a, n3c ! 3 hl + hc and 3 hr + hc [H]
  real :: d_lc, d_cr, d_lcr ! h_lc, h_cr and h_lcr, at least h_neglect [H]
  real :: I_lc, I_cr, I_lcr ! Reciprocals of d_lc, d_cr and d_lcr [H-1]
  real :: I_prod ! Reciprocal of the product of the three denominators [H-3]
  real :: pl1, pl2, pr1, pr2 ! Terms in the differences between
                         ! the internal edge values and the cell mean [A]
  real :: ol1, ol2, ol3, or1, or2, or3 ! Terms in
                         ! the differences between the outer edge values and the cell mean [A]
  real :: e_l(this%n), e_r(this%n) ! Values at the left and right internal edges [A]
  real :: o_l(this%n), o_r(this%n) ! Values at the left and right outer edges [A]
  ! Local variables, for the edge at interface K, between cells k-1 and k
  real :: p_l(this%n), p_r(this%n) ! The h3 estimates from the parabolas to the left and right [A]
  real :: w_l(this%n), w_r(this%n) ! The weights of p_l and p_r [H]
  real :: e_c(this%n) ! Correction to the mean of p_l and p_r [A]
  real :: edge ! Edge value at interface K, between cells k-1 and k [A]
  ! Other local variables
  real :: u0, u1, u2 ! Far left, left, and right cell values [A]
  integer :: k, n

  n = this%n

  ! No sum has a (non-exact) product as an operand that can be contracted into a fused
  ! multiply-add, even by compilers that vectorize the loops and in doing so lose the protection
  ! of parentheses: either the products and sums are in separate loops, or each product has zero
  ! added to it, which is exact and makes any contraction exact.

  do k = 1, n
    this%u_mean(k) = u(k)
  enddo

  ! The h3 estimates of the parabolas that fit cells k-1, k and k+1. With dl = uc - ul and
  ! dr = ur - uc, and h_lc.. the sum of the thicknesses of the left, center, .. cells, the
  ! values are
  !   at the left internal edge:  uc - ( (hc/h_lc) (h_cr/h_lcr) dl + (hc/h_cr) (hl/h_lcr) dr )
  !   at the right internal edge: uc + ( (hc/h_cr) (h_lc/h_lcr) dr + (hc/h_lc) (hr/h_lcr) dl )
  !   at the left outer edge:  uc - ( ( (3hl+hc)/h_lcr + (hr/h_lcr) ((2hl+hc)/h_lc) ) dl
  !                                   - (hl/h_cr) (h_lc/h_lcr) dr )
  !   at the right outer edge: uc + ( ( (3hr+hc)/h_lcr + (hl/h_lcr) ((2hr+hc)/h_cr) ) dr
  !                                   - (hr/h_lc) (h_cr/h_lcr) dl )
  ! Each ratio is between 0 and 3, except hl/h_cr and hr/h_lc, which can be large when the two
  ! cells furthest from an outer edge are thin. The outer edge values are only used at the edges next
  ! to the first and last cells, where they are bounded by the cell means below.
  do k = 2, n-1
    hl = h(k-1)
    hc = h(k)
    hr = h(k+1)
    h_lr = ( hl + hr )
    h_lc = ( hl + hc )
    h_cr = ( hc + hr )
    n2a = ( ( 2. * hl ) + hc ) ! The products by 2 are exact
    n2c = ( ( 2. * hr ) + hc )
    h_lcr = ( hc + h_lr ) ! Symmetric in the left and right cells
    ul = u(k-1)
    uc = u(k)
    ur = u(k+1)
    dl = ( uc - ul )
    dr = ( ur - uc )
    n3a = ( n2a + hl )
    n3c = ( n2c + hr )
    d_lc = max( h_lc, this%h_neglect )
    d_cr = max( h_cr, this%h_neglect )
    d_lcr = max( h_lcr, this%h_neglect )
    I_prod = ( 1.0 / ( ( d_lc * d_cr ) * d_lcr ) )
    I_lc = ( ( d_cr * d_lcr ) * I_prod )
    I_cr = ( ( d_lc * d_lcr ) * I_prod )
    I_lcr = ( ( d_lc * d_cr ) * I_prod )
    pl1 = ( ( ( hc * I_lc ) * ( h_cr * I_lcr ) ) * dl )
    pl2 = ( ( ( hc * I_cr ) * ( hl * I_lcr ) ) * dr )
    pr1 = ( ( ( hc * I_cr ) * ( h_lc * I_lcr ) ) * dr )
    pr2 = ( ( ( hc * I_lc ) * ( hr * I_lcr ) ) * dl )
    ol1 = ( ( n3a * I_lcr ) * dl )
    ol2 = ( ( ( hr * I_lcr ) * ( n2a * I_lc ) ) * dl )
    ol3 = ( ( ( hl * I_cr ) * ( h_lc * I_lcr ) ) * dr )
    or1 = ( ( n3c * I_lcr ) * dr )
    or2 = ( ( ( hl * I_lcr ) * ( n2c * I_cr ) ) * dr )
    or3 = ( ( ( hr * I_lc ) * ( h_cr * I_lcr ) ) * dl )
    ! This loop can be vectorized, which can lose the protection of parentheses and contract a
    ! product and a sum into a fused multiply-add. Adding zero to each product, which is exact,
    ! means any such contraction is also exact. Every product needs it: without it on any one of
    ! them, gfortran -O2 or -O3 -march=native breaks reflection symmetry. If a compiler removes
    ! these additions, the alternative is to break the loop here, storing the ten products in
    ! arrays (or six, with the first terms in e_l, e_r, o_l and o_r) and summing them in a
    ! second loop.
    e_l(k) = ( uc - ( ( pl1 + 0. ) + ( pl2 + 0. ) ) )
    e_r(k) = ( uc + ( ( pr1 + 0. ) + ( pr2 + 0. ) ) )
    o_l(k) = ( uc - ( ( ( ol1 + 0. ) + ( ol2 + 0. ) ) - ( ol3 + 0. ) ) )
    o_r(k) = ( uc + ( ( ( or1 + 0. ) + ( or2 + 0. ) ) - ( or3 + 0. ) ) )
  enddo

  ! The h3 estimates and their weights at each edge. The h4 edge value between two cells is the
  ! mean of the h3 estimates of the two parabolas that include both cells, weighted by the
  ! thickness of the cells that each parabola does not share, i.e.
  !   ( ( h0 + h1 ) Pr + ( h2 + h3 ) Pl ) / ( h0 + h1 + h2 + h3 )
  ! where Pl is the estimate from cells 0, 1 and 2, and Pr that from cells 1, 2 and 3, and the
  ! edge is between cells 1 and 2. Next to the first and last cells, the one-sided h4 edge value
  ! is, with the cells numbered from the end of the column and the edge between cells 1 and 2,
  !   ( h1 Pb + ( h2 + h3 + h4 ) Pa ) / ( h1 + h2 + h3 + h4 )
  ! where Pa is the estimate from cells 1, 2 and 3, and Pb is the value of the parabola that fits
  ! cells 2, 3 and 4 at its outer edge. Both follow from Neville's recurrence for the quartic
  ! primitive function. With three cells, the edge values are the h3 estimates.
  do K = 3, n-1
    p_l(K) = e_r(k-1)
    p_r(K) = e_l(k)
    w_l(K) = ( h(k) + h(k+1) )
    w_r(K) = ( h(k-2) + h(k-1) )
  enddo
  if (n >= 4) then ! The one-sided edge values next to the first and last cells
    p_l(2) = o_l(3)
    p_r(2) = e_l(2)
    w_l(2) = h(1)
    w_r(2) = ( ( h(2) + h(3) ) + h(4) )
    p_l(n) = e_r(n-1)
    p_r(n) = o_r(n-2)
    w_l(n) = ( ( h(n-1) + h(n-2) ) + h(n-3) )
    w_r(n) = h(n)
  elseif (n == 3) then ! The h3 estimates of the only parabola
    p_l(2) = e_l(2)
    p_r(2) = e_l(2)
    w_l(2) = 1.
    w_r(2) = 1.
    p_l(3) = e_r(2)
    p_r(3) = e_r(2)
    w_l(3) = 1.
    w_r(3) = 1.
  elseif (n == 2) then ! The mean of the two cells, which both use PCM
    p_l(2) = u(1)
    p_r(2) = u(2)
    w_l(2) = 1.
    w_r(2) = 1.
  endif

  ! The edge values, ( w_r p_r + w_l p_l ) / ( w_r + w_l ), in a form that is reflection symmetric
  ! and returns p_l when p_l and p_r are equal. This loop can be vectorized, which can lose the
  ! protection of parentheses, so the product e_c is calculated in a separate loop from its sum.
  ! An edge value outside the range of the two cell means is replaced by the nearer mean.
  do K = 2, n
    e_c(K) = ( ( ( w_r(K) - w_l(K) ) / max( w_r(K) + w_l(K), this%h_neglect ) ) * ( p_r(K) - p_l(K) ) )
  enddo
  do K = 2, n
    edge = ( 0.5 * ( ( p_l(K) + p_r(K) ) + e_c(K) ) )
    edge = max( min( edge, max( u(k-1), u(k) ) ), min( u(k-1), u(k) ) )
    this%ur(k-1) = edge
    this%ul(k) = edge
  enddo
  this%ul(1) = u(1)
  this%ur(n) = u(n)

  ! The standard limiter of Colella and Woodward, 1984, as in recon1d_ppm_cw. Other than at extrema,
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

  ! The first and last cells use PCM
  this%ul(1) = u(1)
  this%ur(1) = u(1)
  this%ul(n) = u(n)
  this%ur(n) = u(n)

end subroutine reconstruct

!> Runs PPM_H4 reconstruction unit tests and returns True for any fails, False otherwise
logical function unit_tests(this, verbose, stdout, stderr)
  class(PPM_H4), intent(inout) :: this    !< This reconstruction
  logical,       intent(in)    :: verbose !< True, if verbose
  integer,       intent(in)    :: stdout  !< I/O channel for stdout
  integer,       intent(in)    :: stderr  !< I/O channel for stderr
  ! Local variables
  real, allocatable :: ul(:), ur(:), um(:) ! test values [A]
  real :: h7(7), u7(7) ! Thicknesses [H] and cell means [A] of a polynomial on a non-uniform grid
  real :: ul7(7), ur7(7) ! Edge values of the polynomial [A]
  type(testing) :: test ! convenience functions
  integer :: k

  call test%set( stdout=stdout ) ! Sets the stdout channel in test
  call test%set( stderr=stderr ) ! Sets the stderr channel in test
  call test%set( verbose=verbose ) ! Sets the verbosity flag in test

  if (verbose) write(stdout,'(a)') 'PPM_H4:unit_tests testing with linear fn'

  call this%init(5)
  call test%test( this%n /= 5, 'Setting number of levels')
  allocate( um(5), ul(5), ur(5) )

  ! Straight line, f(x) = x , or  f(K) = 2*K
  call this%reconstruct( (/2.,2.,2.,2.,2./), (/1.,3.,5.,7.,9./) )
  call test%real_arr(5, this%u_mean, (/1.,3.,5.,7.,9./), 'Setting cell values')
  call test%real_arr(5, this%ul, (/1.,2.,4.,6.,9./), 'Left edge values')
  call test%real_arr(5, this%ur, (/1.,4.,6.,8.,9./), 'Right edge values')

  do k = 1, 5
    ul(k) = this%f(k, 0.)
    um(k) = this%f(k, 0.5)
    ur(k) = this%f(k, 1.)
  enddo
  call test%real_arr(5, ul, this%ul, 'Evaluation on left edge')
  call test%real_arr(5, um, (/1.,3.,5.,7.,9./), 'Evaluation in center')
  call test%real_arr(5, ur, this%ur, 'Evaluation on right edge')

  do k = 1, 5
    ul(k) = this%dfdx(k, 0.)
    um(k) = this%dfdx(k, 0.5)
    ur(k) = this%dfdx(k, 1.)
  enddo
  ! The first and last cells are PCM, so have zero slope
  call test%real_arr(5, ul, (/0.,2.,2.,2.,0./), 'dfdx on left edge')
  call test%real_arr(5, um, (/0.,2.,2.,2.,0./), 'dfdx in center')
  call test%real_arr(5, ur, (/0.,2.,2.,2.,0./), 'dfdx on right edge')

  do k = 1, 5
    um(k) = this%average(k, 0.5, 0.75) ! Average from x=0.5 to 0.75 in each cell
  enddo
  ! The first and last cells are PCM, so return the cell mean
  call test%real_arr(5, um, (/1.,3.25,5.25,7.25,9./), 'Return interval average')

  if (verbose) write(stdout,'(a)') 'PPM_H4:unit_tests testing with parabola'

  ! x = 3 i   i=0 at origin
  ! f(x) = x^2 / 3   = 3 i^2
  ! f[i] = [ ( 3 i )^3 - ( 3 i - 3 )^3 ] / 27    i=1,2,3,4,5
  ! means:   1, 7, 19, 37, 61
  ! edges:  0, 3, 12, 27, 48, 75
  call this%reconstruct( (/3.,3.,3.,3.,3./), (/1.,7.,19.,37.,61./) )
  call test%real_arr(5, this%ul, (/1.,3.,12.,27.,61./), 'Parabola left edges')
  call test%real_arr(5, this%ur, (/1.,12.,27.,48.,61./), 'Parabola right edges')

  call this%destroy()

  if (verbose) write(stdout,'(a)') 'PPM_H4:unit_tests testing with cubic on a non-uniform grid'

  ! The edge values of a cubic, f(z) = 4 z^3, are reproduced on a non-uniform grid, except in the
  ! boundary cells
  h7 = (/ 1., 2., 0.5, 1.5, 1., 0.75, 1.25 /)
  call this%polynomial_column( h7, 8., (/0.,0.,0.,4./), u7, ul7, ur7 )
  call this%init(7)
  call this%reconstruct( h7, u7 )
  call test%real_arr(5, (/ (this%f(k, 0.), k=2,6) /), ul7(2:6), 'Cubic left edges, non-uniform grid')
  call test%real_arr(5, (/ (this%f(k, 1.), k=2,6) /), ur7(2:6), 'Cubic right edges, non-uniform grid')
  call this%destroy()

  if (verbose) write(stdout,'(a)') 'PPM_H4:unit_tests testing next to a vanished cell'

  ! The edge value next to a vanished cell is within round-off of the mean of that cell. Changing the
  ! mean by round-off changes whether the edge value is in range, which should have no other effect.
  h7 = (/ 0., 5., 5., 5., 5., 5., 5. /)
  u7 = (/ 1., 16.7, 20., 21.3, 22.1, 22.8, 23.3 /)
  call this%init(7, h_neglect=1.e-30)
  call this%reconstruct( h7, u7 )
  ul7(:) = this%ul(:) ; ur7(:) = this%ur(:)
  u7(1) = 1. + epsilon(1.)
  call this%reconstruct( h7, u7 )
  call test%real_arr(6, this%ul(2:7), ul7(2:7), 'Left edges, vanished cell changed by round-off', robits=4)
  call test%real_arr(6, this%ur(2:7), ur7(2:7), 'Right edges, vanished cell changed by round-off', robits=4)
  call this%destroy()
  deallocate( um, ul, ur )

  unit_tests = test%summarize('PPM_H4:unit_tests')

end function unit_tests

!> \namespace recon1d_ppm_h4
!!
!! The h3 estimates are the edge values of the parabola that fits the means of three successive
!! cells. The h4 edge value between cells 1 and 2 is the mean of the h3 estimates of the two
!! parabolas that include both cells, \f$ P_l \f$ from cells 0, 1 and 2, and \f$ P_r \f$ from
!! cells 1, 2 and 3, weighted by the thicknesses of the cells that each does not share,
!! \f[
!!   u_{3/2} = \frac{(h_0 + h_1) P_r + (h_2 + h_3) P_l}{h_0 + h_1 + h_2 + h_3} .
!! \f]
!! Next to the first and last cells, numbering the cells from the end of the column, the
!! one-sided h4 edge value is
!! \f[
!!   u_{3/2} = \frac{h_1 P_b + (h_2 + h_3 + h_4) P_a}{h_1 + h_2 + h_3 + h_4} ,
!! \f]
!! where \f$ P_a \f$ is the h3 estimate from cells 1, 2 and 3, and \f$ P_b \f$ is the value of the
!! parabola that fits cells 2, 3 and 4 at its outer edge. Both follow from Neville's recurrence for
!! the quartic primitive function. With three cells the edge values are the h3 estimates.
!!
!! An edge value outside the range of the means of the two cells that share it is replaced by the
!! nearer mean,
!! \f[
!!   u_{k+1/2} \leftarrow \max( \min( u_{k+1/2}, \max(\bar{u}_k, \bar{u}_{k+1}) ),
!!   \min(\bar{u}_k, \bar{u}_{k+1}) ) ,
!! \f]
!! which varies continuously with the edge value. The limiter of \ref recon1d_ppm is then applied,
!! and the first and last cells use PCM.

end module Recon1d_PPM_H4
