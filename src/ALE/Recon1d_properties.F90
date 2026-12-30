! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Generic property tests of 1D reconstructions
!!
!! The tests are written once, against the public interface of class(Recon1d), and apply to all
!! reconstructions. Which properties are tested is declared by each reconstruction through its
!! claims_* flags, and the consistency checks that apply through its check_* flags and
!! check_reconstruction(). The flags are set by its init(). The reconstructions declare their
!! properties, and the generic tests of them, with their reporting through
!! numerical_testing_type, are here. The properties are described in the section at the end of this
!! module, and the details of each test with its function.
module Recon1d_properties

use numerical_testing_type, only : testing
use Recon1d_type, only : Recon1d

implicit none ; private

public check_properties

contains

!> Runs the generic property tests that apply to all reconstructions and returns True for
!! any fails, False otherwise
!!
!! Reflection, h scaling, u scaling, vanished layers at the ends of the column, and the order of the
!! averages over consecutive intervals are only tested if the reconstruction claims them. The other
!! tests apply to all reconstructions: set_PCM_cells(), that the average over a whole cell is the
!! cell mean (bitwise, if the exact mean is claimed, and otherwise to round-off), that the averages
!! over adjacent intervals add up, that the averages over the pieces of a divided cell add up to the
!! cell mean, that the averages agree with the quadrature of f(), that dfdx() is the derivative of
!! f(), and the reconstruction's own consistency checks, check_reconstruction().
!!
!! The claims are set by init(), so the reconstruction must be initialized. The state of the
!! reconstruction is replaced, and the state of the random number generator is restored on
!! return. Assumes single process/thread context.
logical function check_properties(recon, verbose, stdout, stderr, label)
  class(Recon1d),   intent(inout) :: recon   !< The reconstruction to test
  logical,          intent(in)    :: verbose !< True, if verbose
  integer,          intent(in)    :: stdout  !< I/O channel for stdout
  integer,          intent(in)    :: stderr  !< I/O channel for stderr
  character(len=*), intent(in)    :: label   !< Label for the summary, usually the name of the scheme
  ! Local variables
  type(testing) :: test ! Convenience functions
  integer :: seed_size ! Number of integers used by seed
  integer, allocatable :: seed(:), saved_seed(:) ! Random number seeds
  integer :: n ! Number of cells in a test column
  character(len=8) :: n_str ! n as a string
  integer, parameter :: h_scale_exp(6) = (/ -60, -30, -10, 10, 30, 60 /) ! Exponents of 2 by
                        ! which to scale the thicknesses
  integer, parameter :: u_scale_exp(5) = (/ -60, -10, 0, 10, 60 /) ! Exponents of 2 by which
                        ! to scale the cell means, with both signs
  real :: u_scale ! Factor by which to scale the cell means [nondim]
  logical :: fails ! True if any column fails
  integer :: m ! Index into h_scale_exp or u_scale_exp
  integer :: sgn ! Sign of u_scale

  call test%set( verbose=verbose, stdout=stdout, stderr=stderr )

  ! recon%init() must be called before we run the property tests
  if (.not. recon%is_initialized) then
    ! Return a failed test state if not initialized
    call test%test( .true., 'initialized before check_properties()' )
    check_properties = test%summarize( trim(label)//':check_properties' )
    return
  endif

  call random_seed( size=seed_size )
  allocate( seed(seed_size), saved_seed(seed_size) )
  call random_seed( get=saved_seed )
  seed(:) = 102030405 ! Repeatable sequences

  ! Columns range from the fewest cells the reconstruction can be used for, min_cells(), to 12
  if (recon%claims_reflection) then
    call random_seed( put=seed )
    do n = recon%min_cells(), 12
      write(n_str,'(i0)') n
      call test%test( test_reflection(recon, n, 100, stdout), 'reflection, n='//trim(n_str) )
    enddo
  endif

  if (recon%claims_h_scaling) then
    call random_seed( put=seed ) ! So that the columns do not depend on the tests above
    do m = 1, size(h_scale_exp)
      write(n_str,'(i0)') h_scale_exp(m)
      fails = .false.
      do n = recon%min_cells(), 12
        if (test_h_scaling(recon, n, 20, 2.**h_scale_exp(m), stdout)) fails = .true.
      enddo
      call test%test( fails, 'h scaling by 2**'//trim(n_str) )
    enddo
  endif

  if (recon%claims_u_scaling) then
    call random_seed( put=seed ) ! So that the columns do not depend on the tests above
    do sgn = -1, 1, 2
      do m = 1, size(u_scale_exp)
        if (sgn == 1 .and. u_scale_exp(m) == 0) cycle ! Scaling by 1 is not a test
        u_scale = real(sgn) * 2.**u_scale_exp(m)
        write(n_str,'(i0)') u_scale_exp(m)
        fails = .false.
        do n = recon%min_cells(), 12
          if (test_u_scaling(recon, n, 20, u_scale, stdout)) fails = .true.
        enddo
        if (sgn == 1) then
          call test%test( fails, 'u scaling by 2**'//trim(n_str) )
        else
          call test%test( fails, 'u scaling by -2**'//trim(n_str) )
        endif
      enddo
    enddo
  endif

  if (recon%claims_vanished_ends) then
    call random_seed( put=seed ) ! So that the columns do not depend on the tests above
    do n = recon%min_cells(), 12
      write(n_str,'(i0)') n
      call test%test( test_vanished_ends(recon, n, 100, stdout), 'vanished ends, n='//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  fails = .false.
  do n = recon%min_cells(), 12
    if (test_PCM_cells(recon, n, 20, stdout)) fails = .true.
  enddo
  call test%test( fails, 'PCM in indicated cells' )

  ! The tolerances of the whole cell mean, additivity, partition, quadrature and derivative tests are a
  ! little larger than the largest errors found in at least 50 times as many columns with the gfortran,
  ! ifx and nvfortran compilers, at all optimization levels tested, so that any loss of accuracy is caught
  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    if (recon%claims_exact_mean) then
      call test%test( test_whole_cell_mean(recon, n, 300, 0., stdout), &
                      'exact whole cell mean, n='//trim(n_str) )
    else
      call test%test( test_whole_cell_mean(recon, n, 300, 1.5, stdout), &
                      'whole cell mean, n='//trim(n_str) )
    endif
  enddo

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_additivity(recon, n, 300, 2.5, stdout), 'additivity, n='//trim(n_str) )
  enddo

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_partition(recon, n, 100, 1.5, stdout), 'partition, n='//trim(n_str) )
  enddo

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_quadrature(recon, n, 300, 2.5, stdout), 'quadrature, n='//trim(n_str) )
  enddo

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_derivative(recon, n, 300, 4.5, stdout), 'derivative, n='//trim(n_str) )
  enddo

  if (recon%claims_monotonic_averages) then
    call random_seed( put=seed ) ! So that the columns do not depend on the tests above
    do n = recon%min_cells(), 12
      write(n_str,'(i0)') n
      call test%test( test_monotonic_averages(recon, n, 300, stdout), 'monotonic averages, n='//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  do n = recon%min_cells(), 12
    write(n_str,'(i0)') n
    call test%test( test_consistency(recon, n, 300, stdout), 'consistency, n='//trim(n_str) )
  enddo

  call random_seed( put=saved_seed )

  check_properties = test%summarize( trim(label)//':check_properties' )

end function check_properties

!> Returns true if the average over the whole of any cell, average(k, 0., 1.), differs from the
!! cell mean, u(k), by more than tol*epsilon(u) relative to the largest of |u(k)|, |f(k,0)| and
!! |f(k,1)|, in any of niter random columns
!!
!! This is the defining property of a finite-volume reconstruction, and so of conservation. It
!! is tested in every cell, including vanished cells. The edge values are included in the scale
!! because average() may be evaluated from them, and they can be much larger than the cell mean
!! when extrapolating. With tol=0 the average must be the cell mean bitwise.
logical function test_whole_cell_mean(recon, n, niter, tol, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  real,           intent(in)    :: tol    !< Tolerance as a multiple of epsilon [nondim]
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: u_avg ! The average over a whole cell [A]
  real :: u_max ! The largest magnitude of the mean and edge values of a cell [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_whole_cell_mean = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    do k = 1, n
      u_avg = recon%average(k, 0., 1.)
      u_max = max( abs(u(k)), abs(recon%f(k, 0.)), abs(recon%f(k, 1.)) )
      ! This form of the comparison also fails if u_avg is a NaN
      if (.not. (abs(u_avg - u(k)) <= ( tol * epsilon(u) ) * u_max)) then
        test_whole_cell_mean = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0)') 'test_whole_cell_mean: iter=', iter, ' k=', k
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        write(stdout,*) ' u(k), average(k,0,1)=', u(k), u_avg
        return
      endif
    enddo
  enddo

end function test_whole_cell_mean

!> Returns true if, in any of niter random columns, the averages over two adjacent intervals in
!! a cell, weighted by their widths, do not sum to the width-weighted average over their union,
!! to within tol*epsilon(u) relative to the larger of |f(k,xa)| and |f(k,xb)|
!!
!! For positions 0 <= xa <= xm <= xb <= 1 in cell k this tests that
!!   (xm-xa) average(k,xa,xm) + (xb-xm) average(k,xm,xb) = (xb-xa) average(k,xa,xb)
!! which is needed for the integrals over sub-cells to sum to the integral over the cell, and
!! so for conservation. It is evaluated in the equivalent form
!!   (xm-xa) ( average(k,xa,xm) - u_ab ) + (xb-xm) ( average(k,xm,xb) - u_ab ) = 0
!! where u_ab = average(k,xa,xb), because in floating point (xm-xa)+(xb-xm) is not exactly xb-xa,
!! which would add round-off of the size of the values to the test's own arithmetic. The widths
!! then multiply only the differences of averages, so the test measures the round-off of
!! average() itself, and is exactly zero for uniform and PCM cells. The positions are random, with
!! xa and xb each at an edge of the cell, and xm equal to xa or xb, often enough that intervals that
!! start or end at an edge, the whole cell, and intervals of zero width are all tested.
logical function test_additivity(recon, n, niter, tol, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  real,           intent(in)    :: tol    !< Tolerance as a multiple of epsilon [nondim]
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: r(3) ! Random numbers, 10% of which are 0 and 10% are 1 [nondim]
  real :: xa, xm, xb ! Positions within the cell [nondim]
  real :: u_ab  ! The average over the union, from xa to xb [A]
  real :: resid ! The width-weighted sum of the deviations from u_ab, which should be zero [A]
  real :: u_max ! The larger magnitude of the values at xa and xb [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_additivity = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    do k = 1, n
      call random_number( r )
      r(:) = min( max( 1.25 * r(:) - 0.125, 0. ), 1. ) ! Puts 10% of values at each of 0 and 1
      xa = min( r(1), r(2) )
      xb = max( r(1), r(2) )
      ! This form is exactly xa or xb when r(3) is 0 or 1. The bounds correct round-off otherwise.
      xm = max( xa, min( xb, ( 1. - r(3) ) * xa + r(3) * xb ) )
      u_ab = recon%average(k, xa, xb)
      resid = ( ( xm - xa ) * ( recon%average(k, xa, xm) - u_ab ) ) &
            + ( ( xb - xm ) * ( recon%average(k, xm, xb) - u_ab ) )
      u_max = max( abs(recon%f(k, xa)), abs(recon%f(k, xb)) )
      ! This form of the comparison also fails if resid is a NaN
      if (.not. (abs(resid) <= ( tol * epsilon(u) ) * u_max)) then
        test_additivity = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0,a,3f9.6)') 'test_additivity: iter=', iter, ' k=', k, ' x=', xa, xm, xb
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        return
      endif
    enddo
  enddo

end function test_additivity

!> Returns true if, in any of niter random columns, the averages over the pieces of a cell that is
!! divided at random positions, weighted by their widths, do not sum to the cell mean, to within
!! tol*epsilon(u) relative to the largest of |u(k)|, |f(k,0)| and |f(k,1)|
!!
!! For positions 0 = x_0 <= x_1 <= ... <= x_m = 1 in cell k this tests that
!!   sum_i (x_i - x_{i-1}) average(k, x_{i-1}, x_i) = u(k)
!! i.e. that dividing a cell into pieces conserves the amount in it. It is evaluated in the
!! equivalent form
!!   sum_i (x_i - x_{i-1}) ( average(k, x_{i-1}, x_i) - u(k) ) = 0
!! for the reasons given for test_additivity(). Some of the pieces have zero width, both at the
!! edges and within the cell.
logical function test_partition(recon, n, niter, tol, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  real,           intent(in)    :: tol    !< Tolerance as a multiple of epsilon [nondim]
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  integer, parameter :: m = 20 ! Number of pieces into which each cell is divided
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: x(0:m) ! Positions of the edges of the pieces, in increasing order [nondim]
  real :: resid ! The width-weighted sum of the deviations from u(k), which should be zero [A]
  real :: u_max ! The largest magnitude of the mean and edge values of a cell [A]
  integer :: iter, k, i

  call recon%init(n, h_neglect=1.e-30)

  test_partition = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    do k = 1, n
      call random_number( x )
      x(:) = max( 0., 1.1 * x(:) - 0.1 ) ! Random widths, of which about 9% are zero
      x(0) = 0.
      do i = 1, m
        x(i) = x(i-1) + x(i) ! Positions, in increasing order
      enddo
      x(:) = x(:) / x(m) ! So that the last position is exactly 1
      resid = 0.
      do i = 1, m
        resid = resid + ( x(i) - x(i-1) ) * ( recon%average(k, x(i-1), x(i)) - u(k) )
      enddo
      u_max = max( abs(u(k)), abs(recon%f(k, 0.)), abs(recon%f(k, 1.)) )
      ! This form of the comparison also fails if resid is a NaN
      if (.not. (abs(resid) <= ( tol * epsilon(u) ) * u_max)) then
        test_partition = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0)') 'test_partition: iter=', iter, ' k=', k
        write(stdout,*) ' x=', x
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        return
      endif
    enddo
  enddo

end function test_partition

!> Returns true if, in any of niter random columns, the average over a random interval in any cell
!! differs from the average found by quadrature of f(x) by more than tol*epsilon(u) relative to the
!! largest of |u(k)|, |f(k,0)| and |f(k,1)|
!!
!! This tests that average() is the average of f(). The quadrature is exact, to round-off, for
!! polynomials of degree five or less. The difference is relative to the values in the whole cell,
!! rather than in the interval, because f() may be evaluated from the edge values.
logical function test_quadrature(recon, n, niter, tol, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  real,           intent(in)    :: tol    !< Tolerance as a multiple of epsilon [nondim]
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: u_avg ! The average from xa to xb [A]
  real :: u_quad ! The average from xa to xb found by quadrature [A]
  real :: u_max ! The largest magnitude of the mean and edge values of a cell [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_quadrature = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    do k = 1, n
      call random_number( x ) ! x = 0.0 ... 1.0
      xa = minval(x)
      xb = maxval(x)
      u_avg = recon%average(k, xa, xb)
      u_quad = average_by_quadrature(recon, k, xa, xb)
      u_max = max( abs(u(k)), abs(recon%f(k, 0.)), abs(recon%f(k, 1.)) )
      ! This form of the comparison also fails if either average is a NaN
      if (.not. (abs(u_avg - u_quad) <= ( tol * epsilon(u) ) * u_max)) then
        test_quadrature = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0,a,2f9.6)') 'test_quadrature: iter=', iter, ' k=', k, ' x=', xa, xb
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        write(stdout,*) ' average, quadrature=', u_avg, u_quad
        return
      endif
    enddo
  enddo

end function test_quadrature

!> Average between xa and xb for cell k found by quadrature of f(x) [A]
!!
!! This uses the four-point Gauss-Lobatto rule, which is exact, to round-off, if f(x) is a polynomial of
!! degree five or less, and is otherwise sixth order accurate in the width of the interval. It does not
!! use average(), so that it can be used to test it.
!!
!! It is assumed that 0<=xa<=1, 0<=xb<=1, and xa<=xb
real function average_by_quadrature(recon, k, xa, xb)
  class(Recon1d), intent(in) :: recon !< The reconstruction to average
  integer,        intent(in) :: k     !< Cell number
  real,           intent(in) :: xa    !< Start of averaging interval on element (0 to 1) [nondim]
  real,           intent(in) :: xb    !< End of averaging interval on element (0 to 1) [nondim]
  ! Local variables
  real, parameter :: offset = 0.27639320225002103 ! Distance of the interior points from the ends of
                             ! an interval of unit width, ( 1 - 1/sqrt(5) ) / 2 [nondim]
  real, parameter :: I12 = 1. / 12. ! The weight of the ends of the interval [nondim]
  real :: dx                 ! Distance of the interior points from the ends of the interval [nondim]
  real :: f_a, f_b           ! Values at the ends of the interval [A]
  real :: f_1, f_2           ! Values at the interior points nearer to xa and xb [A]
  real :: corr               ! The contribution of the ends, relative to the interior points [A]

  ! Subtracting from 1 twice makes dx a multiple of epsilon/2. If xa and xb are also multiples of
  ! epsilon/2, which they are if 1-xa and 1-xb are exact, then so are the positions of the interior
  ! points, and the points used for the reflected interval are exactly the reflected points.
  dx = ( offset * ( xb - xa ) )
  dx = ( 1. - dx )
  dx = ( 1. - dx )

  f_a = recon%f(k, xa)
  f_1 = recon%f(k, xa + dx)
  f_2 = recon%f(k, xb - dx)
  f_b = recon%f(k, xb)

  ! This is ( ( f_a + f_b ) + 5 ( f_1 + f_2 ) ) / 12, written so that it is exact if f(x) is uniform
  ! and so that exchanging left and right does not change the result
  corr = ( I12 * ( ( f_a - f_1 ) + ( f_b - f_2 ) ) )
  average_by_quadrature = ( ( 0.5 * ( f_1 + f_2 ) ) + corr )

end function average_by_quadrature

!> Returns true if, in any of niter random columns, the change in f(x) across a random interval in any
!! cell differs from the integral of dfdx(x) over the interval by more than tol*epsilon(u) relative to
!! the largest of |u(k)|, |f(k,0)| and |f(k,1)|
!!
!! This tests that dfdx() is the derivative of f(). The integral is found by quadrature that is exact,
!! to round-off, if f(x) is a polynomial of degree six or less. The integral is used, rather than
!! differences of f(x), because dividing by the width of a narrow interval amplifies round-off.
logical function test_derivative(recon, n, niter, tol, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  real,           intent(in)    :: tol    !< Tolerance as a multiple of epsilon [nondim]
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: df     ! The change in f(x) from xa to xb [A]
  real :: df_int ! The integral of dfdx(x) from xa to xb [A]
  real :: u_max  ! The largest magnitude of the mean and edge values of a cell [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_derivative = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    do k = 1, n
      call random_number( x ) ! x = 0.0 ... 1.0
      xa = minval(x)
      xb = maxval(x)
      df = recon%f(k, xb) - recon%f(k, xa)
      df_int = ( xb - xa ) * average_dfdx_by_quadrature(recon, k, xa, xb)
      u_max = max( abs(u(k)), abs(recon%f(k, 0.)), abs(recon%f(k, 1.)) )
      ! This form of the comparison also fails if either change is a NaN
      if (.not. (abs(df - df_int) <= ( tol * epsilon(u) ) * u_max)) then
        test_derivative = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0,a,2f9.6)') 'test_derivative: iter=', iter, ' k=', k, ' x=', xa, xb
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        write(stdout,*) ' change in f, integral of dfdx=', df, df_int
        return
      endif
    enddo
  enddo

end function test_derivative

!> Average of dfdx(x) between xa and xb for cell k found by quadrature [A]
!!
!! This uses the same points and weights as average_by_quadrature(), and so is exact, to round-off, if
!! dfdx(x) is a polynomial of degree five or less.
!!
!! It is assumed that 0<=xa<=1, 0<=xb<=1, and xa<=xb
real function average_dfdx_by_quadrature(recon, k, xa, xb)
  class(Recon1d), intent(in) :: recon !< The reconstruction to average
  integer,        intent(in) :: k     !< Cell number
  real,           intent(in) :: xa    !< Start of averaging interval on element (0 to 1) [nondim]
  real,           intent(in) :: xb    !< End of averaging interval on element (0 to 1) [nondim]
  ! Local variables
  real, parameter :: offset = 0.27639320225002103 ! Distance of the interior points from the ends of
                             ! an interval of unit width, ( 1 - 1/sqrt(5) ) / 2 [nondim]
  real, parameter :: I12 = 1. / 12. ! The weight of the ends of the interval [nondim]
  real :: dx                 ! Distance of the interior points from the ends of the interval [nondim]
  real :: s_a, s_b           ! Slopes at the ends of the interval [A]
  real :: s_1, s_2           ! Slopes at the interior points nearer to xa and xb [A]
  real :: corr               ! The contribution of the ends, relative to the interior points [A]

  ! Subtracting from 1 twice makes dx a multiple of epsilon/2, for the reasons given in
  ! average_by_quadrature()
  dx = ( offset * ( xb - xa ) )
  dx = ( 1. - dx )
  dx = ( 1. - dx )

  s_a = recon%dfdx(k, xa)
  s_1 = recon%dfdx(k, xa + dx)
  s_2 = recon%dfdx(k, xb - dx)
  s_b = recon%dfdx(k, xb)

  ! This is ( ( s_a + s_b ) + 5 ( s_1 + s_2 ) ) / 12, written so that it is exact if dfdx(x) is uniform
  ! and so that exchanging left and right does not change the result
  corr = ( I12 * ( ( s_a - s_1 ) + ( s_b - s_2 ) ) )
  average_dfdx_by_quadrature = ( ( 0.5 * ( s_1 + s_2 ) ) + corr )

end function average_dfdx_by_quadrature

!> Fills a column with random thicknesses, of which a given fraction are zero on average, and
!! random cell means, that use the full mantissa
!!
!! Values from random_number() can be multiples of a fixed step, e.g. 2**-53, in which case the
!! difference between any two is exact, which would hide round-off in the tests. Multiplying two
!! random numbers gives values that are rounded relative to their own magnitude, so that all bits of
!! the mantissa are random. The factor is between 1/2 and 1 so that the values are not much reduced.
subroutine random_column(h, u, vanished)
  real, intent(out) :: h(:) !< Thicknesses of the column [H]
  real, intent(out) :: u(:) !< Cell means of the column [A]
  real, intent(in)  :: vanished !< The average fraction of the cells that have zero thickness (0 to 1) [nondim]
  ! Local variables
  real :: r(size(u)) ! Random numbers [nondim]

  call random_number( h ) ! Uniform in the range 0-1
  h(:) = max(0., h(:) - vanished) ! The fraction that is zero is vanished, on average
  call random_number( r )
  ! Use the full mantissa. This is done last because it does not change which values are zero, and
  ! because the subtraction above can be exact.
  h(:) = h(:) * ( 0.5 + 0.5 * r(:) )

  call random_number( u )
  call random_number( r )
  u(:) = u(:) * ( 0.5 + 0.5 * r(:) ) ! Use the full mantissa

end subroutine random_column

!> Returns true if, in any of niter random columns, the averages over two adjacent intervals in a cell
!! are not in order with each other and with the values at the ends of the intervals
!!
!! For positions 0 <= xa <= xm <= xb <= 1 in cell k this tests that
!!   f(k,0) <= f(k,xa) <= average(k,xa,xm) <= f(k,xm) <= average(k,xm,xb) <= f(k,xb) <= f(k,1)
!! if f(k,0) <= f(k,1), and the reverse otherwise, so that all are equal if the edge values are equal.
!! This holds for a reconstruction that is monotonic within each cell. Since the averages are
!! bounded by the edge values, the averages in adjacent cells are in order wherever the edge values
!! are. There is no allowance for round-off, so that averages over consecutive intervals never have
!! an extremum that the reconstruction does not have. The width from xa to xb is between 1 and
!! 2**-52, with each power of two equally likely, and, as in test_additivity(), intervals at the
!! edges and of zero width are included. In every other column, the cell means are shifted so that
!! one of them is zero, and others are of either sign, because it is where values are small compared
!! with their differences that a loss of relative accuracy is most likely to put the averages out of
!! order.
logical function test_monotonic_averages(recon, n, niter, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: r(3) ! Random numbers [nondim]
  real :: w    ! The width from xa to xb [nondim]
  real :: xa, xm, xb ! Positions within the cell [nondim]
  real :: v(7) ! The values at 0, xa, xm, xb and 1, and the averages from xa to xm and xm to xb, in
               ! the order that they should be in [A]
  logical :: ordered ! True if the values and averages are in the order of the edge values
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_monotonic_averages = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    if (modulo(iter, 2) == 0) u(:) = u(:) - u(1 + modulo(iter/2, n))
    call recon%reconstruct(h, u)
    do k = 1, n
      call random_number( r )
      w = 2.**(-52. * r(3))
      r(:) = min( max( 1.25 * r(:) - 0.125, 0. ), 1. ) ! Puts 10% of values at each of 0 and 1
      xa = r(1) * ( 1. - w )
      xb = min( 1., xa + w )
      ! This form is exactly xa or xb when r(2) is 0 or 1. The bounds correct round-off otherwise.
      xm = max( xa, min( xb, ( 1. - r(2) ) * xa + r(2) * xb ) )
      v(:) = (/ recon%f(k, 0.), recon%f(k, xa), recon%average(k, xa, xm), recon%f(k, xm), &
                recon%average(k, xm, xb), recon%f(k, xb), recon%f(k, 1.) /)
      ! Any comparison is false for a NaN
      if (v(1) <= v(7)) then
        ordered = all( v(1:6) <= v(2:7) )
      else
        ordered = all( v(1:6) >= v(2:7) )
      endif
      if (.not. ordered) then
        test_monotonic_averages = .true. ! Write the details of the first fail only
        write(stdout,'(a,i0,a,i0,a,3es24.16)') 'test_monotonic_averages: iter=', iter, ' k=', k, &
              ' x=', xa, xm, xb
        write(stdout,'(a,7es24.16)') ' values and averages=', v
        write(stdout,*) ' h=', h
        write(stdout,*) ' u=', u
        return
      endif
    enddo
  enddo

end function test_monotonic_averages

!> Returns true if check_reconstruction() finds an inconsistency in the reconstruction of any of
!! niter random columns
!!
!! The columns have random cell means, and random thicknesses of which about 5% are zero.
logical function test_consistency(recon, n, niter, stdout)
  class(Recon1d), intent(inout) :: recon  !< The reconstruction to test
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  integer :: iter, k

  call recon%init(n, h_neglect=1.e-30)

  test_consistency = .false.
  do iter = 1, niter
    call random_column(h, u, 0.05)
    call recon%reconstruct(h, u)
    if (recon%check_reconstruction(h, u)) then ! Write the details of the first fail only
      test_consistency = .true.
      write(stdout,'(a,i0)') 'test_consistency: iter=', iter
      write(stdout,*) ' h=', h
      write(stdout,*) ' u=', u
      write(stdout,*) ' f at left edges=', (recon%f(k, 0.), k=1,n)
      write(stdout,*) ' f at right edges=', (recon%f(k, 1.), k=1,n)
      exit
    endif
  enddo

end function test_consistency

!> Returns true if the reconstruction of a reflected column is not, bitwise, the reflection of
!! the reconstruction of the original column
!!
!! The columns are from random_column(), with 5% of the cells vanished. For this to hold bitwise, a
!! sum of three or more terms must be written symmetrically, e.g. h_c + ( h_l + h_r ), because its
!! round-off depends on the order. The reconstruction, f, its derivative, dfdx, and averages are
!! compared at random positions, x, within each cell for which the reflected position, 1-x, is exact,
!! as it is for any x that was itself calculated as 1-r with r between 0 and 1. Otherwise the two would be
!! compared at different positions. Some of the positions are at the edges, and some of the intervals are
!! centered on x=1/2.
logical function test_reflection(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this   !< This reconstruction
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the reflected column
  real :: h(n), hr(n) ! Thicknesses of the column and its reflection [H]
  real :: u(n), ur(n) ! Cell means of the column and its reflection [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: val(3), val_r(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original
                           ! column, and the same for the reflected column with the sign of
                           ! dfdx reversed [A]
  integer :: iter, k, kr, i

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_reflection = .false.
  columns: do iter = 1, niter
    call random_column(h, u, 0.05)
    hr(:) = h(n:1:-1)
    ur(:) = u(n:1:-1)

    call this%reconstruct(h, u)
    call that%reconstruct(hr, ur)

    do k = 1, n
      kr = n + 1 - k
      do i = 1, 40
        call random_number( x )
        x(:) = max( 0., min( 1., 1.2 * x(:) - 0.1 ) ) ! About 8% are at each edge
        x(:) = 1. - x(:) ! So that 1-x is exact
        if (i <= 4) x(2) = 1. - x(1) ! An interval centered on 1/2
        xa = minval(x)
        xb = maxval(x)
        val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
        val_r(:) = (/ that%f(kr, 1. - xa), - that%dfdx(kr, 1. - xa), that%average(kr, 1. - xb, 1. - xa) /)
        if (any( val(:) /= val_r(:) )) then ! Write the details of the first fail only
          test_reflection = .true.
          write(stdout,'(a,i0,a,i0,a,f6.4,a,f6.4)') 'test_reflection: iter=', iter, ' k=', k, &
                ' x=', xa, ' to ', xb
          write(stdout,*) ' h=', h
          write(stdout,*) ' u=', u
          write(stdout,*) ' f, dfdx, average=', val
          write(stdout,*) ' for reflected column=', val_r
          exit columns
        endif
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_reflection

!> Returns true if, in any of niter random columns, adding vanished layers to the ends of the column
!! changes, bitwise, the reconstruction of the original cells
!!
!! Two layers of zero thickness, with random values, are added: both at one end, or one at each end.
!! The reconstructions are compared through f(), dfdx() and average() at random positions.
logical function test_vanished_ends(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this   !< This reconstruction
  integer,        intent(in)    :: n      !< Number of cells in the original column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the column with the added layers
  real :: h(n), h_v(n+2) ! Thicknesses of the original column, and with the added layers [H]
  real :: u(n), u_v(n+2) ! Cell means of the original column, and with the added layers [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: val(3), val_v(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original
                           ! column, and with the added layers [A]
  integer :: n_left ! Number of layers added at the left end, 0 to 2, with the rest at the right end
  integer :: iter, k, i

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n+2, h_neglect=1.e-30)

  test_vanished_ends = .false.
  columns: do iter = 1, niter
    call random_column(h, u, 0.05)
    n_left = mod(iter, 3)
    call random_column(h_v, u_v, 0.) ! Only the values in the added layers are used
    h_v(:) = 0.
    h_v(n_left+1:n_left+n) = h(:)
    u_v(n_left+1:n_left+n) = u(:)

    call this%reconstruct(h, u)
    call that%reconstruct(h_v, u_v)

    do k = 1, n
      do i = 1, 10
        call random_number( x )
        x(:) = max( 0., min( 1., 1.2 * x(:) - 0.1 ) ) ! About 8% are at each edge
        xa = minval(x)
        xb = maxval(x)
        val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
        val_v(:) = (/ that%f(n_left+k, xa), that%dfdx(n_left+k, xa), that%average(n_left+k, xa, xb) /)
        if (any( val(:) /= val_v(:) )) then ! Write the details of the first fail only
          test_vanished_ends = .true.
          write(stdout,'(3(a,i0),a,f6.4,a,f6.4)') 'test_vanished_ends: iter=', iter, ' k=', k, &
                ' layers added at left=', n_left, ' x=', xa, ' to ', xb
          write(stdout,*) ' h=', h
          write(stdout,*) ' u=', u
          write(stdout,*) ' u with added layers=', u_v
          write(stdout,*) ' f, dfdx, average=', val
          write(stdout,*) ' with added layers=', val_v
          exit columns
        endif
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_vanished_ends

!> Returns true if set_PCM_cells() does not replace the reconstruction with PCM in the
!! indicated cells, or changes it in the other cells
!!
!! In the indicated cells, f() and average() must return the cell mean exactly and dfdx() must
!! return zero, which is what the OM4-era build_reconstructions_1d() does with PCM_cell.
logical function test_PCM_cells(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction with PCM in some cells
  real, parameter :: h_neglect = 1.e-30 ! A negligible thickness [H]
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  logical :: PCM_cell(n) ! True in the cells that are to use PCM
  real :: r ! A random number [nondim]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: val(3), val_p(3) ! f(xa), dfdx(xa) and the average from xa to xb, without and with
                           ! PCM in the indicated cells [A], [A], [A]
  integer :: iter, k, i

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect)

  test_PCM_cells = .false.
  columns: do iter = 1, niter
    call random_column(h, u, 0.05)
    do k = 1, n
      call random_number( r )
      PCM_cell(k) = (r < 0.3)
    enddo

    call this%reconstruct(h, u)
    call that%reconstruct(h, u)
    call that%set_PCM_cells(PCM_cell)

    do k = 1, n
      do i = 1, 40
        call random_number( x )
        x(:) = max( 0., min( 1., 1.2 * x(:) - 0.1 ) ) ! About 8% are at each edge
        xa = minval(x)
        xb = maxval(x)
        if (PCM_cell(k)) then
          val(:) = (/ u(k), 0., u(k) /)
        else
          val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
        endif
        val_p(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
        if (any( val(:) /= val_p(:) )) then ! Write the details of the first fail only
          test_PCM_cells = .true.
          write(stdout,'(a,i0,a,i0,a,l1,a,f6.4,a,f6.4)') 'test_PCM_cells: iter=', iter, &
                ' k=', k, ' PCM_cell=', PCM_cell(k), ' x=', xa, ' to ', xb
          write(stdout,*) ' h=', h
          write(stdout,*) ' u=', u
          write(stdout,*) ' PCM_cell=', PCM_cell
          write(stdout,*) ' expected f, dfdx, average=', val
          write(stdout,*) ' with set_PCM_cells()=', val_p
          exit columns
        endif
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_PCM_cells

!> Returns true if the reconstruction of a column is not, bitwise, the same as that of the column
!! with thicknesses, and h_neglect, scaled by h_scale
!!
!! This is the property needed for the dimensional rescaling of thickness (as in test.dim.h) to
!! leave answers unchanged. The column has random cell means, and random thicknesses of which
!! 5% are zero. Scaling by a power of two is exact so that any difference is a dependence of the
!! reconstruction, or its evaluation, on the units of thickness. Since f(), dfdx() and average()
!! are functions of the non-dimensional position within a cell, they are compared unscaled.
!! h_neglect is scaled with the thicknesses because it is a thickness: with h_neglect fixed, the
!! property holds only where h_neglect is negligible compared with the thicknesses.
logical function test_h_scaling(this, n, niter, h_scale, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  real,           intent(in)    :: h_scale !< Factor by which to scale thicknesses, a power of 2 [nondim]
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the scaled column
  real, parameter :: h_neglect = 1.e-30 ! A negligible thickness [H]
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb, for the original and
                           ! scaled columns [A]
  integer :: iter, k, i

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect*h_scale)

  test_h_scaling = .false.
  columns: do iter = 1, niter
    call random_column(h, u, 0.05)

    call this%reconstruct(h, u)
    call that%reconstruct(h_scale * h, u)

    do k = 1, n
      do i = 1, 40
        call random_number( x )
        x(:) = max( 0., min( 1., 1.2 * x(:) - 0.1 ) ) ! About 8% are at each edge
        xa = minval(x)
        xb = maxval(x)
        val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
        val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
        if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
          test_h_scaling = .true.
          write(stdout,'(a,es8.1,a,i0,a,i0,a,f6.4,a,f6.4)') 'test_h_scaling: h_scale=', h_scale, &
                ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
          write(stdout,*) ' h=', h
          write(stdout,*) ' u=', u
          write(stdout,*) ' f, dfdx, average=', val
          write(stdout,*) ' for scaled column=', val_s
          exit columns
        endif
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_h_scaling

!> Returns true if the reconstruction of a column with cell means scaled by u_scale is not,
!! bitwise, the reconstruction of the original column scaled by u_scale
!!
!! u_scale is a positive or negative power of two, so that scaling, and changing sign, are exact
!! and any difference is a dependence of the reconstruction on the units or sign of the cell
!! means, for example through a limiter that treats maxima and minima differently. The column has
!! random cell means, of both signs, and random thicknesses of which 5% are zero.
logical function test_u_scaling(this, n, niter, u_scale, stdout)
  class(Recon1d), intent(inout) :: this    !< This reconstruction
  integer,        intent(in)    :: n       !< Number of cells in the column
  integer,        intent(in)    :: niter   !< Number of random columns to try
  real,           intent(in)    :: u_scale !< Factor by which to scale cell means, a positive or
                                           !! negative power of 2 [nondim]
  integer,        intent(in)    :: stdout  !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the scaled column
  real :: h(n) ! Thicknesses of the column [H]
  real :: u(n) ! Cell means of the column [A]
  real :: x(2) ! Random positions within a cell [nondim]
  real :: xa, xb ! The positions, x, in increasing order [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original column
                           ! scaled by u_scale, and for the scaled column [A]
  integer :: iter, k, i

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_u_scaling = .false.
  columns: do iter = 1, niter
    call random_column(h, u, 0.05)
    u(:) = 2. * u(:) - 1.

    call this%reconstruct(h, u)
    call that%reconstruct(h, u_scale * u)

    do k = 1, n
      do i = 1, 40
        call random_number( x )
        x(:) = max( 0., min( 1., 1.2 * x(:) - 0.1 ) ) ! About 8% are at each edge
        xa = minval(x)
        xb = maxval(x)
        val(:) = u_scale * (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
        val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
        if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
          test_u_scaling = .true.
          write(stdout,'(a,es9.1,a,i0,a,i0,a,f6.4,a,f6.4)') 'test_u_scaling: u_scale=', u_scale, &
                ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
          write(stdout,*) ' h=', h
          write(stdout,*) ' u=', u
          write(stdout,*) ' scaled f, dfdx, average=', val
          write(stdout,*) ' for scaled column=', val_s
          exit columns
        endif
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_u_scaling

!> \namespace recon1d_properties
!!
!! This section describes the properties that are tested, and why they matter. In a column of
!! \f$ n \f$ cells, cell \f$ k \f$ has thickness \f$ h_k \f$ and cell mean \f$ \bar{u}_k \f$. The
!! reconstruction in the cell is \f$ f_k(x) \f$, returned by f(), where \f$ x \f$ is the position
!! scaled to run from 0 at the left edge to 1 at the right edge. Its average over
!! \f$ a \le x \le b \f$, returned by average(), is
!! \f[
!!   A_k(a,b) = \frac{1}{b-a} \int_a^b f_k(x) \, dx , \qquad A_k(a,a) = f_k(a) .
!! \f]
!!
!! Each property is tested with random columns, of which about 5% of the cells are vanished, with
!! from the fewest cells the reconstruction can be used for up to 12 cells. The thicknesses and cell
!! means use the full mantissa, because values directly from random_number() can be multiples of a
!! fixed step, for which differences are exact and round-off would not be tested. Where a property
!! involves positions within a cell, they are random too.
!!
!! A property is tested either bitwise or to a tolerance that is a multiple of epsilon, relative, unless
!! stated otherwise, to the largest of \f$ |\bar{u}_k| \f$, \f$ |f_k(0)| \f$ and \f$ |f_k(1)| \f$, since
!! the round-off in evaluating a reconstruction is relative to the size of the values in the cell. The
!! tolerances are the smallest, or close to the smallest, that all of the reconstructions meet with the
!! compilers tested, so that a loss of accuracy is noticed.
!!
!! \section section_recon1d_properties_claimed Properties that are tested if claimed
!!
!! These are claimed by default, except for vanished ends. A reconstruction that does not have one of
!! these properties sets the flag that is named to false in its init(). All are tested bitwise.
!! - Reflection symmetry (claims_reflection, [test_reflection()](\ref recon1d_properties::test_reflection)):
!!   turning the column upside down turns the reconstruction upside down. If \f$ f^r \f$ is the
!!   reconstruction of the column with \f$ h^r_k = h_{n+1-k} \f$ and
!!   \f$ \bar{u}^r_k = \bar{u}_{n+1-k} \f$, then
!!   \f[ f^r_k(x) = f_{n+1-k}(1-x) . \f]
!!   A failure means that the scheme, or the order of its arithmetic, favors one direction. For
!!   this to hold bitwise, a sum of three or more terms must be written symmetrically, e.g.
!!   h_c + ( h_l + h_r ). It is tested at random positions, x, for which 1-x is exact.
!! - Scaling of thickness (claims_h_scaling, [test_h_scaling()](\ref recon1d_properties::test_h_scaling)):
!!   the reconstruction is unchanged when \f$ h_k \f$, and h_neglect, are multiplied by a power of
!!   two. This is needed for answers not to depend on the units of thickness, which the model tests
!!   by dimensional rescaling. A failure usually means that there is a dimensional constant in the
!!   scheme.
!! - Scaling of values (claims_u_scaling, [test_u_scaling()](\ref recon1d_properties::test_u_scaling)):
!!   multiplying \f$ \bar{u}_k \f$ by a positive or negative power of two multiplies the
!!   reconstruction by the same factor. This is needed for answers not to depend on the units of the
!!   field, and, with a change of sign, for maxima and minima to be treated in the same way.
!! - Monotonic averages (claims_monotonic_averages,
!!   [test_monotonic_averages()](\ref recon1d_properties::test_monotonic_averages)): the averages over
!!   consecutive intervals are in order with each other, and with the values at the ends of the
!!   intervals, e.g. where \f$ f_k(0) \le f_k(1) \f$
!!   \f[ f_k(0) \le f_k(a) \le A_k(a,m) \le f_k(m) \le A_k(m,b) \le f_k(b) \le f_k(1) \f]
!!   for any \f$ 0 \le a \le m \le b \le 1 \f$, however narrow the intervals, including those of zero
!!   width, for which it means that \f$ A_k(a,a) = f_k(a) \f$. This holds for reconstructions that are
!!   monotonic within each cell. Since the averages are bounded by the edge values, averages in adjacent
!!   cells are in order wherever the edge values are. Remapping averages over consecutive intervals, so
!!   a failure means that round-off in average() can create an extremum that is not in the
!!   reconstruction. There is no allowance for round-off.
!! - Vanished ends (claims_vanished_ends,
!!   [test_vanished_ends()](\ref recon1d_properties::test_vanished_ends)): adding layers of zero
!!   thickness to the ends of the column, with any values, leaves the reconstruction of the original
!!   cells unchanged. If \f$ f^v \f$ is the reconstruction with \f$ m \f$ layers added at the left end,
!!   and any number at the right end, then
!!   \f[ f^v_{m+k}(x) = f_k(x) , \qquad 1 \le k \le n . \f]
!!   Model columns often have vanished layers at the bottom, with values that have no meaning, which
!!   should not affect the layers above. Few reconstructions have this property, because most treat the
!!   end cells differently, e.g. using PCM, or use the value of a neighbor whatever its thickness, so
!!   it is not claimed by default. Vanished layers between cells are not tested because they
!!   separate cells that were neighbors, which changes the data that a reconstruction uses.
!!
!! \section section_recon1d_properties_all Properties that are tested for all reconstructions
!!
!! - Whole cell mean ([test_whole_cell_mean()](\ref recon1d_properties::test_whole_cell_mean)): the
!!   average over the whole of a cell is the cell mean,
!!   \f[ A_k(0,1) = \bar{u}_k . \f]
!!   This is the defining property of a finite-volume reconstruction, and is needed for remapping to
!!   conserve. It is tested bitwise if claims_exact_mean is true, and otherwise to 1.5 epsilon.
!! - Additivity ([test_additivity()](\ref recon1d_properties::test_additivity)): the integrals over
!!   two adjacent intervals add up to the integral over both,
!!   \f[ (m-a) A_k(a,m) + (b-m) A_k(m,b) = (b-a) A_k(a,b) , \f]
!!   for \f$ 0 \le a \le m \le b \le 1 \f$, including intervals of zero width. Together with the cell
!!   mean, this means that a cell can be divided into sub-cells without changing the amount in it. It
!!   is tested to 2.5 epsilon relative to the larger of \f$ |f_k(a)| \f$ and \f$ |f_k(b)| \f$.
!! - Partition ([test_partition()](\ref recon1d_properties::test_partition)): when a cell is divided
!!   at any number of positions, \f$ 0 = x_0 \le x_1 \le \ldots \le x_m = 1 \f$, the amounts in the
!!   pieces add up to the amount in the cell,
!!   \f[ \sum_{i=1}^{m} (x_i - x_{i-1}) A_k(x_{i-1},x_i) = \bar{u}_k . \f]
!!   This is conservation, as far as it depends on the reconstruction: remapping divides each source
!!   cell in this way. In exact arithmetic it follows from the cell mean and additivity, which are
!!   the cases of one and two pieces, so this tests that they still hold together, in floating
!!   point, when there are many pieces. It is tested with 20 pieces, some of zero width, to 1.5 epsilon.
!! - Quadrature ([test_quadrature()](\ref recon1d_properties::test_quadrature)): average() is the
!!   average of f(),
!!   \f[ A_k(a,b) = \frac{1}{b-a} \int_a^b f_k(x) \, dx , \f]
!!   where the integral is found by quadrature, using only f(). The other properties of the averages
!!   can hold for averages of a different function than f(), so a failure means that average() and f()
!!   are not of the same reconstruction. The
!!   [quadrature](\ref recon1d_properties::average_by_quadrature) is the four-point Gauss-Lobatto rule,
!!   \f[ \frac{1}{12} \left( f_k(a) + 5 f_k(a+\delta) + 5 f_k(b-\delta) + f_k(b) \right) , \qquad
!!      \delta = \frac{b-a}{2} \left( 1 - \frac{1}{\sqrt{5}} \right) , \f]
!!   which is exact, other than for round-off, for polynomials of degree five or less. It is tested to
!!   2.5 epsilon, most of which is the round-off in the quadrature.
!! - Derivative ([test_derivative()](\ref recon1d_properties::test_derivative)): dfdx() is the
!!   derivative of f(). This is tested in the form
!!   \f[ f_k(b) - f_k(a) = \int_a^b \frac{df_k}{dx} \, dx , \f]
!!   where the integral is found by the same quadrature as above, but of dfdx(). Unlike differences of
!!   \f$ f_k \f$ divided by the width of the interval, this does not amplify round-off when the interval
!!   is narrow. A failure means that dfdx() and f() are not of the same reconstruction, which would, for
!!   example, slow or prevent the convergence of x(). The quadrature is exact, other than for round-off,
!!   if f() is a polynomial of degree six or less. It is tested to 4.5 epsilon.
!! - PCM cells ([test_PCM_cells()](\ref recon1d_properties::test_pcm_cells)): after set_PCM_cells(),
!!   \f$ f_k(x) = A_k(a,b) = \bar{u}_k \f$ and \f$ df_k/dx = 0 \f$ bitwise in the indicated cells, and
!!   the other cells are unchanged.
!! - Consistency ([test_consistency()](\ref recon1d_properties::test_consistency)): the
!!   check_reconstruction() of the class finds no fault, e.g. that the edge values are bounded by the
!!   neighboring cell means. Which checks apply is declared by the check_* flags, described in
!!   \ref recon1d_type. For PPM, one of the checks is that there is no extremum within a cell, i.e.
!!   \f$ df_k/dx \f$ does not change sign for \f$ 0 < x < 1 \f$. With the cell mean between the
!!   edge values, this is the condition in the limiter of Colella and Woodward, 1984,
!!   \f[ | \bar{u}_k - f_k(0) | \le 2 | f_k(1) - \bar{u}_k | , \qquad
!!      | f_k(1) - \bar{u}_k | \le 2 | \bar{u}_k - f_k(0) | . \f]
!!   This is specific to parabolas. A straight line has no extremum within a cell, and for polynomials of
!!   higher order the condition is neither necessary nor sufficient.
!!
!! The claims of exact means and monotonic averages are together a statement that average() is
!! evaluated so that round-off does not affect these properties. They are not both made by the
!! classes that reproduce the OM4-era schemes, other than PCM, because those have to use the OM4-era
!! expressions, which are less accurate.
!!
!! \section section_recon1d_properties_remapping Properties that are tested by remapping
!!
!! The following involve the source and target grids, and so are tested in
!! [remapping_unit_tests()](\ref mom_remapping::remapping_unit_tests) rather than here, for each
!! scheme for which they are expected to hold:
!! - Uniform fields ([test_preserve_uniform()](\ref mom_remapping::test_preserve_uniform)): a uniform
!!   field remapped between random grids has exactly the same uniform value;
!! - Unchanged grid ([test_unchanged_grid()](\ref mom_remapping::test_unchanged_grid)): remapping to
!!   the same grid returns the original values, to round-off;
!! - Reflection ([test_reflection()](\ref mom_remapping::test_reflection)): remapping a reflected
!!   column between reflected grids gives the reflected values, bitwise.
!!
!! None of these properties is a test of the accuracy of a scheme: a reconstruction with a wrong
!! coefficient in its estimate of the slope or edge values can have all of them. That is tested only
!! by the comparison with known solutions in the unit_tests() of each class.

end module Recon1d_properties
