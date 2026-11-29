! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> A generic type for vertical 1D reconstructions
module Recon1d_type

use numerical_testing_type, only : testing

implicit none ; private

public Recon1d
public testing
public claim_is_supported, claim_is_unsupported

!> The base class for implementations of 1D reconstructions
type, abstract :: Recon1d

  integer :: n = 0 !< Number of cells in column
  real, allocatable, dimension(:) :: u_mean !< Cell mean [A]
  real :: h_neglect = 0. !< A negligibly small width used in cell reconstructions in the same units as h [H]
  real :: x_tolerance = 1. * epsilon(1.) !< Solver tolerance for x in element (0,1) [nondim]
  logical :: check = .false. !< If true, enable some consistency checking

  logical :: debug = .false. !< If true, dump info as calculations are made (do not enable)
contains

  ! The following functions/subroutines are deferred and must be provided specifically by each scheme

  !> Deferred implementation of initialization
  procedure(i_init), deferred :: init
  !> Deferred implementation of reconstruction function
  procedure(i_reconstruct), deferred :: reconstruct
  !> Deferred implementation of the average over an interval
  procedure(i_average), deferred :: average
  !> Deferred implementation of evaluating the reconstruction at a point
  procedure(i_f), deferred :: f
  !> Deferred implementation of the derivative of the reconstruction at a point
  procedure(i_dfdx), deferred :: dfdx
  !> Deferred implementation of check_reconstruction
  !!
  !! Returns True if a check fails. Returns False if all checks pass.
  !! Checks are about internal, or inferred, state for arbitrary inputs.
  !! Checks should cover all the expected properties of a reconstruction.
  procedure(i_check_reconstruction), deferred :: check_reconstruction
  !> Deferred implementation of unit tests for the reconstruction
  !!
  !! Returns True if a test fails. Returns False if all tests pass.
  !! Tests in unit_tests() are usually checks against known (e.g. analytic) solutions.
  procedure(i_unit_tests), deferred :: unit_tests
  !> Deferred implementation of deallocation
  procedure(i_destroy), deferred :: destroy
  !> Deferred implementation of replacing the reconstruction with PCM in indicated cells
  !!
  !! Called after reconstruct(), so that average(), f() and dfdx() return the PCM values
  !! (the cell mean, and zero slope) in the indicated cells.
  procedure(i_set_PCM_cells), deferred :: set_PCM_cells

  ! The following functions/subroutines are shared across all reconstructions and provided by this module
  ! unless replaced for the purpose of optimization

  !> Solves for x such that f(x)=t
  procedure :: x => x
  !> Remaps the column to subgrid h_sub
  procedure :: remap_to_sub_grid => remap_to_sub_grid
  !> Set debugging
  procedure :: set_debug => a_set_debug
  !> Runs the generic property tests that apply to all reconstructions
  !!
  !! Returns True if a test fails. Returns False if all tests pass.
  !! A property is only tested if the reconstruction claims it (see below).
  procedure :: check_properties => check_properties

  ! The following functions declare which properties a reconstruction claims, and so which
  ! tests in check_properties() are applied. They default to claim_is_supported() and are
  ! bound to claim_is_unsupported() by a reconstruction that does not have the property.

  !> True if the reconstruction of a reflected column is the reflection of the reconstruction
  procedure, nopass :: claims_reflection => claim_is_supported
  !> True if the reconstruction is unchanged when the thicknesses, and h_neglect, are scaled
  procedure, nopass :: claims_h_scaling => claim_is_supported
  !> True if the reconstruction scales with the cell means, including a change of sign
  procedure, nopass :: claims_u_scaling => claim_is_supported

  !> The fewest cells in a column that the reconstruction can be used for
  procedure, nopass :: min_cells => one_cell

  ! The following functions usually point to the same implementation as above but
  ! for derived secondary children these allow invocation of the parent class function.

  !> Second interface to init(), used to reach the primary class if derived from a primary implementation
  procedure(i_init_parent), deferred :: init_parent
  !> Second interface to reconstruct(), used to reach the primary class if derived from a primary implementation
  procedure(i_reconstruct_parent), deferred :: reconstruct_parent

end type Recon1d

interface

  !> Initialize a 1D reconstruction for n cells
  subroutine i_init(this, n, h_neglect, check)
    import :: Recon1d
    class(Recon1d),    intent(out) :: this !< This reconstruction
    integer,           intent(in)  :: n    !< Number of cells in this column
    real, optional,    intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
    logical, optional, intent(in)  :: check !< If true, enable some consistency checking
  end subroutine i_init

  !> Calculate a 1D reconstructions based on h(:) and u(:)
  subroutine i_reconstruct(this, h, u)
    import :: Recon1d
    class(Recon1d), intent(inout) :: this !< This reconstruction
    real,           intent(in)    :: h(*) !< Grid spacing (thickness), typically in [H]
    real,           intent(in)    :: u(*) !< Cell mean values [A]
  end subroutine i_reconstruct

  !> Average between xa and xb for cell k of a 1D reconstruction [A]
  !!
  !! It is assumed that 0<=xa<=1, 0<=xb<=1, and xa<=xb
  real function i_average(this, k, xa, xb)
    import :: Recon1d
    class(Recon1d), intent(in) :: this !< This reconstruction
    integer,        intent(in) :: k    !< Cell number
    real,           intent(in) :: xa   !< Start of averaging interval on element (0 to 1) [nondim]
    real,           intent(in) :: xb   !< End of averaging interval on element (0 to 1) [nondim]
  end function i_average

  !> Point-wise value of reconstruction [A]
  !!
  !! The function is only valid for 0 <= x <= 1. x is effectively clipped to this range.
  real function i_f(this, k, x)
    import :: Recon1d
    class(Recon1d), intent(in) :: this !< This reconstruction
    integer,        intent(in) :: k    !< Cell number
    real,           intent(in) :: x    !< Non-dimensional position within element [nondim]
  end function i_f

  !> Point-wise value of derivative reconstruction [A]
  !!
  !! The function is only valid for 0 <= x <= 1. x is effectively clipped to this range.
  real function i_dfdx(this, k, x)
    import :: Recon1d
    class(Recon1d), intent(in) :: this !< This reconstruction
    integer,        intent(in) :: k    !< Cell number
    real,           intent(in) :: x    !< Non-dimensional position within element [nondim]
  end function i_dfdx

  !> Point-wise solver for x: f(x)=t [nondim]
  !!
  !! The function solves for the non-dimensional position x within the cell where
  !! the reconstruction f(x)=t. The solver returns x=0 or x=1 if the target, t,
  !! is outside of the cell.
  real function i_x(this, k, t)
    import :: Recon1d
    class(Recon1d), intent(in) :: this !< This reconstruction
    integer,        intent(in) :: k    !< Cell number
    real,           intent(in) :: t    !< Value to solve for [A]
  end function i_x

  !> Returns true if some inconsistency is detected, false otherwise
  !!
  !! The nature of "consistency" is defined by the implementations
  !! and might be no-ops.
  logical function i_check_reconstruction(this, h, u)
    import :: Recon1d
    class(Recon1d), intent(in) :: this !< This reconstruction
    real,           intent(in) :: h(*) !< Grid spacing (thickness), typically in [H]
    real,           intent(in) :: u(*) !< Cell mean values [A]
  end function i_check_reconstruction

  !> Deallocate a 1D reconstruction
  subroutine i_destroy(this)
    import :: Recon1d
    class(Recon1d), intent(inout) :: this !< This reconstruction
  end subroutine i_destroy

  !> Replace the reconstruction with PCM in the cells where PCM_cell is true
  subroutine i_set_PCM_cells(this, PCM_cell)
    import :: Recon1d
    class(Recon1d), intent(inout) :: this        !< This reconstruction
    logical,        intent(in)    :: PCM_cell(*) !< If true, use PCM in this cell
  end subroutine i_set_PCM_cells

  !> Second interface to init(), or to parent init()
  subroutine i_init_parent(this, n, h_neglect, check)
    import :: Recon1d
    class(Recon1d), intent(out) :: this !< This reconstruction
    integer,        intent(in)  :: n    !< Number of cells in this column
    real, optional, intent(in)  :: h_neglect !< A negligibly small width used in cell reconstructions [H]
    logical, optional, intent(in)  :: check !< If true, enable some consistency checking
  end subroutine i_init_parent

  !> Second interface to reconstruct(), or to parent reconstruct()
  subroutine i_reconstruct_parent(this, h, u)
    import :: Recon1d
    class(Recon1d), intent(inout) :: this !< This reconstruction
    real,           intent(in)    :: h(*) !< Grid spacing (thickness), typically in [H]
    real,           intent(in)    :: u(*) !< Cell mean values [A]
  end subroutine i_reconstruct_parent

  !> Runs reconstruction unit tests and returns True for any fails, False otherwise
  !!
  !! Assumes single process/thread context
  logical function i_unit_tests(this, verbose, stdout, stderr)
    import :: Recon1d
    class(Recon1d), intent(inout) :: this    !< This reconstruction
    logical,        intent(in)    :: verbose !< True, if verbose
    integer,        intent(in)    :: stdout  !< I/O channel for stdout
    integer,        intent(in)    :: stderr  !< I/O channel for stderr
  end function i_unit_tests

end interface

contains

!> Solve for x such that f(x)=t
!!
!! This solver uses bounded Newton-Raphson method with a fixed
!! number of iterations
real function x(this, k, t)
  class(Recon1d), intent(in) :: this !< This reconstruction
  integer,        intent(in) :: k    !< Cell number
  real,           intent(in) :: t    !< Value to solve for [A]
  real :: xl, xr, xo ! Left/right bounds and guess [nondim]
  real :: fl, fr ! Left right values [A]
  real :: slp ! Difference across cell or derivative wrt nondim x [A]
  real :: f_at_x ! Value at current x [A]
  integer :: iter

  x = 0.5 ! Fall back for special conditions
  fl = this%f(k, 0.)
  fr = this%f(k, 1.)
  slp = fr - fl
  if ( ( fl - t ) * ( t - fr ) > 0. ) then
    ! t is inside the range fl..fr
    xl = 0.
    xr = 1.
    xo = ( t - this%f(k, 0.) ) / slp ! First guess by regula falsi
    f_at_x = this%f(k, xo)
    do iter = 1,10
      slp = this%dfdx(k, xo)
      x = xo - ( f_at_x - t ) / slp ! Newton-Raphson step
      if ( x < xl ) x = 0.5 * ( xl + xo ) ! Replace with bi-section
      if ( x > xr ) x = 0.5 * ( xr + xo ) ! Replace with bi-section
      f_at_x = this%f(k, x)
      if ( abs(f_at_x - t) <= 0. .or. abs(x - xo) < this%x_tolerance ) return
      if ( f_at_x < t ) xl = x ! Replace left bound
      if ( f_at_x > t ) xr = x ! Replace right bound
      xo = x
    enddo
  elseif ( abs(slp) > 0. ) then
    slp = sign(1., slp)
    ! if t>u_mean & slp=1 then x=1
    ! if t<u_mean & slp=1 then x=0
    ! if t>u_mean & slp=-1 then x=0
    ! if t<u_mean & slp=-1 then x=1
    x = 0.5 + slp * sign(0.5, t - this%u_mean(k))
  else
    ! slp=0 so estimate "direction" from neighbors
    slp = this%f(min(k+1,this%n), 0.) - this%f(max(k-1,1), 1.)
    if ( abs(slp) > 0. ) slp = sign(1., slp)
    ! if t>u_mean & slp=1 then x=1
    ! if t<u_mean & slp=1 then x=0
    ! if t>u_mean & slp=-1 then x=0
    ! if t<u_mean & slp=-1 then x=1
    ! if t=u_mean then x=0.5
    ! if slp=0 then x=0.5
    if ( abs(t - this%u_mean(k)) > 0. ) x = 0.5 + slp * sign(0.5, t - this%u_mean(k))
  endif
end function x

!> Remaps the column to subgrid h_sub
!!
!! It is assumed that h_sub is a perfect sub-grid of h0, meaning each h0 cell
!! can be constructed by joining a contiguous set of h_sub cells. The integer
!! indices isrc_start, isrc_end, isub_src provide this mapping, and are
!! calculated in MOM_remapping
subroutine remap_to_sub_grid(this, h0, u0, n1, h_sub, &
                                   isrc_start, isrc_end, isrc_max, isub_src, &
                                   u_sub, uh_sub, u02_err)
  class(Recon1d), intent(in) :: this !< 1-D reconstruction type
  real,    intent(in)  :: h0(*)  !< Source grid widths (size n0) [H]
  real,    intent(in)  :: u0(*)  !< Source cell means (size n0) [A]
  integer, intent(in)  :: n1      !< Number of cells in target grid
  real,    intent(in)  :: h_sub(*) !< Overlapping sub-cell thicknesses, h_sub [H]
  integer, intent(in)  :: isrc_start(*) !< Index of first sub-cell within each source cell
  integer, intent(in)  :: isrc_end(*) !< Index of last sub-cell within each source cell
  integer, intent(in)  :: isrc_max(*) !< Index of thickest sub-cell within each source cell
  integer, intent(in)  :: isub_src(*) !< Index of source cell for each sub-cell
  real,    intent(out) :: u_sub(*) !< Sub-cell cell averages (size n0+n1+1) [A]
  real,    intent(out) :: uh_sub(*) !< Sub-cell cell integrals (size n0+n1+1) [A H]
  real,    intent(out) :: u02_err !< Integrated reconstruction error estimates [A H]
  ! Local variables
  integer :: i_sub ! Index of sub-cell
  integer :: i0 ! Index into h0(1:n0), source column
  integer :: i_max ! Used to record which sub-cell is the largest contribution of a source cell
  real :: dh_max ! Used to record which sub-cell is the largest contribution of a source cell [H]
  real :: xa, xb ! Non-dimensional position within a source cell (0..1) [nondim]
  real :: dh ! The width of the sub-cell [H]
  real :: duh ! The total amount of accumulated stuff (u*h) [A H]
  real :: dh0_eff ! Running sum of source cell thickness [H]
  integer :: i0_last_thick_cell, n0
! real :: u0_min(this%n), u0_max(this%n) ! Min/max of u0 for each source cell [A]
! real :: ul, ur ! Left/right edge values [A]

  n0 = this%n

  i0_last_thick_cell = 0
  do i0 = 1, n0
!   ul = this%f(i0, 0.)
!   ur = this%f(i0, 1.)
!   u0_min(i0) = min(ul, ur)
!   u0_max(i0) = max(ul, ur)
    if (h0(i0)>0.) i0_last_thick_cell = i0
  enddo

  ! Loop over each sub-cell to calculate average/integral values within each sub-cell.
  ! Uses: h_sub, isub_src, h0, u0
  ! Sets: u_sub, uh_sub
  xa = 0.
  dh0_eff = 0.
  u02_err = 0.
  do i_sub = 1, n0+n1

    ! Sub-cell thickness from loop above
    dh = h_sub(i_sub)

    ! Source cell
    i0 = isub_src(i_sub)

    ! Evaluate average and integral for sub-cell i_sub.
    ! Integral is over distance dh but expressed in terms of non-dimensional
    ! positions with source cell from xa to xb  (0 <= xa <= xb <= 1).
    dh0_eff = dh0_eff + dh ! Cumulative thickness within the source cell
    if (h0(i0)>0.) then
      xb = dh0_eff / h0(i0) ! This expression yields xa <= xb <= 1.0
      xb = min(1., xb) ! This is only needed when the total target column is wider than the source column
      u_sub(i_sub) = this%average( i0, xa, xb )
    else ! Vanished cell
      xb = 1.
      u_sub(i_sub) = u0(i0)
    endif
!   u_sub(i_sub) = max( u_sub(i_sub), u0_min(i0) )
!   u_sub(i_sub) = min( u_sub(i_sub), u0_max(i0) )
    uh_sub(i_sub) = dh * u_sub(i_sub)

    if (isub_src(i_sub+1) /= i0) then
      ! If the next sub-cell is in a different source cell, reset the position counters
      dh0_eff = 0.
      xa = 0.
    else
      xa = xb ! Next integral will start at end of last
    endif

  enddo
  i_sub = n0+n1+1
  ! Sub-cell thickness from loop above
  dh = h_sub(i_sub)
  ! Source cell
  i0 = isub_src(i_sub)

  ! Evaluate average and integral for sub-cell i_sub.
  ! Integral is over distance dh but expressed in terms of non-dimensional
  ! positions with source cell from xa to xb  (0 <= xa <= xb <= 1).
  dh0_eff = dh0_eff + dh ! Cumulative thickness within the source cell
  if (h0(i0)>0.) then
    xb = dh0_eff / h0(i0) ! This expression yields xa <= xb <= 1.0
    xb = min(1., xb) ! This is only needed when the total target column is wider than the source column
    u_sub(i_sub) = this%average( i0, xa, xb )
  else ! Vanished cell
    xb = 1.
    u_sub(i_sub) = u0(i0)
  endif
! u_sub(i_sub) = max( u_sub(i_sub), u0_min(i0) )
! u_sub(i_sub) = min( u_sub(i_sub), u0_max(i0) )
  uh_sub(i_sub) = dh * u_sub(i_sub)

  ! Loop over each source cell substituting the integral/average for the thickest sub-cell (within
  ! the source cell) with the residual of the source cell integral minus the other sub-cell integrals
  ! aka a genius algorithm for accurate conservation when remapping from Robert Hallberg (\@Hallberg-NOAA).
  ! Uses: i0_last_thick_cell, isrc_max, h_sub, isrc_start, isrc_end, uh_sub, u0, h0
  ! Updates: uh_sub
  do i0 = 1, i0_last_thick_cell
    i_max = isrc_max(i0)
    dh_max = h_sub(i_max)
    if (dh_max > 0.) then
      ! duh will be the sum of sub-cell integrals within the source cell except for the thickest sub-cell.
      duh = 0.
      do i_sub = isrc_start(i0), isrc_end(i0)
        if (i_sub /= i_max) duh = duh + uh_sub(i_sub)
      enddo
      uh_sub(i_max) = u0(i0)*h0(i0) - duh
      u02_err = u02_err + max( abs(uh_sub(i_max)), abs(u0(i0)*h0(i0)), abs(duh) )
    endif
  enddo

  ! This should not generally be used
  if (this%check) then
    if ( this%check_reconstruction(h0, u0) ) stop 910 ! A debugger is required to understand why this failed
  endif

end subroutine remap_to_sub_grid

!> Turns on debugging
subroutine a_set_debug(this)
  class(Recon1d), intent(inout) :: this !< 1-D reconstruction type

  this%debug = .true.

end subroutine a_set_debug

!> Returns true, for binding to the claims_*() procedure of a property the reconstruction has
logical function claim_is_supported()

  claim_is_supported = .true.

end function claim_is_supported

!> Returns false, for binding to the claims_*() procedure of a property the reconstruction lacks
logical function claim_is_unsupported()

  claim_is_unsupported = .false.

end function claim_is_unsupported

!> Returns 1, the fewest cells that most reconstructions can be used for, as the default min_cells()
integer function one_cell()

  one_cell = 1

end function one_cell

!> Runs the generic property tests that apply to all reconstructions and returns True for
!! any fails, False otherwise
!!
!! Each property is only tested if the reconstruction claims it. The state of this
!! reconstruction is replaced, and the state of the random number generator is restored
!! on return. Assumes single process/thread context.
logical function check_properties(this, verbose, stdout, stderr, label)
  class(Recon1d),   intent(inout) :: this    !< This reconstruction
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

  call random_seed( size=seed_size )
  allocate( seed(seed_size), saved_seed(seed_size) )
  call random_seed( get=saved_seed )
  seed(:) = 102030405 ! Repeatable sequences
  call random_seed( put=seed )

  ! Columns range from the fewest cells the reconstruction can be used for, min_cells(), to 12
  if (this%claims_reflection()) then
    do n = this%min_cells(), 12
      write(n_str,'(i0)') n
      call test%test( test_reflection(this, n, 100, stdout), 'reflection, n='//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  if (this%claims_h_scaling()) then
    do m = 1, size(h_scale_exp)
      write(n_str,'(i0)') h_scale_exp(m)
      fails = .false.
      do n = this%min_cells(), 12
        if (test_h_scaling(this, n, 20, 2.**h_scale_exp(m), stdout)) fails = .true.
      enddo
      call test%test( fails, 'h scaling by 2**'//trim(n_str) )
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  if (this%claims_u_scaling()) then
    do sgn = -1, 1, 2
      do m = 1, size(u_scale_exp)
        if (sgn == 1 .and. u_scale_exp(m) == 0) cycle ! Scaling by 1 is not a test
        u_scale = real(sgn) * 2.**u_scale_exp(m)
        write(n_str,'(i0)') u_scale_exp(m)
        fails = .false.
        do n = this%min_cells(), 12
          if (test_u_scaling(this, n, 20, u_scale, stdout)) fails = .true.
        enddo
        if (sgn == 1) then
          call test%test( fails, 'u scaling by 2**'//trim(n_str) )
        else
          call test%test( fails, 'u scaling by -2**'//trim(n_str) )
        endif
      enddo
    enddo
  endif

  call random_seed( put=seed ) ! So that the columns do not depend on the tests above
  fails = .false.
  do n = this%min_cells(), 12
    if (test_PCM_cells(this, n, 20, stdout)) fails = .true.
  enddo
  call test%test( fails, 'PCM in indicated cells' )

  call random_seed( put=saved_seed )

  check_properties = test%summarize( trim(label)//':check_properties' )

end function check_properties

!> Returns true if the reconstruction of a reflected column is not, bitwise, the reflection of
!! the reconstruction of the original column
!!
!! The column has random cell means, and thicknesses that are either zero (5%) or 1, 1/2, 1/4
!! or 1/8. Using powers of two for the thicknesses avoids round-off that depends on the order of
!! operations in calculating, for example, ratios of thicknesses or weighted sums. The
!! reconstruction, f, its derivative, dfdx, and averages are compared at dyadic positions, x,
!! within each cell so that the reflected position, 1-x, is exact. Unlike the reflection test
!! of the full remapping in MOM_remapping, this includes the whole-cell average and averages
!! over intervals centered on x=1/2.
logical function test_reflection(this, n, niter, stdout)
  class(Recon1d), intent(inout) :: this   !< This reconstruction
  integer,        intent(in)    :: n      !< Number of cells in the column
  integer,        intent(in)    :: niter  !< Number of random columns to try
  integer,        intent(in)    :: stdout !< I/O channel for stdout
  ! Local variables
  class(Recon1d), allocatable :: that ! The reconstruction of the reflected column
  real :: h(n), hr(n) ! Thicknesses of the column and its reflection [H]
  real :: u(n), ur(n) ! Cell means of the column and its reflection [A]
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_r(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original
                           ! column, and the same for the reflected column with the sign of
                           ! dfdx reversed [A]
  integer :: iter, k, kr, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_reflection = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        h(k) = 2.**(-int(4.*r))
      endif
    enddo
    call random_number( u )
    hr(:) = h(n:1:-1)
    ur(:) = u(n:1:-1)

    call this%reconstruct(h, u)
    call that%reconstruct(hr, ur)

    do k = 1, n
      kr = n + 1 - k
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_r(:) = (/ that%f(kr, 1. - xa), - that%dfdx(kr, 1. - xa), that%average(kr, 1. - xb, 1. - xa) /)
          if (any( val(:) /= val_r(:) )) then ! Write the details of the first fail only
            test_reflection = .true.
            write(stdout,'(a,i0,a,i0,a,f5.3,a,f5.3)') 'test_reflection: iter=', iter, ' k=', k, &
                  ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' f, dfdx, average=', val
            write(stdout,*) ' for reflected column=', val_r
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_reflection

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
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_p(3) ! f(xa), dfdx(xa) and the average from xa to xb, without and with
                           ! PCM in the indicated cells [A], [A], [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect)

  test_PCM_cells = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
      call random_number( r )
      PCM_cell(k) = (r < 0.3)
    enddo
    call random_number( u )

    call this%reconstruct(h, u)
    call that%reconstruct(h, u)
    call that%set_PCM_cells(PCM_cell)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          if (PCM_cell(k)) then
            val(:) = (/ u(k), 0., u(k) /)
          else
            val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          endif
          val_p(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_p(:) )) then ! Write the details of the first fail only
            test_PCM_cells = .true.
            write(stdout,'(a,i0,a,i0,a,l1,a,f5.3,a,f5.3)') 'test_PCM_cells: iter=', iter, &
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
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb, for the original and
                           ! scaled columns [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=h_neglect)
  call that%init(n, h_neglect=h_neglect*h_scale)

  test_h_scaling = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
    enddo
    call random_number( u )

    call this%reconstruct(h, u)
    call that%reconstruct(h_scale * h, u)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
            test_h_scaling = .true.
            write(stdout,'(a,es8.1,a,i0,a,i0,a,f5.3,a,f5.3)') 'test_h_scaling: h_scale=', h_scale, &
                  ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' f, dfdx, average=', val
            write(stdout,*) ' for scaled column=', val_s
            exit columns
          endif
        enddo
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
  real :: r ! A random number [nondim]
  real :: xa, xb ! Positions within a cell [nondim]
  real :: val(3), val_s(3) ! f(xa), dfdx(xa) and the average from xa to xb for the original column
                           ! scaled by u_scale, and for the scaled column [A]
  integer :: iter, k, i, j

  allocate( that, mold=this )
  call this%init(n, h_neglect=1.e-30)
  call that%init(n, h_neglect=1.e-30)

  test_u_scaling = .false.
  columns: do iter = 1, niter
    do k = 1, n
      call random_number( r )
      if (r < 0.05) then
        h(k) = 0.
      else
        call random_number( h(k) )
      endif
    enddo
    call random_number( u )
    u(:) = 2. * u(:) - 1.

    call this%reconstruct(h, u)
    call that%reconstruct(h, u_scale * u)

    do k = 1, n
      do i = 0, 8
        xa = 0.125 * real(i)
        do j = i, 8
          xb = 0.125 * real(j)
          val(:) = u_scale * (/ this%f(k, xa), this%dfdx(k, xa), this%average(k, xa, xb) /)
          val_s(:) = (/ that%f(k, xa), that%dfdx(k, xa), that%average(k, xa, xb) /)
          if (any( val(:) /= val_s(:) )) then ! Write the details of the first fail only
            test_u_scaling = .true.
            write(stdout,'(a,es9.1,a,i0,a,i0,a,f5.3,a,f5.3)') 'test_u_scaling: u_scale=', u_scale, &
                  ' iter=', iter, ' k=', k, ' x=', xa, ' to ', xb
            write(stdout,*) ' h=', h
            write(stdout,*) ' u=', u
            write(stdout,*) ' scaled f, dfdx, average=', val
            write(stdout,*) ' for scaled column=', val_s
            exit columns
          endif
        enddo
      enddo
    enddo
  enddo columns

  call that%destroy()

end function test_u_scaling

!> \namespace recon1d_type
!!
!! \section section_recon1d_type Generic vertical reconstruction type
!!
!! A class to describe generic reconstruction in 1-D. This module has no implementations
!! but defines the interfaces for members that implement a reconstruction.
!!
!! e.g. a chain of derived reconstructions might look like
!!   Recon1d_type <- Recon1d_XYZ <- Recon1d_XYZ_v2
!! where
!!   Recon1d_type      - defines the interfaces (this module)
!!   Recon1d_XYZ       - extends Recon1d_type, implements the XYZ reconstruction in reconstruct(),
!!                       and reconstruct_parent() -> reconstruct() of the same Recon1d_XYZ module
!!   Recon1d_XYZ_v2    - implements a slight variant of Recon1d_XYZ via reconstruct()
!!                       but reconstruct_parent() is not redefined so that it still is defined by Recon1d_XYZ
!!
!! The schemes that use this structure are described in \ref Vertical_Reconstruction
end module Recon1d_type
