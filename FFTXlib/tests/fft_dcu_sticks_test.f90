! Distributed under the GNU General Public License; see License in the QE root.
! Numerical contract of the staged cft_1z and its QE internal-FFTW host reference.
! This is not the work-array contract of the out-of-place FFTW3 backend.
! Optional argv[1]: backend mode label from the build/test runner. It neither
! selects a backend nor proves where the transform ran.
program fft_dcu_sticks_test
  use fft_scalar, only: cft_1z
  use fft_param, only: dp
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none

  type :: layout
     integer :: nz, nsl, ldz
  end type layout
  type(layout), parameter :: cases(*) = [ &
       layout(5, 3, 8), layout(5, 3, 5), & ! same batch/length, different stick distance
       layout(5, 1, 5), layout(4, 1, 5), & ! vary batch alone, then length alone
       layout(1, 2, 3), layout(5, 0, 8), & ! singleton length; zero sticks, valid storage
       layout(5, 3, 8) ]                   ! revisit the first plan with new data
  real(dp), parameter :: atol = 1.0e-11_dp
  real(dp) :: max_abs_error
  integer :: icase, ncalls, nchecks, stat
  character(64) :: mode

  mode = 'unspecified'
  if (command_argument_count() > 1) error stop 'usage: fft_dcu_sticks_test [backend_mode_label]'
  if (command_argument_count() == 1) then
     call get_command_argument(1, value=mode, status=stat)
     if (stat /= 0 .or. len_trim(mode) == 0) error stop 'invalid backend mode label'
  end if
  ncalls = 0
  nchecks = 0
  max_abs_error = 0.0_dp
  do icase = 1, size(cases)
     call exercise(cases(icase))
  end do
  write(*,'(2A,3(A,I0),2(A,ES10.4))') 'cft_1z numerics=PASS backend_mode=', trim(mode), &
       ' layouts=', size(cases), ' calls=', ncalls, ' checks=', nchecks, &
       ' max_abs_error=', max_abs_error, ' atol=', atol

contains

  subroutine exercise(p)
    type(layout), intent(in) :: p
    ! Different nonempty tails expose writes past the logical extent, even for nsl=0.
    complex(dp) :: x(p%nsl*p%ldz+5), forward(p%nsl*p%ldz+7), back(p%nsl*p%ldz+3), ref
    integer :: i, stick, k, magnitude

    do i = 1, size(x)
       x(i) = cmplx(32+i+icase, -16-i, kind=dp)  ! nonzero padding and tail
    end do
    do stick = 1, p%nsl
       do k = 0, p%nz-1
          i = (stick-1)*p%ldz + k+1
          select case (stick)
          case (1)  ! asymmetric complex data
             x(i) = cmplx((k*k+icase+1)/7.0_dp, (2*k-icase)/5.0_dp, kind=dp)
          case (2)  ! off-origin complex impulse for nz > 1
             x(i) = (0.0_dp, 0.0_dp)
             if (k == mod(1, p%nz)) x(i) = cmplx(1.0_dp+icase/8.0_dp, -1.5_dp, kind=dp)
          case default  ! constant on this stick, not across sticks
             x(i) = cmplx(-stick/4.0_dp, icase/3.0_dp, kind=dp)
          end select
       end do
    end do

    ! Direction depends on the sign, not the magnitude. Check the inverse on
    ! fresh input too: two transforms with cancelling mistakes are not an oracle.
    magnitude = merge(2, 1, icase == size(cases))
    call checked_transform(p, -magnitude, x, forward)
    call checked_transform(p, +magnitude, x, back)
    call checked_transform(p, +magnitude, forward, back)
    do stick = 1, p%nsl
       do k = 0, p%ldz-1
          i = (stick-1)*p%ldz + k+1
          ref = x(i)
          if (k >= p%nz) ref = ref / real(p%nz, dp)  ! padding scaled only on forward
          call check(p, magnitude, 'roundtrip', i, back(i), ref, atol)
       end do
    end do
  end subroutine exercise

  subroutine checked_transform(p, isign, src, cout)
    type(layout), intent(in) :: p
    integer, intent(in) :: isign
    complex(dp), intent(in) :: src(:)
    complex(dp), intent(out) :: cout(:)
    complex(dp) :: c(size(src)), cout_before(size(cout)), raw
    real(dp) :: scale
    integer :: i, base, stick, k

    ncalls = ncalls + 1
    c = src
    do i = 1, size(cout)
       cout_before(i) = cmplx(-128-i, 64+i+ncalls, kind=dp)
    end do
    cout = cout_before
    call cft_1z(c, p%nsl, p%nz, p%ldz, isign, cout)

    scale = 1.0_dp
    if (isign < 0) scale = 1.0_dp / real(p%nz, dp)
    do stick = 1, p%nsl
       base = (stick-1)*p%ldz
       do k = 0, p%nz-1
          i = base+k+1
          raw = dft_bin(src(base+1:base+p%nz), k, isign)
          call check(p, isign, 'c/active', i, c(i), raw, atol)
          call check(p, isign, 'cout/active', i, cout(i), raw*scale, atol)
       end do
       do i = base+p%nz+1, base+p%ldz
          call check(p, isign, 'c/padding', i, c(i), src(i), 0.0_dp)
          call check(p, isign, 'cout/padding', i, cout(i), src(i)*scale, merge(atol, 0.0_dp, isign < 0))
       end do
    end do
    do i = p%nsl*p%ldz+1, size(c)
       call check(p, isign, 'c/tail', i, c(i), src(i), 0.0_dp)
    end do
    do i = p%nsl*p%ldz+1, size(cout)
       call check(p, isign, 'cout/tail', i, cout(i), cout_before(i), 0.0_dp)
    end do
  end subroutine checked_transform

  pure function dft_bin(stick, k, isign) result(z)
    complex(dp), intent(in) :: stick(:)
    integer, intent(in) :: k, isign
    complex(dp) :: z
    real(dp), parameter :: twopi = 2.0_dp*acos(-1.0_dp)
    real(dp) :: theta
    integer :: j

    ! Direct DFT of one nz-element sequence, no FFT library or padding in the sum.
    z = (0.0_dp, 0.0_dp)
    do j = 0, size(stick)-1
       theta = sign(twopi, real(isign, dp))*real(j*k, dp)/real(size(stick), dp)
       z = z + stick(j+1)*cmplx(cos(theta), sin(theta), kind=dp)
    end do
  end function dft_bin

  subroutine check(p, isign, field, i, actual, expected, limit)
    type(layout), intent(in) :: p
    integer, intent(in) :: isign, i
    character(*), intent(in) :: field
    complex(dp), intent(in) :: actual, expected
    real(dp), intent(in) :: limit
    real(dp) :: err

    err = abs(actual-expected)
    if (.not. (err <= limit)) then  ! reject NaN as well as large differences
       write(error_unit,'(3A,6(A,I0))') 'FAIL cft_1z backend_mode=', trim(mode), ' field='//field, &
            ' case=', icase, ' nz=', p%nz, ' nsl=', p%nsl, ' ldz=', p%ldz, ' isign=', isign, ' index=', i
       write(error_unit,'(A,2(1X,ES23.15),A,2(1X,ES23.15),A,ES10.4)') &
            '  actual (re,im):', real(actual, dp), aimag(actual), '  expected:', real(expected, dp), aimag(expected), &
            '  abs_tol=', limit
       error stop 1
    end if
    nchecks = nchecks + 1
    max_abs_error = max(max_abs_error, err)
  end subroutine check
end program fft_dcu_sticks_test
