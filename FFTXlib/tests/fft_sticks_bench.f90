! Distributed under the GNU General Public License; see License in the QE root.
! A host wall-clock microbenchmark of cft_1z only. Does not measure a PH or MPI FFT.
program fft_sticks_bench
  use fft_scalar, only: cft_1z
  use fft_param, only: dp
  use iso_fortran_env, only: int64
  implicit none
  integer, parameter :: rounds=7, reps=64
  call bench(72,21,72)
  call bench(72,21,74)
  call bench(100,137,100)
contains
  subroutine bench(nz, nsl, ldz)
    integer, intent(in) :: nz, nsl, ldz
    complex(dp) :: x(ldz*nsl), tmp(ldz*nsl), original(ldz*nsl)
    integer :: round, i, j
    integer(int64) :: t0,t1,rate
    real(dp) :: us, samples(rounds), err, first_us
    original=(0.0_dp,0.0_dp)
    do j=1,nsl
       do i=1,nz
          original((j-1)*ldz+i)=cmplx(sin(real(3*i+j,dp)),cos(real(i-2*j,dp)),kind=dp)
       end do
    end do
    x=original
    call system_clock(t0, rate)
    if (rate<=0) error stop 'no wall clock'
    call cft_1z(x,nsl,nz,ldz,-1,tmp)
    call cft_1z(tmp,nsl,nz,ldz,+1,x)
    call system_clock(t1)
    first_us=real(t1-t0,dp)/real(rate,dp)*1.0e6_dp
    do round=1,rounds
       x=original
       call system_clock(t0)
       do i=1,reps
          call cft_1z(x,nsl,nz,ldz,-1,tmp)
          call cft_1z(tmp,nsl,nz,ldz,+1,x)
       end do
       call system_clock(t1)
       samples(round)=real(t1-t0,dp)/real(rate,dp)*1.0e6_dp/reps
       err=maxval(abs(x-original))
       if (.not.(err<=1.0e-10_dp)) error stop 'benchmark roundtrip differs'
    end do
    do i=2,rounds
       us=samples(i); j=i
       do while(j>1)
          if (samples(j-1)<=us) exit
          samples(j)=samples(j-1); j=j-1
       end do
       samples(j)=us
    end do
    write(*,'(3(A,I0),2(A,F12.3),A,ES10.3)') 'stick_pair nz=',nz,' nsl=',nsl,' ldz=',ldz, &
        ' first_us=',first_us,' warm_median_us=',samples((rounds+1)/2),' max_abs_err_last=',err
  end subroutine
end program
