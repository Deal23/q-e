!
! Distributed under the GNU General Public License; see License in the QE root.
!
MODULE fft_scalar_dcu_sticks
  USE fft_param, ONLY : DP
  USE iso_c_binding, ONLY : c_int, c_int64_t, c_double_complex, c_ptr, c_loc
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cft_1z

  INTERFACE
     FUNCTION qe_dcu_fft_z(host, nsl, nz, ldz, isign) BIND(C) RESULT(status)
       IMPORT c_ptr, c_int
       TYPE(c_ptr), VALUE :: host
       INTEGER(c_int), VALUE :: nsl, nz, ldz, isign
       INTEGER(c_int) :: status
     END FUNCTION
  END INTERFACE

CONTAINS

  SUBROUTINE cft_1z(c, nsl, nz, ldz, isign, cout)
    !! Host-staged DP complex stick transforms. Preserve the internal FFTW
    !! backend's work array, leading dimension and sign/normalization contract.
    INTEGER, INTENT(IN) :: nsl, nz, ldz, isign
    COMPLEX(DP), TARGET :: c(:)
    COMPLEX(DP) :: cout(:)
    COMPLEX(DP), ALLOCATABLE, TARGET :: packed(:)
    INTEGER(c_int64_t) :: n
    INTEGER(c_int) :: status, direction
    INTEGER :: ierr
    CHARACTER(*), PARAMETER :: where = 'cft_1z/hipFFT'

#if defined(__FFT_OPENMP_TASKS)
#error QE_DCU_FFT_STICKS does not implement the separate in_place task interface
#endif
    IF (nsl < 0) CALL fftx_error__(where, 'negative batch size', 1)
    IF (nz <= 0 .OR. ldz < nz) CALL fftx_error__(where, 'invalid length or leading dimension', 1)
    IF (nsl == 0 .OR. isign == 0) RETURN
    IF (DP /= c_double_complex .OR. MAX(nsl,ldz) > HUGE(0_c_int)) &
         CALL fftx_error__(where, 'unsupported real kind or hipFFT dimension', 1)
    n = INT(nsl,c_int64_t) * INT(ldz,c_int64_t)
    IF (n > SIZE(c,KIND=c_int64_t) .OR. n > SIZE(cout,KIND=c_int64_t)) &
         CALL fftx_error__(where, 'host array too small', 1)
    direction = MERGE(-1_c_int,1_c_int,isign < 0)
#if defined(__FFT_CLOCKS)
    CALL start_clock('cft_1z')
#endif
    IF (IS_CONTIGUOUS(c)) THEN
       status = qe_dcu_fft_z(C_LOC(c(1)), INT(nsl,c_int), INT(nz,c_int), INT(ldz,c_int), direction)
    ELSE
       ! Assumed-shape sections may have a non-unit Fortran stride. Never
       ! reinterpret such a section as contiguous memory on the C side.
       ALLOCATE(packed(n), STAT=ierr)
       IF (ierr /= 0) CALL fftx_error__(where, 'host packing allocation failed', 1)
       packed(:) = c(1:n)
       status = qe_dcu_fft_z(C_LOC(packed(1)), INT(nsl,c_int), INT(nz,c_int), INT(ldz,c_int), direction)
       IF (status == 0) c(1:n) = packed(:)
    END IF
    IF (status /= 0) CALL fftx_error__(where, 'HIP backend failure (see stderr); no CPU fallback', 1)
    IF (isign < 0) THEN
       cout(1:n) = c(1:n) * (1.0_DP / REAL(nz,DP))
    ELSE
       cout(1:n) = c(1:n)
    END IF
#if defined(__FFT_CLOCKS)
    CALL stop_clock('cft_1z')
#endif
  END SUBROUTINE cft_1z
END MODULE fft_scalar_dcu_sticks
