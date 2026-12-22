! SPDX-License-Identifier: GPL-2.0-only
! Whole-grid, complex-k Vloc on one visible HIP accelerator per FFT rank.
MODULE vloc_dcu_iface
  USE, INTRINSIC :: iso_c_binding, ONLY: c_int, c_double, c_double_complex, c_int64_t
  USE kinds, ONLY: dp
  USE fft_types, ONLY: fft_type_descriptor
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: try_dcu_vloc_k
  INTEGER(c_int64_t), PUBLIC, PROTECTED :: dcu_vloc_calls = 0_c_int64_t

  INTERFACE
     FUNCTION dcu_vloc(nx, ny, nz, lda, npw, bands, indices, psi, v, hpsi) &
          BIND(C, NAME='qe_dcu_vloc_k') RESULT(status)
       IMPORT :: c_double, c_double_complex, c_int
       INTEGER(c_int), VALUE :: nx, ny, nz, lda, npw, bands
       INTEGER(c_int), INTENT(IN) :: indices(*)
       COMPLEX(c_double_complex), INTENT(IN) :: psi(*)
       REAL(c_double), INTENT(IN) :: v(*)
       COMPLEX(c_double_complex), INTENT(INOUT) :: hpsi(*)
       INTEGER(c_int) :: status
     END FUNCTION
  END INTERFACE
CONTAINS
  LOGICAL FUNCTION try_dcu_vloc_k(d, lda, n, m, igk, psi, v, hpsi) RESULT(done)
    TYPE(fft_type_descriptor), INTENT(IN) :: d
    INTEGER, INTENT(IN) :: lda, n, m, igk(:)
    COMPLEX(dp), INTENT(IN) :: psi(lda,m)
    REAL(dp), INTENT(IN) :: v(d%nnr)
    COMPLEX(dp), INTENT(INOUT) :: hpsi(lda,m)
    INTEGER(c_int), ALLOCATABLE :: indices(:)
    INTEGER :: i, code, length
    INTEGER, SAVE :: active = -1
    CHARACTER :: val

    done = .FALSE.
    ! This flag is deliberately independent of QE's general accelerator mode.
    ! Default is CPU. Query once; all subsequent calls see the same selection.
    IF (active == -1) THEN
       CALL get_environment_variable('QE_DCU_VLOC', val, length=length, status=code)
       active = 0
       IF (code == 0 .AND. length == 1 .AND. val == '1') active = 1
    END IF
    IF (active == 0) RETURN
    ! nl is in stick-major (NOT dense Cartesian) order in a distributed FFT.
    IF (d%lpara .OR. d%nproc /= 1 .OR. d%lgamma .OR. d%has_task_groups) RETURN
    IF (d%nr1 /= d%nr1x .OR. d%nr2 /= d%nr2x .OR. d%nr3 /= d%nr3x) RETURN
    IF (MIN(d%nr1,d%nr2,d%nr3) < 1 .OR. &
        INT(d%nr1,c_int64_t)*d%nr2*d%nr3 /= d%nnr) RETURN
    IF (n == 0 .OR. m == 0) THEN
       done = .TRUE.
       RETURN
    END IF
    IF (n < 0 .OR. m < 0 .OR. n > lda .OR. n > SIZE(igk)) &
       CALL errore('try_dcu_vloc_k','invalid wavefunction size',1)
    ! Indices are one-based. The effective PW list changes with k, including in DFPT.
    ALLOCATE(indices(n))
    DO i = 1,n
       IF (igk(i) < 1 .OR. igk(i) > SIZE(d%nl)) CALL errore('try_dcu_vloc_k','invalid G index',1)
       indices(i) = d%nl(igk(i))
       IF (indices(i) < 1 .OR. indices(i) > d%nnr) CALL errore('try_dcu_vloc_k','invalid FFT index',1)
    END DO
    code = dcu_vloc(INT(d%nr1,c_int),INT(d%nr2,c_int),INT(d%nr3,c_int), &
                    INT(lda,c_int),INT(n,c_int),INT(m,c_int),indices,psi,v,hpsi)
    IF (code /= 0) CALL errore('try_dcu_vloc_k','HIP local-potential operator failed; no CPU replay',1)
    dcu_vloc_calls = dcu_vloc_calls + 1_c_int64_t
    done = .TRUE.
  END FUNCTION
END MODULE
