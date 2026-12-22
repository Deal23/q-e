! SPDX-License-Identifier: GPL-2.0-only
! Whole-box smooth-grid operators for a Gamma perturbation in a complex-k basis.
MODULE dcu_grid_iface
  USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_double, c_double_complex
  USE kinds, ONLY : DP
  USE fft_base, ONLY : dffts
  USE qpoint, ONLY : ikks, ikqs
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: try_dcu_dpot, try_dcu_drho

  INTERFACE
     FUNCTION dpot(nx, ny, nz, lda, n, bands, map, psi, dv, out) &
          BIND(C, NAME='qe_dcu_dpot_gamma') RESULT(rc)
       IMPORT :: c_int, c_double_complex
       INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, bands
       INTEGER(c_int), INTENT(IN) :: map(*)
       COMPLEX(c_double_complex), INTENT(IN) :: psi(lda,*), dv(*)
       COMPLEX(c_double_complex), INTENT(OUT) :: out(lda,*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION drho(nx, ny, nz, lda, n, bands, map, psi, dx, w, rho) &
          BIND(C, NAME='qe_dcu_drho_gamma') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, bands
       INTEGER(c_int), INTENT(IN) :: map(*)
       COMPLEX(c_double_complex), INTENT(IN) :: psi(lda,*), dx(lda,*)
       REAL(c_double), VALUE :: w
       COMPLEX(c_double_complex), INTENT(INOUT) :: rho(*)
       INTEGER(c_int) :: rc
     END FUNCTION
  END INTERFACE

CONTAINS
  LOGICAL FUNCTION eligible(ik) RESULT(ok)
    USE control_lr, ONLY : lgamma
    USE control_flags, ONLY : gamma_only, use_gpu
    USE noncollin_module, ONLY : noncolin, npol
    INTEGER, INTENT(IN) :: ik
    INTEGER :: length, rc
    CHARACTER :: val

    ok = .FALSE.
    ! No mutable saved flag: independent threads may enter either operator.
    CALL get_environment_variable('QE_DCU_LR_GRID', val, length=length, status=rc)
    IF (rc /= 0 .OR. length /= 1 .OR. val /= '1') RETURN
    IF (use_gpu .OR. .NOT. lgamma .OR. gamma_only .OR. noncolin .OR. npol /= 1) RETURN
    IF (ikks(ik) /= ikqs(ik)) RETURN
    ! A distributed nl is stick-major, not a dense Fortran-order grid index.
    IF (dffts%lpara .OR. dffts%nproc /= 1 .OR. dffts%lgamma .OR. dffts%has_task_groups) RETURN
    IF (dffts%nr1 /= dffts%nr1x .OR. dffts%nr2 /= dffts%nr2x .OR. dffts%nr3 /= dffts%nr3x) RETURN
    IF (MIN(dffts%nr1,dffts%nr2,dffts%nr3,dffts%nnr) <= 0) RETURN
    IF (dffts%nr1 > dffts%nnr / dffts%nr2) RETURN
    IF (dffts%nr1*dffts%nr2 > dffts%nnr / dffts%nr3) RETURN
    ok = dffts%nr1*dffts%nr2*dffts%nr3 == dffts%nnr
  END FUNCTION

  SUBROUTINE make_map(ik, lda, map)
    USE klist, ONLY : ngk, igk_k
    INTEGER, INTENT(IN) :: ik, lda
    INTEGER(c_int), ALLOCATABLE, INTENT(OUT) :: map(:)
    INTEGER :: ikk, n, i, ig

    ikk = ikks(ik)
    n = ngk(ikk)
    IF (n < 0 .OR. n > MIN(lda, SIZE(igk_k,1), dffts%nnr)) CALL errore('dcu_grid','invalid PW count',1)
    IF (n == 0) RETURN
    ! Both operands have the same k+G list. Its contents may change even at
    ! the same address; use fresh one-based indices on every call.
    ALLOCATE(map(n))
    DO i = 1, n
       ig = igk_k(i,ikk)
       IF (ig < 1 .OR. ig > SIZE(dffts%nl)) CALL errore('dcu_grid','invalid G index',1)
       map(i) = dffts%nl(ig)
    END DO
  END SUBROUTINE

  LOGICAL FUNCTION try_dcu_dpot(ik, psi, dv, out) RESULT(done)
    USE lsda_mod, ONLY : current_spin
    INTEGER, INTENT(IN) :: ik
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:), dv(:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: out(:,:)
    INTEGER(c_int), ALLOCATABLE :: map(:)
    INTEGER(c_int) :: rc
    INTEGER :: lda, bands

    done = .FALSE.
    IF (.NOT. eligible(ik)) RETURN
    lda = SIZE(psi,1)
    bands = SIZE(psi,2)
    IF (bands == 0) RETURN
    IF (SIZE(out,1) /= lda .OR. SIZE(out,2) /= bands .OR. SIZE(dv,1) /= dffts%nnr .OR. &
        current_spin < 1 .OR. current_spin > SIZE(dv,2)) CALL errore('dcu_grid','invalid dpot shape/spin',1)
    CALL make_map(ik, lda, map)
    IF (.NOT. ALLOCATED(map)) RETURN
    rc = dpot(INT(dffts%nr1,c_int), INT(dffts%nr2,c_int), INT(dffts%nr3,c_int), INT(lda,c_int), &
              SIZE(map,kind=c_int), INT(bands,c_int), map, psi, dv(:,current_spin), out)
    IF (rc /= 0) CALL errore('dcu_grid','HIP dpot failed; no CPU replay',1)
    done = .TRUE.
  END FUNCTION

  LOGICAL FUNCTION try_dcu_drho(ik, first, last, psi, dx, w, rho) RESULT(done)
    INTEGER, INTENT(IN) :: ik, first, last
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:), dx(:,:)
    REAL(DP), INTENT(IN) :: w
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: rho(:)
    INTEGER(c_int), ALLOCATABLE :: map(:)
    INTEGER(c_int) :: rc
    INTEGER :: lda

    done = .FALSE.
    IF (.NOT. eligible(ik)) RETURN
    IF (first > last) RETURN  ! legal empty firstband range: don't form a slice
    IF (first < 1 .OR. last > MIN(SIZE(psi,2),SIZE(dx,2)) .OR. SIZE(rho) /= dffts%nnr) &
       CALL errore('dcu_grid','invalid density extent',1)
    lda = SIZE(dx,1)
    IF (SIZE(psi,1) /= lda) RETURN    ! the C ABI takes one common column pitch
    CALL make_map(ik, lda, map)
    IF (.NOT. ALLOCATED(map)) RETURN
    ! Full leading dimension, consecutive columns. Do NOT compact 1:n rows
    ! or offset only one operand for a two-chemical-potentials calculation.
    rc = drho(INT(dffts%nr1,c_int), INT(dffts%nr2,c_int), INT(dffts%nr3,c_int), INT(lda,c_int), &
              SIZE(map,kind=c_int), INT(last-first+1,c_int), map, psi(:,first:last), dx(:,first:last), w, rho)
    IF (rc /= 0) CALL errore('dcu_grid','HIP density update failed; no CPU replay',1)
    done = .TRUE.
  END FUNCTION
END MODULE dcu_grid_iface
