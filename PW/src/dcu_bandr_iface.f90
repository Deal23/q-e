! SPDX-License-Identifier: GPL-2.0-only
! Smooth PW charge only. The caller retains its USPP, spin and MPI bookkeeping.
MODULE dcu_bandr_iface
  USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_int64_t, c_double, c_double_complex
  USE kinds, ONLY : DP
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: try_dcu_band_rho, try_dcu_band_rho_sequence
  PUBLIC :: begin_dcu_band_rho, step_dcu_band_rho, end_dcu_band_rho

  INTERFACE
     FUNCTION band_rho(nx, ny, nz, lda, npw, bands, map, psi, weights, rho) &
          BIND(C, NAME='qe_dcu_band_rho_k') RESULT(rc)
        IMPORT :: c_int, c_double, c_double_complex
        INTEGER(c_int), VALUE :: nx, ny, nz, lda, npw, bands
        INTEGER(c_int), INTENT(IN) :: map(*)
        COMPLEX(c_double_complex), INTENT(IN) :: psi(lda,*)
        REAL(c_double), INTENT(IN) :: weights(*)
        REAL(c_double), INTENT(INOUT) :: rho(*)
        INTEGER(c_int) :: rc
     END FUNCTION

     FUNCTION band_rho_begin(nx, ny, nz, nks, spin, rho, token) &
          BIND(C, NAME='qe_dcu_band_rho_begin') RESULT(rc)
        IMPORT :: c_int, c_int64_t, c_double
        INTEGER(c_int), VALUE :: nx, ny, nz, nks, spin
        REAL(c_double), INTENT(IN) :: rho(*)
        INTEGER(c_int64_t), INTENT(INOUT) :: token
        INTEGER(c_int) :: rc
     END FUNCTION

     FUNCTION band_rho_step(token, ik, nx, ny, nz, spin, lda, npw, bands, map, psi, weights) &
          BIND(C, NAME='qe_dcu_band_rho_step') RESULT(rc)
        IMPORT :: c_int, c_int64_t, c_double, c_double_complex
        INTEGER(c_int64_t), VALUE :: token
        INTEGER(c_int), VALUE :: ik, nx, ny, nz, spin, lda, npw, bands
        INTEGER(c_int), INTENT(IN) :: map(*)
        COMPLEX(c_double_complex), INTENT(IN) :: psi(lda,*)
        REAL(c_double), INTENT(IN) :: weights(*)
        INTEGER(c_int) :: rc
     END FUNCTION

     FUNCTION band_rho_end(token) BIND(C, NAME='qe_dcu_band_rho_end') RESULT(rc)
        IMPORT :: c_int, c_int64_t
        INTEGER(c_int64_t), VALUE :: token
        INTEGER(c_int) :: rc
     END FUNCTION
  END INTERFACE

CONTAINS
  !-----------------------------------------------------------------------
  FUNCTION prepare_band_rho(ik, first, last, psi, rho, map, weights) RESULT(ready)
  !-----------------------------------------------------------------------
  ! Common R4 eligibility and input construction for standalone and sequence
  ! wrappers. In particular these checks prove singleton whole-grid FFT scope;
  ! the C API cannot infer that property from host pointers.
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
  USE fft_base, ONLY : d => dffts
  USE cell_base, ONLY : omega
  USE control_flags, ONLY : use_gpu, gamma_only, sic, lxdm, tqr, tq_smoothing, tbeta_smoothing
  USE noncollin_module, ONLY : noncolin, npol, nspin_mag, lspinorb, i_cons
  USE lsda_mod, ONLY : nspin, current_spin
  USE paw_variables, ONLY : okpaw
  USE xc_lib, ONLY : xclib_dft_is
  USE ldaU, ONLY : lda_plus_u
  USE add_dmft_occ, ONLY : dmft
  USE realus, ONLY : real_space
  USE two_chem, ONLY : twochem
  USE gcscf_module, ONLY : lgcscf
  USE extfield, ONLY : dipfield
  USE klist, ONLY : ngk, igk_k
  USE wvfct, ONLY : npwx, wg
#if defined(__OSCDFT)
  USE plugin_flags, ONLY : use_oscdft
#endif
  LOGICAL :: ready
  INTEGER, INTENT(IN) :: ik, first, last
  COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:)
  REAL(DP), CONTIGUOUS, INTENT(IN) :: rho(:,:)
  INTEGER(c_int), ALLOCATABLE, INTENT(OUT) :: map(:)
  REAL(c_double), ALLOCATABLE, INTENT(OUT) :: weights(:)
  INTEGER :: i, ig, n, length, status
  CHARACTER :: val

  ready = .FALSE.
#if defined(_OPENACC) || defined(__CUDA) || defined(__OPENMP_GPU)
  RETURN  ! Host inputs must be authoritative (including the accumulating rho).
#endif
  CALL get_environment_variable('QE_DCU_BAND_RHO', val, length=length, status=status)
  IF (status /= 0 .OR. length /= 1 .OR. val /= '1') RETURN
  IF (use_gpu .OR. gamma_only .OR. noncolin .OR. lspinorb .OR. npol /= 1 .OR. i_cons /= 0) RETURN
  IF (nspin < 1 .OR. nspin > 2 .OR. nspin_mag /= nspin .OR. current_spin < 1 .OR. current_spin > nspin) RETURN
  IF (sic .OR. dmft .OR. lxdm .OR. lda_plus_u .OR. okpaw .OR. twochem .OR. lgcscf .OR. dipfield) RETURN
  IF (xclib_dft_is('meta') .OR. xclib_dft_is('hybrid')) RETURN
  IF (real_space .OR. tqr .OR. tq_smoothing .OR. tbeta_smoothing) RETURN
#if defined(__OSCDFT)
  IF (use_oscdft) RETURN
#endif
  ! Parallel nl is stick-major, not a dense Cartesian box. Independent k
  ! pools/band groups are OK: take only this rank's k point and band slice.
  IF (d%lgamma .OR. d%lpara .OR. d%has_task_groups .OR. d%nproc /= 1) RETURN
  IF (d%nproc2 /= 1 .OR. d%nproc3 /= 1 .OR. d%my_nr2p /= d%nr2 .OR. d%my_nr3p /= d%nr3) RETURN
  IF (d%my_i0r2p /= 0 .OR. d%my_i0r3p /= 0) RETURN
  IF (d%nr1 /= d%nr1x .OR. d%nr2 /= d%nr2x .OR. d%nr3 /= d%nr3x) RETURN
  IF (MIN(d%nr1,d%nr2,d%nr3,d%nnr) <= 0 .OR. .NOT. ALLOCATED(d%nl)) RETURN
  IF (d%nr1 > d%nnr / d%nr2) RETURN
  IF (d%nr1*d%nr2 > d%nnr / d%nr3) RETURN
  IF (d%nr1*d%nr2*d%nr3 /= d%nnr) RETURN

  IF (.NOT. ALLOCATED(ngk) .OR. .NOT. ALLOCATED(igk_k) .OR. .NOT. ALLOCATED(wg)) RETURN
  IF (ik < 1 .OR. ik > MIN(SIZE(ngk),SIZE(igk_k,2),SIZE(wg,2))) RETURN
  IF (first > last .OR. first < 1 .OR. last > MIN(SIZE(psi,2),SIZE(wg,1))) RETURN
  n = ngk(ik)
  IF (n <= 0 .OR. n > MIN(npwx,SIZE(igk_k,1),d%nnr) .OR. SIZE(psi,1) /= npwx) RETURN
  IF (SIZE(rho,1) < d%nnr .OR. SIZE(rho,2) < current_spin .OR. .NOT. ieee_is_finite(omega) .OR. omega <= 0.0_DP) RETURN

  ALLOCATE(map(n), weights(last-first+1))
  DO i = 1,n
     ig = igk_k(i,ik)
     IF (ig < 1 .OR. ig > SIZE(d%nl)) THEN
        DEALLOCATE(map, weights)
        RETURN
     END IF
     map(i) = d%nl(ig)
  END DO
  weights = wg(first:last,ik) / omega
  ready = .TRUE.
END FUNCTION prepare_band_rho

  !-----------------------------------------------------------------------
  LOGICAL FUNCTION try_dcu_band_rho(ik, first, last, psi, rho) RESULT(done)
  !-----------------------------------------------------------------------
  ! Legacy standalone behavior retained for existing callers/checkers.
  USE fft_base, ONLY : d => dffts
  USE wvfct, ONLY : npwx
  USE lsda_mod, ONLY : current_spin
  INTEGER, INTENT(IN) :: ik, first, last
  COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:)
  REAL(DP), CONTIGUOUS, INTENT(INOUT) :: rho(:,:)
  INTEGER(c_int), ALLOCATABLE :: map(:)
  REAL(c_double), ALLOCATABLE :: weights(:)
  INTEGER :: n, status
  INTEGER(c_int) :: rc
  LOGICAL :: ready

  done = .FALSE.
  ready = prepare_band_rho(ik, first, last, psi, rho, map, weights)
  IF (.NOT. ready) RETURN
  n = SIZE(map)
  ! Keep the full host pitch (npwx). Pass exactly the smooth prefix, NOT
  ! the dense USPP FFT size or both spin channels. Neither input is cached.
  rc = band_rho(INT(d%nr1,c_int), INT(d%nr2,c_int), INT(d%nr3,c_int), INT(npwx,c_int), &
                INT(n,c_int), SIZE(weights,kind=c_int), map, psi(:,first:last), weights, rho(1:d%nnr,current_spin))
  DEALLOCATE(map, weights)
  IF (rc == -1_c_int) RETURN
  IF (rc /= 0) CALL errore('try_dcu_band_rho','HIP smooth charge update failed; no CPU replay',1)
  done = .TRUE.
END FUNCTION try_dcu_band_rho

  !-----------------------------------------------------------------------
  FUNCTION begin_dcu_band_rho(nx, ny, nz, nks, spin, rho, token) RESULT(rc)
  !-----------------------------------------------------------------------
  INTEGER(c_int), INTENT(IN) :: nx, ny, nz, nks, spin
  REAL(c_double), CONTIGUOUS, INTENT(IN) :: rho(:)
  INTEGER(c_int64_t), INTENT(INOUT) :: token
  INTEGER(c_int) :: rc
  rc = band_rho_begin(nx, ny, nz, nks, spin, rho, token)
END FUNCTION begin_dcu_band_rho

  !-----------------------------------------------------------------------
  FUNCTION step_dcu_band_rho(token, ik, nx, ny, nz, spin, lda, npw, map, psi, weights) RESULT(rc)
  !-----------------------------------------------------------------------
  INTEGER(c_int64_t), INTENT(IN) :: token
  INTEGER(c_int), INTENT(IN) :: ik, nx, ny, nz, spin, lda, npw
  INTEGER(c_int), INTENT(IN) :: map(:)
  COMPLEX(c_double_complex), INTENT(IN) :: psi(:,:)
  REAL(c_double), INTENT(IN) :: weights(:)
  INTEGER(c_int) :: rc
  rc = band_rho_step(token, ik, nx, ny, nz, spin, lda, npw, SIZE(weights,kind=c_int), &
                     map, psi, weights)
END FUNCTION step_dcu_band_rho

  !-----------------------------------------------------------------------
  FUNCTION end_dcu_band_rho(token) RESULT(rc)
  !-----------------------------------------------------------------------
  INTEGER(c_int64_t), INTENT(IN) :: token
  INTEGER(c_int) :: rc
  rc = band_rho_end(token)
END FUNCTION end_dcu_band_rho

  !-----------------------------------------------------------------------
  LOGICAL FUNCTION try_dcu_band_rho_sequence(ik, first, last, psi, rho, token, &
       sequence_active, sequence_disabled, host_authoritative) RESULT(done)
  !-----------------------------------------------------------------------
  ! Ordered begin/step/end policy used by sum_band. A decline after any device
  ! work has already published the completed prefix in C; stock QE then handles
  ! the current and later k and the sequence is never re-enabled in this call.
  USE fft_base, ONLY : d => dffts
  USE klist, ONLY : nks
  USE lsda_mod, ONLY : current_spin
  USE wvfct, ONLY : npwx
  INTEGER, INTENT(IN) :: ik, first, last
  COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:)
  REAL(DP), CONTIGUOUS, INTENT(INOUT) :: rho(:,:)
  INTEGER(c_int64_t), INTENT(INOUT) :: token
  LOGICAL, INTENT(INOUT) :: sequence_active, sequence_disabled
  LOGICAL, INTENT(OUT) :: host_authoritative
  INTEGER(c_int), ALLOCATABLE :: map(:)
  REAL(c_double), ALLOCATABLE :: weights(:)
  INTEGER :: n
  INTEGER(c_int) :: rc
  LOGICAL :: ready

  done = .FALSE.
  host_authoritative = .FALSE.
  IF (sequence_disabled) RETURN
  ready = prepare_band_rho(ik, first, last, psi, rho, map, weights)
  IF (.NOT. ready) THEN
     IF (sequence_active) THEN
        ! End is deliberately used as the controlled incomplete-sequence
        ! publish/close operation before the legacy current-k path.
        rc = end_dcu_band_rho(token)
        sequence_active = .FALSE.
        sequence_disabled = .TRUE.
        IF (rc /= -1_c_int) CALL errore('try_dcu_band_rho_sequence', &
             'HIP resident incomplete publish/close failed; no CPU replay',1)
     END IF
     RETURN
  END IF
  n = SIZE(map)
  IF (.NOT. sequence_active) THEN
     IF (ik /= 1) RETURN
     rc = begin_dcu_band_rho(INT(d%nr1,c_int), INT(d%nr2,c_int), INT(d%nr3,c_int), &
          INT(nks,c_int), INT(current_spin,c_int), rho(1:d%nnr,current_spin), token)
     IF (rc < 0) THEN
        sequence_disabled = .TRUE.
        DEALLOCATE(map, weights)
        RETURN
     END IF
     IF (rc /= 0) CALL errore('try_dcu_band_rho_sequence', &
          'HIP resident begin failed; no CPU fallback',1)
     sequence_active = .TRUE.
  END IF
  rc = step_dcu_band_rho(token, INT(ik,c_int), INT(d%nr1,c_int), INT(d%nr2,c_int), &
       INT(d%nr3,c_int), INT(current_spin,c_int), INT(npwx,c_int), INT(n,c_int), map, &
       psi(:,first:last), weights)
  DEALLOCATE(map, weights)
  IF (rc < 0) THEN
     ! C has published the prefix, fenced and invalidated the token.
     sequence_active = .FALSE.
     sequence_disabled = .TRUE.
     RETURN
  END IF
  IF (rc /= 0) CALL errore('try_dcu_band_rho_sequence', &
       'HIP resident step failed; no CPU replay',1)
  done = .TRUE.
  IF (ik == nks) THEN
     rc = end_dcu_band_rho(token)
     sequence_active = .FALSE.
     ! This k was already accumulated and published. Any nonzero result is a
     ! fatal protocol/backend error, never permission to replay the final k.
     IF (rc /= 0) CALL errore('try_dcu_band_rho_sequence', &
          'HIP resident final publish failed; no CPU replay',1)
     host_authoritative = .TRUE.
  END IF
END FUNCTION try_dcu_band_rho_sequence
END MODULE dcu_bandr_iface
