! SPDX-License-Identifier: GPL-2.0-only
! Whole-box smooth-grid operators for a Gamma perturbation in a complex-k basis.
MODULE dcu_grid_iface
  USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_ptr, c_loc, c_double, c_double_complex
  USE kinds, ONLY : DP
  USE fft_base, ONLY : dffts
  USE qpoint, ONLY : ikks, ikqs
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: try_dcu_dpot, try_dcu_dpot_local, try_dcu_drho, try_dcu_symdvscf, try_dcu_dgradcorr, try_dcu_d2ion_g, &
            try_dcu_dvanqq_pair, try_dcu_dvanqq_batch, try_dcu_newdq, try_dcu_lr_addusddens, &
            try_dcu_dvlocall, try_dcu_drho_begin, try_dcu_drho_step, try_dcu_drho_end, &
             try_dcu_drho_pending
  EXTERNAL :: rotate_grid_point

  TYPE :: sym_cache_type
     INTEGER(c_int), ALLOCATABLE :: map(:,:)
     INTEGER, ALLOCATABLE :: key_s(:,:,:), key_ftau(:,:)
     INTEGER :: key_nr1=0, key_nr2=0, key_nr3=0
     INTEGER :: key_nr1x=0, key_nr2x=0, key_nr3x=0, key_nsym=0
     INTEGER :: generation=0
     LOGICAL :: valid=.FALSE.
  END TYPE sym_cache_type
  TYPE(sym_cache_type), SAVE, TARGET :: sym_cache(2)
  INTEGER, SAVE :: sym_generation=0, sym_next=1
  LOGICAL, SAVE :: drho_sequence_active=.FALSE.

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
     FUNCTION dvlocall_batch(nr1, nr2, nr3, nnr, ngms, ngm, nat, ntyp, nmodes, &
          nl, ityp, g, xq, vlocq, phase, fact, u, active, out) &
          BIND(C, NAME='qe_dcu_dvlocall_batch') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: nr1, nr2, nr3, nnr, ngms, ngm, nat, ntyp, nmodes
       INTEGER(c_int), INTENT(IN) :: nl(*), ityp(*), active(*)
       REAL(c_double), INTENT(IN) :: g(*), xq(*), vlocq(*)
       COMPLEX(c_double_complex), INTENT(IN) :: phase(*), fact(*), u(*)
       COMPLEX(c_double_complex), INTENT(INOUT) :: out(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION drho_begin(nx, ny, nz, fields, zero, rho) &
          BIND(C, NAME='qe_dcu_drho_begin') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double_complex
       INTEGER(c_int), VALUE :: nx, ny, nz, fields, zero
       TYPE(c_ptr), VALUE :: rho
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION drho_step(nx, ny, nz, lda, n, bands, map, psi, dx, w, field) &
          BIND(C, NAME='qe_dcu_drho_step') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, bands, field
       INTEGER(c_int), INTENT(IN) :: map(*)
       COMPLEX(c_double_complex), INTENT(IN) :: psi(lda,*), dx(lda,*)
       REAL(c_double), VALUE :: w
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION drho_end(rho) BIND(C, NAME='qe_dcu_drho_end') RESULT(rc)
       IMPORT :: c_int, c_ptr
       TYPE(c_ptr), VALUE :: rho
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION dvlocall_contract(nr1, nr2, nr3, nnr, ngms, ngm, nat, ntyp, nmodes, &
          nl, ityp, g, xq, vlocq, phase, fact, u, active, omega, out) &
          BIND(C, NAME='qe_dcu_dvlocall_contract') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: nr1, nr2, nr3, nnr, ngms, ngm, nat, ntyp, nmodes
       INTEGER(c_int), INTENT(IN) :: nl(*), ityp(*), active(*)
       REAL(c_double), INTENT(IN) :: g(*), xq(*), vlocq(*)
       COMPLEX(c_double_complex), INTENT(IN) :: phase(*), fact(*), u(*)
       REAL(c_double), VALUE :: omega
       COMPLEX(c_double_complex), INTENT(INOUT) :: out(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION symdvscf(generation, nr1, nr2, nr3, nr1x, nr2x, nr3x, npert, nsym, &
                      map, dv, out, t_rev, upert) &
          BIND(C, NAME='qe_dcu_symdvscf') RESULT(rc)
       IMPORT :: c_int, c_double_complex
       INTEGER(c_int), VALUE :: generation, nr1, nr2, nr3, nr1x, nr2x, nr3x, npert, nsym
       INTEGER(c_int), INTENT(IN) :: map(*), t_rev(*)
       COMPLEX(c_double_complex), INTENT(IN) :: dv(*), upert(*)
       COMPLEX(c_double_complex), INTENT(OUT) :: out(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION d2ion_g(ntyp, nat, nat_l, ngm, nmodes, atomo_l, ityp, tau, g, q, zv, fac, facq, tpi, dy3) &
          BIND(C, NAME='qe_dcu_d2ion_g') RESULT(rc)
     IMPORT :: c_int, c_ptr, c_double, c_double_complex
     INTEGER(c_int), VALUE :: ntyp, nat, nat_l, ngm, nmodes
     REAL(c_double), VALUE :: tpi
     TYPE(c_ptr), VALUE :: atomo_l
     INTEGER(c_int), INTENT(IN), TARGET :: ityp(*)
     REAL(c_double), INTENT(IN), TARGET :: tau(*), g(*), q(*), zv(*), fac(*), facq(*)
     COMPLEX(c_double_complex), INTENT(INOUT), TARGET :: dy3(*)
     INTEGER(c_int) :: rc
     END FUNCTION d2ion_g
     FUNCTION dgradcorr(nr1, nr2, nr3, ngm, nnr, lgamma, tpiba, &
          rho, grho, dvxc_rr, dvxc_sr, dvxc_ss, dvxc_s, g, xq, map, nlm, drho, dv) &
          BIND(C, NAME='qe_dcu_dgradcorr') RESULT(rc)
      IMPORT :: c_int, c_double, c_double_complex
      INTEGER(c_int), VALUE :: nr1, nr2, nr3, ngm, nnr, lgamma
      REAL(c_double), VALUE :: tpiba
      REAL(c_double), INTENT(IN) :: rho(*), grho(*), dvxc_rr(*), dvxc_sr(*), dvxc_ss(*), dvxc_s(*), g(*), xq(*)
      INTEGER(c_int), INTENT(IN) :: map(*), nlm(*)
      COMPLEX(c_double_complex), INTENT(IN) :: drho(*)
      COMPLEX(c_double_complex), INTENT(INOUT) :: dv(*)
      INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION dvanqq_batch(ngm, nat, npair, nterm, nr, ncol, ny, first, count, ntb_nat, refresh, &
          omega, dq, qmod, ylm, rad, rowptr, harm, col, cr, ci, nb_list, phase, sk, veffg, g, xq, z9a, z9b) &
          BIND(C, NAME='qe_dcu_dvanqq_batch') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: ngm, nat, npair, nterm, nr, ncol, ny, first, count, ntb_nat, refresh
       REAL(c_double), VALUE :: omega, dq
       REAL(c_double), INTENT(IN) :: qmod(*), ylm(*), rad(*), cr(*), ci(*), g(*), xq(*)
       INTEGER(c_int), INTENT(IN) :: rowptr(*), harm(*), col(*), nb_list(*)
       COMPLEX(c_double_complex), INTENT(IN) :: phase(*), sk(*), veffg(*)
       COMPLEX(c_double_complex), INTENT(OUT) :: z9a(*), z9b(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION newdq(generation, ngm, nat, nentries, npert, nspin, ityp, nt_map, ijh_map, qgm, sk, aux, omega, out) &
          BIND(C, NAME='qe_dcu_newdq') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: generation, ngm, nat, nentries, npert, nspin
       INTEGER(c_int), INTENT(IN) :: ityp(*), nt_map(*), ijh_map(*)
       COMPLEX(c_double_complex), INTENT(IN) :: qgm(*), sk(*), aux(*)
       REAL(c_double), VALUE :: omega
       COMPLEX(c_double_complex), INTENT(OUT) :: out(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION lr_addusddens(generation, ngm, nat, nentries, nij, npert, nspin, nnr, nr1, nr2, nr3, &
          ityp, nt_map, ijh_map, qgm, sk, dbecsum, map, drhop) &
          BIND(C, NAME='qe_dcu_lr_addusddens') RESULT(rc)
       IMPORT :: c_int, c_double_complex
       INTEGER(c_int), VALUE :: generation, ngm, nat, nentries, nij, npert, nspin, nnr, nr1, nr2, nr3
       INTEGER(c_int), INTENT(IN) :: ityp(*), nt_map(*), ijh_map(*), map(*)
       COMPLEX(c_double_complex), INTENT(IN) :: qgm(*), sk(*), dbecsum(*)
       COMPLEX(c_double_complex), INTENT(INOUT) :: drhop(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION dvanqq_pair(ngm, nat, ntb_nat, nb_list, qgm, phase, sk, veffg, g, xq, z9a, z9b) &
          BIND(C, NAME='qe_dcu_dvanqq_pair') RESULT(rc)
       IMPORT :: c_int, c_double, c_double_complex
       INTEGER(c_int), VALUE :: ngm, nat, ntb_nat
       INTEGER(c_int), INTENT(IN) :: nb_list(*)
       COMPLEX(c_double_complex), INTENT(IN) :: qgm(*), phase(*), sk(*), veffg(*)
       REAL(c_double), INTENT(IN) :: g(*), xq(*)
       COMPLEX(c_double_complex), INTENT(OUT) :: z9a(*), z9b(*)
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

  LOGICAL FUNCTION try_dcu_dpot_local(ik, psi, dv, out) RESULT(done)
    USE lsda_mod, ONLY : current_spin
    INTEGER, INTENT(IN) :: ik
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:), dv(:)
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: out(:,:)
    INTEGER(c_int), ALLOCATABLE :: map(:)
    INTEGER(c_int) :: rc
    INTEGER :: lda, bands
    done=.FALSE.
    IF (.NOT. eligible(ik)) RETURN
    lda=SIZE(psi,1); bands=SIZE(psi,2)
    IF (bands == 0) RETURN
    IF (SIZE(out,1) /= lda .OR. SIZE(out,2) /= bands .OR. SIZE(dv) /= dffts%nnr .OR. &
        current_spin /= 1) CALL errore('dcu_grid','invalid local dpot shape/spin',1)
    CALL make_map(ik,lda,map)
    IF (.NOT. ALLOCATED(map)) RETURN
    rc=dpot(INT(dffts%nr1,c_int),INT(dffts%nr2,c_int),INT(dffts%nr3,c_int),INT(lda,c_int), &
         SIZE(map,kind=c_int),INT(bands,c_int),map,psi,dv,out)
    IF (rc /= 0) CALL errore('dcu_grid','HIP local dpot failed; no CPU replay',1)
    done=.TRUE.
  END FUNCTION try_dcu_dpot_local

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

  LOGICAL FUNCTION try_dcu_dvlocall(lmultipole, u, dvlocall, wdyn) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE noncollin_module, ONLY : noncolin, nspin_lsda
    USE ions_base, ONLY : nat, ityp
    USE cell_base, ONLY : tpiba, omega
    USE gvecs, ONLY : ngms
    USE gvect, ONLY : ngm, mill, g, eigts1, eigts2, eigts3
    USE eqv, ONLY : vlocq
    USE qpoint, ONLY : xq, eigqts
    LOGICAL, INTENT(IN) :: lmultipole
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: u(:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: dvlocall(:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT), OPTIONAL :: wdyn(:,:)
    COMPLEX(DP), ALLOCATABLE :: phase(:,:), fact(:)
    INTEGER(c_int), ALLOCATABLE :: active(:,:)
    INTEGER(c_int) :: rc
    INTEGER :: length, status, na, ig, mu, nmodes, stat
    LOGICAL :: strict
    CHARACTER :: val
    done=.FALSE.
    CALL get_environment_variable('QE_DCU_DVLOCALL',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_DVLOCALL_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_DVLOCALL_STRICT=1 but QE_DCU_DVLOCALL is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_DVLOCALL_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    nmodes=3*nat
    IF (use_gpu .OR. noncolin .OR. lmultipole .OR. nspin_lsda < 1 .OR. nmodes < 1 .OR. &
        ngms < 1 .OR. ngms > ngm .OR. nat < 1 .OR. dffts%lpara .OR. dffts%nproc /= 1 .OR. &
        dffts%lgamma .OR. dffts%has_task_groups .OR. dffts%nr1 /= dffts%nr1x .OR. &
        dffts%nr2 /= dffts%nr2x .OR. dffts%nr3 /= dffts%nr3x .OR. &
        MIN(dffts%nr1,dffts%nr2,dffts%nr3,dffts%nnr) <= 0) THEN
       IF (strict) CALL errore('dcu_grid','strict dvlocall DCU path unsupported; no CPU fallback',1)
       RETURN
    END IF
    IF (dffts%nr1 > dffts%nnr/dffts%nr2 .OR. dffts%nr1*dffts%nr2 > dffts%nnr/dffts%nr3 .OR. &
        dffts%nr1*dffts%nr2*dffts%nr3 /= dffts%nnr) THEN
       IF (strict) CALL errore('dcu_grid','strict dvlocall requires an unpadded FFT box',1)
       RETURN
    END IF
    IF (SIZE(dvlocall,1) /= dffts%nnr .OR. SIZE(dvlocall,2) /= nmodes .OR. &
        SIZE(u,1) /= nmodes .OR. SIZE(u,2) < nmodes .OR. SIZE(vlocq,1) /= ngm .OR. &
        SIZE(ityp) /= nat .OR. SIZE(eigqts) /= nat .OR. SIZE(g,1) /= 3 .OR. SIZE(g,2) /= ngm .OR. &
        SIZE(xq) /= 3 .OR. SIZE(mill,1) /= 3 .OR. SIZE(mill,2) < ngms .OR. SIZE(dffts%nl) < ngms .OR. &
        SIZE(eigts1,2) < nat .OR. SIZE(eigts2,2) < nat .OR. SIZE(eigts3,2) < nat) &
       CALL errore('dcu_grid','invalid dvlocall DCU shape',1)
    DO na=1,nat
       IF (ityp(na) < 1 .OR. ityp(na) > SIZE(vlocq,2)) CALL errore('dcu_grid','invalid dvlocall atom type',1)
    END DO
    ALLOCATE(phase(ngms,nat),fact(nat),active(nat,nmodes),STAT=stat)
    IF (stat /= 0) CALL errore('dcu_grid','dvlocall DCU allocation failed',1)
    DO ig=1,ngms
       DO na=1,nat
          IF (mill(1,ig) < LBOUND(eigts1,1) .OR. mill(1,ig) > UBOUND(eigts1,1) .OR. &
              mill(2,ig) < LBOUND(eigts2,1) .OR. mill(2,ig) > UBOUND(eigts2,1) .OR. &
              mill(3,ig) < LBOUND(eigts3,1) .OR. mill(3,ig) > UBOUND(eigts3,1)) &
             CALL errore('dcu_grid','invalid dvlocall phase index',1)
          phase(ig,na)=eigts1(mill(1,ig),na)*eigts2(mill(2,ig),na)*eigts3(mill(3,ig),na)
       END DO
    END DO
    DO na=1,nat
       fact(na)=tpiba*(0.0_DP,-1.0_DP)*eigqts(na)
       mu=3*(na-1)
       DO ig=1,nmodes
          IF (ABS(u(mu+1,ig))+ABS(u(mu+2,ig))+ABS(u(mu+3,ig)) > 1.0d-12) THEN
             active(na,ig)=1_c_int
          ELSE
             active(na,ig)=0_c_int
          END IF
       END DO
    END DO
    IF (PRESENT(wdyn)) THEN
       IF (.NOT. drho_sequence_active) CALL errore('dcu_grid','dvlocall contraction requires resident drhous',1)
       IF (SIZE(wdyn,1) /= nmodes .OR. SIZE(wdyn,2) /= nmodes) &
          CALL errore('dcu_grid','invalid dvlocall contraction shape',1)
       rc=dvlocall_contract(INT(dffts%nr1,c_int),INT(dffts%nr2,c_int),INT(dffts%nr3,c_int), &
            INT(dffts%nnr,c_int),INT(ngms,c_int),INT(ngm,c_int),INT(nat,c_int),INT(SIZE(vlocq,2),c_int), &
            INT(nmodes,c_int),dffts%nl,ityp,g,xq,vlocq,phase,fact,u,active,REAL(omega,c_double),wdyn)
    ELSE
       rc=dvlocall_batch(INT(dffts%nr1,c_int),INT(dffts%nr2,c_int),INT(dffts%nr3,c_int), &
            INT(dffts%nnr,c_int),INT(ngms,c_int),INT(ngm,c_int),INT(nat,c_int),INT(SIZE(vlocq,2),c_int), &
            INT(nmodes,c_int),dffts%nl,ityp,g,xq,vlocq,phase,fact,u,active,dvlocall)
    END IF
    DEALLOCATE(phase,fact,active)
    IF (rc == -1_c_int) THEN
       IF (strict) CALL errore('dcu_grid','strict dvlocall backend decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0_c_int) CALL errore('dcu_grid','HIP dvlocall batch failed; no CPU replay',1)
    done=.TRUE.
  END FUNCTION

  LOGICAL FUNCTION try_dcu_drho_begin(ik, fields, rho) RESULT(done)
    USE ions_base, ONLY : nat
    INTEGER, INTENT(IN) :: ik, fields
    COMPLEX(DP), CONTIGUOUS, TARGET, INTENT(INOUT) :: rho(:,:,:)
    INTEGER(c_int) :: rc
    INTEGER :: length, status
    CHARACTER :: val
    done = .FALSE.
    IF (.NOT. eligible(ik)) RETURN
    IF (fields <= 0 .OR. fields /= 3*nat .OR. SIZE(rho) /= dffts%nnr*fields) RETURN
    CALL get_environment_variable('QE_DCU_DRHO_RESIDENT', val, length=length, status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') RETURN
    rc = drho_begin(INT(dffts%nr1,c_int), INT(dffts%nr2,c_int), INT(dffts%nr3,c_int), &
                    INT(fields,c_int), 1_c_int, C_LOC(rho(1,1,1)))
    IF (rc /= 0) CALL errore('dcu_grid','HIP resident drho begin failed; no CPU replay',1)
    drho_sequence_active = .TRUE.
    done = .TRUE.
  END FUNCTION

  LOGICAL FUNCTION try_dcu_drho_step(ik, first, last, psi, dx, w, rho, field) RESULT(done)
    INTEGER, INTENT(IN) :: ik, first, last, field
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: psi(:,:), dx(:,:)
    REAL(DP), INTENT(IN) :: w
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: rho(:)
    INTEGER(c_int), ALLOCATABLE :: map(:)
    INTEGER(c_int) :: rc
    INTEGER :: lda
    done = .FALSE.
    IF (.NOT. drho_sequence_active) THEN
       done = try_dcu_drho(ik, first, last, psi, dx, w, rho)
       RETURN
    END IF
    IF (.NOT. eligible(ik)) CALL errore('dcu_grid','resident drho lost eligibility; no CPU replay',1)
    IF (first < 1 .OR. last > MIN(SIZE(psi,2),SIZE(dx,2)) .OR. field < 1) &
       CALL errore('dcu_grid','invalid resident density extent',1)
    lda = SIZE(dx,1)
    IF (SIZE(psi,1) /= lda) CALL errore('dcu_grid','resident density pitch mismatch',1)
    CALL make_map(ik, lda, map)
    IF (.NOT. ALLOCATED(map)) CALL errore('dcu_grid','resident density map missing',1)
    rc = drho_step(INT(dffts%nr1,c_int), INT(dffts%nr2,c_int), INT(dffts%nr3,c_int), INT(lda,c_int), &
                   SIZE(map,kind=c_int), INT(last-first+1,c_int), map, psi(:,first:last), dx(:,first:last), w, INT(field-1,c_int))
    IF (rc /= 0) CALL errore('dcu_grid','HIP resident drho step failed; no CPU replay',1)
    done = .TRUE.
  END FUNCTION

  SUBROUTINE try_dcu_drho_end(rho)
    COMPLEX(DP), CONTIGUOUS, TARGET, INTENT(INOUT) :: rho(:,:,:)
    INTEGER(c_int) :: rc
    IF (.NOT. drho_sequence_active) RETURN
    rc = drho_end(C_LOC(rho(1,1,1)))
    IF (rc /= 0) CALL errore('dcu_grid','HIP resident drho end failed; no CPU replay',1)
    drho_sequence_active = .FALSE.
  END SUBROUTINE

  LOGICAL FUNCTION try_dcu_drho_pending() RESULT(pending)
    pending=drho_sequence_active
  END FUNCTION

  LOGICAL FUNCTION try_dcu_d2ion_g(ntyp, nat, nat_l, ngm, nmodes, atomo_l, ityp, tau, g, q, zv, fac, facq, tpi, dy3) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_ptr, c_loc, c_null_ptr, c_double, c_double_complex
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ntyp, nat, nat_l, ngm, nmodes
    INTEGER, INTENT(IN), OPTIONAL, TARGET :: atomo_l(:)
    INTEGER, INTENT(IN) :: ityp(:)
    REAL(DP), INTENT(IN) :: tau(:,:), g(:,:), q(3), zv(:), fac(:), facq(:)
    REAL(DP), INTENT(IN) :: tpi
    COMPLEX(DP), INTENT(INOUT) :: dy3(:,:)
    INTEGER(c_int) :: rc
    INTEGER :: env_length, env_status
    LOGICAL :: strict
    CHARACTER :: val
    TYPE(c_ptr) :: atomo_ptr

    done=.FALSE.
    IF (use_gpu .OR. ngm <= 0 .OR. nat_l <= 0) RETURN
    CALL get_environment_variable('QE_DCU_D2ION',val,length=env_length,status=env_status)
    IF (env_status /= 0 .OR. env_length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_D2ION_STRICT',val,length=env_length,status=env_status)
       IF (env_status == 0 .AND. env_length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_D2ION_STRICT=1 but QE_DCU_D2ION is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_D2ION_STRICT',val,length=env_length,status=env_status)
    strict=env_status == 0 .AND. env_length == 1 .AND. val == '1'
    atomo_ptr=c_null_ptr
    IF (PRESENT(atomo_l)) atomo_ptr=c_loc(atomo_l)
    rc=d2ion_g(INT(ntyp,c_int),INT(nat,c_int),INT(nat_l,c_int),INT(ngm,c_int),INT(nmodes,c_int), &
         atomo_ptr,ityp,tau,g,q,zv,fac,facq,REAL(tpi,c_double),dy3)
    IF (rc == 0_c_int) THEN
       done=.TRUE.
    ELSE IF (rc > 0_c_int .OR. strict) THEN
       CALL errore('dcu_grid','HIP d2ionq G-space failed; no CPU fallback',1)
    END IF
  END FUNCTION try_dcu_d2ion_g

  LOGICAL FUNCTION try_dcu_dgradcorr(dv, drho, rho_in, grho, rr, sr, ss, s, qvec, gvec) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE noncollin_module, ONLY : noncolin, nspin_mag, nspin_gga
    USE fft_base, ONLY : dfftp
    USE cell_base, ONLY : tpiba
    USE xc_lib, ONLY : xclib_dft_is
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: dv(:)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: drho(:)
    REAL(DP), CONTIGUOUS, INTENT(IN) :: rho_in(:), grho(:,:), rr(:), sr(:), ss(:), s(:), gvec(:,:)
    REAL(DP), INTENT(IN) :: qvec(3)
    INTEGER(c_int) :: rc
    INTEGER :: length, status
    LOGICAL :: strict
    CHARACTER :: val

    done=.FALSE.
    IF (use_gpu .OR. noncolin .OR. nspin_mag /= 1 .OR. nspin_gga /= 1 .OR. &
        .NOT. xclib_dft_is('gradient')) RETURN
    CALL get_environment_variable('QE_DCU_DGRAD',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_DGRAD_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_DGRAD_STRICT=1 but QE_DCU_DGRAD is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_DGRAD_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    rc=dgradcorr(INT(dfftp%nr1,c_int),INT(dfftp%nr2,c_int),INT(dfftp%nr3,c_int), &
         INT(dfftp%ngm,c_int),INT(dfftp%nnr,c_int),MERGE(1_c_int,0_c_int,dfftp%lgamma),REAL(tpiba,c_double), &
         rho_in,grho,rr,sr,ss,s,gvec,qvec,dfftp%nl,dfftp%nlm,drho,dv)
    IF (rc == 0_c_int) THEN
       done=.TRUE.
    ELSE IF (rc > 0_c_int .OR. strict) THEN
       CALL errore('dcu_grid','HIP PBE response-gradient failed; no CPU fallback',1)
    END IF
  END FUNCTION try_dcu_dgradcorr

  LOGICAL FUNCTION try_dcu_symdvscf(dv, out, nr1, nr2, nr3, nr1x, nr2x, nr3x, &
       npert, nsym, s_scaled, ftau, t_rev, upert) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE control_lr, ONLY : lgamma
    USE lr_symm_base, ONLY : minus_q, gi
    INTEGER, INTENT(IN) :: nr1, nr2, nr3, nr1x, nr2x, nr3x, npert, nsym
    INTEGER, INTENT(IN) :: s_scaled(3,3,nsym), ftau(3,nsym), t_rev(nsym)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: dv(:,:,:,:), upert(:,:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(OUT) :: out(:,:,:,:)
    INTEGER(c_int) :: rc
    INTEGER :: i, j, k, isym, p, ri, rj, rk, npoints, length, status, slot
    TYPE(sym_cache_type), POINTER :: cache
    LOGICAL :: strict, rebuild, found
    CHARACTER :: val

    done = .FALSE.
    CALL get_environment_variable('QE_DCU_SYM', val, length=length, status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_SYM_STRICT', val, length=length, status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_SYM_STRICT=1 but QE_DCU_SYM is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_SYM_STRICT', val, length=length, status=status)
    strict = status == 0 .AND. length == 1 .AND. val == '1'
    ! symdvscf has already applied the Gamma minus-q real projection before
    ! calling this spatial-small-group kernel.  Non-Gamma minus-q is unsupported.
    IF (use_gpu .OR. (minus_q .AND. .NOT.lgamma) .OR. nsym <= 1 .OR. npert < 1 .OR. npert > 8 .OR. &
        nr1 < 1 .OR. nr2 < 1 .OR. nr3 < 1 .OR. nr1x < nr1 .OR. nr2x < nr2 .OR. nr3x < nr3 .OR. &
        ANY(gi /= 0)) THEN
       IF (strict) THEN
          WRITE(*,*) 'QE_DCU_SYM unsupported: use_gpu=',use_gpu,'minus_q=',minus_q, &
               'nsym=',nsym,'npert=',npert,'gi_nonzero=',ANY(gi /= 0), &
               'grid=',nr1,nr2,nr3,'padded=',nr1x,nr2x,nr3x
          CALL errore('dcu_grid','strict symmetry DCU path unsupported; no CPU fallback',1)
       END IF
       RETURN
    END IF
    IF (SIZE(dv,1) /= nr1x .OR. SIZE(dv,2) /= nr2x .OR. SIZE(dv,3) /= nr3x .OR. &
        SIZE(dv,4) /= npert .OR. SIZE(out,1) /= nr1x .OR. SIZE(out,2) /= nr2x .OR. &
        SIZE(out,3) /= nr3x .OR. SIZE(out,4) /= npert .OR. &
        SIZE(upert,1) /= npert .OR. SIZE(upert,2) /= npert .OR. SIZE(upert,3) /= nsym) &
       CALL errore('dcu_grid','invalid symmetry DCU shape',1)
    IF (nr1 > INT(HUGE(npoints))/nr2 .OR. nr1*nr2 > INT(HUGE(npoints))/nr3) &
       CALL errore('dcu_grid','symmetry grid extent overflow',1)
    npoints = nr1*nr2*nr3

    slot = 0
    DO i = 1, 2
       cache => sym_cache(i)
       IF (.NOT. cache%valid) CYCLE
       IF (cache%key_nr1 /= nr1 .OR. cache%key_nr2 /= nr2 .OR. cache%key_nr3 /= nr3 .OR. &
           cache%key_nr1x /= nr1x .OR. cache%key_nr2x /= nr2x .OR. cache%key_nr3x /= nr3x .OR. &
           cache%key_nsym /= nsym) CYCLE
       IF (ANY(s_scaled /= cache%key_s) .OR. ANY(ftau /= cache%key_ftau)) CYCLE
       slot = i
       EXIT
    END DO
    rebuild = slot == 0
    IF (rebuild) THEN
       DO i = 1, 2
          IF (.NOT. sym_cache(i)%valid) THEN
             slot = i
             EXIT
          END IF
       END DO
       IF (slot == 0) THEN
          slot = sym_next
          sym_next = 3 - sym_next
       END IF
    END IF
    cache => sym_cache(slot)
    IF (rebuild) THEN
       IF (ALLOCATED(cache%map)) DEALLOCATE(cache%map)
       IF (ALLOCATED(cache%key_s)) DEALLOCATE(cache%key_s)
       IF (ALLOCATED(cache%key_ftau)) DEALLOCATE(cache%key_ftau)
       ALLOCATE(cache%map(npoints,nsym), cache%key_s(3,3,nsym), cache%key_ftau(3,nsym))
       cache%key_s = s_scaled
       cache%key_ftau = ftau
       p = 0
       DO k = 1, nr3
          DO j = 1, nr2
             DO i = 1, nr1
                p = p + 1
                DO isym = 1, nsym
                   CALL rotate_grid_point(s_scaled(1,1,isym), ftau(1,isym), &
                        i, j, k, nr1, nr2, nr3, ri, rj, rk)
                   cache%map(p,isym) = INT((ri-1) + nr1x*(rj-1) + nr1x*nr2x*(rk-1),c_int)
                END DO
             END DO
          END DO
       END DO
       cache%key_nr1=nr1; cache%key_nr2=nr2; cache%key_nr3=nr3
       cache%key_nr1x=nr1x; cache%key_nr2x=nr2x; cache%key_nr3x=nr3x; cache%key_nsym=nsym
       cache%valid=.TRUE.
       sym_generation=sym_generation+1
       cache%generation=sym_generation
    END IF

    rc = symdvscf(INT(cache%generation,c_int), INT(nr1,c_int), INT(nr2,c_int), INT(nr3,c_int), &
         INT(nr1x,c_int), INT(nr2x,c_int), INT(nr3x,c_int), INT(npert,c_int), INT(nsym,c_int), &
         cache%map, dv, out, t_rev, upert)
    IF (rc == -1) THEN
       IF (strict) CALL errore('dcu_grid','strict symmetry backend decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0) CALL errore('dcu_grid','HIP symmetrization failed; no CPU replay',1)
    done = .TRUE.
  END FUNCTION

  LOGICAL FUNCTION try_dcu_dvanqq_pair(ngm, nat, ntb_nat, nb_list, qgm, phase, sk, veffg, g, xq, z9a, z9b) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE control_lr, ONLY : lgamma
    USE noncollin_module, ONLY : noncolin, nspin_mag
    INTEGER, INTENT(IN) :: ngm, nat, ntb_nat, nb_list(ntb_nat)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: qgm(:), phase(:,:), sk(:,:), veffg(:,:,:)
    REAL(DP), CONTIGUOUS, INTENT(IN) :: g(:,:)
    REAL(DP), INTENT(IN) :: xq(3)
    COMPLEX(DP), CONTIGUOUS, INTENT(OUT) :: z9a(:,:,:), z9b(:,:)
    INTEGER(c_int) :: rc
    INTEGER :: length, status
    LOGICAL :: strict
    CHARACTER :: val

    done=.FALSE.
    CALL get_environment_variable('QE_DCU_DVANQQ',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_DVANQQ_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_DVANQQ_STRICT=1 but QE_DCU_DVANQQ is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_DVANQQ_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    IF (use_gpu .OR. .NOT.lgamma .OR. noncolin .OR. nspin_mag /= 1 .OR. &
        ngm < 1 .OR. nat < 1 .OR. ntb_nat < 1) THEN
       IF (strict) CALL errore('dcu_grid','strict dvanqq DCU path unsupported; no CPU fallback',1)
       RETURN
    END IF
    IF (SIZE(phase,1) /= ngm .OR. SIZE(phase,2) /= nat .OR. &
        SIZE(sk,1) /= ngm .OR. SIZE(sk,2) /= nat .OR. &
        SIZE(veffg,1) /= 9 .OR. SIZE(veffg,2) /= ngm .OR. SIZE(veffg,3) /= 1 .OR. &
        SIZE(g,1) /= 3 .OR. SIZE(g,2) /= ngm .OR. &
        SIZE(z9a,1) /= 9 .OR. SIZE(z9a,2) /= nat .OR. SIZE(z9a,3) < ntb_nat .OR. &
        SIZE(z9b,1) /= 9 .OR. SIZE(z9b,2) < ntb_nat) THEN
       WRITE(*,*) 'QE_DCU_DVANQQ shape: ngm=',ngm,'nat=',nat,'ntb_nat=',ntb_nat, &
            'phase=',SHAPE(phase),'sk=',SHAPE(sk),'veffg=',SHAPE(veffg), &
            'g=',SHAPE(g),'z9a=',SHAPE(z9a),'z9b=',SHAPE(z9b)
       CALL errore('dcu_grid','invalid dvanqq DCU shape',1)
    END IF
    rc=dvanqq_pair(INT(ngm,c_int),INT(nat,c_int),INT(ntb_nat,c_int),nb_list, &
         qgm,phase,sk,veffg,g,xq,z9a,z9b)
    IF (rc == -1) THEN
       IF (strict) CALL errore('dcu_grid','strict dvanqq backend decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0) CALL errore('dcu_grid','HIP dvanqq pair failed; no CPU replay',1)
    done=.TRUE.
  END FUNCTION
  LOGICAL FUNCTION try_dcu_dvanqq_batch(ngm, nat, ntb, ntb_nat, nb_list, qmod, ylm, tab_qrad, &
       phase, sk, veffg, g, xq, z9a, z9b, refresh) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE control_lr, ONLY : lgamma
    USE noncollin_module, ONLY : noncolin, nspin_mag
    USE cell_base, ONLY : omega
    USE qrad_mod, ONLY : dq
    USE uspp, ONLY : indv, nhtolm, lpx, lpl, ap, nlx
    USE uspp_param, ONLY : upf, nh, nsp, nbetam, lmaxq
    INTEGER, INTENT(IN) :: ngm, nat, ntb, ntb_nat, nb_list(ntb_nat)
    REAL(DP), CONTIGUOUS, INTENT(IN) :: qmod(:), ylm(:,:), tab_qrad(:,:,:,:), g(:,:)
    REAL(DP), INTENT(IN) :: xq(3)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: phase(:,:), sk(:,:), veffg(:,:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(OUT) :: z9a(:,:,:), z9b(:,:)
    LOGICAL, INTENT(INOUT) :: refresh
    INTEGER(c_int), ALLOCATABLE :: rowptr(:), harm(:), col(:)
    REAL(c_double), ALLOCATABLE :: cr(:), ci(:)
    INTEGER, ALLOCATABLE :: pair_start(:), pair_count(:)
    INTEGER(c_int) :: rc
    INTEGER :: nt, ih, jh, iv, jv, nb, mb, ijv, lp, l, m, row, npair, nterm, nijv, ncol, ny, it, stat
    COMPLEX(DP) :: coeff
    INTEGER :: length, status
    LOGICAL :: strict
    CHARACTER :: val

    done=.FALSE.
    CALL get_environment_variable('QE_DCU_DVANQQ',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_DVANQQ_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_DVANQQ_STRICT=1 but QE_DCU_DVANQQ is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_DVANQQ_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    IF (use_gpu .OR. .NOT.lgamma .OR. noncolin .OR. nspin_mag /= 1 .OR. ntb < 1 .OR. ntb > nsp) THEN
       IF (strict) CALL errore('dcu_grid','strict dvanqq batch unsupported; no CPU fallback',1)
       RETURN
    END IF
    nijv=SIZE(tab_qrad,2)
    ncol=nijv*lmaxq*nsp
    ny=lmaxq*lmaxq
    IF (ngm < 1 .OR. nat < 1 .OR. ntb_nat < 1 .OR. lmaxq < 1 .OR. nijv < 1 .OR. &
        SIZE(qmod) /= ngm .OR. SIZE(ylm,1) /= ngm .OR. SIZE(ylm,2) /= ny .OR. &
        SIZE(tab_qrad,1) < 4 .OR. SIZE(tab_qrad,3) /= lmaxq .OR. SIZE(tab_qrad,4) /= nsp .OR. &
        SIZE(phase,1) /= ngm .OR. SIZE(phase,2) /= nat .OR. SIZE(sk,1) /= ngm .OR. SIZE(sk,2) /= nat .OR. &
        SIZE(veffg,1) /= 9 .OR. SIZE(veffg,2) /= ngm .OR. SIZE(veffg,3) /= 1 .OR. &
        SIZE(g,1) /= 3 .OR. SIZE(g,2) /= ngm .OR. SIZE(z9a,1) /= 9 .OR. SIZE(z9a,2) /= nat .OR. &
        SIZE(z9a,3) < ntb_nat .OR. SIZE(z9b,1) /= 9 .OR. SIZE(z9b,2) < ntb_nat) &
       CALL errore('dcu_grid','invalid dvanqq batch shape',1)

    ALLOCATE(pair_start(nsp),pair_count(nsp),STAT=stat)
    IF (stat /= 0) CALL errore('dcu_grid','dvanqq batch allocation failed',1)
    pair_start=0; pair_count=0; npair=0
    DO nt=1,nsp
       pair_start(nt)=npair
       IF (upf(nt)%tvanp) pair_count(nt)=nh(nt)*(nh(nt)+1)/2
       npair=npair+pair_count(nt)
    END DO
    IF (npair < 1 .OR. pair_count(ntb) < 1) CALL errore('dcu_grid','invalid dvanqq pair map',1)
    ALLOCATE(rowptr(0:npair),STAT=stat)
    IF (stat /= 0) CALL errore('dcu_grid','dvanqq CSR allocation failed',1)
    rowptr=0; row=0
    DO nt=1,nsp
       IF (pair_count(nt) == 0) CYCLE
       DO ih=1,nh(nt)
          DO jh=ih,nh(nt)
             iv=nhtolm(ih,nt); jv=nhtolm(jh,nt)
             rowptr(row+1)=rowptr(row)+lpx(iv,jv)
             row=row+1
          END DO
       END DO
    END DO
    nterm=rowptr(npair)
    IF (nterm < 1) CALL errore('dcu_grid','empty dvanqq CSR',1)
    ALLOCATE(harm(nterm),col(nterm),cr(nterm),ci(nterm),STAT=stat)
    IF (stat /= 0) CALL errore('dcu_grid','dvanqq terms allocation failed',1)
    row=0
    DO nt=1,nsp
       IF (pair_count(nt) == 0) CYCLE
       DO ih=1,nh(nt)
          iv=nhtolm(ih,nt)
          DO jh=ih,nh(nt)
             jv=nhtolm(jh,nt)
             nb=MAX(indv(ih,nt),indv(jh,nt)); mb=MIN(indv(ih,nt),indv(jh,nt))
             ijv=nb*(nb-1)/2+mb
             DO m=1,lpx(iv,jv)
                lp=lpl(iv,jv,m)
                l=INT(SQRT(REAL(lp-1,DP)))
                it=rowptr(row)+m
                harm(it)=INT(lp-1,c_int)
                col(it)=INT(ijv-1+nijv*(l+lmaxq*(nt-1)),c_int)
                coeff=(0.0_DP,-1.0_DP)**l*ap(lp,iv,jv)
                cr(it)=REAL(coeff,DP); ci(it)=AIMAG(coeff)
             END DO
             row=row+1
          END DO
       END DO
    END DO
    rc=dvanqq_batch(INT(ngm,c_int),INT(nat,c_int),INT(npair,c_int),INT(nterm,c_int), &
         INT(SIZE(tab_qrad,1),c_int),INT(ncol,c_int),INT(ny,c_int), &
         INT(pair_start(ntb),c_int),INT(pair_count(ntb),c_int),INT(ntb_nat,c_int), &
         MERGE(1_c_int,0_c_int,refresh),omega,dq,qmod,ylm,tab_qrad,rowptr,harm,col,cr,ci, &
         nb_list,phase,sk,veffg,g,xq,z9a,z9b)
    IF (rc == -1) THEN
       IF (strict) CALL errore('dcu_grid','strict dvanqq batch decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0) CALL errore('dcu_grid','HIP dvanqq batch failed; no CPU replay',1)
    refresh=.FALSE.
    done=.TRUE.
  END FUNCTION
  LOGICAL FUNCTION try_dcu_newdq(generation, ngm, nat, nentries, npe, nspin, ityp, nt_map, ijh_map, &
       qgm_all, sk, aux1, omega, packed) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE control_lr, ONLY : lgamma
    USE noncollin_module, ONLY : noncolin
    USE paw_variables, ONLY : okpaw
    INTEGER, INTENT(IN) :: generation, ngm, nat, nentries, npe, nspin, ityp(nat), nt_map(nentries), ijh_map(nentries)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: qgm_all(:,:), sk(:,:), aux1(:,:,:)
    REAL(DP), INTENT(IN) :: omega
    COMPLEX(DP), CONTIGUOUS, INTENT(OUT) :: packed(:,:,:,:)
    INTEGER(c_int) :: rc
    INTEGER :: length, status
    LOGICAL :: strict
    CHARACTER :: val

    done=.FALSE.
    CALL get_environment_variable('QE_DCU_NEWDQ',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_NEWDQ_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_NEWDQ_STRICT=1 but QE_DCU_NEWDQ is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_NEWDQ_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    IF (use_gpu .OR. .NOT.lgamma .OR. noncolin .OR. okpaw .OR. ngm < 1 .OR. nat < 1 .OR. &
        nentries < 1 .OR. npe < 1 .OR. nspin < 1) THEN
       IF (strict) CALL errore('dcu_grid','strict newdq DCU path unsupported; no CPU fallback',1)
       RETURN
    END IF
    IF (SIZE(qgm_all,1) /= ngm .OR. SIZE(qgm_all,2) /= nentries .OR. &
        SIZE(sk,1) /= ngm .OR. SIZE(sk,2) /= nat .OR. &
        SIZE(aux1,1) /= ngm .OR. SIZE(aux1,2) /= nspin .OR. SIZE(aux1,3) /= npe .OR. &
        SIZE(packed,1) /= nentries .OR. SIZE(packed,2) /= nat .OR. &
        SIZE(packed,3) /= npe .OR. SIZE(packed,4) /= nspin) &
       CALL errore('dcu_grid','invalid newdq DCU shape',1)
    rc=newdq(INT(generation,c_int),INT(ngm,c_int),INT(nat,c_int),INT(nentries,c_int), &
         INT(npe,c_int),INT(nspin,c_int),ityp,nt_map,ijh_map,qgm_all,sk,aux1,omega,packed)
    IF (rc == -1) THEN
       IF (strict) CALL errore('dcu_grid','strict newdq backend decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0) CALL errore('dcu_grid','HIP newdq failed; no CPU replay',1)
    done=.TRUE.
  END FUNCTION
  LOGICAL FUNCTION try_dcu_lr_addusddens(generation, ngm, nat, nentries, nij, npert, nspin, &
       nnr, nr1, nr2, nr3, ityp, nt_map, ijh_map, qgm_all, sk, dbecsum, map, drhop) RESULT(done)
    USE control_flags, ONLY : use_gpu
    USE control_lr, ONLY : lgamma
    USE noncollin_module, ONLY : noncolin
    USE paw_variables, ONLY : okpaw
    INTEGER, INTENT(IN) :: generation, ngm, nat, nentries, nij, npert, nspin
    INTEGER, INTENT(IN) :: nnr, nr1, nr2, nr3, ityp(nat), nt_map(nentries), ijh_map(nentries), map(ngm)
    COMPLEX(DP), CONTIGUOUS, INTENT(IN) :: qgm_all(:,:), sk(:,:), dbecsum(:,:,:,:)
    COMPLEX(DP), CONTIGUOUS, INTENT(INOUT) :: drhop(:,:,:)
    INTEGER(c_int) :: rc
    INTEGER :: length, status
    LOGICAL :: strict
    CHARACTER :: val

    done=.FALSE.
    CALL get_environment_variable('QE_DCU_LR_AUG',val,length=length,status=status)
    IF (status /= 0 .OR. length /= 1 .OR. val /= '1') THEN
       CALL get_environment_variable('QE_DCU_LR_AUG_STRICT',val,length=length,status=status)
       IF (status == 0 .AND. length == 1 .AND. val == '1') &
          CALL errore('dcu_grid','QE_DCU_LR_AUG_STRICT=1 but QE_DCU_LR_AUG is not 1',1)
       RETURN
    END IF
    CALL get_environment_variable('QE_DCU_LR_AUG_STRICT',val,length=length,status=status)
    strict=status == 0 .AND. length == 1 .AND. val == '1'
    IF (use_gpu .OR. .NOT.lgamma .OR. noncolin .OR. okpaw .OR. ngm < 1 .OR. nat < 1 .OR. &
        nentries < 1 .OR. nij < 1 .OR. npert < 1 .OR. nspin < 1 .OR. nnr < 1 .OR. &
        nr1 < 1 .OR. nr2 < 1 .OR. nr3 < 1) THEN
       IF (strict) CALL errore('dcu_grid','strict lr augmentation DCU path unsupported; no CPU fallback',1)
       RETURN
    END IF
    IF (SIZE(qgm_all,1) /= ngm .OR. SIZE(qgm_all,2) /= nentries .OR. &
        SIZE(sk,1) /= ngm .OR. SIZE(sk,2) /= nat .OR. &
        SIZE(dbecsum,1) /= nij .OR. SIZE(dbecsum,2) /= nat .OR. &
        SIZE(dbecsum,3) /= nspin .OR. SIZE(dbecsum,4) /= npert .OR. &
        SIZE(drhop,1) /= nnr .OR. SIZE(drhop,2) /= nspin .OR. SIZE(drhop,3) /= npert) &
       CALL errore('dcu_grid','invalid lr augmentation DCU shape',1)
    rc=lr_addusddens(INT(generation,c_int),INT(ngm,c_int),INT(nat,c_int),INT(nentries,c_int), &
         INT(nij,c_int),INT(npert,c_int),INT(nspin,c_int),INT(nnr,c_int), &
         INT(nr1,c_int),INT(nr2,c_int),INT(nr3,c_int),ityp,nt_map,ijh_map, &
         qgm_all,sk,dbecsum,map,drhop)
    IF (rc == -1) THEN
       IF (strict) CALL errore('dcu_grid','strict lr augmentation backend decline; no CPU fallback',1)
       RETURN
    END IF
    IF (rc /= 0) CALL errore('dcu_grid','HIP lr augmentation failed; no CPU replay',1)
    done=.TRUE.
  END FUNCTION
END MODULE dcu_grid_iface
