! SPDX-License-Identifier: GPL-2.0-only
! Host QE + HIP, scalar reciprocal-space USPP. run_pwscf owns the generation:
! from init_run's first newd through the forces/stress at the SAME geometry.
! No address comparisons, no sharing with a subsequent PW/PH calculation.
MODULE dcu_aug_iface
  USE, INTRINSIC :: iso_c_binding, ONLY : c_ptr, c_null_ptr, c_associated, c_loc, &
                                          c_int, c_int64_t, c_double, c_double_complex
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
  USE kinds,      ONLY : dp
  USE fft_base,   ONLY : dfftp
  USE ions_base,  ONLY : nat, nsp, ityp
  USE gvect,      ONLY : g, gg, ngm
  USE uspp_param, ONLY : upf, nh, nhm, lmaxq
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: dcu_aug_begin, dcu_aug_end, try_dcu_aug_newq, try_dcu_aug_density, &
            try_dcu_aug_force, try_dcu_aug_stress

  PUBLIC :: dcu_aug_stamp, dcu_aug_span

  LOGICAL, SAVE :: in_generation = .FALSE.
  TYPE(c_ptr), SAVE :: ctx = c_null_ptr
  INTEGER(c_int), ALLOCATABLE, SAVE :: count_atom(:)
  REAL(c_double), ALLOCATABLE, SAVE :: packed(:)
  COMPLEX(c_double_complex), ALLOCATABLE, TARGET, SAVE :: vg(:,:)
  INTEGER(c_int64_t), PARAMETER :: max_index = MIN(INT(HUGE(0_c_int),c_int64_t), INT(HUGE(0),c_int64_t))

  ! dcu_aug.h. Assumed-size arrays pass their data, NOT Fortran descriptors.
  ! Only open takes a pointer to the context handle (void **).
  INTERFACE
     FUNCTION aug_open(ctx, ng, na, np, nt, nr, nc, ny, omega, tpiba, dq, g, qmod, ylm, rad, &
                       rowptr, harm, col, cr, ci, first, counts, phase) BIND(C, NAME='qe_aug_open') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), INTENT(OUT) :: ctx
       INTEGER(c_int), VALUE :: ng, na, np, nt, nr, nc, ny
       REAL(c_double), VALUE :: omega, tpiba, dq
       REAL(c_double), INTENT(IN) :: g(*), qmod(*), ylm(*), rad(*), cr(*), ci(*)
       INTEGER(c_int), INTENT(IN) :: rowptr(*), harm(*), col(*), first(*), counts(*)
       TYPE(c_ptr), VALUE :: phase
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_density(ctx, w, rho) BIND(C, NAME='qe_aug_density') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, rho
       REAL(c_double), INTENT(IN) :: w(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_newd(ctx, v, d) BIND(C, NAME='qe_aug_newd') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, v
       REAL(c_double), INTENT(OUT) :: d(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_force(ctx, w, v, f) BIND(C, NAME='qe_aug_force') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, v
       REAL(c_double), INTENT(IN) :: w(*)
       REAL(c_double), INTENT(OUT) :: f(*)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_stress(ctx, idir, dy, w, v, s) BIND(C, NAME='qe_aug_stress') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, v
       INTEGER(c_int), VALUE :: idir
       REAL(c_double), INTENT(IN) :: dy(*), w(*)
       REAL(c_double), INTENT(OUT) :: s(*)
       INTEGER(c_int) :: rc
     END FUNCTION
#ifdef QE_DCU_AUG_STREAM
     FUNCTION aug_stress3(ctx, gg_in, w, v, s) BIND(C, NAME='qe_aug_stress3') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, v
       REAL(c_double), INTENT(IN) :: gg_in(*), w(*)
       REAL(c_double), INTENT(OUT) :: s(3,3)
       INTEGER(c_int) :: rc
     END FUNCTION
#endif
     FUNCTION aug_stress3_dy(ctx, dy3, w, v, s) BIND(C, NAME='qe_aug_stress3_dy') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, dy3, v
       REAL(c_double), INTENT(IN) :: w(*)
       REAL(c_double), INTENT(OUT) :: s(3,3)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_stress3_g(ctx, g3, gg, w, v, s) BIND(C, NAME='qe_aug_stress3_g') RESULT(rc)
       IMPORT :: c_int, c_ptr, c_double
       TYPE(c_ptr), VALUE :: ctx, g3, gg, v
       REAL(c_double), INTENT(IN) :: w(*)
       REAL(c_double), INTENT(OUT) :: s(3,3)
       INTEGER(c_int) :: rc
     END FUNCTION
     FUNCTION aug_close(ctx) BIND(C, NAME='qe_aug_close') RESULT(rc)
       IMPORT :: c_int, c_ptr
       TYPE(c_ptr), VALUE :: ctx
       INTEGER(c_int) :: rc
     END FUNCTION
  END INTERFACE

CONTAINS

  SUBROUTINE dcu_aug_begin()
    CHARACTER(32) :: reason
    ! setup() has selected the physics and MPI layout. G, eigts, tab_qrad
    ! do not exist yet; build on first use, AFTER hinit0 has initialized them.
    CALL dcu_aug_end()
    IF (.NOT. env_one('QE_DCU_AUG')) RETURN
    reason = scope_reason()
    in_generation = reason == ' '
    IF (.NOT. in_generation) CALL trace_delegation(reason)
  END SUBROUTINE

  LOGICAL FUNCTION env_one(name)
    CHARACTER(*), INTENT(IN) :: name
    CHARACTER :: val
    INTEGER :: length, status
    CALL get_environment_variable(name, val, length=length, status=status)
    env_one = status == 0 .AND. length == 1 .AND. val == '1'
  END FUNCTION

  ! Low frequency host-boundary diagnostics (not additive with QE parent clocks).
  SUBROUTINE dcu_aug_stamp(t)
    REAL(dp), INTENT(OUT) :: t
    INTEGER(c_int64_t) :: count,rate
    t=-1.0_dp
    IF (.NOT.in_generation .OR. .NOT.env_one('QE_DCU_AUG_TRACE')) RETURN
    CALL system_clock(count,rate)
    IF (rate>0) t=REAL(count,dp)/REAL(rate,dp)
  END SUBROUTINE

  SUBROUTINE dcu_aug_span(t,label)
    USE io_global, ONLY : stdout
    REAL(dp), INTENT(INOUT) :: t
    CHARACTER(*), INTENT(IN) :: label
    REAL(dp) :: now
    IF (t<0.0_dp) RETURN
    CALL dcu_aug_stamp(now)
    IF (now>=t) WRITE(stdout,'(5X,3A,F12.6)') 'QE_DCU_HOST span=',TRIM(label),' seconds=',now-t
    t=now
  END SUBROUTINE

  SUBROUTINE trace_delegation(reason)
    USE io_global, ONLY : stdout, meta_ionode
    CHARACTER(*), INTENT(IN) :: reason
    IF (meta_ionode .AND. env_one('QE_DCU_AUG_TRACE')) WRITE(stdout,'(5X,2A)') 'QE_DCU_AUG delegated=', TRIM(reason)
  END SUBROUTINE

  FUNCTION scope_reason() RESULT(reason)
    USE command_line_options, ONLY : library_init, command_line
    USE upf_utils, ONLY : matches
    USE mp_world, ONLY : nproc
    USE mp_images, ONLY : nimage
    USE mp_pools, ONLY : npool
    USE mp_bands, ONLY : nbgrp, ntask_groups
    USE control_flags, ONLY : gamma_only, lscf, nstep, lbfgs, lmd, restart, treinit_gvecs, &
                              use_gpu, tqr, tq_smoothing, tbeta_smoothing, sic, scissor, &
                              lconstrain, textfor, llondon, ldftd3, ts_vdw, mbd_vdw, lxdm, lensemb
    USE input_parameters, ONLY : calculation, restart_mode, lberry, lelfield, lorbm, tefield, dipfield, &
                                 gate, assume_isolated, nextffield, use_wannier, lfcp, lgcscf, trism, &
                                 tqmmm, twochem, dmft, la2f, lecrpa
    USE starting_scf, ONLY : starting_wfc, starting_pot, startingconfig
    USE qmmm, ONLY : qmmm_mode
    USE cellmd, ONLY : lmovecell
    USE lsda_mod, ONLY : nspin
    USE noncollin_module, ONLY : nspin_mag, noncolin, lspinorb, npol, lforcet
    USE uspp, ONLY : okvan
    USE paw_variables, ONLY : okpaw
    USE realus, ONLY : real_space
    USE ldaU, ONLY : lda_plus_u
    USE xc_lib, ONLY : xclib_get_dft_short, xclib_dft_is, xclib_dft_is_libxc
    USE funct, ONLY : dft_is_nonlocc
    CHARACTER(32) :: reason

    reason = 'build-mode'
#if defined(QE_DCU_AUG_PLUGINS) || defined(__LEGACY_PLUGINS) || defined(__ENVIRON) || defined(__OSCDFT) \
 || defined(_OPENACC) || defined(__CUDA)
    RETURN
#endif
    IF (use_gpu .OR. dp /= c_double .OR. KIND((0.0_dp,0.0_dp)) /= c_double_complex) RETURN
    reason = 'standalone-invocation'
    ! COUPLE uses set_command_line; i-PI does not enter run_pwscf. Reject
    ! manypw and any unconsumed switch (including all plugin arguments).
    IF (library_init .OR. matches('manypw.x',command_line)) RETURN
    IF (LEN_TRIM(command_line) == 0 .OR. INDEX(TRIM(ADJUSTL(command_line)), ' ') /= 0) RETURN
    reason = 'mpi-layout'
    IF (nproc /= 1 .OR. nimage /= 1 .OR. npool /= 1 .OR. nbgrp /= 1 .OR. ntask_groups /= 1) RETURN
    reason = 'run-lifecycle'
    IF (calculation /= 'scf' .OR. .NOT. lscf .OR. nstep /= 1 .OR. lmd .OR. lbfgs .OR. lmovecell .OR. treinit_gvecs) RETURN
    IF (restart .OR. restart_mode /= 'from_scratch' .OR. startingconfig /= 'input' .OR. &
        starting_pot /= 'atomic' .OR. starting_wfc == 'file') RETURN
    IF (qmmm_mode >= 0 .OR. tqmmm .OR. nextffield /= 0 .OR. use_wannier) RETURN
    reason = 'unsupported-physics'
    IF (gamma_only .OR. nspin /= 1 .OR. nspin_mag /= 1 .OR. npol /= 1 .OR. noncolin .OR. lspinorb .OR. lforcet) RETURN
    IF (.NOT. okvan .OR. okpaw .OR. tqr .OR. real_space .OR. tq_smoothing .OR. tbeta_smoothing) RETURN
    IF (lda_plus_u .OR. sic .OR. scissor .OR. dmft .OR. twochem .OR. la2f .OR. lecrpa .OR. lensemb) RETURN
    IF (lberry .OR. lelfield .OR. lorbm .OR. tefield .OR. dipfield .OR. gate .OR. assume_isolated /= 'none') RETURN
    IF (lfcp .OR. lgcscf .OR. trism .OR. lconstrain .OR. textfor) RETURN
    IF (llondon .OR. ldftd3 .OR. ts_vdw .OR. mbd_vdw .OR. lxdm .OR. dft_is_nonlocc()) RETURN
    IF (xclib_dft_is_libxc('ANY') .OR. xclib_dft_is('hybrid') .OR. xclib_get_dft_short() /= 'PBE') RETURN
    reason = 'pseudopotentials'
    IF (.NOT. ALLOCATED(upf) .OR. nsp <= 0) RETURN
    IF (LBOUND(upf,1) /= 1 .OR. SIZE(upf) /= nsp) RETURN
    IF (ANY(upf%has_so) .OR. ANY(upf%rel == 'full') .OR. ANY(upf%tpawp)) RETURN
    reason = ' '
  END FUNCTION

  SUBROUTINE dcu_aug_end()
    INTEGER(c_int) :: rc
    CALL release(rc)
    IF (rc /= 0) CALL errore('dcu_aug','context close failed',MAX(1,INT(rc)))
  END SUBROUTINE

  SUBROUTINE release(rc)
    INTEGER(c_int), INTENT(OUT) :: rc
    in_generation = .FALSE.
    rc = 0
    IF (c_associated(ctx)) rc = aug_close(ctx)
    ctx = c_null_ptr
    IF (ALLOCATED(count_atom)) DEALLOCATE(count_atom)
    IF (ALLOCATED(packed)) DEALLOCATE(packed)
    IF (ALLOCATED(vg)) DEALLOCATE(vg)
  END SUBROUTINE

  SUBROUTINE check_backend(op, rc)
    CHARACTER(*), INTENT(IN) :: op
    INTEGER(c_int), INTENT(IN) :: rc
    INTEGER(c_int) :: cleanup_rc
    IF (rc == 0) RETURN
    CALL release(cleanup_rc) ! Drain even a poisoned context; report the ORIGINAL operation failure.
    CALL errore('dcu_aug',op//' failed; no CPU replay',MAX(1,INT(rc)))
  END SUBROUTINE

  SUBROUTINE require(valid, message)
    LOGICAL, INTENT(IN) :: valid
    CHARACTER(*), INTENT(IN) :: message
    INTEGER(c_int) :: cleanup_rc
    IF (valid) RETURN
    CALL release(cleanup_rc)
    CALL errore('dcu_aug',message,1)
  END SUBROUTINE

  LOGICAL FUNCTION ready()
    ready = in_generation
    IF (.NOT. ready) RETURN
    IF (.NOT. c_associated(ctx)) THEN
       ready = build_context()
       IF (.NOT. ready) THEN ! Unsupported before touching any caller output.
          in_generation = .FALSE.
          CALL trace_delegation('dense-grid-or-table-layout')
       END IF
    END IF
  END FUNCTION

  LOGICAL FUNCTION build_context() RESULT(ok)
    USE gvect, ONLY : ngm_g, mill, eigts1, eigts2, eigts3
    USE qrad_mod, ONLY : tab_qrad, dq
    USE cell_base, ONLY : omega, tpiba
    INTEGER :: nr, ny, ig, a, j, lo(3), hi(3), stat
    INTEGER(c_int64_t) :: nc, nw
    INTEGER(c_int), ALLOCATABLE :: first(:), counts(:), rowptr(:), harm(:), col(:)
    REAL(c_double), ALLOCATABLE :: cr(:), ci(:), ylm(:,:), qmod(:)
    COMPLEX(c_double_complex), ALLOCATABLE, TARGET :: phase(:,:)
    REAL(dp) :: x
    INTEGER(c_int) :: rc

    ok = .FALSE.
    IF (dfftp%lpara .OR. dfftp%lgamma .OR. dfftp%has_task_groups .OR. dfftp%nproc /= 1) RETURN
    IF (ngm_g /= ngm .OR. dfftp%ngm /= ngm) RETURN
    IF (ngm < 1 .OR. ngm >= max_index .OR. nat < 1 .OR. nat >= max_index .OR. nhm < 1 .OR. nhm > max_index) RETURN
    IF (INT(ngm,c_int64_t)*nat > HUGE(0_c_int64_t)/16_c_int64_t) RETURN ! byte extent of phase
    IF (lmaxq < 1 .OR. lmaxq > 7) RETURN ! qvan2 and dqvan2 accept lm = 1..49.
    ny = lmaxq*lmaxq
    CALL require(ieee_is_finite(omega) .AND. ieee_is_finite(tpiba) .AND. ieee_is_finite(dq), 'nonfinite cell/radial scale')
    CALL require(MIN(omega,tpiba,dq) > 0.0_dp, 'invalid cell/radial scale')
    CALL require(ALLOCATED(tab_qrad), 'missing augmentation radial table')
    CALL require(ALL(LBOUND(tab_qrad) == 1) .AND. SIZE(tab_qrad,3) == lmaxq .AND. SIZE(tab_qrad,4) == nsp, &
                 'unexpected augmentation radial table shape')
    IF (SIZE(tab_qrad,1,kind=c_int64_t) > max_index) RETURN
    nr = SIZE(tab_qrad,1)
    CALL require(nr >= 4 .AND. SIZE(tab_qrad,2) > 0, 'invalid cubic interpolation table dimensions')
    nc = SIZE(tab_qrad,kind=c_int64_t)/nr
    IF (nc > max_index) RETURN
    IF (.NOT. make_terms(SIZE(tab_qrad,2), first, counts, rowptr, harm, col, cr, ci)) RETURN
    nw = SUM(INT(counts,c_int64_t))
    IF (nw <= 0 .OR. nw > max_index) RETURN

    CALL require(ALLOCATED(g) .AND. ALLOCATED(gg) .AND. ALLOCATED(mill), 'missing dense G list')
    CALL require(ALL(SHAPE(g) == [3,ngm]) .AND. ALL(SHAPE(mill) == [3,ngm]) .AND. SIZE(gg) == ngm, 'dense G shape')
    CALL require(ALL(LBOUND(g) == 1) .AND. ALL(LBOUND(mill) == 1) .AND. LBOUND(gg,1) == 1, 'dense G bounds')
    CALL require(ALLOCATED(dfftp%nl) .AND. dfftp%nnr >= ngm, 'missing dense FFT map')
    CALL require(SIZE(dfftp%nl) == ngm .AND. LBOUND(dfftp%nl,1) == 1, 'dense FFT map shape')
    CALL require(ALL(dfftp%nl >= 1) .AND. ALL(dfftp%nl <= dfftp%nnr), 'invalid dense FFT index')
    CALL require(ALLOCATED(eigts1) .AND. ALLOCATED(eigts2) .AND. ALLOCATED(eigts3), 'missing structure factors')
    CALL require(ALL([LBOUND(eigts1,2),LBOUND(eigts2,2),LBOUND(eigts3,2)] == 1) .AND. &
                 ALL([SIZE(eigts1,2),SIZE(eigts2,2),SIZE(eigts3,2)] == nat), 'wrong structure factor atom range')
    lo = [LBOUND(eigts1,1), LBOUND(eigts2,1), LBOUND(eigts3,1)]
    hi = [UBOUND(eigts1,1), UBOUND(eigts2,1), UBOUND(eigts3,1)]
    ALLOCATE(qmod(ngm), ylm(ngm,ny), phase(ngm,nat), STAT=stat)
    CALL require(stat == 0, 'cannot allocate immutable host grid inputs')
    DO ig = 1, ngm
       CALL require(ieee_is_finite(gg(ig)) .AND. gg(ig) >= 0.0_dp .AND. ALL(ieee_is_finite(g(:,ig))), 'invalid dense G')
       CALL require(ALL(mill(:,ig) >= lo) .AND. ALL(mill(:,ig) <= hi), 'Miller index outside structure factors')
       qmod(ig) = SQRT(gg(ig))*tpiba
       x = qmod(ig)*(1.0_dp/dq)
       ! Check before converting: the last 1-based index is INT(x)+4 for
       ! qvan2, but INT(x+4) for dqvan2 (rounding at the edge can differ).
       CALL require(ieee_is_finite(x) .AND. x < REAL(nr-3,dp) .AND. x+4.0_dp < REAL(nr,dp)+1.0_dp, &
                    'G outside cubic augmentation radial table')
       ! dQ/dK must use the same four samples as the value. Unmodified QE
       ! dqvan2 instead truncates each x+j separately. Refuse this generation
       ! up front if those addresses differ: no silent change of CPU physics.
       DO j = 1, 4
          IF (INT(x+REAL(j,dp)) /= INT(x)+j) THEN
             CALL trace_delegation('stock-dqvan2-knot-stencil')
             RETURN  ! before aug_open, any HIP work on this generation, or modification of outputs
          END IF
       END DO
    END DO
    CALL ylmr2(ny, ngm, g, gg, ylm)
    DO a = 1, nat
       DO ig = 1, ngm
          phase(ig,a) = eigts1(mill(1,ig),a)*eigts2(mill(2,ig),a)*eigts3(mill(3,ig),a)
       END DO
    END DO

    ALLOCATE(packed(nw), vg(ngm,1), STAT=stat)
    CALL require(stat == 0, 'cannot allocate scalar contraction buffers')
    ! Whole contiguous arrays, including the ORIGINAL global radial table.
    ! open consumes these inputs synchronously and keeps its own generation.
    rc = aug_open(ctx, INT(ngm,c_int), INT(nat,c_int), INT(SIZE(rowptr)-1,c_int), INT(SIZE(harm),c_int), &
                  INT(nr,c_int), INT(nc,c_int), INT(ny,c_int), omega, tpiba, dq, g, qmod, ylm, tab_qrad, &
                  rowptr, harm, col, cr, ci, first, counts, c_loc(phase(1,1)))
    CALL check_backend('open', rc)
    CALL require(c_associated(ctx), 'open returned no context')
    CALL MOVE_ALLOC(counts,count_atom)
    ok = .TRUE.
  END FUNCTION

  LOGICAL FUNCTION make_terms(nijv, first, counts, rowptr, harm, col, cr, ci) RESULT(ok)
    USE uspp, ONLY : indv, nhtolm, lpx, lpl, ap, nlx
    USE uspp_param, ONLY : nbetam
    INTEGER, INTENT(IN) :: nijv
    INTEGER(c_int), ALLOCATABLE, INTENT(OUT) :: first(:), counts(:), rowptr(:), harm(:), col(:)
    REAL(c_double), ALLOCATABLE, INTENT(OUT) :: cr(:), ci(:)
    INTEGER, ALLOCATABLE :: start_type(:), count_type(:)
    INTEGER :: nt, ih, jh, row, npair, nterm, iv, jv, n, m, it, lp, l, nb, mb, ijv
    INTEGER(c_int64_t) :: nij
    COMPLEX(dp) :: coeff

    ok = .FALSE.
    CALL require(ALLOCATED(nh) .AND. ALLOCATED(ityp) .AND. ALLOCATED(indv) .AND. ALLOCATED(nhtolm), 'missing US indices')
    CALL require(SIZE(nh) == nsp .AND. LBOUND(nh,1) == 1 .AND. SIZE(ityp) == nat .AND. LBOUND(ityp,1) == 1, 'atom/type shape')
    CALL require(ALL(ityp >= 1) .AND. ALL(ityp <= nsp) .AND. ALL(nh >= 0) .AND. MAXVAL(nh) == nhm, 'invalid atom/type map')
    CALL require(ALL(SHAPE(indv) == [nhm,nsp]) .AND. ALL(SHAPE(nhtolm) == [nhm,nsp]) .AND. &
                 ALL(LBOUND(indv) == 1) .AND. ALL(LBOUND(nhtolm) == 1), 'projector shape')
    ALLOCATE(start_type(nsp), count_type(nsp), first(nat), counts(nat))
    start_type = 0
    count_type = 0
    npair = 0
    DO nt = 1, nsp
       IF (.NOT. upf(nt)%tvanp .OR. .NOT. ANY(ityp == nt)) CYCLE
       n = nh(nt)
       nij = INT(n,c_int64_t)*(INT(n,c_int64_t)+1)/2
       IF (nij + npair >= max_index) RETURN ! room for npair+1 row pointers
       start_type(nt) = npair
       count_type(nt) = INT(nij)
       npair = npair + INT(nij)
       CALL require(ALL(indv(1:n,nt) >= 1) .AND. ALL(indv(1:n,nt) <= upf(nt)%nbeta) .AND. &
                    upf(nt)%nbeta <= nbetam, 'invalid radial projector index')
       CALL require(ALL(nhtolm(1:n,nt) >= 1) .AND. ALL(nhtolm(1:n,nt) <= nlx), 'invalid angular projector index')
    END DO
    IF (npair == 0) RETURN
    first = start_type(ityp)
    counts = count_type(ityp) ! NC atoms consume NO entries in the per-call buffer.

    ALLOCATE(rowptr(0:npair))
    row = 0
    rowptr(0) = 0
    DO nt = 1, nsp
       IF (count_type(nt) == 0) CYCLE
       DO ih = 1, nh(nt)
          DO jh = ih, nh(nt)
             n = lpx(nhtolm(ih,nt),nhtolm(jh,nt))
             CALL require(n >= 0 .AND. n <= SIZE(lpl,3), 'invalid angular product length')
             IF (INT(rowptr(row),c_int64_t)+n > max_index) RETURN
             rowptr(row+1) = rowptr(row)+n
             row = row+1
          END DO
       END DO
    END DO
    nterm = rowptr(npair)
    IF (nterm == 0) RETURN
    ALLOCATE(harm(nterm), col(nterm), cr(nterm), ci(nterm))
    row = 0
    DO nt = 1, nsp
       IF (count_type(nt) == 0) CYCLE
       DO ih = 1, nh(nt)
          iv = nhtolm(ih,nt)
          DO jh = ih, nh(nt)
             jv = nhtolm(jh,nt)
             nb = MAX(indv(ih,nt),indv(jh,nt))
             mb = MIN(indv(ih,nt),indv(jh,nt))
             nij = INT(nb,c_int64_t)*(nb-1)/2+mb
             CALL require(nij >= 1 .AND. nij <= nijv, 'invalid radial pair')
             ijv = INT(nij)
             DO m = 1, lpx(iv,jv)
                it = rowptr(row)+m
                lp = lpl(iv,jv,m)
                CALL require(lp >= 1 .AND. lp <= MIN(lmaxq*lmaxq,49,SIZE(ap,1)), 'invalid angular product')
                l = INT(SQRT(REAL(lp-1,dp))) ! physical L; tab_qrad is indexed by L+1
                harm(it) = lp-1
                col(it) = ijv-1 + nijv*(l + lmaxq*(nt-1)) ! zero-based GLOBAL column; radial coordinate fastest
                CALL require(ieee_is_finite(ap(lp,iv,jv)), 'nonfinite angular coefficient')
                coeff = (0.0_dp,-1.0_dp)**l * ap(lp,iv,jv)
                cr(it) = REAL(coeff,dp)
                ci(it) = AIMAG(coeff)
             END DO
             row = row+1
          END DO
       END DO
    END DO
    ok = .TRUE.
  END FUNCTION

  ! Only the allocation of vg and packed is reused. Refresh their VALUES on
  ! every operation, even when the caller reuses the same V/becsum storage.
  SUBROUTINE transform_v(vr, skip_vltot)
    USE fft_rho, ONLY : rho_r2g
    USE scf, ONLY : vltot
    REAL(dp), INTENT(IN) :: vr(:,:)
    LOGICAL, INTENT(IN) :: skip_vltot
    CALL require(ALL(SHAPE(vr) == [dfftp%nnr,1]), 'unexpected scalar potential shape')
    IF (skip_vltot) THEN
       CALL rho_r2g(dfftp, vr, vg, igs=1)
    ELSE
       CALL require(ALLOCATED(vltot), 'missing local potential')
       CALL require(SIZE(vltot) == dfftp%nnr, 'unexpected local potential shape')
       CALL rho_r2g(dfftp, vr, vg, v=vltot, igs=1)
    END IF
  END SUBROUTINE

  SUBROUTINE pack_weights()
    USE uspp, ONLY : becsum
    INTEGER :: a, n, off
    CALL require(ALLOCATED(becsum), 'missing augmentation weights')
    CALL require(INT(SIZE(becsum,1),c_int64_t) == INT(nhm,c_int64_t)*(INT(nhm,c_int64_t)+1)/2 .AND. &
                 SIZE(becsum,2) == nat .AND. SIZE(becsum,3) == 1 .AND. ALL(LBOUND(becsum) == 1), 'becsum shape')
    off = 0
    DO a = 1, nat
       n = count_atom(a)
       IF (n == 0) CYCLE
       packed(off+1:off+n) = becsum(1:n,a,1) ! QE has already doubled off-diagonal terms.
       off = off+n
    END DO
  END SUBROUTINE

  LOGICAL FUNCTION try_dcu_aug_density(rho) RESULT(done)
    COMPLEX(dp), CONTIGUOUS, TARGET, INTENT(INOUT) :: rho(:,:)
    done = ready()
    IF (.NOT. done) RETURN
    CALL require(ALL(SHAPE(rho) == [ngm,1]), 'rho shape')
    CALL pack_weights()
    CALL check_backend('density', aug_density(ctx,packed,c_loc(rho(1,1)))) ! INOUT, not just the increment
  END FUNCTION

  LOGICAL FUNCTION try_dcu_aug_newq(vr, deeq, skip_vltot) RESULT(done)
    REAL(dp), INTENT(IN) :: vr(:,:)
    REAL(dp), INTENT(INOUT) :: deeq(:,:,:,:)
    LOGICAL, INTENT(IN) :: skip_vltot
    INTEGER :: a, ih, jh, n, i
    done = ready()
    IF (.NOT. done) RETURN
    CALL require(ALL(SHAPE(deeq) == [nhm,nhm,nat,1]), 'deeq shape')
    CALL transform_v(vr,skip_vltot)
    CALL check_backend('newd', aug_newd(ctx,c_loc(vg(1,1)),packed))
    deeq = 0.0_dp ! including NC atoms and padding; newd_us still adds the bare ionic D
    i = 0
    DO a = 1, nat
       IF (count_atom(a) == 0) CYCLE
       n = nh(ityp(a))
       DO ih = 1, n
          DO jh = ih, n
             i = i+1
             deeq(ih,jh,a,1) = packed(i)
             deeq(jh,ih,a,1) = packed(i)
          END DO
       END DO
    END DO
  END FUNCTION

  LOGICAL FUNCTION try_dcu_aug_force(forcenl) RESULT(done)
    USE scf, ONLY : v
    REAL(dp), INTENT(INOUT) :: forcenl(:,:)
    REAL(c_double), ALLOCATABLE :: delta(:,:)
    INTEGER :: stat
    done = ready()
    IF (.NOT. done) RETURN
    CALL require(ALL(SHAPE(forcenl) == [3,nat]) .AND. ALLOCATED(v%of_r), 'force inputs')
    CALL pack_weights()
    CALL transform_v(v%of_r,.FALSE.) ! Unmodified V(G); backend includes -i*tpiba.
    ALLOCATE(delta(3,nat), STAT=stat)
    CALL require(stat == 0, 'cannot allocate force increments')
    CALL check_backend('force', aug_force(ctx,packed,c_loc(vg(1,1)),delta))
    forcenl = forcenl + delta
  END FUNCTION

  LOGICAL FUNCTION try_dcu_aug_stress(sigmanlc) RESULT(done)
    USE scf, ONLY : v
    REAL(dp), INTENT(INOUT) :: sigmanlc(:,:)
    REAL(c_double), ALLOCATABLE, TARGET :: dylm(:,:), dy3(:,:,:)
    REAL(c_double) :: s(3), delta(3,3)
    INTEGER :: ipol, ny, stat
    LOGICAL :: hostdy
    done = ready()
    IF (.NOT. done) RETURN
    CALL require(ALL(SHAPE(sigmanlc) == [3,3]) .AND. ALLOCATED(v%of_r), 'stress inputs')
    CALL pack_weights()
    CALL transform_v(v%of_r,.FALSE.)
    IF (env_one('QE_DCU_AUG_STRESS_DY_DEVICE')) THEN
       IF (env_one('QE_DCU_AUG_STRESS_HOSTDY')) &
          CALL require(.FALSE., 'device-dY and host-dY stress are mutually exclusive')
       CALL check_backend('stress3_g',aug_stress3_g(ctx,c_loc(g(1,1)),c_loc(gg(1)),packed,c_loc(vg(1,1)),delta))
       sigmanlc = sigmanlc + delta
       RETURN
    END IF
    hostdy = env_one('QE_DCU_AUG_STRESS_HOSTDY')
#ifdef QE_DCU_AUG_STREAM
    IF (hostdy .AND. env_one('QE_DCU_AUG_STREAM')) &
       CALL require(.FALSE., 'QE_DCU_AUG_STREAM and QE_DCU_AUG_STRESS_HOSTDY are mutually exclusive')
#endif
    IF (hostdy) THEN
       ! One contiguous allocation keeps all three stock dylmr2 planes alive
       ! through the single synchronous ABI call; direction is the slow index.
       ny = lmaxq*lmaxq
       ALLOCATE(dy3(ngm,ny,3), STAT=stat)
       CALL require(stat == 0, 'cannot allocate three host derivative harmonic planes')
       DO ipol = 1, 3
          CALL dylmr2(ny, ngm, g, gg, dy3(:,:,ipol), ipol)
       END DO
       CALL check_backend('stress3_dy',aug_stress3_dy(ctx,c_loc(dy3(1,1,1)),packed,c_loc(vg(1,1)),delta))
       sigmanlc = sigmanlc + delta
       RETURN
    END IF
#ifdef QE_DCU_AUG_STREAM
    IF (env_one('QE_DCU_AUG_STREAM')) THEN
       ! No host dylmr2, no large derivative buffer, one complete stress tensor.
       CALL check_backend('stress3',aug_stress3(ctx,gg,packed,c_loc(vg(1,1)),delta))
       sigmanlc = sigmanlc + delta
       RETURN
    END IF
#endif
    ny = lmaxq*lmaxq
    ALLOCATE(dylm(ngm,ny), STAT=stat) ! one direction at a time, never three full derivative tables
    CALL require(stat == 0, 'cannot allocate derivative harmonics')
    DO ipol = 1, 3
       CALL dylmr2(ny, ngm, g, gg, dylm, ipol)
       CALL check_backend('stress', aug_stress(ctx,INT(ipol-1,c_int),dylm,packed,c_loc(vg(1,1)),s))
       delta(ipol,:) = s
    END DO
    sigmanlc = sigmanlc + delta ! already includes -omega; caller retains final -1/omega and symmetry
  END FUNCTION
END MODULE dcu_aug_iface
