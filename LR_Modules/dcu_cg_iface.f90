! SPDX-License-Identifier: GPL-2.0-only
! Host bridge for the static ch_psi_all / cg_psi pair, not a generic CG solver.
MODULE dcu_cg_iface
   USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_int64_t, c_double, c_ptr, c_loc, c_null_ptr
   USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
   USE kinds, ONLY : dp
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: try_dcu_cgsolve

   INTERFACE
      FUNCTION dcu_cgsolve(nx, ny, nz, lda, n, nb, k, nkb, map1, v, t, beta, dmat, qmat, &
                           ev, alpha, e, hdiag, rhs, x, ethr, maxter, kter, conv, anorm, dbecq) &
                           BIND(C, NAME='qe_dcu_cgsolve') RESULT(status)
         IMPORT :: c_int, c_double, c_ptr
         INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, nb, k, nkb, maxter
         INTEGER(c_int), INTENT(IN) :: map1(*)
         REAL(c_double), VALUE :: alpha, ethr
         REAL(c_double), INTENT(IN) :: v(*), t(*), dmat(*), qmat(*), e(*), hdiag(*)
         TYPE(c_ptr), VALUE :: beta, ev, rhs, x, dbecq
         INTEGER(c_int), INTENT(OUT) :: kter, conv
         REAL(c_double), INTENT(OUT) :: anorm
         INTEGER(c_int) :: status
      END FUNCTION
   END INTERFACE
CONTAINS
   LOGICAL FUNCTION try_dcu_cgsolve(ikk, ikq, time_reversed, exclude_hubbard, hdiag, rhs, x, dbecq, &
                                    ethr, kter, conv, anorm) RESULT(done)
      USE control_lr, ONLY : nbnd_occ, alpha_pv
      USE eqv, ONLY : evq
      USE fft_base, ONLY : dffts
      USE ions_base, ONLY : nat, ityp
      USE klist, ONLY : nks, ngk, igk_k
      USE lsda_mod, ONLY : current_spin
      USE scf, ONLY : vrs
      USE uspp, ONLY : nkb, vkb, ofsbeta, deeq, qq_at
      USE uspp_param, ONLY : nh, upf
      USE wvfct, ONLY : npwx, nbnd, g2kin, et, current_k
      INTEGER, INTENT(IN) :: ikk, ikq
      LOGICAL, INTENT(IN) :: time_reversed, exclude_hubbard
      REAL(dp), INTENT(IN), CONTIGUOUS :: hdiag(:,:)
      COMPLEX(dp), INTENT(IN), CONTIGUOUS, TARGET :: rhs(:,:)
      COMPLEX(dp), INTENT(INOUT), CONTIGUOUS :: x(:,:)
      COMPLEX(dp), INTENT(OUT), CONTIGUOUS, TARGET, OPTIONAL :: dbecq(:,:)
      REAL(dp), INTENT(IN) :: ethr
      ! INOUT: even the scalar results remain untouched on a declined call.
      INTEGER, INTENT(INOUT) :: kter
      LOGICAL, INTENT(INOUT) :: conv
      REAL(dp), INTENT(INOUT) :: anorm
      INTEGER(c_int), PARAMETER :: maxter = 400_c_int ! cgsolve_all (not control_lr's SCF bound)
      INTEGER(c_int) :: status, kter_out, conv_out
      REAL(c_double) :: norm_out
      INTEGER :: n, nb, k, ig, ir, na, nt, lo, hi, ierr, length
      CHARACTER :: flag
      INTEGER(c_int), ALLOCATABLE :: map1(:)
      LOGICAL, ALLOCATABLE :: seen(:)
      REAL(dp), ALLOCATABLE :: dmat(:,:), qmat(:,:)
      COMPLEX(dp), ALLOCATABLE, TARGET :: x_trial(:,:)
      TYPE(c_ptr) :: beta, bec_ptr

      done = .FALSE.
      CALL get_environment_variable('QE_DCU_CG', flag, length=length, status=ierr)
      IF (ierr /= 0 .OR. length /= 1 .OR. flag /= '1') RETURN
      IF (time_reversed .OR. exclude_hubbard .OR. ikk /= ikq) RETURN
      IF (.NOT. supported_mode()) RETURN
      IF (.NOT. supported_grid()) RETURN

      ! Match the two *different uses* of nbnd_occ in the caller and ch_psi_all_k.
      ! At Gamma q, ikmk=ikk and ikqs(ik)=ikq=ikk. Use the actual prepared
      ! g2kin, beta, evq, eigenvalues and preconditioner; never regenerate them.
      IF (ikk < 1 .OR. ikq > nks) RETURN
      IF (.NOT. ALLOCATED(ngk) .OR. .NOT. ALLOCATED(nbnd_occ) .OR. .NOT. ALLOCATED(igk_k)) RETURN
      IF (ikq > SIZE(ngk) .OR. ikq > SIZE(igk_k,2) .OR. MAX(ikk,ikq) > SIZE(nbnd_occ)) RETURN
      n = ngk(ikq)
      nb = nbnd_occ(ikk)
      k = nbnd_occ(ikq)
      IF (n < 1 .OR. n > MIN(npwx, SIZE(igk_k,1), dffts%nnr) .OR. nkb < 0) RETURN
      IF (MIN(nb,k) < 1 .OR. MAX(nb,k) > nbnd) RETURN
      ! Conservative limits for the single-grid FFT, BLAS and device indexing.
      IF (INT(npwx,c_int64_t) * MAX(nb,k,nkb) > HUGE(0_c_int)) RETURN
      IF (INT(nkb,c_int64_t) * nkb > HUGE(0_c_int)) RETURN
      IF (INT(dffts%nnr,c_int64_t) * MAX(nb,k) > HUGE(0_c_int)) RETURN
      IF (.NOT. ASSOCIATED(evq)) RETURN
      IF (.NOT. IS_CONTIGUOUS(evq) .OR. ANY(LBOUND(evq) /= 1)) RETURN
      IF (ANY([SIZE(x,1), SIZE(rhs,1), SIZE(hdiag,1), SIZE(evq,1)] /= npwx)) RETURN
      IF (MIN(SIZE(x,2), SIZE(rhs,2), SIZE(hdiag,2)) < nb .OR. SIZE(evq,2) < k) RETURN
      IF (.NOT. ALLOCATED(et) .OR. .NOT. ALLOCATED(g2kin) .OR. .NOT. ALLOCATED(vrs)) RETURN
      IF (SIZE(et,1) < nb .OR. SIZE(et,2) < ikk .OR. SIZE(g2kin) < n) RETURN
      ! vrs may be *allocated* on dfftp. Only its leading smooth grid is used by h_psi.
      IF (SIZE(vrs,1) < dffts%nnr .OR. SIZE(vrs,2) < current_spin) RETURN
      IF (.NOT. ieee_is_finite(ethr) .OR. .NOT. ieee_is_finite(alpha_pv)) RETURN
      IF (ethr <= 0.0_dp .OR. alpha_pv < 0.0_dp) RETURN
      IF (.NOT. ALL(ieee_is_finite(et(1:nb,ikk)))) RETURN
      ! V, T, beta, D and Q finiteness is checked on the device after upload,
      ! before any setup GEMM; the existing setup barrier returns the fault flag.
      ! PCG's initial_residual checks every active x, A*x-rhs and hdiag in-stream;
      ! each take_step checks the updated x and residual.  The device setup
      ! validates V, T, beta, D and Q before any setup GEMM.
      ! The host CG takes residual dots over npwx. Nonzero RHS padding would
      ! change its stopping test, but is never uploaded by the resident solver.
      IF (.NOT. ALL(finite_z(rhs(n+1:,1:nb)))) RETURN
      IF (ANY(rhs(n+1:,1:nb) /= (0.0_dp,0.0_dp))) RETURN
      IF (.NOT. supported_projectors(n)) RETURN

      ALLOCATE(map1(n), seen(dffts%nnr), STAT=ierr)
      IF (ierr /= 0) RETURN
      seen = .FALSE.
      DO ig = 1, n
         ir = igk_k(ig,ikq)
         IF (ir < 1 .OR. ir > SIZE(dffts%nl)) RETURN
         ir = dffts%nl(ir)
         IF (ir < 1 .OR. ir > dffts%nnr) RETURN
         IF (seen(ir)) RETURN
         seen(ir) = .TRUE.
         map1(ig) = INT(ir,c_int) ! one-based, including for a shifted electronic k
      END DO
      DEALLOCATE(seen)
      ALLOCATE(dmat(MAX(1,nkb),MAX(1,nkb)), qmat(MAX(1,nkb),MAX(1,nkb)), x_trial(npwx,nb), STAT=ierr)
      IF (ierr /= 0) RETURN

      ! Committed to this backend. Time assembly, data movement, solve and copy-back;
      ! never charge a rejected call (or a subsequent host solve) a second time.
      CALL start_clock('cgsolve')
      dmat = 0.0_dp
      qmat = 0.0_dp
      beta = c_null_ptr
      IF (nkb > 0) THEN
         beta = c_loc(vkb(1,1))
         DO na = 1, nat
            nt = ityp(na)
            IF (nh(nt) == 0) CYCLE
            lo = ofsbeta(na) + 1
            hi = ofsbeta(na) + nh(nt)
            ! add_vuspsi_k uses the full per-atom D (also for NC); s_psi_k
            ! uses per-atom qq_at only for US atoms, including in mixed cells.
            dmat(lo:hi,lo:hi) = deeq(1:nh(nt),1:nh(nt),na,current_spin)
            IF (upf(nt)%tvanp) qmat(lo:hi,lo:hi) = qq_at(1:nh(nt),1:nh(nt),na)
         END DO
      END IF
      x_trial(1:n,:) = x(1:n,1:nb)
      x_trial(n+1:,:) = (0.0_dp,0.0_dp)
      bec_ptr = c_null_ptr
      IF (PRESENT(dbecq)) THEN
         IF (SIZE(dbecq,1) < nkb .OR. SIZE(dbecq,2) < nb .OR. .NOT. IS_CONTIGUOUS(dbecq)) RETURN
         IF (nkb > 0) bec_ptr = c_loc(dbecq(1,1))
      END IF
      status = dcu_cgsolve(INT(dffts%nr1,c_int), INT(dffts%nr2,c_int), INT(dffts%nr3,c_int), &
                           INT(npwx,c_int), INT(n,c_int), INT(nb,c_int), INT(k,c_int), INT(nkb,c_int), &
                           map1, vrs(:,current_spin), g2kin, beta, dmat, qmat, c_loc(evq(1,1)), alpha_pv, &
                           et(:,ikk), hdiag, c_loc(rhs(1,1)), c_loc(x_trial(1,1)), ethr, maxter, &
                           kter_out, conv_out, norm_out, bec_ptr)
      IF (status /= 0) CALL errore('try_dcu_cgsolve','resident solver failed; no CPU replay',1)
      IF (kter_out < 1 .OR. kter_out > maxter .OR. (conv_out /= 0 .AND. conv_out /= 1) .OR. &
          .NOT. ieee_is_finite(norm_out)) CALL errore('try_dcu_cgsolve','invalid resident solver result',1)
      IF (norm_out < 0.0_dp .OR. (conv_out == 1 .AND. norm_out >= ethr) .OR. &
          .NOT. ALL(finite_z(x_trial(1:n,:)))) CALL errore('try_dcu_cgsolve','invalid resident solution',1)
          IF (PRESENT(dbecq) .AND. nkb > 0) THEN
             IF (.NOT. ALL(finite_z(dbecq(1:nkb,1:nb)))) &
                CALL errore('try_dcu_cgsolve','invalid resident beta projection',1)
          END IF
      ! ch_psi_all leaves current_k at k+q. The temporary use_bgrp_in_hpsi
      ! change in cgsolve_all never escapes that routine; no H/S callback here needs it.
      current_k = ikq
      x(1:n,1:nb) = x_trial(1:n,:) ! preserve inactive bands and the caller's x padding
      kter = kter_out
      conv = conv_out == 1
      anorm = norm_out
      done = .TRUE.
      CALL stop_clock('cgsolve')
   END FUNCTION

   LOGICAL FUNCTION supported_mode() RESULT(ok)
      USE bp, ONLY : lelfield, lberry, lorbm
      USE constrained_dfpt, ONLY : cdfpt
      USE control_flags, ONLY : use_gpu, gamma_only, scissor, sic, tqr, tq_smoothing, tbeta_smoothing, &
                                llondon, ldftd3, ts_vdw, mbd_vdw, lxdm, lensemb, do_makov_payne, lecrpa, tddfpt
      USE control_lr, ONLY : lgamma, lrpa, lnoloc, lnolr
      USE Coul_cut_2D, ONLY : do_cutoff_2D
      USE esm, ONLY : do_comp_esm
      USE fcp_module, ONLY : lfcp
      USE fixed_occ, ONLY : tfixed_occ
      USE funct, ONLY : get_dft_short, dft_is_nonlocc
      USE gcscf_module, ONLY : lgcscf
      USE klist, ONLY : ltetra, two_fermi_energies
      USE ldaU, ONLY : lda_plus_u
      USE lsda_mod, ONLY : nspin, current_spin, lsda
      USE martyna_tuckerman, ONLY : do_comp_mt
      USE noncollin_module, ONLY : npol, noncolin, lspinorb, domag, nspin_mag, i_cons
      USE paw_variables, ONLY : okpaw
      USE qpoint, ONLY : xq
      USE realus, ONLY : real_space
      USE rism_module, ONLY : lrism
      USE rism3d_facade, ONLY : lrism3d
      USE solvmol, ONLY : nsolV
      USE two_chem, ONLY : twochem
      USE xc_lib, ONLY : exx_is_active, xclib_dft_is, xclib_dft_is_libxc
      ok = .FALSE.
#if defined(_OPENACC) || defined(__CUDA) || defined(__FAST_MATH__) || defined(__ENVIRON) || \
    defined(__OSCDFT) || defined(__LEGACY_PLUGINS) || defined(QE_DCU_CG_PLUGINS)
      ! Do not infer host coherence or plugin state from flags that ph.x need not initialize.
      RETURN
#endif
      IF (use_gpu .OR. gamma_only .OR. noncolin .OR. lspinorb .OR. domag .OR. lsda .OR. i_cons /= 0) RETURN
      IF (npol /= 1 .OR. nspin /= 1 .OR. nspin_mag /= 1 .OR. current_spin /= 1) RETURN
      IF (.NOT. lgamma .OR. ANY(xq /= 0.0_dp) .OR. cdfpt .OR. twochem .OR. two_fermi_energies) RETURN
      IF (tfixed_occ .OR. ltetra .OR. lrpa .OR. lnoloc .OR. lnolr .OR. lecrpa .OR. tddfpt) RETURN
      IF (okpaw .OR. real_space .OR. tqr .OR. tq_smoothing .OR. tbeta_smoothing) RETURN
      IF (lda_plus_u .OR. scissor .OR. sic .OR. lelfield .OR. lberry .OR. lorbm) RETURN
      IF (lrism .OR. lrism3d .OR. nsolV /= 0 .OR. lfcp .OR. lgcscf) RETURN
      IF (do_comp_mt .OR. do_comp_esm .OR. do_cutoff_2D .OR. do_makov_payne) RETURN
      IF (llondon .OR. ldftd3 .OR. ts_vdw .OR. mbd_vdw .OR. lxdm .OR. lensemb) RETURN
      IF (exx_is_active() .OR. xclib_dft_is('hybrid') .OR. xclib_dft_is('meta')) RETURN
      IF (dft_is_nonlocc() .OR. xclib_dft_is_libxc('ANY')) RETURN
      SELECT CASE (get_dft_short())
      CASE ('PBE', 'PZ')
         ok = .TRUE.
      END SELECT
   END FUNCTION

   LOGICAL FUNCTION supported_grid() RESULT(ok)
      USE fft_base, ONLY : d => dffts
      USE mp, ONLY : mp_size
      USE mp_bands, ONLY : nbgrp, nproc_bgrp, intra_bgrp_comm, inter_bgrp_comm, ntask_groups
      ok = .FALSE.
      ! K-point parallelism may use several one-rank task groups. The resident
      ! solver needs a complete local band/FFT slab, not a single global rank.
      IF (nbgrp /= 1 .OR. nproc_bgrp /= 1) RETURN
      IF (mp_size(intra_bgrp_comm) /= 1) RETURN
      IF (d%lpara .OR. d%lgamma .OR. d%has_task_groups .OR. d%nproc /= 1) RETURN
      IF (d%nproc2 /= 1 .OR. d%nproc3 /= 1 .OR. d%my_nr2p /= d%nr2 .OR. d%my_nr3p /= d%nr3) RETURN
      IF (d%nr1 /= d%nr1x .OR. d%nr2 /= d%nr2x .OR. d%nr3 /= d%nr3x) RETURN
      IF (MIN(d%nr1,d%nr2,d%nr3,d%nnr) < 1 .OR. .NOT. ALLOCATED(d%nl)) RETURN
      IF (INT(d%nr1,c_int64_t)*d%nr2 > d%nnr) RETURN
      ok = INT(d%nr1,c_int64_t)*d%nr2*d%nr3 == d%nnr
   END FUNCTION

   LOGICAL FUNCTION supported_projectors(n) RESULT(ok)
      USE ions_base, ONLY : ityp, nat, nsp
      USE lsda_mod, ONLY : current_spin
      USE uspp, ONLY : nkb, vkb, ofsbeta, okvan, deeq, qq_at
      USE uspp_param, ONLY : upf, nh, nhm
      USE wvfct, ONLY : npwx
      INTEGER, INTENT(IN) :: n
      INTEGER :: ofs, na, nt, m
      ok = .FALSE.
      IF (MIN(nat,nsp) < 1 .OR. .NOT. ALLOCATED(ityp) .OR. .NOT. ALLOCATED(ofsbeta)) RETURN
      IF (.NOT. ALLOCATED(nh) .OR. .NOT. ALLOCATED(upf)) RETURN
      IF (MIN(SIZE(nh),SIZE(upf)) < nsp .OR. MIN(SIZE(ityp),SIZE(ofsbeta)) < nat) RETURN
      IF (ANY(ityp(1:nat) < 1) .OR. ANY(ityp(1:nat) > nsp)) RETURN
      IF (ANY(upf(1:nsp)%tvanp) .NEQV. okvan) RETURN
      IF (nkb > 0) THEN
         IF (.NOT. ALLOCATED(vkb) .OR. .NOT. ALLOCATED(deeq)) RETURN
         IF (SIZE(vkb,1) /= npwx .OR. SIZE(vkb,2) < nkb) RETURN
         IF (MIN(SIZE(deeq,1),SIZE(deeq,2)) < nhm .OR. SIZE(deeq,3) < nat .OR. SIZE(deeq,4) < current_spin) RETURN
      END IF
      IF (okvan) THEN
         IF (nkb == 0 .OR. .NOT. ALLOCATED(qq_at)) RETURN
         IF (MIN(SIZE(qq_at,1),SIZE(qq_at,2)) < nhm .OR. SIZE(qq_at,3) < nat) RETURN
      END IF
      ! init_us_1 lays out projector columns by species, then by atom of that species.
      ! Check for gaps, overlaps, and inconsistent counts before starting the solve.
      ofs = 0
      DO nt = 1, nsp
         IF (upf(nt)%tpawp .OR. upf(nt)%has_so .OR. upf(nt)%tcoulombp) RETURN
         SELECT CASE (upf(nt)%typ)
         CASE ('NC')
            IF (upf(nt)%tvanp) RETURN
         CASE ('US', 'USPP')
            IF (.NOT. upf(nt)%tvanp) RETURN
         CASE DEFAULT
            RETURN
         END SELECT
         m = nh(nt)
         IF (m < 0 .OR. m > nhm) RETURN
         DO na = 1, nat
            IF (ityp(na) /= nt) CYCLE
            IF (ofsbeta(na) /= ofs .OR. m > nkb-ofs) RETURN
            ofs = ofs + m
            IF (m == 0) CYCLE
            IF (upf(nt)%tvanp) THEN
               ! U=S*evq gives U U^H = S evq evq^H S precisely for Hermitian S.
               IF (ANY(qq_at(1:m,1:m,na) /= TRANSPOSE(qq_at(1:m,1:m,na)))) RETURN
            END IF
         END DO
      END DO
      ok = ofs == nkb
   END FUNCTION

   ELEMENTAL LOGICAL FUNCTION finite_z(z)
      COMPLEX(dp), INTENT(IN) :: z
      finite_z = ieee_is_finite(REAL(z,dp)) .AND. ieee_is_finite(AIMAG(z))
   END FUNCTION
END MODULE dcu_cg_iface
