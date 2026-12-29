! SPDX-License-Identifier: GPL-2.0-only
! Host bridge for ONE ordinary complex-k PW cegterg call, not a replacement for diag_bands.
! No cached geometry, communicator, potential, projectors or wavefunctions between calls.
#if defined(QE_DCU_DAVIDSON) && !defined(_OPENACC) && !defined(__CUDA) && !defined(__OPENMP_GPU) && !defined(__FAST_MATH__) \
 && !defined(__LEGACY_PLUGINS) && !defined(__ENVIRON) && !defined(__OSCDFT) && !defined(QE_DCU_DAVIDSON_PLUGINS) \
 && !defined(QE_DCU_AUG_PLUGINS) && !defined(QE_DCU_VXC_PLUGINS)
#define QE_DAV_HOST_BRIDGE
#endif
MODULE dcu_dav_iface
#ifdef QE_DAV_HOST_BRIDGE
  USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_int64_t, c_double, c_double_complex, c_ptr, c_null_ptr, &
                                          c_loc, c_associated, c_f_pointer, c_funptr, c_funloc, c_null_funptr
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite, ieee_value, ieee_quiet_nan
  USE kinds, ONLY : dp
#endif
  IMPLICIT NONE
  PRIVATE
#ifdef QE_DCU_DAVIDSON
  PUBLIC :: try_dcu_davidson
#endif
#ifdef QE_DAV_HOST_BRIDGE
  INTEGER(c_int), PARAMETER :: maxter = 20_c_int  ! KS_Solvers/Davidson/cegterg.f90
  INTEGER(c_int64_t), PARAMETER :: max_index = MIN(INT(HUGE(0_c_int),c_int64_t), INT(HUGE(0),c_int64_t))

  ! Frozen dcu_davidson.h. Arrays have no descriptors. The function pointer is BY VALUE.
  INTERFACE
     FUNCTION dav_solve(nx, ny, nz, lda, n, nvec, nvecx, nkb, map1, v, t, beta, d, q, &
                        hdiag, sdiag, btype, ethr, lrot, maxit, psi, e, notcnv, dav_iter, nhpsi, diag) &
                        BIND(C, NAME='qe_dcu_davidson') RESULT(rc)
       IMPORT :: c_int, c_double, c_ptr, c_funptr
       INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, nvec, nvecx, nkb, lrot, maxit
       INTEGER(c_int), INTENT(IN) :: map1(*), btype(*)
       REAL(c_double), INTENT(IN) :: v(*), t(*), d(*), q(*), hdiag(*), sdiag(*)
       REAL(c_double), VALUE :: ethr
       TYPE(c_ptr), VALUE :: beta, psi
       TYPE(c_funptr), VALUE :: diag
       REAL(c_double), INTENT(INOUT) :: e(*)
       INTEGER(c_int), INTENT(INOUT) :: notcnv, dav_iter, nhpsi
       INTEGER(c_int) :: rc
     END FUNCTION
      FUNCTION dav_solve_device(nx, ny, nz, lda, n, nvec, nvecx, nkb, map1, v, t, beta, d, q, &
                         hdiag, sdiag, btype, ethr, lrot, maxit, psi, e, notcnv, dav_iter, nhpsi, diag) &
                         BIND(C, NAME='qe_dcu_davidson_device_diag') RESULT(rc)
        IMPORT :: c_int, c_double, c_ptr, c_funptr
        INTEGER(c_int), VALUE :: nx, ny, nz, lda, n, nvec, nvecx, nkb, lrot, maxit
        INTEGER(c_int), INTENT(IN) :: map1(*), btype(*)
        REAL(c_double), INTENT(IN) :: v(*), t(*), d(*), q(*), hdiag(*), sdiag(*)
        REAL(c_double), VALUE :: ethr
        TYPE(c_ptr), VALUE :: beta, psi
        TYPE(c_funptr), VALUE :: diag
        REAL(c_double), INTENT(INOUT) :: e(*)
        INTEGER(c_int), INTENT(INOUT) :: notcnv, dav_iter, nhpsi
        INTEGER(c_int) :: rc
      END FUNCTION
  END INTERFACE
#endif
#ifdef QE_DCU_DAVIDSON
CONTAINS
  LOGICAL FUNCTION try_dcu_davidson(ik, n, lrot, notcnv, dav_iter, nhpsi) RESULT(done)
#ifdef QE_DAV_HOST_BRIDGE
    USE wvfct, ONLY : npwx, nbnd, nbndx, g2kin, et, btype, current_k
    USE wavefunctions, ONLY : evc
    USE klist, ONLY : nks, ngk, igk_k
    USE fft_base, ONLY : grid => dffts
    USE scf, ONLY : vrs
    USE g_psi_mod, ONLY : h_diag, s_diag
    USE control_flags, ONLY : ethr
    USE lsda_mod, ONLY : current_spin
    USE uspp, ONLY : nkb
    USE io_global, ONLY : stdout
#endif
    INTEGER, INTENT(IN) :: ik, n
    LOGICAL, INTENT(IN) :: lrot
    ! NOT INTENT(OUT): a declined attempt must not even undefine the caller's counters.
    INTEGER, INTENT(INOUT) :: notcnv, dav_iter, nhpsi
#ifdef QE_DAV_HOST_BRIDGE
    INTEGER(c_int), ALLOCATABLE :: map1(:), types(:)
    LOGICAL, ALLOCATABLE :: seen(:)
    REAL(c_double), ALLOCATABLE :: dd(:,:), qq(:,:), e(:)
    COMPLEX(c_double_complex), ALLOCATABLE, TARGET :: psi(:,:)
    TYPE(c_ptr) :: beta
    INTEGER :: i, ig, ix, ierr
    LOGICAL :: device_diag
    INTEGER(c_int) :: rc, nc, it, nhpsi_out
#endif
    done = .FALSE.
#ifdef QE_DAV_HOST_BRIDGE
    IF (.NOT. env_one('QE_DCU_DAV')) RETURN
    ! Sample once, before allocation/backend work. A declined attempt remains
    ! untouched and a selected solve can never switch to the callback mid-run.
    device_diag = env_one('QE_DCU_DAV_DEVICE_DIAG')
    IF (.NOT. supported_pw()) RETURN
    IF (.NOT. full_box()) RETURN
    IF (ik /= current_k .OR. ik < 1 .OR. ik > nks) RETURN
    IF (MIN(n,nbnd) < 1 .OR. n > MIN(npwx,grid%nnr) .OR. nkb < 0) RETURN
    IF (nbnd > nbndx/2 .OR. nbndx > n) RETURN
    ! C/BLAS dimensions and products, before allocating or narrowing to C int.
    IF (INT(npwx,c_int64_t)*MAX(nkb,nbndx) > max_index .OR. INT(nkb,c_int64_t)*nkb > max_index) RETURN
    IF (INT(grid%nnr,c_int64_t)*nbndx > max_index) RETURN
    IF (.NOT. ALLOCATED(ngk) .OR. .NOT. ALLOCATED(igk_k)) RETURN
    IF (LBOUND(ngk,1) /= 1 .OR. ANY(LBOUND(igk_k) /= 1)) RETURN
    IF (ik > MIN(SIZE(ngk),SIZE(igk_k,2)) .OR. n > SIZE(igk_k,1)) RETURN
    IF (n /= ngk(ik)) RETURN
    IF (.NOT. ALLOCATED(evc) .OR. .NOT. ALLOCATED(et) .OR. .NOT. ALLOCATED(btype)) RETURN
    IF (ANY(LBOUND(evc) /= 1) .OR. ANY(LBOUND(et) /= 1) .OR. ANY(LBOUND(btype) /= 1)) RETURN
    IF (SIZE(evc,1) /= npwx .OR. MIN(SIZE(evc,2),SIZE(et,1),SIZE(btype,1)) < nbnd) RETURN
    IF (ik > MIN(SIZE(et,2),SIZE(btype,2))) RETURN
    IF (.NOT. ALLOCATED(g2kin) .OR. .NOT. ALLOCATED(vrs)) RETURN
    IF (.NOT. ALLOCATED(h_diag) .OR. .NOT. ALLOCATED(s_diag)) RETURN
    IF (LBOUND(g2kin,1) /= 1 .OR. ANY(LBOUND(vrs) /= 1)) RETURN
    IF (ANY(LBOUND(h_diag) /= 1) .OR. ANY(LBOUND(s_diag) /= 1)) RETURN
    IF (SIZE(g2kin) < n .OR. SIZE(vrs,1) < grid%nnr .OR. SIZE(vrs,2) < current_spin) RETURN
    IF (ANY(SHAPE(h_diag) /= [npwx,1]) .OR. ANY(SHAPE(s_diag) /= [npwx,1])) RETURN
    IF (.NOT. ieee_is_finite(ethr)) RETURN
    IF (ethr <= 0.0_dp) RETURN
    IF (.NOT. ALL(ieee_is_finite(g2kin(1:n))) .OR. .NOT. ALL(ieee_is_finite(vrs(1:grid%nnr,current_spin)))) RETURN
    IF (.NOT. ALL(ieee_is_finite(h_diag(1:n,1))) .OR. .NOT. ALL(ieee_is_finite(s_diag(1:n,1)))) RETURN

    ALLOCATE(map1(n), seen(grid%nnr), STAT=ierr)
    IF (ierr /= 0) RETURN
    seen = .FALSE.
    DO i = 1, n
       ig = igk_k(i,ik)
       IF (ig < 1 .OR. ig > SIZE(grid%nl)) RETURN
       ix = grid%nl(ig)
       IF (ix < 1 .OR. ix > grid%nnr) RETURN
       IF (seen(ix)) RETURN
       map1(i) = INT(ix,c_int)  ! one-based smooth-box index, including for shifted k
       seen(ix) = .TRUE.
    END DO
    DEALLOCATE(seen)
    IF (.NOT. pack_projectors(n, beta, dd, qq)) RETURN
    ALLOCATE(types(nbnd), e(nbnd), psi(npwx,nbnd), STAT=ierr)
    IF (ierr /= 0) RETURN
    types = MERGE(1_c_int,0_c_int,btype(1:nbnd,ik) == 1)
    ! Only the active rows enter from QE. The rest are PRIVATE pitch padding.
    psi(1:n,:) = evc(1:n,1:nbnd)
    psi(n+1:,:) = (0.0_dp,0.0_dp)
    IF (.NOT. ALL(finite_z(psi(1:n,:)))) RETURN
    e = ieee_value(0.0_c_double,ieee_quiet_nan)  ! et is output, not an initial guess
    nc = -1; it = -1; nhpsi_out = -1
    ! V is the smooth prefix of a possibly DENSE allocation. h_diag/s_diag are
    ! the live outputs of usnldiag, NOT T+v(0) and 1. No PW transfers in diag.
    CALL start_clock('dcu_dav')
    IF (device_diag) THEN
       rc = dav_solve_device(INT(grid%nr1,c_int), INT(grid%nr2,c_int), INT(grid%nr3,c_int), &
                    INT(npwx,c_int), INT(n,c_int), INT(nbnd,c_int), INT(nbndx,c_int), INT(nkb,c_int), &
                    map1, vrs(1:grid%nnr,current_spin), g2kin(1:n), beta, dd, qq, h_diag(1:n,1), s_diag(1:n,1), &
                    types, ethr, MERGE(1_c_int,0_c_int,lrot), maxter, c_loc(psi(1,1)), e, nc, it, nhpsi_out, &
                    c_null_funptr)
    ELSE
       rc = dav_solve(INT(grid%nr1,c_int), INT(grid%nr2,c_int), INT(grid%nr3,c_int), &
                    INT(npwx,c_int), INT(n,c_int), INT(nbnd,c_int), INT(nbndx,c_int), INT(nkb,c_int), &
                    map1, vrs(1:grid%nnr,current_spin), g2kin(1:n), beta, dd, qq, h_diag(1:n,1), s_diag(1:n,1), &
                    types, ethr, MERGE(1_c_int,0_c_int,lrot), maxter, c_loc(psi(1,1)), e, nc, it, nhpsi_out, &
                    c_funloc(dav_diag_host))
    END IF
    CALL stop_clock('dcu_dav')
    IF (env_one('QE_DCU_DAV_TRACE')) WRITE(stdout,'(5x,a,11(1x,i0))') &
       'QE_DCU_DAV ik nx ny nz lda n nvec nvecx nkb lrot rc:', ik, grid%nr1, grid%nr2, grid%nr3, &
       npwx, n, nbnd, nbndx, nkb, MERGE(1,0,lrot), rc
    IF (rc == -1_c_int) RETURN                       ! unsupported; nothing published
    IF (rc /= 0) CALL fatal('resident solver failed',rc)
    IF (nc < 0 .OR. nc > nbnd .OR. it < 1 .OR. it > maxter .OR. nhpsi_out < nbnd) CALL fatal('invalid counters',1_c_int)
    IF (INT(nhpsi_out,c_int64_t) > INT(nbnd,c_int64_t)*(it+1)) CALL fatal('invalid H*psi count',1_c_int)
    IF (.NOT. ALL(ieee_is_finite(e)) .OR. .NOT. ALL(finite_z(psi(1:n,:)))) CALL fatal('nonfinite solution',1_c_int)
    IF (ANY(e(2:) < e(:nbnd-1))) CALL fatal('unordered roots',1_c_int)
    ! Commit once. Positive notcnv is a legitimate result for QE's OUTER retry loop.
    evc(1:n,1:nbnd) = psi(1:n,:)
    et(1:nbnd,ik) = e
    notcnv = INT(nc); dav_iter = INT(it); nhpsi = INT(nhpsi_out)
    done = .TRUE.
#endif
  END FUNCTION try_dcu_davidson
#endif
#ifdef QE_DAV_HOST_BRIDGE
  LOGICAL FUNCTION supported_pw() RESULT(ok)
    USE command_line_options, ONLY : library_init, command_line
    USE read_input, ONLY : has_been_read
    USE mp_world, ONLY : nproc
    USE mp_images, ONLY : nimage
    USE mp_pools, ONLY : npool
    USE mp_bands, ONLY : nbgrp, nproc_bgrp, ntask_groups
    USE mp_bands_util, ONLY : intra_bgrp_comm, inter_bgrp_comm, me_bgrp, root_bgrp, my_bgrp_id, root_bgrp_id
    USE mp, ONLY : mp_size
    USE control_flags, ONLY : isolve, use_para_diag, use_gpu, gamma_only, nstep, lscf, lmd, lbfgs, treinit_gvecs, &
                              restart, tqr, tq_smoothing, tbeta_smoothing, scissor, sic, lconstrain, textfor, &
                              llondon, ldftd3, ts_vdw, mbd_vdw, lxdm, lensemb
    USE input_parameters, ONLY : calculation, restart_mode, lberry, lelfield, lorbm, tefield, dipfield, gate, &
                                 assume_isolated, nextffield, use_wannier, lfcp, lgcscf, trism, tqmmm, &
                                 twochem, dmft, la2f, lecrpa
    USE starting_scf, ONLY : starting_wfc, starting_pot, startingconfig
    USE qmmm, ONLY : qmmm_mode
    USE cellmd, ONLY : lmovecell
    USE lsda_mod, ONLY : current_spin, nspin, lsda
    USE noncollin_module, ONLY : npol, nspin_mag, noncolin, domag, i_cons, lspinorb, lforcet
    USE ldaU, ONLY : lda_plus_u
    USE paw_variables, ONLY : okpaw
    USE realus, ONLY : real_space
    USE xc_lib, ONLY : xclib_get_dft_short, xclib_dft_is, xclib_dft_is_libxc, exx_is_active
    USE funct, ONLY : dft_is_nonlocc
    CHARACTER(LEN=LEN(command_line)) :: exe
    ok = .FALSE.
    IF (KIND(0) /= c_int .OR. dp /= c_double .OR. KIND((0.0_dp,0.0_dp)) /= c_double_complex) RETURN
    ! diag_bands is also called by c_bands_ph. Reject non-PW/library/driver invocations
    ! BEFORE reading PW namelist state. get_command_line has consumed recognized QE switches.
    IF (library_init .OR. .NOT. has_been_read) RETURN
    exe = ADJUSTL(command_line)
    IF (SCAN(TRIM(exe),' '//ACHAR(9)) /= 0 .OR. INDEX(exe,'manypw.x') /= 0) RETURN
    IF (exe(INDEX(exe,'/',BACK=.TRUE.)+1:) /= 'pw.x') RETURN
    IF (isolve /= 0 .OR. use_para_diag .OR. use_gpu) RETURN
    IF (nproc /= 1 .OR. nimage /= 1 .OR. npool /= 1 .OR. nbgrp /= 1 .OR. nproc_bgrp /= 1 .OR. ntask_groups /= 1) RETURN
    IF (me_bgrp /= 0 .OR. root_bgrp /= 0 .OR. my_bgrp_id /= 0 .OR. root_bgrp_id /= 0) RETURN
    IF (mp_size(intra_bgrp_comm) /= 1 .OR. mp_size(inter_bgrp_comm) /= 1) RETURN
    IF (calculation /= 'scf' .OR. .NOT. lscf .OR. nstep /= 1 .OR. lmd .OR. lbfgs .OR. lmovecell .OR. treinit_gvecs) RETURN
    IF (restart .OR. restart_mode /= 'from_scratch' .OR. startingconfig /= 'input' .OR. &
        starting_pot /= 'atomic' .OR. starting_wfc == 'file') RETURN
    IF (qmmm_mode >= 0 .OR. tqmmm .OR. nextffield /= 0 .OR. use_wannier) RETURN
    IF (gamma_only .OR. npol /= 1 .OR. nspin /= 1 .OR. nspin_mag /= 1 .OR. current_spin /= 1) RETURN
    IF (lsda .OR. noncolin .OR. domag .OR. i_cons /= 0 .OR. lspinorb .OR. lforcet) RETURN
    IF (okpaw .OR. real_space .OR. tqr .OR. tq_smoothing .OR. tbeta_smoothing) RETURN
    IF (lda_plus_u .OR. scissor .OR. sic .OR. dmft .OR. twochem .OR. la2f .OR. lecrpa .OR. lensemb) RETURN
    IF (lberry .OR. lelfield .OR. lorbm .OR. tefield .OR. dipfield .OR. gate .OR. assume_isolated /= 'none') RETURN
    IF (lfcp .OR. lgcscf .OR. trism .OR. lconstrain .OR. textfor) RETURN
    IF (llondon .OR. ldftd3 .OR. ts_vdw .OR. mbd_vdw .OR. lxdm .OR. dft_is_nonlocc()) RETURN
    IF (exx_is_active() .OR. xclib_dft_is('hybrid') .OR. xclib_dft_is('meta') .OR. xclib_dft_is_libxc('ANY')) RETURN
    ok = xclib_get_dft_short() == 'PBE'
  END FUNCTION supported_pw

  LOGICAL FUNCTION full_box() RESULT(ok)
    USE fft_base, ONLY : g => dffts
    ok = .FALSE.
    IF (g%lpara .OR. g%lgamma .OR. g%has_task_groups .OR. g%nproc /= 1 .OR. g%nproc2 /= 1 .OR. g%nproc3 /= 1) RETURN
    IF (g%my_i0r2p /= 0 .OR. g%my_i0r3p /= 0 .OR. g%my_nr2p /= g%nr2 .OR. g%my_nr3p /= g%nr3) RETURN
    IF (g%nr1 /= g%nr1x .OR. g%nr2 /= g%nr2x .OR. g%nr3 /= g%nr3x) RETURN
    IF (MIN(g%nr1,g%nr2,g%nr3,g%nnr) < 1 .OR. .NOT. ALLOCATED(g%nl)) RETURN
    IF (LBOUND(g%nl,1) /= 1 .OR. INT(g%nr1,c_int64_t)*g%nr2 > g%nnr) RETURN
    ok = INT(g%nr1,c_int64_t)*g%nr2*g%nr3 == g%nnr
  END FUNCTION full_box

  LOGICAL FUNCTION pack_projectors(n, beta, dd, qq) RESULT(ok)
    USE wvfct, ONLY : npwx
    USE ions_base, ONLY : nsp, nat, ityp
    USE uspp_param, ONLY : upf, nh, nhm
    USE uspp, ONLY : vkb, deeq, qq_at, ofsbeta, nkb, okvan
    USE lsda_mod, ONLY : current_spin
    INTEGER, INTENT(IN) :: n
    TYPE(c_ptr), INTENT(OUT) :: beta
    REAL(c_double), ALLOCATABLE, INTENT(OUT) :: dd(:,:), qq(:,:)
    INTEGER :: na, nt, m, lo, hi, ofs, ierr
    ok = .FALSE.
    beta = c_null_ptr
    IF (MIN(nat,nsp) < 1 .OR. .NOT. ALLOCATED(ityp) .OR. .NOT. ALLOCATED(ofsbeta)) RETURN
    IF (.NOT. ALLOCATED(upf) .OR. .NOT. ALLOCATED(nh)) RETURN
    IF (LBOUND(upf,1) /= 1 .OR. LBOUND(nh,1) /= 1 .OR. LBOUND(ityp,1) /= 1 .OR. LBOUND(ofsbeta,1) /= 1) RETURN
    IF (SIZE(upf) /= nsp .OR. SIZE(nh) /= nsp .OR. SIZE(ityp) /= nat .OR. SIZE(ofsbeta) /= nat) RETURN
    IF (ANY(ityp < 1) .OR. ANY(ityp > nsp) .OR. ANY(nh < 0) .OR. MAXVAL(nh) /= nhm) RETURN
    IF (ANY(upf%tpawp) .OR. ANY(upf%has_so) .OR. ANY(upf%rel == 'full') .OR. ANY(upf%tcoulombp)) RETURN
    IF (okvan .NEQV. ANY(upf%tvanp)) RETURN
    IF (nkb > 0) THEN
       IF (.NOT. ALLOCATED(vkb) .OR. .NOT. ALLOCATED(deeq)) RETURN
       IF (ANY(LBOUND(vkb) /= 1) .OR. ANY(LBOUND(deeq) /= 1)) RETURN
       IF (ANY(SHAPE(vkb) /= [npwx,nkb])) RETURN
       IF (MIN(SIZE(deeq,1),SIZE(deeq,2)) < nhm .OR. SIZE(deeq,3) < nat .OR. SIZE(deeq,4) < current_spin) RETURN
       IF (.NOT. ALL(finite_z(vkb(1:n,:)))) RETURN
       beta = c_loc(vkb(1,1))    ! the current k's B with leading dimension npwx (not n)
    END IF
    IF (okvan) THEN
       IF (nkb == 0 .OR. .NOT. ALLOCATED(qq_at)) RETURN
       IF (ANY(LBOUND(qq_at) /= 1)) RETURN
       IF (MIN(SIZE(qq_at,1),SIZE(qq_at,2)) < nhm .OR. SIZE(qq_at,3) < nat) RETURN
    END IF
    m = MAX(1,nkb)
    ALLOCATE(dd(m,m), qq(m,m), STAT=ierr)
    IF (ierr /= 0) RETURN
    dd = 0.0_dp
    qq = 0.0_dp
    ! init_us_1 orders B by SPECIES then atom; do not assume input atom order.
    ofs = 0
    DO nt = 1, nsp
       SELECT CASE (upf(nt)%typ)
       CASE ('NC')
          IF (upf(nt)%tvanp) RETURN
       CASE ('US','USPP')
          IF (.NOT. upf(nt)%tvanp) RETURN
       CASE DEFAULT
          RETURN
       END SELECT
       m = nh(nt)
       DO na = 1, nat
          IF (ityp(na) /= nt) CYCLE
          IF (ofsbeta(na) /= ofs .OR. m > nkb-ofs) RETURN
          IF (m == 0) CYCLE
          lo = ofsbeta(na)+1; hi = ofsbeta(na)+m
          ! Scalar add_vuspsi_k uses ALL D blocks including NC; s_psi_k uses
          ! only US Q blocks. Copy BOTH indices (also for multi-projector NC).
          dd(lo:hi,lo:hi) = deeq(1:m,1:m,na,current_spin)
          IF (upf(nt)%tvanp) qq(lo:hi,lo:hi) = qq_at(1:m,1:m,na)
          ofs = hi
       END DO
    END DO
    ok = ofs == nkb .AND. ALL(ieee_is_finite(dd)) .AND. ALL(ieee_is_finite(qq))
  END FUNCTION pack_projectors

  ! qe_dav_diag_fn: invoked synchronously on the calling QE/MPI thread, with
  ! disjoint HOST buffers. These are compact reduced matrices, never PW columns.
  FUNCTION dav_diag_host(n, roots, hp, sp, e, vp) BIND(C, NAME='qe_pw_dav_diag_host') RESULT(rc)
    USE mp_bands_util, ONLY : me_bgrp, root_bgrp, intra_bgrp_comm
    USE wvfct, ONLY : nbnd, nbndx
    INCLUDE 'laxlib_hi.fh'   ! same generated native diaghg interface used by cegterg
    INTEGER(c_int), VALUE :: n, roots
    TYPE(c_ptr), VALUE :: hp, sp, vp
    REAL(c_double), OPTIONAL, INTENT(OUT) :: e(*)  ! double *; NULL is invalid
    INTEGER(c_int) :: rc
    COMPLEX(c_double_complex), POINTER, CONTIGUOUS :: h(:,:), s(:,:), v(:,:)
    INTEGER :: dim, nr
    rc = 1_c_int
    IF (roots < 1 .OR. roots > n .OR. roots > nbnd .OR. n > nbndx) RETURN
    IF (.NOT. PRESENT(e) .OR. .NOT. c_associated(hp) .OR. .NOT. c_associated(sp) .OR. .NOT. c_associated(vp)) RETURN
    IF (c_associated(hp,sp) .OR. c_associated(hp,vp) .OR. c_associated(sp,vp)) RETURN
    dim = INT(n); nr = INT(roots)
    CALL c_f_pointer(hp,h,[dim,dim]); CALL c_f_pointer(sp,s,[dim,dim]); CALL c_f_pointer(vp,v,[dim,nr])
    ! Native Fortran integers by reference INSIDE this call, not the C ABI.
    ! LAPACK's ZHEGV/ZHEGVX return the lowest roots in ascending order as
    ! (e(i), v(:,i)); only e(1:nr), v(:,1:nr) are results. LDA=dim, not nbndx.
    ! The stock routine owns its intra-group broadcasts/errors. No outer reduction.
    CALL diaghg(dim,nr,h,s,dim,e(1:dim),v,me_bgrp,root_bgrp,intra_bgrp_comm)
    IF (.NOT. ALL(ieee_is_finite(e(1:nr))) .OR. .NOT. ALL(finite_z(v))) RETURN
    IF (ANY(e(2:nr) < e(1:nr-1))) RETURN
    rc = 0_c_int
  END FUNCTION dav_diag_host

  LOGICAL FUNCTION env_one(name)
    CHARACTER(*), INTENT(IN) :: name
    CHARACTER :: val
    INTEGER :: length, status
    CALL get_environment_variable(name,val,length=length,status=status)
    env_one = status == 0 .AND. length == 1 .AND. val == '1'
  END FUNCTION env_one

  ELEMENTAL LOGICAL FUNCTION finite_z(z)
    COMPLEX(dp), INTENT(IN) :: z
    finite_z = ieee_is_finite(REAL(z,dp)) .AND. ieee_is_finite(AIMAG(z))
  END FUNCTION finite_z

  SUBROUTINE fatal(message, rc)
    CHARACTER(*), INTENT(IN) :: message
    INTEGER(c_int), INTENT(IN) :: rc
    CALL errore('try_dcu_davidson',message//'; no CPU replay',MAX(1,INT(rc)))
    ERROR STOP 1  ! even a returning error handler must not reach stock cegterg
  END SUBROUTINE fatal
#endif
END MODULE dcu_dav_iface
