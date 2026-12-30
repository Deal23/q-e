!
! Copyright (C) 2001-2015 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------------
MODULE lr_augmentation_geometry
  !---------------------------------------------------------------------------
  !
  !! One-q cache of the geometry-only USPP augmentation quantities.  qgm_all
  !! stores the raw packed complex output of qvan2 (without the LR factor 2),
  !! sk stores only the atomic structure factors, and ijh_map identifies each
  !! (nt, local ijh) entry.  No qgm*sk product is retained.
  !!
  !! Lifecycle contract: geometry is immutable for the lifetime of a q.
  !! clean_pw_ph explicitly clears this cache before clean_pw tears down the
  !! old q.  Generic non-PH callers that mutate g, mill, eigts1/2/3, eigqts,
  !! tab_qrad, upf contents, or other geometry inputs must call
  !! augmentation_geometry_clear before that mutation, or not use this cache.
  !! The O(1) key detects scalar, shape and PAW-state transitions only; it
  !! deliberately does not scan geometry arrays or the interpolation table.
  !
  USE kinds,                ONLY : DP
  USE cell_base,            ONLY : tpiba, omega
  USE gvect,                ONLY : ngm, g, mill, eigts1, eigts2, eigts3
  USE ions_base,            ONLY : nat, ityp, nsp
  USE paw_variables,        ONLY : okpaw
  USE qpoint,               ONLY : xq, eigqts
  USE qrad_mod,             ONLY : tab_qrad
  USE qvan2_shells,         ONLY : qvan2_batch, use_qvan2_shells
  USE io_global,            ONLY : stdout, ionode
  USE uspp,                 ONLY : okvan, indv, nhtolm
  USE uspp_param,           ONLY : upf, lmaxq, nh, nhm, nbetam
  !
  IMPLICIT NONE
  EXTERNAL :: errore
  !
  PRIVATE
  !
  PUBLIC :: lr_augmentation_geometry_type, augmentation_geometry_get, &
            augmentation_geometry_clear
  !
  TYPE, PRIVATE :: augmentation_geometry_key_type
     REAL(DP) :: xq(3), omega, tpiba
     INTEGER :: ngm, nat, nsp, lmaxq, nhm, nbetam
     INTEGER :: qrad_shape(4)
     LOGICAL :: okpaw
  END TYPE augmentation_geometry_key_type
  !
  TYPE, PUBLIC :: lr_augmentation_geometry_type
     REAL(DP), ALLOCATABLE :: qpg(:,:)
     COMPLEX(DP), ALLOCATABLE :: qgm_all(:,:), sk(:,:)
     INTEGER, ALLOCATABLE :: nt_map(:), ijh_map(:)
     INTEGER :: n_entries
     INTEGER :: generation
     TYPE(augmentation_geometry_key_type) :: key
  END TYPE lr_augmentation_geometry_type
  !
  TYPE(lr_augmentation_geometry_type), POINTER, SAVE :: geometry_cache => NULL()
  INTEGER, SAVE :: geometry_generation = 0
  !
CONTAINS
  !
  SUBROUTINE augmentation_geometry_get(cache)
  !---------------------------------------------------------------------------
  !! Return the current-q geometry cache, rebuilding it if any key changed.
  !
  TYPE(lr_augmentation_geometry_type), POINTER, INTENT(OUT) :: cache
  !
  INTEGER :: nt, na, ih, jh, ijh, ig, ientry, n_entries
  INTEGER :: nr, nij
  LOGICAL :: shells
  INTEGER :: is1, is2, is3
  REAL(DP), ALLOCATABLE :: qmod(:), ylmk0(:,:)
  COMPLEX(DP), ALLOCATABLE :: qgm(:)
  !
  cache => NULL()
  !

  !
  CALL check_inputs()
  !
  IF ( ASSOCIATED(geometry_cache) ) THEN
     IF ( same_key(geometry_cache%key) ) THEN
        cache => geometry_cache

        RETURN
     ENDIF
  ENDIF
  !
  CALL release_cache()
  geometry_generation = geometry_generation + 1
  ALLOCATE(geometry_cache)
  cache => geometry_cache
  cache%generation = geometry_generation
  !
  CALL store_key(cache%key)
  !
  n_entries = 0
  DO nt = 1, nsp
     IF ( upf(nt)%tvanp ) THEN
        DO ih = 1, nh(nt)
           DO jh = ih, nh(nt)
              n_entries = n_entries + 1
           ENDDO
        ENDDO
     ENDIF
  ENDDO
  !
  cache%n_entries = n_entries
  ALLOCATE(cache%qpg(3,ngm))
  ALLOCATE(cache%qgm_all(ngm,n_entries))
  ALLOCATE(cache%sk(ngm,nat))
  ALLOCATE(cache%nt_map(n_entries), cache%ijh_map(n_entries))
  !
  ! qpg and qmod are computed by exactly the same FP64 operations as setqmod
  ! in the original routines.
  !
  shells = use_qvan2_shells()
  ALLOCATE(qmod(ngm), ylmk0(ngm,lmaxq*lmaxq))
  IF (.NOT.shells) ALLOCATE(qgm(ngm))
  CALL setqmod(ngm, xq, g, qmod, cache%qpg)
  CALL ylmr2(lmaxq*lmaxq, ngm, cache%qpg, qmod, ylmk0)
  DO ig = 1, ngm
     qmod(ig) = sqrt(qmod(ig)) * tpiba
  ENDDO
  !
  ientry = 0
  DO nt = 1, nsp
     IF ( upf(nt)%tvanp ) THEN
        IF (shells) THEN
           nij = nh(nt)*(nh(nt)+1)/2
           CALL qvan2_batch(ngm, nh(nt), nt, qmod, omega, ylmk0, &
                            cache%qgm_all(:,ientry+1:ientry+nij), nr)
           IF (ionode) WRITE(stdout,'(A,3(1X,I0))') 'QE_QVAN2_SHELLS lr species/G/radii:', nt, ngm, nr
        ENDIF
        ijh = 0
        DO ih = 1, nh(nt)
           DO jh = ih, nh(nt)
              ijh = ijh + 1
              ientry = ientry + 1
              cache%nt_map(ientry) = nt
              cache%ijh_map(ientry) = ijh
              IF (.NOT.shells) THEN
                 CALL qvan2(ngm, ih, jh, nt, qmod, omega, qgm, ylmk0)
                 cache%qgm_all(:,ientry) = qgm
              ENDIF
           ENDDO
        ENDDO
     ENDIF
  ENDDO
  !
  ! Preserve the original product order for the atom-only structure factor.
  !
  DO na = 1, nat
     DO ig = 1, ngm
        is1 = mill(1,ig)
        is2 = mill(2,ig)
        is3 = mill(3,ig)
        cache%sk(ig,na) = eigts1(is1,na) * eigts2(is2,na) * &
                          eigts3(is3,na) * eigqts(na)
     ENDDO
  ENDDO
  !
  DEALLOCATE(qmod, ylmk0)
  IF (ALLOCATED(qgm)) DEALLOCATE(qgm)
  !
  ! Keep these arrays device-resident for LR calls.  Pulay accesses the host
  ! copies; qvan2 has already synchronized the newly built qgm values.
  !
  IF ( SIZE(cache%qgm_all) > 0 ) THEN
     !$acc enter data copyin(cache%qgm_all, cache%sk)
  ENDIF
  !

  !
  END SUBROUTINE augmentation_geometry_get
  !
  SUBROUTINE augmentation_geometry_clear()
  !---------------------------------------------------------------------------
  !! Explicitly invalidate the cache (in particular before pw/ph teardown).
  !

  CALL release_cache()
  geometry_cache => NULL()

  !
  END SUBROUTINE augmentation_geometry_clear
  !
  SUBROUTINE check_inputs()
  !---------------------------------------------------------------------------
  !! Fail explicitly rather than using an incomplete geometry cache.
  !
  LOGICAL :: ready
  !
  ready = ALLOCATED(g) .AND. ALLOCATED(mill) .AND. ALLOCATED(ityp) .AND. &
          ALLOCATED(eigts1) .AND. ALLOCATED(eigts2) .AND. &
          ALLOCATED(eigts3) .AND. ALLOCATED(eigqts) .AND. &
          ALLOCATED(tab_qrad) .AND. ALLOCATED(upf) .AND. ALLOCATED(nh) .AND. &
          ALLOCATED(indv) .AND. ALLOCATED(nhtolm)
  ! Do not query SIZE on an optional array until allocation is established.
  IF ( ready ) THEN
     ready = ngm > 0 .AND. nat > 0 .AND. nsp > 0
     ready = ready .AND. SIZE(g,1) == 3 .AND. SIZE(g,2) == ngm
     ready = ready .AND. SIZE(mill,1) == 3 .AND. SIZE(mill,2) == ngm
     ready = ready .AND. SIZE(ityp) == nat
     ready = ready .AND. SIZE(eigts1,2) == nat .AND. &
                        SIZE(eigts2,2) == nat .AND. SIZE(eigts3,2) == nat .AND. &
                        SIZE(eigqts) == nat
     ready = ready .AND. SIZE(indv,1) == nhm .AND. SIZE(indv,2) == nsp
     ready = ready .AND. SIZE(nhtolm,1) == nhm .AND. SIZE(nhtolm,2) == nsp
     ready = ready .AND. SIZE(upf) == nsp .AND. SIZE(nh) == nsp
  ENDIF
  IF ( .NOT. ready ) CALL errore('augmentation_geometry_get', &
       'unsupported or incomplete USPP geometry inputs', 1)
  !
  END SUBROUTINE check_inputs
  !
  SUBROUTINE store_key(key)
  !---------------------------------------------------------------------------
  !
  TYPE(augmentation_geometry_key_type), INTENT(OUT) :: key
  !
  key%xq = xq
  key%omega = omega
  key%tpiba = tpiba
  key%ngm = ngm
  key%nat = nat
  key%nsp = nsp
  key%lmaxq = lmaxq
  key%nhm = nhm
  key%nbetam = nbetam
  key%qrad_shape = SHAPE(tab_qrad)
  key%okpaw = okpaw
  !
  END SUBROUTINE store_key
  !
  LOGICAL FUNCTION same_key(key)
  !---------------------------------------------------------------------------
  !! O(1) scalar, dimension and PAW-state checks.  Geometry contents are
  !! immutable between explicit augmentation_geometry_clear calls.
  !
  TYPE(augmentation_geometry_key_type), INTENT(IN) :: key
  !
  same_key = .FALSE.
  IF ( key%ngm /= ngm .OR. key%nat /= nat .OR. key%nsp /= nsp ) RETURN
  IF ( key%lmaxq /= lmaxq .OR. key%nhm /= nhm .OR. key%nbetam /= nbetam ) RETURN
  IF ( ANY(key%xq /= xq) .OR. key%omega /= omega .OR. key%tpiba /= tpiba ) RETURN
  IF ( key%okpaw .NEQV. okpaw ) RETURN
  IF ( ANY(key%qrad_shape /= SHAPE(tab_qrad)) ) RETURN
  !
  same_key = .TRUE.
  !
  END FUNCTION same_key
  !
  SUBROUTINE release_cache()
  !---------------------------------------------------------------------------
  !
  IF ( .NOT. ASSOCIATED(geometry_cache) ) RETURN
  IF ( ALLOCATED(geometry_cache%qgm_all) ) THEN
     IF ( SIZE(geometry_cache%qgm_all) > 0 ) THEN
        !$acc exit data delete(geometry_cache%qgm_all, geometry_cache%sk)
     ENDIF
  ENDIF
  DEALLOCATE(geometry_cache)
  geometry_cache => NULL()
  !
  END SUBROUTINE release_cache
  !
END MODULE lr_augmentation_geometry
!
!-----------------------------------------------------------------------------
SUBROUTINE lr_addusddens (npert, dbecsum, drhop)
  !---------------------------------------------------------------------------
  !
  ! Self-consistent ultrasoft-augmentation contribution to drho.
  ! Given dbecsum (built from the Sternheimer dpsi), adds to drhop the
  ! corresponding augmentation density: Eq. (36) of B. Walker and
  ! R. Gebauer, J. Chem. Phys. 127, 164106 (2007).
  !
  ! It assumes that the array dbecsum has already been computed.
  !
  USE kinds,                ONLY : DP
  USE ions_base,            ONLY : nat, ityp
  USE fft_base,             ONLY : dfftp
  USE fft_interfaces,       ONLY : invfft
  USE gvect,                ONLY : ngm
  USE noncollin_module,     ONLY : nspin_mag
  USE uspp,                 ONLY : okvan
  USE uspp_param,           ONLY : nhm
  USE lr_augmentation_geometry, ONLY : lr_augmentation_geometry_type, &
                                       augmentation_geometry_get
#if defined(QE_DCU_LR_GRID)
  USE dcu_grid_iface, ONLY : try_dcu_lr_addusddens
#endif
  !
  IMPLICIT NONE
  !
  INTEGER, INTENT(in) :: npert
  COMPLEX(DP), INTENT(in)    :: dbecsum(nhm*(nhm+1)/2, nat, nspin_mag, npert)
  COMPLEX(DP), INTENT(inout) :: drhop(dfftp%nnr, nspin_mag, npert)
  !
  COMPLEX(DP) :: dbec
  INTEGER :: ig, na, nt, iatom, ijh, ientry, is, ir, ipert
  TYPE(lr_augmentation_geometry_type), POINTER :: cache
  COMPLEX(DP), ALLOCATABLE :: aux(:, :, :), aux_r(:)
#if defined(QE_DCU_LR_GRID)
  LOGICAL :: device_done
#endif
  !
  IF (.NOT.okvan) RETURN
  !
  CALL start_clock ('lr_addusddens')
  !
  CALL augmentation_geometry_get(cache)
#if defined(QE_DCU_LR_GRID)
  device_done=try_dcu_lr_addusddens(cache%generation,ngm,nat,cache%n_entries, &
       nhm*(nhm+1)/2,npert,nspin_mag,dfftp%nnr,dfftp%nr1,dfftp%nr2,dfftp%nr3, &
       ityp,cache%nt_map,cache%ijh_map,cache%qgm_all,cache%sk,dbecsum,dfftp%nl,drhop)
  IF (device_done) THEN
     CALL stop_clock('lr_addusddens')
     RETURN
  END IF
#endif
  !
  ALLOCATE(aux(ngm, nspin_mag, npert))
  ALLOCATE(aux_r(dfftp%nnr))
  !
  !$acc data create(aux) copyout(aux)
  !
  !$acc kernels
  aux(:, :, :) = (0.d0, 0.d0)
  !$acc end kernels
  !
  DO ientry = 1, cache%n_entries
     nt = cache%nt_map(ientry)
     ijh = cache%ijh_map(ientry)
     na = 0
     DO iatom = 1, nat
        IF (ityp(iatom) == nt) THEN
           na = na + 1
           DO ipert = 1, npert
              DO is = 1, nspin_mag
                 dbec = dbecsum(ijh, iatom, is, ipert)
                 !$acc parallel loop present(aux, cache%qgm_all, cache%sk)
                 !$omp parallel do default(shared) private(ig)
                 DO ig = 1, ngm
                    !
                    aux(ig, is, ipert) = aux(ig, is, ipert) &
                       + 2.0d0 * cache%qgm_all(ig,ientry) * cache%sk(ig,iatom) * dbec
                    !
                 ENDDO
                 !$omp end parallel do
              ENDDO
           ENDDO
        ENDIF
     ENDDO
  ENDDO
  !$acc end data
  ! aux is copied back to host due to copyout(aux)
  !
  DO ipert = 1, npert
     DO is = 1, nspin_mag
        aux_r(:) = (0.d0, 0.d0)
        DO ig = 1, ngm
           aux_r(dfftp%nl(ig)) = aux(ig, is, ipert)
        ENDDO
        CALL invfft('Rho', aux_r, dfftp)
        DO ir = 1, dfftp%nnr
           drhop(ir, is, ipert) = drhop(ir, is, ipert) + aux_r(ir)
        ENDDO
     ENDDO
  ENDDO
  !
  DEALLOCATE(aux, aux_r)
  !
  CALL stop_clock ('lr_addusddens')
  !
END SUBROUTINE lr_addusddens
