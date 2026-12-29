!
! Copyright (C) 2001-2015 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!----------------------------------------------------------------------
subroutine addusddens_pulay (drhop, dbecsum, mode0, npe)
   !----------------------------------------------------------------------
   !! Non-self-consistent, Pulay-like ultrasoft-augmentation contribution
   !! to drho for atomic-displacement (phonon) perturbations.  Geometry-only
   !! q_lm(G) and atomic structure factors come from the shared q-scoped cache.
   !! One ordered HIP kernel accumulates a complete perturbation batch when
   !! requested; scatter, inverse FFT and the real-space density zaxpy stay here.
   !
   USE kinds, only : DP
   USE, INTRINSIC :: iso_c_binding, ONLY : c_int, c_int8_t, c_int64_t, c_double, c_double_complex
   use fft_base,  only: dfftp
   use fft_interfaces, only: invfft
   USE cell_base, ONLY : tpiba
   USE ions_base, ONLY : nat, ityp
   USE gvect,     ONLY : ngm
   USE uspp,     ONLY : okvan, becsum
   USE wavefunctions,  ONLY: psic
   USE uspp_param, ONLY: nhm
   USE paw_variables, ONLY : okpaw
   USE modes,     ONLY : u
   USE phus,    ONLY: becsumort, alphasum
   USE noncollin_module, ONLY : nspin_mag
   USE lr_augmentation_geometry, ONLY : lr_augmentation_geometry_type, &
                                        augmentation_geometry_get

   implicit none
   !
   integer :: npe
   complex(DP) :: drhop (dfftp%nnr, nspin_mag, npe)
   complex(DP) :: dbecsum (nhm*(nhm+1)/2, nat, nspin_mag, npe)
   integer :: mode0
   !
   integer :: ig, na, mode, ipert, is, ientry, npair, stat
   integer :: env_length, env_status
   logical :: enabled, strict, try_device, device_done, device_dense
   logical :: displacement_active
   character :: env_value
   !
   complex(DP) :: fact, zsum, bb, u1, u2, u3, fact_alpha_bb
   complex(DP), allocatable :: sk(:), aux(:,:,:), alpha_array(:)
   complex(DP), allocatable :: pack_u(:,:,:), pack_factbb(:,:), pack_zsum(:,:,:)
   integer(c_int), allocatable :: pair_entry(:), pair_atom(:)
   integer(c_int8_t), allocatable :: active(:,:)
   type(lr_augmentation_geometry_type), pointer :: cache
   integer(c_int) :: rc
   !
#ifdef QE_DCU_LR_GRID
   INTERFACE
      FUNCTION qe_dcu_pulay_k(generation, ngm, nat, nspin, npe, n_entries, n_pairs, &
                              qpg, qgm, sk, ityp, nt_map, ijh_map, pair_entry, pair_atom, u, &
                              factbb, zsum, active, aux) BIND(C, NAME='qe_dcu_pulay_k') RESULT(rc)
         IMPORT :: c_int, c_int8_t, c_double, c_double_complex
         INTEGER(c_int), VALUE :: generation, ngm, nat, nspin, npe, n_entries, n_pairs
         ! Geometry is resident per augmentation q-generation.
         REAL(c_double), INTENT(IN) :: qpg(*)
         COMPLEX(c_double_complex), INTENT(IN) :: qgm(*), sk(*)
         INTEGER(c_int), INTENT(IN) :: ityp(*), nt_map(*), ijh_map(*), pair_entry(*), pair_atom(*)
         COMPLEX(c_double_complex), INTENT(IN) :: u(*), factbb(*), zsum(*)
         INTEGER(c_int8_t), INTENT(IN) :: active(*)
         COMPLEX(c_double_complex), INTENT(INOUT) :: aux(*)
         INTEGER(c_int) :: rc
      END FUNCTION qe_dcu_pulay_k
      FUNCTION qe_dcu_pulay_dense_k(generation, ngm, nat, nspin, npe, n_entries, n_pairs, &
                              qpg, qgm, sk, ityp, nt_map, ijh_map, pair_entry, pair_atom, u, &
                              factbb, zsum, active, map, drhop, nnr, nr1, nr2, nr3) &
         BIND(C, NAME='qe_dcu_pulay_dense_k') RESULT(rc)
         IMPORT :: c_int, c_int8_t, c_double, c_double_complex
         INTEGER(c_int), VALUE :: generation, ngm, nat, nspin, npe, n_entries, n_pairs
         INTEGER(c_int), VALUE :: nnr, nr1, nr2, nr3
         REAL(c_double), INTENT(IN) :: qpg(*)
         COMPLEX(c_double_complex), INTENT(IN) :: qgm(*), sk(*), u(*), factbb(*), zsum(*)
         INTEGER(c_int), INTENT(IN) :: ityp(*), nt_map(*), ijh_map(*), pair_entry(*), pair_atom(*), map(*)
         INTEGER(c_int8_t), INTENT(IN) :: active(*)
         COMPLEX(c_double_complex), INTENT(INOUT) :: drhop(*)
         INTEGER(c_int) :: rc
      END FUNCTION qe_dcu_pulay_dense_k
   END INTERFACE
#endif
   !
   IF (.not.okvan) return
   !
   CALL start_clock ('addusddens_pulay')
   !
   CALL augmentation_geometry_get(cache)
   !
   IF (npe <= 0) THEN
      CALL stop_clock ('addusddens_pulay')
      RETURN
   END IF
   !
   CALL get_environment_variable('QE_DCU_PULAY', env_value, length=env_length, status=env_status)
   enabled = env_status == 0 .AND. env_length == 1 .AND. env_value == '1'
   CALL get_environment_variable('QE_DCU_PULAY_STRICT', env_value, length=env_length, status=env_status)
   strict = env_status == 0 .AND. env_length == 1 .AND. env_value == '1'
   !
   ! PAW keeps the complete original host path, including becsumort updates,
   ! even in strict mode.  Noncollinear spin is represented explicitly by
   ! nspin_mag in both the packing and the single ordered device kernel.
   !
   try_device = .FALSE.
#ifdef QE_DCU_LR_GRID
   IF (DP == c_double .AND. KIND((0.0_DP,0.0_DP)) == c_double_complex) &
      try_device = (enabled .OR. strict) .AND. .NOT. okpaw
#endif
   IF (strict .AND. .NOT. okpaw .AND. .NOT. try_device) &
      CALL errore('addusddens_pulay','strict Pulay DCU path unavailable; no CPU fallback',1)
   !
   ALLOCATE(aux(ngm,nspin_mag,npe), STAT=stat)
   IF (stat /= 0) CALL errore('addusddens_pulay','cannot allocate reciprocal accumulator',1)
   !
   device_done = .FALSE.
   device_dense = .FALSE.
   IF (try_device) THEN
      !
      ! Count first so only the matching (ientry,na) pairs are transferred.
      ! The resulting order is exactly ientry ascending, then na ascending.
      !
      IF (INT(cache%n_entries,c_int64_t)*INT(nat,c_int64_t) > INT(HUGE(npair),c_int64_t)) &
         CALL errore('addusddens_pulay','Pulay pair count overflows',1)
      npair = 0
      DO ientry = 1, cache%n_entries
         DO na = 1, nat
            IF (ityp(na) == cache%nt_map(ientry)) npair = npair + 1
         ENDDO
      ENDDO
      IF (npair == 0) THEN
         ! No matching USPP pair is a mathematical zero; the dense device
         ! contract leaves drhop unchanged without forming zero-sized arrays.
         device_done = .TRUE.
         device_dense = .TRUE.
      ELSE
      ALLOCATE(pair_entry(npair), pair_atom(npair), active(nat,npe), &
               pack_u(3,nat,npe), pack_factbb(npair,nspin_mag), &
               pack_zsum(npair,nspin_mag,npe), STAT=stat)
      IF (stat /= 0) CALL errore('addusddens_pulay','cannot allocate Pulay device coefficients',1)
      !
      fact = cmplx(0.d0, -tpiba, kind=DP)
      pack_factbb(:,:) = (0.d0, 0.d0)
      npair = 0
      DO ientry = 1, cache%n_entries
         DO na = 1, nat
            IF (ityp(na) /= cache%nt_map(ientry)) CYCLE
            npair = npair + 1
            pair_entry(npair) = INT(ientry-1,c_int)
            pair_atom(npair) = INT(na-1,c_int)
            !
            DO ipert = 1, npe
               mode = mode0 + ipert
               u1 = u(3*(na-1)+1,mode)
               u2 = u(3*(na-1)+2,mode)
               u3 = u(3*(na-1)+3,mode)
               pack_u(1,na,ipert) = u1
               pack_u(2,na,ipert) = u2
               pack_u(3,na,ipert) = u3
               ! Evaluate the stock threshold on the host, including complex
               ! abs semantics.  Inactive displacements still get zsum*sk.
               displacement_active = abs(u1)+abs(u2)+abs(u3) >= 1.0E-12_DP
               IF (displacement_active) THEN
                  active(na,ipert) = 1_c_int8_t
               ELSE
                  active(na,ipert) = 0_c_int8_t
               ENDIF
            ENDDO
            !
            ! fact*bb is invariant over perturbations.  Do not form it at all
            ! for a completely inactive displacement batch.
            !
            IF (ANY(active(na,1:npe) == 1_c_int8_t)) THEN
               DO is = 1, nspin_mag
                  bb = becsum(cache%ijh_map(ientry),na,is)
                  pack_factbb(npair,is) = fact * bb
               ENDDO
            ENDIF
            !
            DO ipert = 1, npe
               DO is = 1, nspin_mag
                  zsum = dbecsum(cache%ijh_map(ientry),na,is,ipert)
                  IF (active(na,ipert) == 1_c_int8_t) THEN
                     zsum = zsum + ( alphasum(cache%ijh_map(ientry),1,na,is)*u(3*(na-1)+1,mode0+ipert) + &
                                     alphasum(cache%ijh_map(ientry),2,na,is)*u(3*(na-1)+2,mode0+ipert) + &
                                     alphasum(cache%ijh_map(ientry),3,na,is)*u(3*(na-1)+3,mode0+ipert) )
                  ENDIF
                  pack_zsum(npair,is,ipert) = zsum
               ENDDO
            ENDDO
         ENDDO
      ENDDO
      !
      ! The C ABI returns -1 only before touching aux.  Positive return codes
      ! are fatal because the kernel/copy may already have written part of aux.
      ! HIP copies qpg/qgm/sk from these ordinary host arguments every batch.
      !
      rc = -1_c_int
#ifdef QE_DCU_LR_GRID
      rc = qe_dcu_pulay_dense_k(INT(cache%generation,c_int), INT(ngm,c_int), INT(nat,c_int), INT(nspin_mag,c_int), INT(npe,c_int), &
                          INT(cache%n_entries,c_int), INT(npair,c_int), &
                          cache%qpg, cache%qgm_all, cache%sk, ityp, cache%nt_map, cache%ijh_map, &
                          pair_entry, pair_atom, pack_u, pack_factbb, pack_zsum, active, &
                          dfftp%nl, drhop, INT(dfftp%nnr,c_int), INT(dfftp%nr1,c_int), &
                          INT(dfftp%nr2,c_int), INT(dfftp%nr3,c_int))
#endif
      !
      IF (rc == 0_c_int) THEN
         device_done = .TRUE.
         device_dense = .TRUE.
      ELSE IF (rc > 0_c_int .OR. strict) THEN
         CALL errore('addusddens_pulay','ordered Pulay DCU accumulation failed; no CPU fallback',1)
      ENDIF
      !
      DEALLOCATE(pair_entry, pair_atom, active, pack_u, pack_factbb, pack_zsum)
      ENDIF
   ENDIF
   !
   IF (.NOT. device_done) THEN
      !
      ! Original host accumulation.  This is used when the DCU path was not
      ! requested or when a non-strict preflight declined before any work.
      !
      ALLOCATE(sk(ngm), STAT=stat)
      IF (stat /= 0) CALL errore('addusddens_pulay','cannot allocate host structure factor',1)
      fact = cmplx(0.d0, -tpiba, kind=DP)
      aux(:,:,:) = (0.d0, 0.d0)
      !
      DO ientry = 1, cache%n_entries
         DO na = 1, nat
            IF (ityp(na) /= cache%nt_map(ientry)) CYCLE
            !
            ! Reproduce the original left-associated product, using separately
            ! cached qgm and atom-only structure factor. No conjugation: the
            ! stock Pulay formula uses sk*qgm directly.
            !
            DO ig = 1, ngm
               sk(ig) = cache%sk(ig,na) * cache%qgm_all(ig,ientry)
            ENDDO
            !
            DO ipert = 1, npe
               allocate(alpha_array(ngm))
               mode = mode0 + ipert
               u1 = u(3*(na-1)+1,mode)
               u2 = u(3*(na-1)+2,mode)
               u3 = u(3*(na-1)+3,mode)
               IF (abs(u1)+abs(u2)+abs(u3) >= 1.0E-12_DP) THEN
                  alpha_array(1:ngm) = cache%qpg(1,1:ngm)*u1 + &
                                       cache%qpg(2,1:ngm)*u2 + &
                                       cache%qpg(3,1:ngm)*u3
               ENDIF
               DO is = 1, nspin_mag
                  zsum = dbecsum(cache%ijh_map(ientry),na,is,ipert)
                  bb = becsum(cache%ijh_map(ientry),na,is)
                  IF (abs(u1)+abs(u2)+abs(u3) >= 1.0E-12_DP) THEN
                     zsum = zsum + ( alphasum(cache%ijh_map(ientry),1,na,is)*u1 + &
                                     alphasum(cache%ijh_map(ientry),2,na,is)*u2 + &
                                     alphasum(cache%ijh_map(ientry),3,na,is)*u3 )
                  ENDIF
                  IF (abs(u1)+abs(u2)+abs(u3) >= 1.0E-12_DP) THEN
                     fact_alpha_bb = fact * bb
                     !$omp parallel do default(shared) private(ig)
                     DO ig = 1, ngm
                        aux(ig,is,ipert) = aux(ig,is,ipert) + &
                                           fact_alpha_bb * alpha_array(ig) * sk(ig)
                     ENDDO
                     !$omp end parallel do
                  ENDIF
                  CALL zaxpy(ngm,zsum,sk,1,aux(1,is,ipert),1)
                  IF (okpaw) becsumort(cache%ijh_map(ientry),na,is,mode) = zsum
               ENDDO
               deallocate(alpha_array)
            ENDDO
         ENDDO
      ENDDO
      DEALLOCATE(sk)
   ENDIF
   !
   IF (.NOT. device_dense) THEN
      ! Host fallback keeps QE's scatter, inverse FFT and density zaxpy.
      !
      DO ipert = 1, npe
         DO is = 1, nspin_mag
            psic(:) = (0.d0, 0.d0)
            DO ig = 1, ngm
               psic(dfftp%nl(ig)) = aux(ig,is,ipert)
            ENDDO
            CALL invfft('Rho',psic,dfftp)
            CALL zaxpy(dfftp%nnr,(1.d0,0.d0),psic,1,drhop(1,is,ipert),1)
         ENDDO
      ENDDO
   END IF
   !
   deallocate(aux)
   !
   call stop_clock ('addusddens_pulay')
   !
end subroutine addusddens_pulay
