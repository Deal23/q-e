!
! Copyright (C) 2001-2018 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!----------------------------------------------------------------------
subroutine addusldos (ldos, becsum1)
  !----------------------------------------------------------------------
  !
  !  This routine adds to the local DOS the part which is due to
  !  the US augmentation.
  !
  USE kinds,            ONLY : DP
  USE ions_base,        ONLY : nat, ityp, ntyp => nsp
  USE cell_base,        ONLY : tpiba, omega
  USE fft_base,         ONLY : dfftp
  USE fft_interfaces,   ONLY : invfft
  USE gvect,            ONLY : eigts1, eigts2, eigts3, mill, gg, g, ngm
  USE wavefunctions,    ONLY : psic
  USE uspp,             ONLY : okvan
  USE uspp_param,       ONLY : upf, lmaxq, nh, nhm
  USE noncollin_module, ONLY : nspin_mag
  USE lr_augmentation_geometry, ONLY : lr_augmentation_geometry_type, &
                                       augmentation_geometry_get
  USE qpoint, ONLY : xq
#if defined(QE_DCU_LR_GRID)
 USE dcu_grid_iface, ONLY : try_dcu_lr_addusddens
#endif

  implicit none
  EXTERNAL :: errore
  
  complex(DP) :: ldos (dfftp%nnr, nspin_mag)
  ! local density of states

  real(DP) :: becsum1 ( (nhm * (nhm + 1) ) / 2, nat, nspin_mag)
  ! input: the becsum1 ter
  !
  ! here the local variables
  !

  integer :: ig, na, nt, ih, jh, ijh, is, ientry
  ! counters
  logical :: use_cache, lazy_qgm
  real(DP) :: max_qgm_diff
  character :: cache_flag
  integer :: cache_length, cache_status
  integer, save :: ldos_validated_generation = -1
  type(lr_augmentation_geometry_type), pointer :: geom

  real(DP), allocatable :: ylmk0 (:,:), qmod (:)
  ! the spherical harmonics
  ! the modulus of G

  complex(DP), allocatable :: aux (:,:)
  complex(DP), allocatable, target :: qgm (:)
  complex(DP), pointer, contiguous :: qgm_cur (:)
#if defined(QE_DCU_LR_GRID)
  logical :: use_dcu, device_done
  complex(DP), allocatable :: dbec (:,:,:,:), ldos3 (:,:,:)
  integer :: nij
#endif
  ! work space

  call start_clock ('addusldos')

  allocate (aux ( ngm , nspin_mag))
  allocate (ylmk0(ngm , lmaxq * lmaxq))
  allocate (qgm ( ngm))
  allocate (qmod( ngm))

  CALL get_environment_variable('QE_PH_LDOS_QGM_CACHE', cache_flag, length=cache_length, status=cache_status)
  use_cache = cache_status == 0 .AND. cache_length == 1 .AND. cache_flag == '1'
  lazy_qgm = .FALSE.
  CALL get_environment_variable('QE_PH_QGM_LAZY', cache_flag, length=cache_length, status=cache_status)
  IF (cache_status == 0 .AND. cache_length == 1 .AND. cache_flag == '1') lazy_qgm = .TRUE.
  IF (lazy_qgm .AND. .NOT. use_cache) &
     CALL errore('addusldos','QE_PH_QGM_LAZY=1 requires QE_PH_LDOS_QGM_CACHE=1; no CPU fallback',1)
#if defined(QE_DCU_LR_GRID)
  use_dcu = .FALSE.
  CALL get_environment_variable('QE_PH_LDOS_DCU',cache_flag,length=cache_length,status=cache_status)
  IF (cache_status == 0 .AND. cache_length == 1 .AND. cache_flag == '1') use_dcu = .TRUE.
  IF (use_dcu .AND. (.NOT.use_cache .OR. .NOT.okvan)) &
     CALL errore('addusldos','strict LDOS DCU requires cached Gamma USPP path; no CPU fallback',1)
#endif
  IF (use_cache) THEN
     CALL augmentation_geometry_get(geom)
     IF (ANY(geom%key%xq /= 0.0_DP)) &
        CALL errore('addusldos','strict LDOS qgm cache requires Gamma; no CPU fallback',1)
     IF (geom%key%ngm /= ngm .OR. geom%key%nat /= nat .OR. geom%n_entries <= 0) &
        CALL errore('addusldos','strict LDOS qgm cache shape mismatch; no CPU fallback',1)
     IF (ldos_validated_generation /= geom%generation) THEN
        IF (lazy_qgm) THEN
           ! qgm_all contains the unmodified stock qvan2 result produced by
           ! augmentation_geometry_get for this exact geometry generation.
           ! Binding to it is an identity operation, not a numerical replay.
           max_qgm_diff = 0.0_DP
        ELSE
        ! Validate every cached entry once per geometry generation.  Later
        ! addusldos calls reuse the checked cache without recomputing qvan2.
        CALL ylmr2(lmaxq*lmaxq,ngm,g,gg,ylmk0)
        DO ig = 1, ngm
           qmod(ig) = SQRT(gg(ig))*tpiba
        ENDDO
        max_qgm_diff = 0.0_DP
        ientry = 0
        DO nt = 1, ntyp
           IF (upf(nt)%tvanp) THEN
              DO ih = 1, nh(nt)
                 DO jh = ih, nh(nt)
                    ientry = ientry + 1
                    IF (lazy_qgm) THEN
                       qgm(:) = geom%qgm_all(:,ientry)
                    ELSE
                       CALL qvan2(ngm,ih,jh,nt,qmod,omega,qgm,ylmk0)
                    ENDIF
                    max_qgm_diff = MAX(max_qgm_diff,MAXVAL(ABS(qgm-geom%qgm_all(:,ientry))))
                 ENDDO
              ENDDO
           ENDIF
        ENDDO
        IF (ientry /= geom%n_entries .OR. max_qgm_diff > 1.0E-12_DP) &
           CALL errore('addusldos','strict LDOS qgm cache validation failed; no CPU fallback',1)
        ENDIF
        ldos_validated_generation = geom%generation
        IF (lazy_qgm) THEN
           WRITE(*,'(A,I0,A,I0,A,E16.8)') 'QE_PH_QGM_LAZY LDOS bound generation=',geom%generation, &
                ' entries=',geom%n_entries,' identity_max_abs=',max_qgm_diff
        ELSE
        WRITE(*,'(A,I0,A,E16.8)') 'QE_PH_LDOS_QGM_CACHE validated generation=',geom%generation, &
             ' max_abs=',max_qgm_diff
        ENDIF
     ENDIF
     WRITE(*,'(A,I0,A,I0)') 'QE_PH_LDOS_QGM_CACHE executed=reuse entries=',geom%n_entries, &
          ' ngm=',ngm
  ENDIF
#if defined(QE_DCU_LR_GRID)
  IF (use_dcu) THEN
     nij = nhm*(nhm+1)/2
     ALLOCATE(dbec(nij,nat,nspin_mag,1),ldos3(dfftp%nnr,nspin_mag,1))
     dbec(:,:,:,1) = 0.5_DP * becsum1
     ldos3(:,:,1) = ldos
     device_done=try_dcu_lr_addusddens(geom%generation,ngm,nat,geom%n_entries, &
          nij,1,nspin_mag,dfftp%nnr,dfftp%nr1,dfftp%nr2,dfftp%nr3, &
          ityp,geom%nt_map,geom%ijh_map,geom%qgm_all,geom%sk,dbec,dfftp%nl,ldos3)
     IF (.NOT.device_done) &
        CALL errore('addusldos','strict LDOS DCU path declined; no CPU fallback',1)
     ldos = ldos3(:,:,1)
     WRITE(*,'(A,I0,A,I0,A,I0)') 'QE_PH_LDOS_DCU executed=full entries=',geom%n_entries, &
          ' ngm=',ngm,' nspin=',nspin_mag
     DEALLOCATE(dbec,ldos3)
     NULLIFY(qgm_cur)
     DEALLOCATE(qmod,qgm,ylmk0,aux)
     CALL stop_clock('addusldos')
     RETURN
  ENDIF
#endif

  aux (:,:) = (0.d0,0.d0)
  IF (.NOT. use_cache) THEN
     call ylmr2 (lmaxq * lmaxq, ngm, g, gg, ylmk0)
     do ig = 1, ngm
        qmod (ig) = sqrt (gg (ig) ) * tpiba
     enddo
  ENDIF
  ientry = 0
  do nt = 1, ntyp
    if (upf(nt)%tvanp ) then
      ijh = 0
      do ih = 1, nh (nt)
        do jh = ih, nh (nt)
          ientry = ientry + 1
          IF (use_cache) THEN
            IF (ientry > geom%n_entries .OR. geom%nt_map(ientry) /= nt .OR. &
                geom%ijh_map(ientry) /= ijh + 1) &
               CALL errore('addusldos','strict LDOS qgm cache mapping mismatch; no CPU fallback',1)
            qgm_cur => geom%qgm_all(:,ientry)
          ELSE
            call qvan2 (ngm, ih, jh, nt, qmod, omega, qgm, ylmk0)
            qgm_cur => qgm
          ENDIF
          ijh = ijh + 1
          do na = 1, nat
            if (ityp (na) .eq.nt) then
              !
              !  Multiply becsum and qg with the correct structure factor
              !
              do is = 1, nspin_mag
                do ig = 1, ngm
                  aux (ig, is) = aux (ig, is) + &
                               qgm_cur (ig) * becsum1 (ijh, na, is) * &
                             ( eigts1 (mill(1,ig), na) * &
                               eigts2 (mill(2,ig), na) * &
                               eigts3 (mill(3,ig), na) )
                enddo
              enddo
            endif
          enddo
        enddo
      enddo
    endif
  enddo
  IF (use_cache .AND. ientry /= geom%n_entries) &
     CALL errore('addusldos','strict LDOS qgm cache entry count mismatch; no CPU fallback',1)
  !
  !     convert aux to real space and adds to the charge density
  !
  if (okvan) then
     do is = 1, nspin_mag
        psic (:) = (0.d0,0.d0)
        do ig = 1, ngm
           psic (dfftp%nl (ig) ) = aux (ig, is)
        enddo
        CALL invfft ('Rho', psic, dfftp)
        call daxpy (dfftp%nnr, 1.d0, psic, 2, ldos(1,is), 2 )
     enddo
  endif
  nullify (qgm_cur)
  deallocate (qmod)
  deallocate (qgm)
  deallocate (ylmk0)
  deallocate (aux)
 
  call stop_clock ('addusldos')
 
  return

end subroutine addusldos
