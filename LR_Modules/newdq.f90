!
! Copyright (C) 2001-2023 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!
!----------------------------------------------------------------------
subroutine newdq (dvscf, npe)
  !----------------------------------------------------------------------
  !
  !     This routine computes the contribution of the selfconsistent
  !     change of the potential to the known part of the linear
  !     system and adds it to dvpsi.
  !
  !
  USE kinds,                ONLY : DP
  USE ions_base,            ONLY : nat, ityp
  USE noncollin_module,     ONLY : noncolin, nspin_mag
  USE cell_base,            ONLY : omega
  USE fft_base,             ONLY : dfftp
  USE fft_interfaces,       ONLY : fwfft
  USE gvect,                ONLY : ngm
  USE uspp,                 ONLY : okvan
  USE uspp_param,           ONLY : nh
  USE paw_variables,        ONLY : okpaw
  USE mp_bands,             ONLY: intra_bgrp_comm
  USE mp,                   ONLY: mp_sum
  USE lrus,                 ONLY : int3, int3_paw
  USE lr_augmentation_geometry, ONLY : lr_augmentation_geometry_type, &
                                       augmentation_geometry_get
#if defined(QE_DCU_LR_GRID)
  USE dcu_grid_iface, ONLY : try_dcu_newdq
#endif

  implicit none
  !
  !   The dummy variables
  !
  integer, intent(in) :: npe
  ! input: the number of perturbations

  complex(DP), intent(in) :: dvscf (dfftp%nnr, nspin_mag, npe)
  ! input: the change of the selfconsistent pot.
  !
  !   And the local variables
  !
  integer :: na, ig, nt, ir, ipert, is, ih, jh, ientry, ijh, ijh_offset
  ! counters

  complex(DP), allocatable :: aux1 (:,:,:), veff (:)
#if defined(QE_DCU_LR_GRID)
  complex(DP), allocatable :: packed (:,:,:,:)
  logical :: device_done
#endif
  ! work space

  TYPE(lr_augmentation_geometry_type), POINTER :: cache

  COMPLEX(DP) :: tmp
  ! temporary scalar to hold accumulated value

  if (.not.okvan) return
  !
  call start_clock ('newdq')
  !
  call augmentation_geometry_get(cache)
  !
  allocate (aux1 (ngm , nspin_mag, npe))
  allocate (veff (dfftp%nnr))
  !
  !     Compute the Fourier-transformed potential once for all
  !     perturbations and spin components.
  !
  do ipert = 1, npe
     do is = 1, nspin_mag
        do ir = 1, dfftp%nnr
           veff (ir) = dvscf (ir, is, ipert)
        enddo
        CALL fwfft ('Rho', veff, dfftp)
        do ig = 1, ngm
           aux1 (ig, is, ipert) = veff (dfftp%nl (ig) )
        enddo
     enddo
  enddo
  !
  !     Integrate the change of the self consistent potential and
  !     the Q functions, reusing the cached structure factors and Q functions
  !     for all perturbations.
  !
  int3 (:,:,:,:,:) = (0.d0, 0.0d0)
#if defined(QE_DCU_LR_GRID)
  ALLOCATE(packed(cache%n_entries,nat,npe,nspin_mag))
  device_done=try_dcu_newdq(cache%generation,ngm,nat,cache%n_entries,npe,nspin_mag, &
       ityp,cache%nt_map,cache%ijh_map,cache%qgm_all,cache%sk,aux1,omega,packed)
  IF (.NOT.device_done) THEN
#endif
  !$acc data copyin(aux1)
  !
  int3 (:,:,:,:,:) = (0.d0, 0.0d0)
  do ientry = 1, cache%n_entries
     nt = cache%nt_map(ientry)
     ijh = cache%ijh_map(ientry)
     !
     ! Recover ih and jh from the triangular local index ijh.
     !
     ih = 1
     ijh_offset = ijh - 1
     do while (ijh_offset >= nh(nt) - ih + 1)
        ijh_offset = ijh_offset - (nh(nt) - ih + 1)
        ih = ih + 1
     enddo
     jh = ih + ijh_offset
     !
     do ipert = 1, npe
        do na = 1, nat
           if (ityp (na) == nt) then
              do is = 1, nspin_mag
                 tmp = (0.d0, 0.d0)
                 !$acc parallel loop reduction(+:tmp) present(cache%qgm_all, cache%sk, aux1)
                 !$omp parallel do default(shared) private(ig) reduction(+:tmp)
                 do ig = 1, ngm
                    tmp = tmp + conjg(cache%qgm_all(ig,ientry) * cache%sk(ig,na)) * aux1(ig,is,ipert)
                 enddo
                 !$omp end parallel do
                 int3(ih,jh,na,is,ipert) = omega * tmp
                 !
                 !    We use the symmetry properties of the ps factor:
                 !    int3(jh,ih,...) = int3(ih,jh,...)
                 !
                 int3(jh,ih,na,is,ipert) = omega * tmp
              enddo
           endif
        enddo
     enddo
  enddo
  !$acc end data ! aux1
#if defined(QE_DCU_LR_GRID)
  END IF
  IF (device_done) THEN
     DO ientry=1,cache%n_entries
        nt=cache%nt_map(ientry)
        ijh=cache%ijh_map(ientry)
        ih=1
        ijh_offset=ijh-1
        DO WHILE (ijh_offset >= nh(nt)-ih+1)
           ijh_offset=ijh_offset-(nh(nt)-ih+1)
           ih=ih+1
        END DO
        jh=ih+ijh_offset
        DO na=1,nat
           IF (ityp(na) /= nt) CYCLE
           DO ipert=1,npe
              DO is=1,nspin_mag
                 int3(ih,jh,na,is,ipert)=packed(ientry,na,ipert,is)
                 int3(jh,ih,na,is,ipert)=packed(ientry,na,ipert,is)
              END DO
           END DO
        END DO
     END DO
  END IF
  DEALLOCATE(packed)
#endif
#if defined(__MPI)
  call mp_sum ( int3, intra_bgrp_comm )
#endif
  !
  ! Sum of the USPP and PAW terms 
  ! (see last two terms in Eq.(12) in PRB 81, 075123 (2010))
  !
  IF (okpaw) int3 = int3 + int3_paw
  !
  IF (noncolin) CALL set_int3_nc(npe)
  !
  deallocate (veff)
  deallocate (aux1)
  !
  call stop_clock ('newdq')
  !
  return
  !
end subroutine newdq
