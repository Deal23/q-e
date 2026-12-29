!
! Copyright (C) 2001-2008 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
subroutine drhodvloc (nu_i0, npe, drhos, wdyn)
  !-----------------------------------------------------------------------
  !! This subroutine computes the contribution of the local
  !! potential to the electronic term <psi|dv-e ds|dpsi> of the dynamical
  !! matrix. It can be used both for KB and for US pseudopotentials.
  !
  USE kinds,     ONLY : DP
  USE ions_base, ONLY : nat
  USE fft_base,  ONLY : dffts
  USE cell_base, ONLY : omega
  USE lsda_mod,  ONLY : nspin
  USE noncollin_module, ONLY : nspin_lsda, nspin_mag
  USE modes,     ONLY : u
 USE qpoint,    ONLY : xq
 USE control_lr, ONLY : lgamma

  USE mp_bands,  ONLY: intra_bgrp_comm
  USE mp,        ONLY: mp_sum

  implicit none

  integer :: npe
  !! input: the number of perturbation of this representations
  integer :: nu_i0
  !! input: the initial position of the mode
  complex(DP) :: drhos (dffts%nnr, nspin_mag, npe)
  !! the change of density due to perturbations
  complex(DP) :: wdyn(3*nat, 3*nat)
  !! auxiliary matrix where drhodv is stored
  !
  ! ... local variables
  !
  integer :: ipert, is, nu_i, nu_j
  ! counter on perturbations
  ! counter on spin polarizations
  ! counter on the i modes
  ! counter on the j modes

  complex(DP) :: dynwrk (3 * nat, 3 * nat)
  complex(DP), allocatable, target :: dvloc (:)
  complex(DP), allocatable, target :: dvloc_cache (:,:)
  complex(DP), pointer, contiguous :: dvloc_cur (:)
  complex(DP), allocatable :: saved_u (:)
  real(DP) :: saved_xq(3)
  logical :: cache_saved
  logical :: use_cache, cache_hit
  integer :: cache_length, cache_status, nm
  character :: cache_flag
  SAVE :: saved_xq, cache_saved, saved_u, dvloc_cache
  DATA saved_xq /3*0.0_DP/, cache_saved /.FALSE./
  ! d Vloc / dtau

  CALL get_environment_variable('QE_PH_DVLOC_CACHE',cache_flag,length=cache_length,status=cache_status)
  use_cache = cache_status == 0 .AND. cache_length == 1 .AND. cache_flag == '1'
  IF (use_cache .AND. .NOT.lgamma) &
     CALL errore('drhodvloc','strict dvloc cache requires Gamma; no CPU fallback',1)
  nm = 3 * nat
  cache_hit = .FALSE.
  ALLOCATE(dvloc(dffts%nnr))
  IF (use_cache) THEN
     IF (cache_saved) THEN
        IF (SIZE(saved_u,1) /= nm .OR. SIZE(dvloc_cache,1) /= dffts%nnr .OR. &
            SIZE(dvloc_cache,2) /= nm .OR. ANY(saved_xq /= xq) .OR. &
            ANY(saved_u /= u(1,1:nm))) &
           CALL errore('drhodvloc','strict dvloc cache key mismatch; no CPU fallback',1)
        cache_hit = .TRUE.
        WRITE(*,'(A,I0)') 'QE_PH_DVLOC_CACHE executed=reuse modes=',nm
     ELSE
        ALLOCATE(dvloc_cache(dffts%nnr,nm),saved_u(nm))
        DO nu_j = 1, nm
           CALL compute_dvloc(u(:,nu_j),.FALSE.,dvloc)
           dvloc_cache(:,nu_j) = dvloc(:)
        ENDDO
        saved_u(:) = u(1,1:nm)
        saved_xq(:) = xq
        cache_saved = .TRUE.
        WRITE(*,'(A,I0)') 'QE_PH_DVLOC_CACHE executed=build modes=',nm
     ENDIF
  ENDIF
  dynwrk (:,:) = (0.d0, 0.d0)
  !
  ! We need a sum over all perturbations
  !
  do nu_j = 1, 3 * nat
     IF (use_cache) THEN
        dvloc_cur => dvloc_cache(:,nu_j)
     ELSE
        call compute_dvloc (u(1, nu_j), .FALSE., dvloc)
        dvloc_cur => dvloc
     ENDIF
     do ipert = 1, npe
        nu_i = nu_i0 + ipert
        do is = 1, nspin_lsda
        ! FIXME : use zgemm instead of dot_product
           dynwrk (nu_i, nu_j) = dynwrk (nu_i, nu_j) + &
                dot_product(drhos (1:dffts%nnr, is, ipert), dvloc_cur) * &
                  omega / (dffts%nr1 * dffts%nr2 * dffts%nr3)
        enddo
     enddo

  enddo
  !
  ! collect contributions from nodes of a pool (sum over G & R space)
  !
  call mp_sum ( dynwrk, intra_bgrp_comm )

  wdyn(:,:) = wdyn(:,:) + dynwrk(:,:)
  DEALLOCATE(dvloc)
  NULLIFY(dvloc_cur)
  return
end subroutine drhodvloc
