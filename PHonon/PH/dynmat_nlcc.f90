!
! Copyright (C) 2001-2016 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
subroutine dynmat_nlcc (imode0, drhop, npe)
  !
  !! This routine adds a contribution to the dynamical matrix due
  !! to the NLCC.
  !

  USE kinds, only : DP
  USE mp_bands,  ONLY: intra_bgrp_comm
  USE mp,        ONLY: mp_sum
  USE ions_base, ONLY : nat
  USE cell_base, ONLY : omega
  USE fft_base, ONLY : dfftp
  USE noncollin_module, ONLY : nspin_lsda, nspin_mag
  USE dynmat, ONLY : dyn, dyn_rec
  USE modes,  ONLY : nirr, npert, u
  USE uspp,   ONLY : nlcc_any
  USE dv_of_drho_lr,    ONLY : dv_of_drho_xc
  USE control_ph, ONLY: lmultipole
#ifdef QE_DCU_LR_GRID
  USE qpoint, ONLY: xq
  USE iso_c_binding, ONLY: c_int, c_ptr, c_loc
  USE paw_variables, ONLY: okpaw
#endif

  implicit none

  integer, intent(in) :: imode0
  !! input: the starting mode
  integer, intent(in) :: npe
  !! input: the number of perturbations
  complex(DP), intent(in) :: drhop (dfftp%nnr, nspin_mag, npe)
  !! input: the change of density due to perturbation

  integer :: nrtot, ipert, jpert, is, irr, mode, mode1
  ! the total number of points
  ! counter on perturbations
  ! counter on spin
  ! counter on representations
  ! counter on modes

  complex(DP) :: dyn1 (3 * nat, 3 * nat)
  ! auxiliary dynamical matrix
  complex(DP), allocatable, TARGET :: drhoc (:), dvaux (:,:)
#ifdef QE_DCU_LR_GRID
  complex(DP), allocatable, SAVE, TARGET :: core_cache (:,:)
  complex(DP), TARGET :: dots(3*nat)
  real(DP), SAVE :: cache_q(3) = 0.0_DP
  logical, SAVE :: cache_valid = .FALSE.
  logical :: gpu_dots
  integer :: env_status, env_length, dot_status
  character(len=1) :: env_value
  interface
     function qe_dcu_core_cache_sync(host,n,cols) bind(C) result(status)
       import c_int, c_ptr
       type(c_ptr), value :: host
       integer(c_int), value :: n, cols
       integer(c_int) :: status
     end function qe_dcu_core_cache_sync
     function qe_dcu_core_dots(host_aux,n,cols,host_out) bind(C) result(status)
       import c_int, c_ptr
       type(c_ptr), value :: host_aux, host_out
       integer(c_int), value :: n, cols
       integer(c_int) :: status
     end function qe_dcu_core_dots
  end interface
#endif
  ! the change of the core
  ! the change of the potential

  real(DP) :: fac
  ! auxiliary factor

  if (.not.nlcc_any) return

#ifdef QE_DCU_LR_GRID
  gpu_dots = .FALSE.
  CALL get_environment_variable('QE_PH_CORE_GPU_DOT', env_value, length=env_length, status=env_status)
  IF (env_status == 0 .AND. env_length == 1 .AND. env_value == '1' .AND. &
      .NOT. okpaw .AND. nspin_mag == 1 .AND. .NOT. lmultipole) gpu_dots = .TRUE.
  IF (gpu_dots) THEN
     IF (.NOT. cache_valid .OR. ANY(cache_q /= xq)) THEN
        IF (ALLOCATED(core_cache)) DEALLOCATE(core_cache)
        ALLOCATE(core_cache(dfftp%nnr,3*nat))
        DO mode1 = 1, 3*nat
           CALL addcore(u(1,mode1),core_cache(:,mode1))
        END DO
        dot_status = qe_dcu_core_cache_sync(c_loc(core_cache),int(dfftp%nnr,c_int),int(3*nat,c_int))
        IF (dot_status /= 0) ERROR STOP 'qe_dcu_core_cache_sync failed; no CPU fallback'
        cache_q = xq
        cache_valid = .TRUE.
     END IF
  END IF
#endif
  allocate (drhoc(  dfftp%nnr))
  allocate (dvaux(  dfftp%nnr, nspin_mag))

  dyn1 (:,:) = (0.d0, 0.d0)
!
!  compute the exchange and correlation potential for this mode
!
  nrtot = dfftp%nr1 * dfftp%nr2 * dfftp%nr3
  fac = 1.d0 / DBLE (nspin_lsda)
!
!  Compute the change of xc potential due to the perturbation
!
  do ipert = 1, npe
     mode = imode0 + ipert
#ifdef QE_DCU_LR_GRID
     IF (gpu_dots) THEN
        drhoc = core_cache(:,mode)
     ELSE
#endif
        call addcore(u(1, mode), drhoc)
#ifdef QE_DCU_LR_GRID
     END IF
#endif
     !
     dvaux(:, :) = (0.d0, 0.d0)
     IF (.NOT. lmultipole) THEN
       CALL dv_of_drho_xc(dvaux, drho = drhop(1, 1, ipert), drhoc = drhoc)
     ELSE
       CALL dv_of_drho_xc(dvaux, drho = drhop(1, 1, ipert))
     ENDIF
     !
#ifdef QE_DCU_LR_GRID
     IF (gpu_dots) THEN
        do is = 1, nspin_lsda
           dot_status = qe_dcu_core_dots(c_loc(dvaux(1,is)),int(dfftp%nnr,c_int), &
                                        int(3*nat,c_int),c_loc(dots))
           IF (dot_status /= 0) ERROR STOP 'qe_dcu_core_dots failed; no CPU fallback'
           do mode1 = 1, 3*nat
              dyn1(mode,mode1) = dyn1(mode,mode1) + dots(mode1)*omega*fac/DBLE(nrtot)
           enddo
        enddo
     ELSE
#endif
        mode1 = 0
        do irr = 1, nirr
           do jpert = 1, npert (irr)
              mode1 = mode1 + 1
              call addcore(u(1, mode1), drhoc)
              do is = 1, nspin_lsda
                 dyn1 (mode, mode1) = dyn1 (mode, mode1) + &
                      dot_product (dvaux (:,is), drhoc) * &
                      omega * fac / DBLE (nrtot)
              enddo
           enddo
        enddo
#ifdef QE_DCU_LR_GRID
     END IF
#endif
  enddo
  !
  ! collect contributions from all r/G points.
  !
  call mp_sum ( dyn1, intra_bgrp_comm )

  dyn (:,:) = dyn(:,:) + dyn1(:,:)
  dyn_rec(:,:)=dyn_rec(:,:)+dyn1(:,:)
  deallocate (dvaux)
  deallocate (drhoc)
  return
end subroutine dynmat_nlcc
