!
! Copyright (C) 2001-2021 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
MODULE uspp_init
  USE kinds, ONLY : DP
  INTEGER, PARAMETER :: us2_slots=64
  TYPE :: US2Entry
    INTEGER :: npw=-1
    REAL(DP) :: q(3)=0.0_DP
    INTEGER, ALLOCATABLE :: igk(:)
    COMPLEX(DP), ALLOCATABLE :: vkb(:,:)
  END TYPE
  TYPE(US2Entry), SAVE :: us2_cache(us2_slots)
  INTEGER, SAVE :: us2_next=1
  !
  PRIVATE
  PUBLIC :: init_us_2, gen_us_dj, gen_us_dy
  !
CONTAINS
  !
  !----------------------------------------------------------------------
  SUBROUTINE init_us_2( npw_, igk_, q_, vkb_, run_on_gpu_ )
    !----------------------------------------------------------------------
    !! Wrapper to call init_us_2_base.  
    !! Calculates beta functions (Kleinman-Bylander projectors), with
    !! structure factor, for all atoms, in reciprocal space.
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base ,    ONLY : dfftp
    USE iso_fortran_env, ONLY : int64
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: npw_
    !! number of PWs 
    INTEGER, INTENT(IN) :: igk_(npw_)
    !! indices of G in the list of q+G vectors
    REAL(DP), INTENT(IN) :: q_(3)
    !! q vector (2pi/a units)
    COMPLEX(DP), INTENT(OUT) :: vkb_(npwx,nkb)
    !! beta functions (npw_ <= npwx)
    LOGICAL, OPTIONAL, INTENT(IN) :: run_on_gpu_
    !! if false (default), copy output vkb back to CPU using OpenACC:
    !! allows to use this accelerated routine in non-accelerated code
    !
    LOGICAL :: run_on_gpu
    INTEGER :: ikb, cache_status
    CHARACTER(1) :: cache_flag
    LOGICAL :: cache_fixed, read_only
    !
    run_on_gpu = .FALSE.
    IF (PRESENT(run_on_gpu_)) run_on_gpu = run_on_gpu_
    !
    ! Projectors also depend on the geometry, basis and pseudopotentials.
    ! Only opt in for a single fixed geometry in a fresh host process.
    cache_fixed = .FALSE.
    read_only = .FALSE.
#if !defined(_OPENACC)
    CALL get_environment_variable('QE_DCU_FIXED_PROJECTORS',cache_flag,status=cache_status)
    cache_fixed = .NOT.run_on_gpu .AND. cache_status==0 .AND. cache_flag=='1'
#if !defined(__CUDA)
    ! Without OpenACC the request to keep vkb on the device has no effect.
    ! Mode 2 lets these calls read entries from ordinary host calls, without
    ! filling or evicting entries when the requested projector is missing.
    IF (cache_status==0 .AND. cache_flag=='2') THEN
       cache_fixed = .NOT.run_on_gpu
       read_only = run_on_gpu
    END IF
#endif
#endif
    IF (cache_fixed .OR. read_only) THEN
       DO ikb=1,us2_slots
          IF (us2_cache(ikb)%npw==npw_) THEN
             IF (SIZE(us2_cache(ikb)%vkb,2)/=nkb) CYCLE
             IF (ALL(TRANSFER(q_,[0_int64])==TRANSFER(us2_cache(ikb)%q,[0_int64])) .AND. &
                 ALL(igk_==us2_cache(ikb)%igk)) THEN
                vkb_(1:npw_,1:nkb)=us2_cache(ikb)%vkb
                ! init_us_2_acc also zeros the unused rows of each column.
                IF (npw_<npwx) vkb_(npw_+1:npwx,:)=(0.0_DP,0.0_DP)
                RETURN
             END IF
          END IF
       END DO
    END IF
    !
    CALL start_clock( 'init_us_2' )
    !
    !$acc data present_or_copyin ( igk_(1:npw_) ) &
    !$acc      present ( mill(:,:),g(:,:),eigts1(:,:),eigts2(:,:), eigts3(:,:) ) &
    !$acc      present_or_copyout( vkb_(1:npwx,1:nkb) )
    CALL init_us_2_acc( npw_, npwx, igk_, q_, nat, tau, ityp, tpiba, omega, &
                        dfftp%nr1, dfftp%nr2, dfftp%nr3, eigts1, eigts2,    &
                        eigts3, mill, g, vkb_ )
    IF (.not.run_on_gpu) THEN
       CONTINUE
       !$acc update self(vkb_)
    ENDIF
    !$acc end data
    !
    IF (cache_fixed) THEN
       ikb=us2_next
       us2_next=MOD(us2_next,us2_slots)+1
       us2_cache(ikb)%npw=npw_
       us2_cache(ikb)%q=q_
       us2_cache(ikb)%igk=igk_
       us2_cache(ikb)%vkb=vkb_(1:npw_,1:nkb)
    END IF
    !
    CALL stop_clock( 'init_us_2' )
    !
    !
  END SUBROUTINE init_us_2
  !
  !----------------------------------------------------------------------
  SUBROUTINE gen_us_dj( ik, dvkb )
    !----------------------------------------------------------------------
    !! Wrapper to call gen_us_dj: same as init_us_2, but with the derivative
    !! of the Bessel functions dj_l/dq instead of j_l(qr) in the integral
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ntyp=>nsp, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base,     ONLY : dfftp
    USE klist,        ONLY : xk, ngk, igk_k
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: ik
    !! k-point index
    COMPLEX(DP), INTENT(OUT) :: dvkb(npwx,nkb)
    !! beta functions computed with dj_l/dq
    !
    ! CALL start_clock( 'gen_us_dj' )
    !
    !$acc data present_or_copyout( dvkb )
    CALL gen_us_dj_base( ngk(ik), npwx, igk_k(1,ik), xk(1,ik), nat, tau, &
                         ityp, ntyp, tpiba, omega, dfftp%nr1, dfftp%nr2, &
                         dfftp%nr3, eigts1, eigts2, eigts3, mill, g, dvkb )
    !$acc end data
    !
    ! CALL stop_clock( 'gen_us_dj' )
    !
  END SUBROUTINE gen_us_dj
  !
  !----------------------------------------------------------------------
  SUBROUTINE gen_us_dy( ik, u, dvkb )
    !----------------------------------------------------------------------
    !! wrapper to call gen_us_dj: same as init_us_2, but with the derivative
    !! of the spherical harmonics dY_lm/dq instead of Y_lm(q) in the integral
    !
    USE kinds,        ONLY : DP
    USE ions_base,    ONLY : nat, ntyp=>nsp, ityp, tau
    USE cell_base,    ONLY : tpiba, omega
    USE gvect,        ONLY : eigts1, eigts2, eigts3, mill, g
    USE wvfct,        ONLY : npwx
    USE uspp,         ONLY : nkb
    USE fft_base ,    ONLY : dfftp
    USE klist,        ONLY : xk, ngk, igk_k
    !
    IMPLICIT NONE
    !
    INTEGER, INTENT(IN) :: ik
    !! k-point index
    REAL(dp), INTENT(IN) :: u(3)
    !! k-point index
    COMPLEX(DP), INTENT(OUT) :: dvkb(npwx,nkb)
    !! beta functions computed with dY_lm/dq
    !
    ! CALL start_clock( 'gen_us_dy' )
    !
    !$acc data present_or_copyout( dvkb )
    CALL gen_us_dy_base( ngk(ik), npwx, igk_k(1,ik), xk(1,ik), nat, tau, &
                         ityp, ntyp, tpiba, omega, dfftp%nr1, dfftp%nr2, &
                         dfftp%nr3, eigts1, eigts2, eigts3, mill, g, u, dvkb )
    !$acc end data
    !
    ! CALL stop_clock( 'gen_us_d' )
    !
  END SUBROUTINE gen_us_dy
  !
END MODULE
