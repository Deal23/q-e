!
! This file is distributed under the terms of the GNU General Public
! License. See the file `License' in the root directory of this distribution.
!
! Host implementation of the qvan2 interpolation for a complete list
! of projector pairs. Keep the LM order and the two real components of
! the output separate. No geometry survives the current call.
!
MODULE qvan2_shells
  USE iso_fortran_env, ONLY : int64
  USE upf_kinds,       ONLY : DP
  USE qrad_mod,        ONLY : dq, tab_qrad
  USE uspp_param,      ONLY : lmaxq, nbetam
  USE uspp,            ONLY : nlx, lpl, lpx, ap, indv, nhtolm
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: qvan2_batch, use_qvan2_shells
CONTAINS
  !
  LOGICAL FUNCTION use_qvan2_shells()
    CHARACTER :: flag
    INTEGER :: length, status
    use_qvan2_shells = .FALSE.
#if !defined(_OPENACC) && !defined(__CUDA)
    CALL GET_ENVIRONMENT_VARIABLE('QE_QVAN2_SHELLS',flag,LENGTH=length,STATUS=status)
    IF (status == 0 .AND. length == 1) use_qvan2_shells = flag == '1'
#endif
  END FUNCTION use_qvan2_shells
  !
  SUBROUTINE qvan2_batch(ngy, nhnt, np, qmod, omega, ylmk0, qg, nr)
    INTEGER, INTENT(IN) :: ngy, nhnt, np
    REAL(DP), INTENT(IN) :: qmod(ngy), omega, ylmk0(ngy,lmaxq*lmaxq)
    COMPLEX(DP), INTENT(OUT) :: qg(ngy,nhnt*(nhnt+1)/2)
    INTEGER, INTENT(OUT) :: nr
    !
    INTEGER, ALLOCATABLE :: slot(:), first(:)
    REAL(DP), ALLOCATABLE :: radial(:)
    INTEGER :: ig, ir, ih, jh, ijh, nb, mb, ijv, ivl, jvl, lm, lp, l, last
    INTEGER :: i0, i1, i2, i3
    REAL(DP) :: qm, px, ux, vx, wx, uvx, pwx, sig, dqi
    REAL(DP), PARAMETER :: sixth = 1.0_DP / 6.0_DP
    !
    ! G vectors near one another often have exactly equal moduli.
    ! Check only the four most recent distinct entries. A miss always
    ! gets its own interpolation, even for nearly equal radii.
    ALLOCATE(slot(ngy), first(ngy))
    nr = 0
    DO ig = 1, ngy
       DO ir = nr, MAX(1,nr-3), -1
          IF (TRANSFER(qmod(ig),0_int64) == TRANSFER(qmod(first(ir)),0_int64)) EXIT
       ENDDO
       IF (ir < MAX(1,nr-3)) THEN
          nr = nr + 1
          first(nr) = ig
          ir = nr
       ENDIF
       slot(ig) = ir
    ENDDO
    !
    ALLOCATE(radial(nr))
    dqi = 1.0_DP / dq
    ijh = 0
    DO ih = 1, nhnt
       DO jh = ih, nhnt
          ijh = ijh + 1
          nb = indv(ih,np)
          mb = indv(jh,np)
          ijv = MAX(nb,mb) * (MAX(nb,mb)-1) / 2 + MIN(nb,mb)
          ivl = nhtolm(ih,np)
          jvl = nhtolm(jh,np)
          IF (MIN(nb,mb) < 1 .OR. MAX(nb,mb) > nbetam) &
               CALL upf_error('qvan2_batch','invalid projector index',1)
          IF (MIN(ivl,jvl) < 1 .OR. MAX(ivl,jvl) > nlx) &
               CALL upf_error('qvan2_batch','invalid harmonic index',1)
          !
          last = 0
          qg(:,ijh) = (0.0_DP,0.0_DP)
          DO lm = 1, lpx(ivl,jvl)
             lp = lpl(ivl,jvl,lm)
             IF (lp < 1 .OR. lp > MIN(49,lmaxq*lmaxq)) &
                  CALL upf_error('qvan2_batch','invalid angular component',1)
             l = 1 + INT(SQRT(REAL(lp-1,DP)))
             sig = ap(lp,ivl,jvl)
             IF (MOD(l/2,2) == 1) sig = -sig
             !
             ! The radial factor is common to all m of the same l.
             IF (l /= last) THEN
                DO ir = 1, nr
                   qm = qmod(first(ir)) * dqi
                   px = qm - INT(qm)
                   ux = 1.0_DP - px
                   vx = 2.0_DP - px
                   wx = 3.0_DP - px
                   i0 = INT(qm) + 1
                   i1 = i0 + 1
                   i2 = i0 + 2
                   i3 = i0 + 3
                   uvx = ux * vx * sixth
                   pwx = px * wx * 0.5_DP
                   radial(ir) = ( tab_qrad(i0,ijv,l,np) * uvx * wx + &
                                  tab_qrad(i1,ijv,l,np) * pwx * vx - &
                                  tab_qrad(i2,ijv,l,np) * pwx * ux + &
                                  tab_qrad(i3,ijv,l,np) * px * uvx ) / omega
                ENDDO
                last = l
             ENDIF
             IF (MOD(l,2) == 1) THEN
                DO ig = 1, ngy
                   qg(ig,ijh)%re = qg(ig,ijh)%re + sig * ylmk0(ig,lp) * radial(slot(ig))
                ENDDO
             ELSE
                DO ig = 1, ngy
                   qg(ig,ijh)%im = qg(ig,ijh)%im + sig * ylmk0(ig,lp) * radial(slot(ig))
                ENDDO
             ENDIF
          ENDDO
       ENDDO
    ENDDO
  END SUBROUTINE qvan2_batch
END MODULE qvan2_shells
