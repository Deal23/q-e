! SPDX-License-Identifier: GPL-2.0-only
! Link with the QE LR library and run on one, two and four MPI ranks.
! Two real fields, each with five physical values, use a uniform slab stride.
PROGRAM test_mix_potential
   USE kinds, ONLY : DP
   USE mp_global, ONLY : mp_startup, mp_global_end
   USE mp_bands, ONLY : me_bgrp, nproc_bgrp
   IMPLICIT NONE
   INTEGER, PARAMETER :: planes = 5
   REAL(DP), PARAMETER :: tolerance = 0.09_DP
   REAL(DP), ALLOCATABLE :: vin(:,:), vout(:,:)
   REAL(DP) :: dr2, expected
   INTEGER :: stride, owned, n
   LOGICAL :: done
   CHARACTER(LEN=256) :: history

   CALL mp_startup()
   history = ' '
   stride = (planes + nproc_bgrp - 1) / nproc_bgrp
   owned = planes / nproc_bgrp
   IF (me_bgrp < MOD(planes, nproc_bgrp)) owned = owned + 1
   ALLOCATE(vin(stride,2), vout(stride,2))
   n = SIZE(vin)

   ! With two or four ranks, including padding causes premature convergence.
   vin = 0.0_DP
   vout = 0.0_DP
   vout(1:owned,:) = 1.0_DP
   CALL mix_potential_counted(n, vout, vin, 0.5_DP, dr2, tolerance, 1, 2, history, done, 2 * owned)
   IF (ABS(dr2 - 0.1_DP) > 1.e-14_DP .OR. done) ERROR STOP 'physical norm'
   IF (ANY(vin /= 0.5_DP * vout)) ERROR STOP 'first mixing step'
   vout = vin
   CALL mix_potential_counted(n, vout, vin, 0.5_DP, dr2, tolerance, 2, 2, history, done, 2 * owned)
   IF (.NOT. done .OR. dr2 /= 0.0_DP) ERROR STOP 'identical inputs'

   ! Other callers still count their complete input vector.
   vin = 0.0_DP
   vout = 0.0_DP
   vout(1:owned,:) = 1.0_DP
   CALL mix_potential(n, vout, vin, 0.5_DP, dr2, 1.0_DP, 1, 2, history, done)
   expected = 2.0_DP * planes / REAL(n * nproc_bgrp, DP)**2
   IF (ABS(dr2 - expected) > 1.e-14_DP .OR. .NOT. done) ERROR STOP 'full vector norm'
   IF (me_bgrp == 0) WRITE(*,*) 'mix_potential: PASS, MPI ranks:', nproc_bgrp
   DEALLOCATE(vin, vout)
   CALL mp_global_end()
END PROGRAM test_mix_potential
