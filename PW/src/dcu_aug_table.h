/* SPDX-License-Identifier: GPL-2.0-only
 * Internal HIP launch. All pointers are on the device. The caller validates
 * all indices/extents on host at context creation. idir=-1: Q; 0..2: dQ/dK.
 * out(ng,npair) in both cases. No allocation, copies, or stream sync here.
 */
#ifndef QE_DCU_AUG_TABLE_H
#define QE_DCU_AUG_TABLE_H
#include <hip/hip_runtime.h>
extern "C" hipError_t qe_aug_table_launch(hipStream_t stream, int ng, int npair, int nr,
        double omega, double tpiba, double dq, const double *g, const double *qmod,
        const double *ylm, const double *dylm, const double *rad, const int *rowptr,
        const int *harm, const int *col, const double *cr, const double *ci,
        int idir, double2 *out);
#endif
