/* SPDX-License-Identifier: GPL-2.0-only
 * Internal bridge between the HIP response operator and the scalar static PCG.
 * The caller owns the persistent stream; all operators execute in that stream.
 */
#ifndef QE_DCU_RESPONSE_DEVICE_H
#define QE_DCU_RESPONSE_DEVICE_H
#include <hip/hip_runtime.h>
extern "C" {
int qe_dcu_op_begin(void **ctx, hipStream_t stream, int nx, int ny, int nz,
                    int lda, int n, int max_bands, int k, int nkb,
                    const int *map1, const double *v, const double *t,
                    const void *beta, const double *dmat, const double *qmat,
                    const void *ev, double alpha);
int qe_dcu_op_apply(void *ctx, int m, const void *x_d, const double *e_d, void *out_d);
int qe_dcu_op_end(void *ctx);
int qe_dcu_cgsolve(int nx, int ny, int nz, int lda, int n, int nb, int k, int nkb,
                   const int *map1, const double *v, const double *t, const void *beta,
                   const double *dmat, const double *qmat, const void *ev, double alpha,
                   const double *e, const double *hdiag, const void *rhs, void *x,
                   double ethr, int maxter, int *kter, int *conv, double *anorm);
}
#endif
