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
/* Form the PCG direction and scatter it in one pass, then apply A.  The
 * previous and applied panels may alias: previous is consumed before out is
 * written.  selection uses the scalar PCG Slot ABI. */
int qe_dcu_op_apply_direction(void *ctx, int m, const void *g_d, const double *diag_d,
                              const double *e_d, const void *previous_d,
                              const void *selection_d, int first, void *direction_d,
                              double *shifts_d, void *applied_d);
/* B^H X for the resident beta basis; asynchronous on the begin stream. */
int qe_dcu_op_project(void *ctx, int m, const void *x_d, void *c_d);
#ifdef QE_DCU_DAVIDSON
/* After begin(k=0,alpha=0), enqueue H*X and S*X on the begin stream.
 * X, H and S are three disjoint compact complex(DP) device panels (n,m).
 * m=0 is a no-op (null panels allowed). Do not mix apply and hs in a lease.
 * Nonzero is an error, not a fallback: call end on the owned lease even if
 * an enqueue failed. Only successful synchronization establishes completion. */
int qe_dcu_op_hs(void *ctx, int m, const void *x_d, void *h_d, void *s_d);
#endif
int qe_dcu_op_end(void *ctx);
int qe_dcu_cgsolve(int nx, int ny, int nz, int lda, int n, int nb, int k, int nkb,
                   const int *map1, const double *v, const double *t, const void *beta,
                   const double *dmat, const double *qmat, const void *ev, double alpha,
                   const double *e, const double *hdiag, const void *rhs, void *x,
                   double ethr, int maxter, int *kter, int *conv, double *anorm, void *dbecq);
}
#endif
