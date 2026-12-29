/* SPDX-License-Identifier: GPL-2.0-only
 * Scalar reciprocal-space USPP augmentation. All arrays below are host-side,
 * FP64 or C int, column-major; starts/term maps are ZERO based. No distributed
 * G partitions. A context owns an immutable generation and one device/stream.
 */
#ifndef QE_DCU_AUG_H
#define QE_DCU_AUG_H
#ifdef __cplusplus
extern "C" {
#endif
int qe_aug_open(void **ctx, int ng, int nat, int npair, int nterm, int nr, int ncol,
                int ny, double omega, double tpiba, double dq, const double *g,
                const double *qmod, const double *ylm, const double *rad,
                const int *rowptr, const int *harm, const int *col,
                const double *cr, const double *ci, const int *first,
                const int *count, const void *phase);
/* g(3,ng), qmod(ng), ylm(ng,ny), rad(nr,ncol), rowptr(npair+1),
 * harm/col/cr/ci(nterm), first/count(nat), phase(ng,nat)=exp(-iG.R).
 * Terms are cr+i*ci = (-i)^L*ap, before interpolating rad / omega.
 * Q and its derivative use the same four consecutive radial samples. Clients
 * comparing with stock QE dqvan2 must exclude any grid on which a rounded
 * (qm+j) selects another address; the Fortran caller does so before open.
 * A species row block may be shared by atoms. count==0 for an NC atom.
 * For each call below the host atom-specific packed array starts with atom 1's
 * count[0] entries, then atom 2's, etc. Force and stress outputs are *increments*
 * (overwrite the output with just the computed contribution). No gamma doubling.
 */
int qe_aug_density(void *ctx, const double *w, void *rho_inout);
int qe_aug_newd(void *ctx, const void *v_g, double *packed_out);
int qe_aug_force(void *ctx, const double *w, const void *v_g, double *out_3_nat);
int qe_aug_stress(void *ctx, int idir, const double *dylm, const double *w,
                  const void *v_g, double *out_3);
/* v_g is the unmodified normalized QE rho_r2g potential (no -i*tpiba).
 * idir=0,1,2; dylm(ng,ny) is stock dylmr2 wrt DIMENSIONLESS g. out_3 is one
 * row of sus, with stock -omega factor, before stres_knl's later -1/omega. */
#ifdef QE_DCU_AUG_STREAM
/* Scalar stock real harmonics through l=6. gg(ng) is QE's own dimensionless
 * squared norm of g (as supplied to dylmr2). Refresh gg, w and V each call;
 * return out9[d+3*j] = raw sus(d+1,j+1), including -omega. Non-aliasing
 * resident-generation inputs; never submit/fallback twice on error. */
int qe_aug_stress3(void *ctx, const double *gg, const double *w,
                   const void *v_g, double *out9);
#endif
/* Independent host-dY ABI, available with or without QE_DCU_AUG_STREAM.
 * dy3 is three contiguous direction-major planes, each dylmr2's column-major
 * (ng,ny) stock derivative wrt dimensionless g. out9[d+3*j] includes -omega.
 * No gg/device FD and no derivative Q table. Host inputs must remain alive and
 * unchanged until this synchronous entry returns; out9 must not alias any input.
 */
int qe_aug_stress3_dy(void *ctx, const double *dy3, const double *w,
                    const void *v_g, double *out9);
int qe_aug_stress3_g(void *ctx, const double *g, const double *gg, const double *w,
                    const void *v_g, double *out9);
int qe_aug_close(void *ctx);
#ifdef __cplusplus
}
#endif
#endif
