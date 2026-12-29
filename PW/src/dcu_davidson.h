/* SPDX-License-Identifier: GPL-2.0-only */
#ifndef QE_DCU_DAVIDSON_H
#define QE_DCU_DAVIDSON_H
#ifdef __cplusplus
extern "C" {
#endif
/* Compact reduced Hermitian H/S on HOST (n,n), column-major. Callback may
 * overwrite them, sets e(n) with lowest roots at front, v(n,n) first roots
 * columns. Production uses one-rank stock QE diaghg, tests a dense host solver. */
typedef int (*qe_dav_diag_fn)(int n,int roots,void *H,void *S,double *e,void *v);
/* Ordinary complex-k FP64, normalized as QE; map1 from dffts is ONE based.
 * beta(lda,nkb) uses the SAME padded host stride as psi; only n active rows.
 * btype(nvec) [1 occupied, otherwise empty], lrot as stock; maxter=20 for PW.
 * hdiag/sdiag are the ACTUAL g_psi preconditioner, T is g2kin, v is smooth
 * V(r). Dense per-atom D and Q embedded in column-major nkb x nkb. NC -> Q=0,
 * not D=0. psi(lda,nvec) INOUT, only first n rows touched. No nested host PW
 * transfers; reduced H,S,V and eigenvalues/active IDs may cross device boundary.
 * 0 success with converged or legit unconverged outputs, -1 untouched unsupported,
 * >0 fatal. Preserve caller outputs on unsupported inputs. */
int qe_dcu_davidson(int nx,int ny,int nz,int lda,int n,int nvec,int nvecx,int nkb,const int *map1,
 const double *v,const double *t,const void *beta,const double *d,const double *q,
 const double *hdiag,const double *sdiag,const int *btype,double ethr,int lrot,int maxter,
 void *psi,double *e,int *notcnv,int *dav_iter,int *nhpsi,qe_dav_diag_fn diag);
/* Same physical ABI. Selected in Fortran only by QE_DCU_DAV_DEVICE_DIAG=1.
 * diag is ignored and may be NULL: compact H/S/V stay on device. Only the
 * nvec root/control plane is D2H per RR; failures are fatal, never replayed. */
int qe_dcu_davidson_device_diag(int nx,int ny,int nz,int lda,int n,int nvec,int nvecx,int nkb,const int *map1,
 const double *v,const double *t,const void *beta,const double *d,const double *q,
 const double *hdiag,const double *sdiag,const int *btype,double ethr,int lrot,int maxter,
 void *psi,double *e,int *notcnv,int *dav_iter,int *nhpsi,qe_dav_diag_fn diag);
#ifdef __cplusplus
}
#endif
#endif
