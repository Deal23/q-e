/* SPDX-License-Identifier: GPL-2.0-only */
#ifndef QE_DCU_VXC_H
#define QE_DCU_VXC_H
#ifdef __cplusplus
extern "C" {
#endif
/* Scalar QE-built-in PBE, ordinary complex-k complete FFT on one CPU rank.
 * Host layout: no padding; map is one-based unique; gxyz(3,ng); rhog, coreg
 * are interleaved complex FP64; real input & outputs are distinct. Derive
 * grho from rhog+coreg and apply cutoff to the divergence (not a full FFT
 * grid of G modulo vectors). Every call refreshes all physical data, including
 * mapping. Don't infer a cache hit from host pointers. Return 0 on success,
 * -1 for untouched unsupported/preflight and >0 for fatal runtime errors.
 * Return V_xc, etxc, vtxc in QE units including e2 / cell quadrature and
 * positive integrated valence charge deficit rhoneg as in PW v_xc. */
int qe_dcu_vxc_pbe(int nx,int ny,int nz,int ng,const int *map,const double *gxyz,
                    double tpiba,double omega,double e2,double lda_min,double gga_min,double gr2_min,
                    const double *val,const double *core,const void *rhog,const void *coreg,
                    double *v,double *etxc,double *vtxc,double *rhoneg);
#ifdef __cplusplus
}
#endif
#endif
