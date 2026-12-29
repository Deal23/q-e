/* SPDX-License-Identifier: GPL-2.0-only
 * Separate precise-FP TU. Do not relax its norm, divisions, angular branches
 * or signed zeros, and do not change legacy HIP TU flags to control this one.
 */
#include "dcu_aug_stream_fd.h"
#include "dcu_aug_fd.hpp"
#include "dcu_aug_stream_core.hpp"

namespace {
__global__ void fd_tile(int first, int live, int pitch, int lmax, int ny,
        const double *g, const double *gg, double *dy, unsigned *fault)
{
    const int k=int(blockIdx.x)*qe_aug_stream::lanes+threadIdx.x, d=blockIdx.y;
    if (k>=live) return;
    const int ig=first+k;
    double *column=dy+size_t(d)*ny*pitch+k;
    if (!(gg[ig]>=0.) || !::isfinite(gg[ig])) {
        atomicOr(fault,1u);
        for (int h=0;h<ny;++h) column[h*pitch]=0.;
    } else {
        // Neighboring lanes own neighboring G's in each harmonic. Emit directly
        // into the shared tile: no lane-local plus/minus arrays materialized.
        qe_aug_stream::angular_fd_strided(lmax,g+3*size_t(ig),gg[ig],d,column,pitch);
    }
    return;
}
}

extern "C" hipError_t qe_aug_stream_fd_launch(hipStream_t stream, int first, int live,
        int pitch, int lmax, int ny, const double *g, const double *gg, double *dy, unsigned *fault)
{
    if (first<0 || live<=0 || live>pitch || pitch>qe_aug_stream::tile_g || lmax<0 || lmax>6 ||
        ny!=(lmax+1)*(lmax+1) || !g || !gg || !dy || !fault) return hipErrorInvalidValue;
    const int block=qe_aug_stream::lanes;
    fd_tile<<<dim3(1+(live-1)/block,3),block,0,stream>>>(first,live,pitch,lmax,ny,g,gg,dy,fault);
    return hipGetLastError();
}
