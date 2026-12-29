/* SPDX-License-Identifier: GPL-2.0-only
 * Device construction of Q(G,pair) and dQ(G,pair), following
 * upflib/{qvan2,dqvan2}.f90. The CSR term order is the QE lm sum order.
 */
#include "dcu_aug_table.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE augmentation tables require IEEE FP64 interpolation"
#endif

namespace {
using std::size_t;
static_assert(sizeof(size_t) >= 8 && sizeof(int) == 4 && sizeof(double) == 8 &&
              std::numeric_limits<double>::is_iec559 && sizeof(double2) == 2*sizeof(double),
              "expected DTK LP64 and QE complex(DP)");
constexpr unsigned threads = 256;
constexpr double sixth = 1.0 / 6.0;

struct Table {
    size_t ng, npair, nr;
    double omega, tpiba, dqi;
    const double *g, *qmod, *ylm, *dylm, *rad;
    const int *rowptr, *harm, *col;
    const double *cr, *ci;
};

struct Stencil {
    size_t i0, i1, i2, i3;
    double px;
};

__device__ inline Stencil stencil(double q, double dqi)
{
    // Do not contract q*dqi with a subsequent addition: near a knot both
    // the rounded qm and the order of addition vs. truncation matter.
#pragma clang fp contract(off)
    const double qm = q*dqi;
    const int iq = int(qm);
    const double px = qm - double(iq);
    // Differentiate the very same forward cubic used for Q. Independently
    // rounding qm+1,...,+4 can skip a radial sample one ulp below a knot.
    // The QE caller preflights compatibility with the stock stress routine.
    const size_t i0 = size_t(iq);
    return {i0, i0+1, i0+2, i0+3, px};
}

template<bool derivative>
__global__ void fill_table(Table t, int idir, double2 *__restrict__ out)
{
    // Adjacent lanes read adjacent G entries of each harmonic and write
    // adjacent entries of one output column. No inter-thread reduction.
    for (size_t ig = size_t(blockIdx.x)*blockDim.x + threadIdx.x; ig < t.ng;
         ig += size_t(gridDim.x)*blockDim.x) {
        const double q = t.qmod[ig];
        const Stencil s = stencil(q, t.dqi);
        const double px = s.px, ux = 1.0-px, vx = 2.0-px, wx = 3.0-px;
        const double uvx = ux*vx*sixth, pwx = px*wx*0.5;
        double a0, a1, a2, a3, gi;
        if (derivative) {
            a0 = ux*vx + vx*wx + ux*wx;
            a1 = wx*vx - px*wx - px*vx;
            a2 = wx*ux - px*wx - px*ux;
            a3 = ux*vx - px*ux - px*vx;
            gi = t.g[3*ig + size_t(idir)]; // Fortran g(3,ng), dimensionless
        }
        for (size_t pair = blockIdx.y; pair < t.npair; pair += gridDim.y) {
            double2 sum{0.0, 0.0};
            const size_t begin = size_t(t.rowptr[pair]), end = size_t(t.rowptr[pair+1]);
            for (size_t term = begin; term < end; ++term) {
                const double *r = t.rad + size_t(t.col[term])*t.nr;
                const double r0 = r[s.i0], r1 = r[s.i1], r2 = r[s.i2], r3 = r[s.i3];
                const double work = (r0*uvx*wx + r1*pwx*vx - r2*pwx*ux + r3*px*uvx) / t.omega;
                const size_t iy = size_t(t.harm[term])*t.ng + ig;
                const double y = t.ylm[iy], cr = t.cr[term], ci = t.ci[term];
                if (derivative) {
                    const double dy = t.dylm[iy]; // derivative w.r.t. dimensionless g
                    sum.x += cr*dy*work / t.tpiba;
                    sum.y += ci*dy*work / t.tpiba;
                    if (q > 1.0e-9) {
                        const double work1 = (-r0*a0*sixth + r1*a1*0.5 - r2*a2*0.5 + r3*a3*sixth)
                                             * t.dqi / t.omega;
                        sum.x += cr*y*work1*t.tpiba*gi / q;
                        sum.y += ci*y*work1*t.tpiba*gi / q;
                    }
                } else {
                    sum.x += cr*y*work;
                    sum.y += ci*y*work;
                }
            }
            out[pair*t.ng + ig] = sum;
        }
    }
    return;
}
} // namespace

extern "C" hipError_t qe_aug_table_launch(hipStream_t stream, int ng, int npair, int nr,
        double omega, double tpiba, double dq, const double *g, const double *qmod,
        const double *ylm, const double *dylm, const double *rad, const int *rowptr,
        const int *harm, const int *col, const double *cr, const double *ci,
        int idir, double2 *out)
{
    if (ng <= 0 || npair <= 0 || nr < 4 || idir < -1 || idir > 2 ||
        !std::isfinite(omega) || omega <= 0.0 || !std::isfinite(dq) || dq <= 0.0 ||
        !qmod || !ylm || !rad || !rowptr || !harm || !col || !cr || !ci || !out ||
        (idir >= 0 && (!g || !dylm || !std::isfinite(tpiba) || tpiba <= 0.0)))
        return hipErrorInvalidValue;
    const double dqi = 1.0 / dq;
    const size_t byte_limit = size_t(std::numeric_limits<std::ptrdiff_t>::max());
    if (!std::isfinite(dqi) || size_t(npair) > byte_limit / sizeof(double2) / size_t(ng))
        return hipErrorInvalidValue;
    const Table t{size_t(ng), size_t(npair), size_t(nr), omega, tpiba, dqi,
                  g, qmod, ylm, dylm, rad, rowptr, harm, col, cr, ci};

    int device;
    hipError_t rc = hipGetDevice(&device);
    if (rc != hipSuccess) return rc;
    hipDeviceProp_t prop{};
    rc = hipGetDeviceProperties(&prop, device);
    if (rc != hipSuccess) return rc;
    if (prop.maxThreadsPerBlock < int(threads) || prop.maxThreadsDim[0] < int(threads) ||
        prop.maxGridSize[0] < 1 || prop.maxGridSize[1] < 1) return hipErrorInvalidConfiguration;
    // Both axes grid-stride if capped. Rounding the positive int32 ng up to
    // whole blocks still leaves the x dispatch below 2^32 work-items.
    const dim3 grid(unsigned(std::min((t.ng+threads-1)/threads, size_t(prop.maxGridSize[0]))),
                    unsigned(std::min(t.npair, size_t(prop.maxGridSize[1]))));
    if (idir == -1) fill_table<false><<<grid, threads, 0, stream>>>(t, idir, out);
    else            fill_table<true><<<grid, threads, 0, stream>>>(t, idir, out);
    return hipGetLastError();
}
