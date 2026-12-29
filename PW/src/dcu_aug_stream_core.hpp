/* SPDX-License-Identifier: GPL-2.0-only
 * FP64 fixed-geometry USPP stress in three directions at once. The HIP kernel
 * and the serial arithmetic tests call this same per-G/per-atom-tile function.
 * No Q or dQ(G,pair) lookup here; the resident bare table is still used by the
 * independent density, newd and force paths. l<=6; zero-based CSR as dcu_aug.h.
 */
#ifndef QE_DCU_AUG_STREAM_CORE_HPP
#define QE_DCU_AUG_STREAM_CORE_HPP
#include <cstddef>
#include <limits>
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "USPP stress requires IEEE FP64 arithmetic"
#endif
#if defined(__HIPCC__) || defined(__HIP__)
#define QE_S3_FUNC __host__ __device__ __forceinline__
#else
#define QE_S3_FUNC inline
#endif

namespace qe_aug_stream {
constexpr int tile_g=2048;
constexpr int tasks_per_batch=256;
constexpr int lanes=128;

struct Radial {
    int base;
    double v[4], d[4];  // value and derivative coefficients; d/dq_grid, not d/d|K|
};
QE_S3_FUNC Radial radial_coeff(double q,double dqi)
{
#ifdef __clang__
#pragma clang fp contract(off)
#endif
    const double x=q*dqi;
    const int i=int(x); // preflight 0 <= x < nr-3
    const double p=x-i,u=1-p,v=2-p,w=3-p,uv=u*v*(1.0/6.0),pw=p*w*.5;
    return {i,{uv*w,pw*v,-pw*u,p*uv},
            {-(u*v+v*w+u*w)*(1.0/6.0),(w*v-p*w-p*v)*.5,
             -(w*u-p*w-p*u)*.5,(u*v-p*u-p*v)*(1.0/6.0)}};
}

// Z has interleaved FP64 .x/.y components (HIP double2 or the serial ABI view).
// ny harmonic columns are global; dy is a three-direction local tile, pitched
// even when the final tile is short. Each PairTile owns only its own w slots.
template<class Z> struct View {
    int ng,ny,nr;
    double omega,tpiba,dqi;
    const double *g,*qmod,*ylm,*rad,*cr,*ci,*weights;
    const int *rowptr,*harm,*col;
    const Z *phase,*potential;
};

template<class Z, class Task>
QE_S3_FUNC void moment9(const View<Z> &t,const Task &task,int ig,int local,int pitch,
                        const double *dy,double (&s)[9])
{
    using std::size_t;
    const double q=t.qmod[ig];
    const Radial l=radial_coeff(q,t.dqi);
    const Z b=t.potential[ig],p=t.phase[size_t(task.atom)*t.ng+ig];
    // z = conj(V_G)*exp(-iK.R_a). Retain the sign of the imaginary part.
    const double zr=b.x*p.x+b.y*p.y,zi=b.x*p.y-b.y*p.x;
    double angular[3]={},radial=0.;
    for (int j=0;j<task.count;++j) {
        const int row=task.first+j;
        const double weight=t.weights[task.packed+j];  // off-diagonal factors already in QE's becsum
        for (int n=t.rowptr[row];n<t.rowptr[row+1];++n) {
            const int h=t.harm[n];
            const double *r=t.rad+size_t(t.col[n])*t.nr+l.base;
            const double f=(l.v[0]*r[0]+l.v[1]*r[1]+l.v[2]*r[2]+l.v[3]*r[3])/t.omega;
            const double slope=(l.d[0]*r[0]+l.d[1]*r[1]+l.d[2]*r[2]+l.d[3]*r[3])*t.dqi/t.omega;
            const double a=weight*(zr*t.cr[n]-zi*t.ci[n]);
            const double ang=a*f/t.tpiba;
            for (int d=0;d<3;++d) angular[d]+=ang*dy[(size_t(d)*t.ny+h)*pitch+local];
            if (q>1e-9) radial+=a*t.ylm[size_t(h)*t.ng+ig]*slope;
        }
    }
    const double k[3]={t.tpiba*t.g[size_t(3)*ig],t.tpiba*t.g[size_t(3)*ig+1],t.tpiba*t.g[size_t(3)*ig+2]};
    for (int d=0;d<3;++d) {
        const double z=angular[d]+(q>1e-9 ? radial*(k[d]/q) : 0.0);
        for (int j=0;j<3;++j) s[d+3*j]+=k[j]*z; // column-major (derivative, Cartesian multiplier)
    }
    return;
}
} // namespace qe_aug_stream
#undef QE_S3_FUNC
#endif
