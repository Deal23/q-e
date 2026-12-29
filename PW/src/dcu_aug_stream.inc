/* SPDX-License-Identifier: GPL-2.0-only
 * Included once by dcu_aug.hip. Stream-ordered tile producer/consumers reuse one
 * small three-row angular workspace. No dense G-by-pair derivative is formed.
 * The original device-FD stress3 entry is compiled only with its own selector;
 * qe_aug_stress3_dy consumes stock host dY and never calls the FD launcher.
 */
#include "dcu_aug_hostdy_index.hpp"
namespace {
static_assert(threads == qe_aug_stream::lanes, "shared reduction block width");

__global__ void stream_moments(qe_aug_stream::View<Z> t, int first, int live,
        int pitch, const PairTile *tasks, const double *dy, int max_blocks, int batch_pitch, double *partial)
{
    const int k=int(blockIdx.x)*threads+threadIdx.x;
    double s[9]={};
    if (k<live) qe_aug_stream::moment9(t,tasks[blockIdx.y],first+k,k,pitch,dy,s);
    block_sum(s); // even tail lanes execute this cooperative reduction
    if (!threadIdx.x) {
        // Fixed strides even for the short final G/task tile. One writer per
        // slot per launch; successive batches share the slot IN STREAM ORDER.
        for (int c=0;c<9;++c) partial[(size_t(c)*batch_pitch+blockIdx.y)*max_blocks+blockIdx.x]+=s[c];
    }
    return;
}

// Once, after all tiles. No atomic summation, per-tile final reductions or intermediate D2H.
__global__ void stream_finish(int n, const double *partial, double *out,
        const unsigned *fault, double omega)
{
    const int c=blockIdx.x;
    double s[1]={};
    for (int i=threadIdx.x;i<n;i+=threads) s[0]+=partial[size_t(c)*n+i];
    block_sum(s);
    if (!threadIdx.x) out[c]=*fault ? __longlong_as_double(0x7ff8000000000000LL) : -omega*s[0];
    return;
}

// Validate every uploaded live dY value in ALL THREE pitched planes, including
// harmonics not referenced by the current terms. A fault forces NaN through
// stream_finish; run() rejects after the fence and poisons the context.
__global__ void stream_hostdy_finite(int live, int ny, int pitch, const double *dy, unsigned *fault)
{
    const int k=int(blockIdx.x)*threads+threadIdx.x;
    if (k>=live*ny) return;
    const int harmonic=k/live, local=k%live;
    for (int d=0;d<3;++d) {
        const int index=qe_aug_hostdy::live_index(d,harmonic,local,ny,pitch);
        if (!::isfinite(dy[index])) atomicOr(fault,1u);
    }
    return;
}

// Device equivalent of upflib/ylmr2.f90 for one G and lmax <= 6.
__device__ __forceinline__ void device_ylm(int lmax,const double *x,double *y)
{
    const double eps=1.e-9, pi=3.141592653589793238462643383279502884, fpi=4.0*pi;
    const double gmod=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
    const double cost=gmod<eps ? 0.0 : x[2]/gmod;
    const double sent=sqrt(max(0.0,1.0-cost*cost));
    y[0]=1.0; if (lmax==0) { y[0]/=sqrt(fpi); return; }
    y[1]=cost; y[3]=-sent/sqrt(2.0);
    for (int l=2;l<=lmax;++l) {
        for (int m=0;m<=l-2;++m) {
            const int lm=l*l+2*m, lm1=(l-1)*(l-1)+2*m, lm2=(l-2)*(l-2)+2*m;
            y[lm]=cost*(2*l-1)/sqrt(double(l*l-m*m))*y[lm1]
                 -sqrt(double((l-1)*(l-1)-m*m))/sqrt(double(l*l-m*m))*y[lm2];
        }
        const int lm1=l*l+2*(l-1), lm=l*l+2*l, lm2=(l-1)*(l-1)+2*(l-1);
        y[lm1]=cost*sqrt(double(2*l-1))*y[lm2];
        y[lm]=-sqrt(double(2*l-1))/sqrt(double(2*l))*sent*y[lm2];
    }
    double phi;
    if (x[0]>eps) phi=atan(x[1]/x[0]);
    else if (x[0]<-eps) phi=atan(x[1]/x[0])+pi;
    else phi=::copysign(pi/2.0,x[1]);
    int lm=0; y[0]/=sqrt(fpi);
    for (int l=1;l<=lmax;++l) {
        const double c=sqrt(double(2*l+1)/fpi);
        y[++lm]*=c;
        for (int m=1;m<=l;++m) {
            lm+=2;
            y[lm-1]=c*sqrt(2.0)*y[lm]*cos(m*phi);
            y[lm]=c*sqrt(2.0)*y[lm]*sin(m*phi);
        }
    }
}

// plus=true stores Y(G+dg); plus=false combines it with Y(G-dg).
__global__ void stream_dylm(int lmax,int ny,int ng,int first,int live,int pitch,int direction,
        const double *g,const double *gg,double *dy,bool plus)
{
    const int ig=first+int(blockIdx.x)*blockDim.x+threadIdx.x;
    if (ig>=first+live) return;
    double x[3]={g[size_t(3)*ig],g[size_t(3)*ig+1],g[size_t(3)*ig+2]};
    const double delta=1.e-6, eps=1.e-9;
    const double dg=gg[ig]<0.0 ? 0.0 : delta*sqrt(gg[ig]);
    double y[49];
    if (plus) {
        x[direction]+=dg;
        device_ylm(lmax,x,y);
        double *dst=dy+size_t(direction)*ny*pitch;
        for (int h=0;h<ny;++h) dst[size_t(h)*pitch+ig-first]=y[h];
    } else {
        x[direction]-=dg;
        device_ylm(lmax,x,y);
        double *dst=dy+size_t(direction)*ny*pitch;
        const double scale=gg[ig]>eps ? 0.5/dg : 0.0;
        for (int h=0;h<ny;++h) dst[size_t(h)*pitch+ig-first]=(dst[size_t(h)*pitch+ig-first]-y[h])*scale;
    }
}

bool overlaps9(double *dst,const void *p,size_t bytes)
{
    const auto a=reinterpret_cast<std::uintptr_t>(dst), b=reinterpret_cast<std::uintptr_t>(p);
    return a<=b ? b-a<9*sizeof(double) : a-b<bytes;
}
} // namespace

#ifdef QE_DCU_AUG_STREAM
extern "C" int qe_aug_stress3(void *ctx, const double *gg, const double *w,
                              const void *v_g, double *out9)
{
    if (!ctx || !gg || !w || !v_g || !out9) return error("missing stress3 input/output");
    const Context &spec=*static_cast<const Context *>(ctx);
    int lmax=0;
    while (lmax<=6 && (lmax+1)*(lmax+1)!=spec.ny) ++lmax;
    if (lmax>6 || spec.symax<3 || spec.sbatch<1 ||
        overlaps9(out9,gg,size_t(spec.ng)*sizeof(double)) ||
        overlaps9(out9,w,size_t(spec.packed)*sizeof(double)) ||
        overlaps9(out9,v_g,size_t(spec.ng)*sizeof(Z))) return error("unsupported stress3 shape/alias");
    // C caller's storage remains intact on rejection, copy failure, or nonfinite return.
    double tmp[9];
    const int rc=run(ctx,stress,[&](Context &c,Transfers &t) {
        if (!c.stream_base) {
            Arena sizing; c.bind_stream(sizing);
            CHECK(hipMalloc(&c.stream_base,sizing.used));
            Arena live(c.stream_base); c.bind_stream(live); c.sbytes=sizing.used;
        }
        t.put(c.sgg,gg,c.ng); t.put(c.w,w,c.packed); t.put(c.field,v_g,c.ng);
        const int max_blocks=tiles_for(c.swidth,threads), nslot=max_blocks*c.sbatch;
        CHECK(hipMemsetAsync(c.spart,0,9*size_t(nslot)*sizeof(double),c.stream));
        CHECK(hipMemsetAsync(c.sfault,0,sizeof(unsigned),c.stream));
        const qe_aug_stream::View<Z> view{c.ng,c.ny,c.nr,c.omega,c.tpiba,1./c.dq,
               c.g,c.qmod,c.ylm,c.rad,c.cr,c.ci,c.w,c.rowptr,c.harm,c.col,c.phase,c.field};
        for (int first=0;first<c.ng;) {
            const int live=std::min(c.swidth,c.ng-first), nb=tiles_for(live,threads);
            check(qe_aug_stream_fd_launch(c.stream,first,live,c.swidth,lmax,c.ny,c.g,c.sgg,c.sdy,c.sfault),
                  "stock angular derivatives on device");
            ++t.fd_tiles;
            for (int task=0;task<c.ntask;) {
                const int nt=std::min(c.sbatch,c.ntask-task);
                stream_moments<<<dim3(nb,nt),threads,0,c.stream>>>(view,first,live,c.swidth,c.tasks+task,c.sdy,
                        max_blocks,c.sbatch,c.spart);
                check(hipGetLastError(),"stream stress partials");
                ++t.moment_batches;
                task+=nt;
            }
            first+=live;
        }
        stream_finish<<<9,threads,0,c.stream>>>(nslot,c.spart,c.sacc,c.sfault,c.omega);
        check(hipGetLastError(),"stream stress tensor reduction");
        ++t.final_reductions;
        t.get(tmp,c.sacc,9);
    },tmp);
    if (!rc) std::copy_n(tmp,9,out9);
    return rc;
}
#endif

// Independent of QE_DCU_AUG_STREAM and of every runtime selector. dy3 contains
// three contiguous direction-major host arrays: dy3 + d*ng*ny + (h*ng+ig).
// Each plane is dylmr2's column-major (ng,ny) output. Only live values in each
// 2048-G tile are copied; the pitched device tail is never read by moment9.
extern "C" int qe_aug_stress3_dy(void *ctx, const double *dy3, const double *w,
                                 const void *v_g, double *out9)
{
    return boundary([&] {
        if (!ctx || !dy3 || !w || !v_g || !out9) return error("missing host-dY stress3 input/output");
        const Context &spec=*static_cast<const Context *>(ctx);
        int lmax=0;
        while (lmax<=6 && (lmax+1)*(lmax+1)!=spec.ny) ++lmax;
        if (lmax>6 || spec.ng<1 || spec.nr<4 || spec.packed<1 || spec.ntask<1 ||
            spec.swidth!=std::min(qe_aug_stream::tile_g,spec.ng) ||
            spec.sbatch!=std::min({spec.symax,qe_aug_stream::tasks_per_batch,spec.ntask}) || spec.sbatch<1)
            return error("unsupported host-dY stress3 shape");
        const size_t dy_bytes=product(product(size_t(3)*size_t(spec.ny),size_t(spec.ng)),sizeof(double));
        const size_t w_bytes=product(size_t(spec.packed),sizeof(double));
        const size_t v_bytes=product(size_t(spec.ng),sizeof(Z));
        if (overlaps9(out9,dy3,dy_bytes) || overlaps9(out9,w,w_bytes) || overlaps9(out9,v_g,v_bytes))
            return error("unsupported host-dY stress3 alias");
        // As with stress3, preflight rejection does not poison the context. Any
        // later copy/launch/finite-result failure uses run()'s poisoned rule.
        double tmp[9];
        const int rc=run(ctx,stress,[&](Context &c,Transfers &t) {
            if (!c.stream_base) {
                Arena sizing; c.bind_stream(sizing);
                CHECK(hipMalloc(&c.stream_base,sizing.used));
                Arena live(c.stream_base); c.bind_stream(live); c.sbytes=sizing.used;
            }
            t.put(c.w,w,c.packed); t.put(c.field,v_g,c.ng); // V/w once per tensor
            const int max_blocks=tiles_for(c.swidth,threads), nslot=max_blocks*c.sbatch;
            CHECK(hipMemsetAsync(c.spart,0,9*size_t(nslot)*sizeof(double),c.stream));
            CHECK(hipMemsetAsync(c.sfault,0,sizeof(unsigned),c.stream));
            const qe_aug_stream::View<Z> view{c.ng,c.ny,c.nr,c.omega,c.tpiba,1./c.dq,
                   c.g,c.qmod,c.ylm,c.rad,c.cr,c.ci,c.w,c.rowptr,c.harm,c.col,c.phase,c.field};
            for (int first=0;first<c.ng;) {
                const int live=std::min(c.swidth,c.ng-first), nb=tiles_for(live,threads);
                const size_t bytes=product(product(size_t(live),size_t(c.ny)),sizeof(double));
                for (int d=0;d<3;++d) {
                    double *dst=c.sdy+size_t(d)*size_t(c.ny)*c.swidth;
                    const double *src=dy3+size_t(d)*size_t(c.ng)*size_t(c.ny)+size_t(first);
                    // Each stock plane is (ng,ny) column-major. A pitched 2-D copy
                    // uploads exactly live values per harmonic, not ng-row gaps.
                    // Pageable storage may stage/block; no per-tile fence/overlap promise.
                    CHECK(hipMemcpy2DAsync(dst,size_t(c.swidth)*sizeof(double),
                          src,size_t(c.ng)*sizeof(double),size_t(live)*sizeof(double),size_t(c.ny),
                          hipMemcpyHostToDevice,c.stream));
                    t.up=add(t.up,bytes); t.hostdy_up=add(t.hostdy_up,bytes);
                }
                const int nfinite=live*c.ny;
                stream_hostdy_finite<<<tiles_for(nfinite,threads),threads,0,c.stream>>>(live,c.ny,c.swidth,c.sdy,c.sfault);
                check(hipGetLastError(),"host-dY finite preflight");
                ++t.hostdy_tiles;
                for (int task=0;task<c.ntask;) {
                    const int nt=std::min(c.sbatch,c.ntask-task);
                    stream_moments<<<dim3(nb,nt),threads,0,c.stream>>>(view,first,live,c.swidth,c.tasks+task,c.sdy,
                            max_blocks,c.sbatch,c.spart);
                    check(hipGetLastError(),"host-dY stress partials");
                    ++t.moment_batches;
                    task+=nt;
                }
                first+=live;
            }
            stream_finish<<<9,threads,0,c.stream>>>(nslot,c.spart,c.sacc,c.sfault,c.omega);
            check(hipGetLastError(),"host-dY stress tensor reduction");
            ++t.final_reductions;
            t.get(tmp,c.sacc,9);
        },tmp,true);
        if (!rc) std::copy_n(tmp,9,out9);
        return rc;
    });
}


// Same fused stress contraction as qe_aug_stress3_dy, but computes the stock
// finite-difference angular derivatives on device and never materializes dY on host.
extern "C" int qe_aug_stress3_g(void *ctx, const double *g, const double *gg,
                                const double *w, const void *v_g, double *out9)
{
    return boundary([&] {
        if (!ctx || !g || !gg || !w || !v_g || !out9) return error("missing device-dY stress3 input/output");
        const Context &spec=*static_cast<const Context *>(ctx);
        int lmax=0;
        while (lmax<=6 && (lmax+1)*(lmax+1)!=spec.ny) ++lmax;
        if (lmax>6 || spec.ng<1 || spec.nr<4 || spec.packed<1 || spec.ntask<1 ||
            spec.swidth!=std::min(qe_aug_stream::tile_g,spec.ng) ||
            spec.sbatch!=std::min({spec.symax,qe_aug_stream::tasks_per_batch,spec.ntask}) || spec.sbatch<1)
            return error("unsupported device-dY stress3 shape");
        const size_t w_bytes=product(size_t(spec.packed),sizeof(double));
        const size_t v_bytes=product(size_t(spec.ng),sizeof(Z));
        if (overlaps9(out9,g,product(size_t(3)*size_t(spec.ng),sizeof(double))) ||
            overlaps9(out9,gg,size_t(spec.ng)*sizeof(double)) ||
            overlaps9(out9,w,w_bytes) || overlaps9(out9,v_g,v_bytes))
            return error("unsupported device-dY stress3 alias");
        double tmp[9];
        const int rc=run(ctx,stress,[&](Context &c,Transfers &t) {
            if (!c.stream_base) {
                Arena sizing; c.bind_stream(sizing);
                CHECK(hipMalloc(&c.stream_base,sizing.used));
                Arena live(c.stream_base); c.bind_stream(live); c.sbytes=sizing.used;
            }
            t.put(c.sgg,gg,c.ng); // dylmr2 needs |g|^2, not resident qmod=|g|*tpiba
            t.put(c.w,w,c.packed); t.put(c.field,v_g,c.ng);
            const int max_blocks=tiles_for(c.swidth,threads), nslot=max_blocks*c.sbatch;
            CHECK(hipMemsetAsync(c.spart,0,9*size_t(nslot)*sizeof(double),c.stream));
            CHECK(hipMemsetAsync(c.sfault,0,sizeof(unsigned),c.stream));
            const qe_aug_stream::View<Z> view{c.ng,c.ny,c.nr,c.omega,c.tpiba,1./c.dq,
                   c.g,c.qmod,c.ylm,c.rad,c.cr,c.ci,c.w,c.rowptr,c.harm,c.col,c.phase,c.field};
            for (int first=0;first<c.ng;) {
                const int live=std::min(c.swidth,c.ng-first), nb=tiles_for(live,threads);
                for (int d=0;d<3;++d) {
                    stream_dylm<<<nb,threads,0,c.stream>>>(lmax,c.ny,c.ng,first,live,c.swidth,d,c.g,c.sgg,c.sdy,true);
                    check(hipGetLastError(),"device dY plus");
                    stream_dylm<<<nb,threads,0,c.stream>>>(lmax,c.ny,c.ng,first,live,c.swidth,d,c.g,c.sgg,c.sdy,false);
                    check(hipGetLastError(),"device dY minus/combine");
                }
                const int nfinite=live*c.ny;
                stream_hostdy_finite<<<tiles_for(nfinite,threads),threads,0,c.stream>>>(live,c.ny,c.swidth,c.sdy,c.sfault);
                check(hipGetLastError(),"device-dY finite preflight");
                ++t.hostdy_tiles;
                for (int task=0;task<c.ntask;) {
                    const int nt=std::min(c.sbatch,c.ntask-task);
                    stream_moments<<<dim3(nb,nt),threads,0,c.stream>>>(view,first,live,c.swidth,c.tasks+task,c.sdy,
                            max_blocks,c.sbatch,c.spart);
                    check(hipGetLastError(),"device-dY stress partials");
                    ++t.moment_batches;
                    task+=nt;
                }
                first+=live;
            }
            stream_finish<<<9,threads,0,c.stream>>>(nslot,c.spart,c.sacc,c.sfault,c.omega);
            check(hipGetLastError(),"device-dY stress tensor reduction");
            ++t.final_reductions;
            t.get(tmp,c.sacc,9);
        },tmp,true);
        if (!rc) std::copy_n(tmp,9,out9);
        return rc;
    });
}
