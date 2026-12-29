/* SPDX-License-Identifier: GPL-2.0-only
 * Scalar, complex-k cegterg on a single DCU. The default compact Rayleigh-Ritz
 * problem is diagonalized on the host. QE_DCU_DAV_DEVICE_DIAG=1 selects a
 * fatal-only rocSOLVER device path; there is no CPU fallback. The leased H/S
 * operator receives and produces compact DEVICE columns on this solver's stream.
 */
#include "dcu_davidson.h"
#include "dcu_dav_control.h"
#include "dcu_response_device.h"
#ifndef ROCM_MATHLIBS_API_USE_HIP_COMPLEX
#define ROCM_MATHLIBS_API_USE_HIP_COMPLEX
#endif
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>

#if ROCSOLVER_VERSION_MAJOR != 3 || ROCSOLVER_VERSION_MINOR != 20 || ROCSOLVER_VERSION_PATCH != 0
#error "device Davidson is pinned to the installed rocSOLVER 3.20.0 headers"
#endif

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE Davidson requires IEEE FP64"
#endif

namespace {
using Z = rocblas_double_complex;
using Clock = std::chrono::steady_clock;
using std::size_t;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(Z) == 16 && sizeof(size_t) >= 8 &&
              std::numeric_limits<double>::is_iec559, "expected LP64 and QE complex(DP)");
constexpr int threads = 128;

// Old upper triangles are never used to fill new lower ones. At expansion,
// cegterg forms the new ROWS with (H Xnew)^H Xall (and similarly for S).
__global__ void hermitian(int base, int first, int ld, Z *h, Z *s)
{
    const size_t total = size_t(base)*(base-first);
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < total; p += size_t(gridDim.x)*threads) {
        const int i = p%base, j = first+int(p/base);
        const size_t dst = size_t(j)*ld+i;
        if (i < j) {
            const size_t src = size_t(i)*ld+j;
            const Z a = h[src], b = s[src];
            h[dst] = {a.x,-a.y}; s[dst] = {b.x,-b.y};
        } else if (i == j) { h[dst].y = 0.0; s[dst].y = 0.0; }
    }
    return;
}

// lrot skips ONLY the first reduced diagonalization. After a basis refresh
// the reduced Hamiltonian and metric are explicitly diag(e), I, not stale.
template<bool reboot> __global__ void identity(int roots, int ld, Z *h, Z *s, Z *v, double *e)
{
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < size_t(roots)*roots;
         p += size_t(gridDim.x)*threads) {
        const int i = p%roots, j = p/roots;
        const size_t dst = size_t(j)*ld+i;
        const Z one_or_zero{double(i==j),0.0};
        v[dst] = one_or_zero;
        if (reboot) { h[dst] = {i==j ? e[i] : 0.0,0.0}; s[dst] = one_or_zero; }
        else if (i==j) e[i] = h[dst].x;
    }
    return;
}

// Pack into distinct compact storage: parallelizing the stock in-place
// column copies would race whenever an unconverged root moved to the left.
__global__ void select_roots(int base, int m, int ld, const int *ids, const Z *v,
                             const double *e, Z *active_v, double *active_e)
{
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < size_t(base)*m;
         p += size_t(gridDim.x)*threads) {
        const int i = p%base, j = p/base, root = ids[j];
        active_v[p] = v[size_t(root)*ld+i];
        if (!i) active_e[j] = e[root];
    }
    return;
}

__global__ void minus_shift(int n, int m, const double *e, Z *res)
{
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < size_t(n)*m; p += size_t(gridDim.x)*threads) {
        const double shift = -e[p/n];
        res[p].x *= shift; res[p].y *= shift;
    }
    return;
}

// Fixed-order FP64 block reduction, no FP atomics or host norms.
__device__ __forceinline__ double block_sum(double x)
{
    constexpr int lanes = 32, groups = threads/lanes;
    __shared__ double sums[groups];
    const int t = threadIdx.x;
    #pragma unroll
    for (int d = lanes/2; d; d /= 2) x += __shfl_down(x,d,lanes);
    if (t%lanes == 0) sums[t/lanes] = x;
    __syncthreads();
    if (t < lanes) {
        x = t < groups ? sums[t] : 0.0;
        #pragma unroll
        for (int d = groups/2; d; d /= 2) x += __shfl_down(x,d,lanes);
    }
    return x;
}

__device__ __forceinline__ double block_max(double x)
{
    constexpr int lanes = 32, groups = threads/lanes;
    __shared__ double maxes[groups];
    const int t = threadIdx.x;
    #pragma unroll
    for (int d = lanes/2; d; d /= 2) x = std::max(x,__shfl_down(x,d,lanes));
    if (t%lanes == 0) maxes[t/lanes] = x;
    __syncthreads();
    if (t < lanes) {
        x = t < groups ? maxes[t] : 0.0;
        #pragma unroll
        for (int d = groups/2; d; d /= 2) x = std::max(x,__shfl_down(x,d,lanes));
    }
    return x;
}

__global__ void precondition(int n, const double *hd, const double *sd, const double *e,
                             Z *r, double *partial, unsigned *fault)
{
#pragma clang fp contract(off)
    const size_t b = blockIdx.y;
    double norm = 0.0;
    bool bad = false;
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(n); i += size_t(gridDim.x)*threads) {
        // PW/src/g_psi.f90, TEST_NEW_PRECONDITIONING, scala=1.
        const double x = hd[i]-e[b]*sd[i], y = x-1.0;
        const double den = 0.5*(1.0+x+sqrt(1.0+y*y));
        Z z = r[b*n+i];
        if (den > 0.0 && isfinite(den)) { z.x /= den; z.y /= den; }
        else { bad = true; z = {0.0,0.0}; }
        r[b*n+i] = z;
        norm += z.x*z.x+z.y*z.y;
    }
    if (bad) atomicOr(fault,1u);
    norm = block_sum(norm);
    if (!threadIdx.x) partial[b*gridDim.x+blockIdx.x] = norm;
    return;
}

__global__ void norm_roots(int tiles, const double *partial, double *norm, unsigned *fault)
{
    const size_t b = blockIdx.x;
    double sum = 0.0;
    for (int i = threadIdx.x; i < tiles; i += threads) sum += partial[b*tiles+i];
    sum = block_sum(sum);
    if (!threadIdx.x) {
        if (sum > 0.0 && isfinite(sum)) norm[b] = sqrt(sum);
        else { norm[b] = 1.0; atomicOr(fault,2u); } // do not silently lock a zero/invalid correction
    }
    return;
}

__global__ void normalize(int n, int m, const double *norm, Z *r)
{
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < size_t(n)*m; p += size_t(gridDim.x)*threads) {
        const double d = norm[p/n];
        r[p].x /= d; r[p].y /= d;
    }
    return;
}

__global__ void check_ritz_vectors(size_t words, const Z *x, unsigned *fault)
{
    bool bad = false;
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < words; i += size_t(gridDim.x)*threads)
        bad |= !isfinite(x[i].x) || !isfinite(x[i].y);
    if (bad) atomicOr(fault,4u);
    return;
}

// Device-path checks never copy a compact matrix back to the host. The solver
// gets disposable lower-triangle H/S copies; these kernels read the intact
// projected matrices and the solver's original generalized eigenvectors.
__global__ void diag_input(int n, int ld, const Z *h, const Z *s, unsigned *fault)
{
    bool bad = false;
    for (size_t p = size_t(blockIdx.x)*threads+threadIdx.x; p < size_t(n)*n;
         p += size_t(gridDim.x)*threads) {
        const Z a = h[size_t(p/n)*ld+p%n], b = s[size_t(p/n)*ld+p%n];
        bad |= !isfinite(a.x) || !isfinite(a.y) || !isfinite(b.x) || !isfinite(b.y);
    }
    if (bad) atomicOr(fault,8u);
    return;
}

__global__ void diag_roots(int n, const double *e, unsigned *fault)
{
    bool bad = false;
    for (int i = threadIdx.x; i < n; i += threads) bad |= !isfinite(e[i]) || (i && !(e[i]>=e[i-1]));
    if (bad) atomicOr(fault,16u);
    return;
}

__global__ void diag_vectors(int n, int ld, const Z *h, const Z *s, const Z *v,
                             const double *e, unsigned *fault)
{
#pragma clang fp contract(off)
    const int root = blockIdx.x;
    double rr = 0.0, gr = 0.0, gi = 0.0, hs = 0.0, ss = 0.0;
    bool bad = false;
    for (int i = threadIdx.x; i < n; i += threads) {
        Z hr{}, sr{};
        for (int j = 0; j < n; ++j) {
            const Z a = h[size_t(j)*ld+i], b = s[size_t(j)*ld+i], x = v[size_t(root)*ld+j];
            hr.x += a.x*x.x-a.y*x.y; hr.y += a.x*x.y+a.y*x.x;
            sr.x += b.x*x.x-b.y*x.y; sr.y += b.x*x.y+b.y*x.x;
            hs = std::max(hs,std::abs(a.x)>std::abs(a.y) ? std::abs(a.x) : std::abs(a.y));
            ss = std::max(ss,std::abs(b.x)>std::abs(b.y) ? std::abs(b.x) : std::abs(b.y));
        }
        const Z x = v[size_t(root)*ld+i]; const double y = e[root];
        const double ar = hr.x-y*sr.x, ai = hr.y-y*sr.y;
        rr += ar*ar+ai*ai;
        gr += x.x*sr.x+x.y*sr.y; gi += x.x*sr.y-x.y*sr.x;
        bad |= !isfinite(ar) || !isfinite(ai) || !isfinite(x.x) || !isfinite(x.y);
    }
    rr = block_sum(rr); gr = block_sum(gr); gi = block_sum(gi);
    hs = block_max(hs); ss = block_max(ss);
    if (!threadIdx.x) {
        const double eps = std::numeric_limits<double>::epsilon();
        const double scale = std::max(1.0,hs+std::abs(e[root])*ss);
        const double rtol = 512.0*eps*n*scale;
        const double gtol = 1024.0*eps*n*std::max(1.0,ss);
        if (bad || !isfinite(rr) || !std::isfinite(gr) || !std::isfinite(gi) ||
            !(std::sqrt(rr)<=rtol) || !(std::abs(std::sqrt(gr*gr+gi*gi)-1.0)<=gtol))
            atomicOr(fault,32u);
    }
    return;
}

int message(const char *why, int code) { std::fprintf(stderr,"qe_dcu_davidson: %s\n",why); return code; }
struct Failure {};
struct Unsupported {};
[[noreturn]] void fail(const char *why) { message(why,1); throw Failure{}; }
[[noreturn]] void reject(const char *why) { message(why,-1); throw Unsupported{}; }
void check(hipError_t rc, const char *name)
{
    if (rc != hipSuccess) {
        std::fprintf(stderr,"qe_dcu_davidson: %s: HIP %d (%s)\n",name,int(rc),hipGetErrorString(rc));
        throw Failure{};
    }
    return;
}
void check(rocblas_status rc, const char *name)
{
    if (rc != rocblas_status_success) {
        std::fprintf(stderr,"qe_dcu_davidson: %s: rocBLAS %d (%s)\n",name,int(rc),rocblas_status_to_string(rc));
        throw Failure{};
    }
    return;
}
void check_op(int rc, const char *name)
{
    if (rc) { std::fprintf(stderr,"qe_dcu_davidson: %s returned %d\n",name,rc); throw Failure{}; }
    return;
}
#define CHECK(call) check((call), #call)
constexpr size_t limit = size_t(std::numeric_limits<std::ptrdiff_t>::max());
size_t mul(size_t a, size_t b) { if (b && a > limit/b) reject("array extent overflows"); return a*b; }
size_t add(size_t a, size_t b) { if (b > limit-a) reject("combined extent overflows"); return a+b; }
struct Span { const void *p; size_t bytes; };
bool valid(Span s)
{
    return !s.bytes || (s.p && s.bytes-1 <= std::numeric_limits<std::uintptr_t>::max()-reinterpret_cast<std::uintptr_t>(s.p));
}
bool overlaps(Span a, Span b)
{
    if (!a.bytes || !b.bytes) return false;
    const auto x = reinterpret_cast<std::uintptr_t>(a.p), y = reinterpret_cast<std::uintptr_t>(b.p);
    return x <= y ? y-x < a.bytes : x-y < b.bytes;
}
int blocks(size_t count) { return int(std::min<size_t>(4096,1+(count-1)/threads)); }
struct Arena {
    char *base;
    size_t used = 0;
    template<class T> T *take(size_t n, size_t m = 1)
    {
        const size_t off = add(used,(alignof(T)-used%alignof(T))%alignof(T));
        used = add(off,mul(mul(n,m),sizeof(T)));
        return base ? reinterpret_cast<T *>(base+off) : nullptr;
    }
};
struct Work {
    int n, roots, ld, tiles;
    Z *x, *h, *s, *rot, *hc, *sc, *vc, *active_v, *diag_h, *diag_s;
    double *hd, *sd, *eval, *active_e, *parts, *norm, *diag_e;
    int *ids, *diag_info, *diag_nev, *diag_ifail;
    unsigned *fault;
    Work(Arena &a, int n_, int nb, int mx) : n(n_), roots(nb), ld(mx), tiles(std::min(128,blocks(n))),
        x(a.take<Z>(n,mx)), h(a.take<Z>(n,mx)), s(a.take<Z>(n,mx)), rot(a.take<Z>(n,nb)),
        hc(a.take<Z>(mx,mx)), sc(a.take<Z>(mx,mx)), vc(a.take<Z>(mx,mx)), active_v(a.take<Z>(mx,nb)),
        diag_h(a.take<Z>(mx,mx)), diag_s(a.take<Z>(mx,mx)),
        hd(a.take<double>(n)), sd(a.take<double>(n)), eval(a.take<double>(nb)), active_e(a.take<double>(nb)),
        parts(a.take<double>(tiles,nb)), norm(a.take<double>(nb)),
        // rocSOLVER 3.20 zhegvd writes past E[n]; keep ids/info outside its guard region.
        diag_e(a.take<double>(2*mx+512)), diag_nev(a.take<int>(1)), diag_ifail(a.take<int>(mx)),
        ids(a.take<int>(nb)), diag_info(a.take<int>(1)), fault(a.take<unsigned>(1)) {}
};
struct Host {
    std::vector<Z> h,s,v; // callback explicitly owns writable compact copies, including v(nbase,nbase)
    std::vector<double> ew, previous;
    std::vector<int> active;
    int info = 0, nev = 0;
    unsigned fault = 0;
    Host(size_t square, int mx, int nb, bool compact = false) : h(compact ? 0 : square), s(compact ? 0 : square),
        v(compact ? 0 : square), ew(mx), previous(nb), active(nb) {}
};
// rocBLAS 4.3 eagerly loads its full Tensile library in create_handle
// (about 9.3 s on this node). Start that one-time initialization when the DSO
// loads, overlapping it with QE host initialization. The worker publishes a
// single handle only after success; the solver reuses it on its own stream.
// Any failure is fatal. The handle intentionally lives for the process lifetime.
struct BlasWarmup {
    std::mutex mutex;
    std::condition_variable cv;
    bool started = false, done = false;
    rocblas_handle handle{};
    rocblas_status status = rocblas_status_success;
    double warmup_s = 0.0;
    BlasWarmup()
    {
        // Only the runner-selected material PW process opts into eager startup.
        // Checkers retain their original lazy lifecycle and short-process exit.
        const char *eager = std::getenv("QE_DCU_DAV_EAGER_WARMUP");
        if (eager && std::string(eager) == "1") start();
        else done = true;
    }
    void start()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (started) return;
            started = true;
            done = false;
        }
        std::thread([this] {
            const auto t0 = Clock::now();
            status = hipSetDevice(0) == hipSuccess ? rocblas_create_handle(&handle)
                                                   : rocblas_status_internal_error;
            if (status == rocblas_status_success)
                status = rocblas_set_pointer_mode(handle,rocblas_pointer_mode_host);
            warmup_s = std::chrono::duration<double>(Clock::now()-t0).count();
            {
                std::lock_guard<std::mutex> lock(mutex);
                done = true;
            }
            cv.notify_all();
        }).detach();
    }
    ~BlasWarmup()
    {
        std::unique_lock<std::mutex> lock(mutex);
        cv.wait(lock,[&] { return done; });
    }
    rocblas_handle get()
    {
        start();
        std::unique_lock<std::mutex> lock(mutex);
        cv.wait(lock,[&] { return done; });
        if (status != rocblas_status_success) fail("background rocBLAS initialization failed");
        return handle;
    }
};
BlasWarmup blas_warmup_global;
BlasWarmup &blas_warmup()
{
    return blas_warmup_global;
}

struct Cache {
    std::mutex mutex;
    bool poisoned = false;
    hipStream_t stream{};
    rocblas_handle blas{};
    void *slab = nullptr;
    size_t capacity = 0;
    unsigned long long solves = 0;
    double blas_create_s = 0.0, blas_wait_s = 0.0, blas_warmup_s = 0.0, slab_alloc_s = 0.0;
    void prepare(size_t bytes)
    {
        if (!stream) CHECK(hipStreamCreateWithFlags(&stream,hipStreamNonBlocking));
        if (!blas) {
            const auto t0 = Clock::now();
            blas = blas_warmup().get();
            CHECK(rocblas_set_stream(blas,stream));
            blas_wait_s = std::chrono::duration<double>(Clock::now()-t0).count();
            blas_warmup_s = blas_warmup().warmup_s;
        }
        if (bytes > capacity) {
            const auto t0 = Clock::now();
            if (slab) CHECK(hipFree(slab));
            slab = nullptr; capacity = 0;
            CHECK(hipMalloc(&slab,bytes));
            capacity = bytes;
            slab_alloc_s = std::chrono::duration<double>(Clock::now()-t0).count();
        }
        return;
    }
    // No HIP calls in a process-exit destructor. Only reusable capacity, not
    // any wave, preconditioner, geometry or projector value, survives a solve.
    void poison(void *ctx) noexcept
    {
        poisoned = true;
        if (stream) (void)hipStreamSynchronize(stream);
        if (ctx && qe_dcu_op_end(ctx)) message("could not release failed H/S lease",1);
        if (blas) (void)rocblas_destroy_handle(blas);
        if (slab) (void)hipFree(slab);
        if (stream) (void)hipStreamDestroy(stream);
        blas = {}; slab = nullptr; capacity = 0; stream = nullptr;
        return;
    }
};

struct Traffic { unsigned long long bytes = 0, copies = 0; };
struct Stats {
    int hs = 0, columns = 0, diags = 0, gemms = 0, reboots = 0, peak = 0, device_diags = 0;
    double diag_s = 0.0;
    Traffic wave_up, wave_down, setup, reduced_up, reduced_down, ctrl_up, ctrl_down, diag_d2d;
};
void copy(void *dst, size_t dp, const void *src, size_t sp, size_t width, int cols,
          hipMemcpyKind kind, hipStream_t stream, Traffic &count)
{
    if (cols==1 || (dp==width && sp==width)) CHECK(hipMemcpyAsync(dst,src,width*cols,kind,stream));
    else CHECK(hipMemcpy2DAsync(dst,dp,src,sp,width,cols,kind,stream));
    count.bytes += width*cols; ++count.copies;
    return;
}
void put(void *dst, const void *src, size_t bytes, hipStream_t s, Traffic &t)
{ copy(dst,bytes,src,bytes,bytes,1,hipMemcpyHostToDevice,s,t); return; }
void get(void *dst, const void *src, size_t bytes, hipStream_t s, Traffic &t)
{ copy(dst,bytes,src,bytes,bytes,1,hipMemcpyDeviceToHost,s,t); return; }

void gemm(Cache &c, Stats &z, bool adj, int m, int n, int k, const Z *a, int lda, const Z *b,
          int ldb, Z *out, int ldc, bool accumulate = false)
{
    const Z one{1.0,0.0}, zero{0.0,0.0};
    CHECK(rocblas_zgemm(c.blas,adj ? rocblas_operation_conjugate_transpose : rocblas_operation_none,
          rocblas_operation_none,m,n,k,&one,a,lda,b,ldb,accumulate ? &one : &zero,out,ldc));
    ++z.gemms;
    return;
}
void hs(void *ctx, Work &w, int first, int m, Stats &z)
{
    const size_t offset = size_t(first)*w.n;
    // The leased fused action forms B^H X once for H and S; no host PW staging.
    check_op(qe_dcu_op_hs(ctx,m,w.x+offset,w.h+offset,w.s+offset),"op_hs");
    ++z.hs; z.columns += m;
    return;
}
void project(Cache &c, Work &w, int base, int first, Stats &z)
{
    const int n = w.n, ld = w.ld, m = base-first;
    if (!first) {
        gemm(c,z,true,base,base,n,w.x,n,w.h,n,w.hc,ld);
        gemm(c,z,true,base,base,n,w.x,n,w.s,n,w.sc,ld);
    } else {
        const size_t o = size_t(first)*n;
        gemm(c,z,true,m,base,n,w.h+o,n,w.x,n,w.hc+first,ld);
        gemm(c,z,true,m,base,n,w.s+o,n,w.x,n,w.sc+first,ld);
    }
    hermitian<<<blocks(size_t(base)*m),threads,0,c.stream>>>(base,first,ld,w.hc,w.sc);
    check(hipGetLastError(),"lower Hermitian completion");
    z.peak = std::max(z.peak,base);
    return;
}
bool finite_z(Z x) { return std::isfinite(x.x) && std::isfinite(x.y); }
void diagonalize_device(Cache &c, Work &w, int base, Host &h, Stats &z)
{
    const int nb = w.roots;
    const size_t width = size_t(base)*sizeof(Z), pitch = size_t(w.ld)*sizeof(Z);
    const auto start = Clock::now();
    // zhegvd destroys both triangles/factors. Never pass projected H/S itself:
    // expand/restart still need the physical reduced operator after this solve.
    copy(w.diag_h,pitch,w.hc,pitch,width,base,hipMemcpyDeviceToDevice,c.stream,z.diag_d2d);
    copy(w.diag_s,pitch,w.sc,pitch,width,base,hipMemcpyDeviceToDevice,c.stream,z.diag_d2d);
    CHECK(hipMemsetAsync(w.diag_info,0,sizeof(int),c.stream));
    diag_input<<<blocks(size_t(base)*base),threads,0,c.stream>>>(base,w.ld,w.hc,w.sc,w.fault);
    check(hipGetLastError(),"check device reduced input");
    // Match stock cdiaghg for roots < base: ZHEGVX, lowest index range,
    // original eigenvectors, UPPER triangle. Only the requested roots exist.
    CHECK(rocsolver_zhegvx(c.blas,rocblas_eform_ax,rocblas_evect_original,rocblas_erange_index,
                          rocblas_fill_upper,base,w.diag_h,w.ld,w.diag_s,w.ld,0.0,0.0,1,nb,0.0,
                          w.diag_nev,w.diag_e,w.vc,w.ld,w.diag_ifail,w.diag_info));
    ++z.device_diags; ++z.diags;
    diag_roots<<<1,threads,0,c.stream>>>(nb,w.diag_e,w.fault);
    diag_vectors<<<nb,threads,0,c.stream>>>(base,w.ld,w.hc,w.sc,w.vc,w.diag_e,w.fault);
    check(hipGetLastError(),"check device Ritz roots/vectors");
    CHECK(hipMemcpyAsync(w.eval,w.diag_e,size_t(nb)*sizeof(double),hipMemcpyDeviceToDevice,c.stream));
    z.diag_d2d.bytes += size_t(nb)*sizeof(double); ++z.diag_d2d.copies;
    // Only the small root/control plane crosses to the host. No compact H/S/V
    // matrix copy is needed; h.ew/h.previous/h.active keep stock RR semantics.
    get(h.ew.data(),w.diag_e,size_t(nb)*sizeof(double),c.stream,z.ctrl_down);
    get(&h.info,w.diag_info,sizeof(int),c.stream,z.ctrl_down);
    get(&h.nev,w.diag_nev,sizeof(int),c.stream,z.ctrl_down);
    get(&h.fault,w.fault,sizeof(unsigned),c.stream,z.ctrl_down);
    CHECK(hipStreamSynchronize(c.stream));
    z.diag_s += std::chrono::duration<double>(Clock::now()-start).count();
    if (h.info) {
        std::fprintf(stderr,"qe_dcu_davidson: rocsolver_zhegvx info=%d (%s)\n",h.info,
                     h.info>base ? "S leading minor not positive definite" : "eigensolve did not converge");
        fail("device generalized eigensolve failed");
    }
    if (h.nev != nb) fail("device generalized eigensolve returned wrong root count");
    if (h.fault&8u) fail("nonfinite device reduced H or S");
    if (h.fault&16u) fail("nonfinite or unordered device Ritz roots");
    if (h.fault&32u) fail("device Ritz residual, finiteness or S-normalization check failed");
    return;
}
void diagonalize(Cache &c, Work &w, int base, Host &h, qe_dav_diag_fn callback, Stats &z)
{
    const int nb = w.roots;
    const size_t width = size_t(base)*sizeof(Z), pitch = size_t(w.ld)*sizeof(Z);
    copy(h.h.data(),width,w.hc,pitch,width,base,hipMemcpyDeviceToHost,c.stream,z.reduced_down);
    copy(h.s.data(),width,w.sc,pitch,width,base,hipMemcpyDeviceToHost,c.stream,z.reduced_down);
    CHECK(hipStreamSynchronize(c.stream));
    const size_t square = size_t(base)*base, vc = size_t(base)*nb;
    for (size_t k=0;k<square;++k)
        if (!finite_z(h.h[k]) || !finite_z(h.s[k])) fail("nonfinite reduced H or S");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::fill_n(h.ew.data(),nb,nan);
    std::fill_n(h.v.data(),vc,Z{nan,nan});
    const auto start = Clock::now();
    const int status = callback(base,nb,h.h.data(),h.s.data(),h.ew.data(),h.v.data());
    z.diag_s += std::chrono::duration<double>(Clock::now()-start).count();
    ++z.diags;
    check_op(status,"compact host generalized eigensolve");
    for (int i=0;i<nb;++i) if (!std::isfinite(h.ew[i])) fail("nonfinite Ritz value");
    for (size_t k=0;k<vc;++k) if (!finite_z(h.v[k])) fail("nonfinite Ritz coefficient");
    // The callback can destroy its H and S. The device reduced matrices are
    // untouched. Only the first roots columns of its eigenvectors are read.
    copy(w.vc,pitch,h.v.data(),width,width,nb,hipMemcpyHostToDevice,c.stream,z.reduced_up);
    put(w.eval,h.ew.data(),size_t(nb)*sizeof(double),c.stream,z.ctrl_up);
    return;
}
void expand(Cache &c, Work &w, Host &h, int base, int m, Stats &z)
{
    const int n = w.n;
    put(w.ids,h.active.data(),size_t(m)*sizeof(int),c.stream,z.ctrl_up);
    select_roots<<<blocks(size_t(base)*m),threads,0,c.stream>>>(base,m,w.ld,w.ids,w.vc,w.eval,w.active_v,w.active_e);
    check(hipGetLastError(),"pack active Ritz coefficients");
    Z *r = w.x+size_t(base)*n;
    gemm(c,z,false,n,m,base,w.s,n,w.active_v,base,r,n);
    minus_shift<<<blocks(size_t(n)*m),threads,0,c.stream>>>(n,m,w.active_e,r);
    check(hipGetLastError(),"scale overlap correction");
    gemm(c,z,false,n,m,base,w.h,n,w.active_v,base,r,n,true);
    precondition<<<dim3(w.tiles,m),threads,0,c.stream>>>(n,w.hd,w.sd,w.active_e,r,w.parts,w.fault);
    check(hipGetLastError(),"g_psi preconditioner");
    norm_roots<<<m,threads,0,c.stream>>>(w.tiles,w.parts,w.norm,w.fault);
    check(hipGetLastError(),"correction norms");
    get(&h.fault,w.fault,sizeof(h.fault),c.stream,z.ctrl_down);
    CHECK(hipStreamSynchronize(c.stream));
    if (h.fault) fail("invalid g_psi denominator or zero/nonfinite correction norm");
    normalize<<<blocks(size_t(n)*m),threads,0,c.stream>>>(n,m,w.norm,r);
    check(hipGetLastError(),"normalize corrections");
    return;
}
void rotate(Cache &c, Work &w, int base, Z *source, bool store_back, Stats &z)
{
    gemm(c,z,false,w.n,w.roots,base,source,w.n,w.vc,w.ld,w.rot,w.n);
    if (store_back) CHECK(hipMemcpyAsync(source,w.rot,size_t(w.n)*w.roots*sizeof(Z),hipMemcpyDeviceToDevice,c.stream));
    return;
}
} // namespace

static int davidson(int nx,int ny,int nz,int lda,int n,int nvec,int nvecx,int nkb,
        const int *map1,const double *v,const double *t,const void *beta,const double *d,const double *q,
        const double *hdiag,const double *sdiag,const int *btype,double ethr,int lrot,int maxter,
        void *psi,double *e,int *notcnv,int *dav_iter,int *nhpsi,qe_dav_diag_fn diag,bool device_diag)
{
    const auto start = Clock::now();
    try {
        if (nx<1 || ny<1 || nz<1 || nx>INT_MAX/ny || nx*ny>INT_MAX/nz || n<1 || n>nx*ny*nz ||
            lda<n || nvec<1 || nvec>n || nvec>nvecx/2 || nkb<0 || maxter<1 || maxter>20 ||
            nvec>INT_MAX/(maxter+1) || (lrot!=0 && lrot!=1) || (!device_diag && !diag) || !(ethr>0.0) ||
            !std::isfinite(ethr*5.0)) reject("unsupported dimensions, rotation, threshold or iteration limit");
        const int volume = nx*ny*nz;
        const size_t width = size_t(n)*sizeof(Z), pitch = size_t(lda)*sizeof(Z), db = size_t(n)*sizeof(double);
        const size_t extent = add(mul(pitch,nvec-1),width), desc = nkb ? add(mul(pitch,nkb-1),width) : 0;
        const size_t matrix = mul(mul(nkb,nkb),sizeof(double)), square = mul(nvecx,nvecx);
        if (!device_diag) (void)mul(square,3*sizeof(Z)); // writable host H,S,V for the callback only
        Arena sizing{nullptr};
        (void)Work(sizing,n,nvec,nvecx);
        const Span in[] = {{map1,size_t(n)*sizeof(int)},{v,size_t(volume)*sizeof(double)},{t,db},
                           {beta,desc},{d,matrix},{q,matrix},{hdiag,db},{sdiag,db},{btype,size_t(nvec)*sizeof(int)}};
        const Span out[] = {{psi,extent},{e,size_t(nvec)*sizeof(double)},{notcnv,sizeof(int)},
                            {dav_iter,sizeof(int)},{nhpsi,sizeof(int)}};
        for (Span a : in) if (!valid(a)) reject("absent or overflowing physical input");
        for (int i=0;i<5;++i) {
            if (!valid(out[i])) reject("absent or overflowing output");
            for (Span b : in) if (overlaps(out[i],b)) reject("output aliases physical input");
            for (int j=0;j<i;++j) if (overlaps(out[i],out[j])) reject("overlapping outputs");
        }
        static Cache c;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) fail("backend failed previously; do not replay");
        int devices = 0;
        const auto rc = hipGetDeviceCount(&devices);
        if (rc == hipErrorNoDevice) reject("no visible DCU");
        check(rc,"hipGetDeviceCount");
        if (devices!=1) reject("need one visible gfx936");
        CHECK(hipSetDevice(0));
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop,0));
        if (std::strncmp(prop.gcnArchName,"gfx936",6) || (prop.gcnArchName[6] && prop.gcnArchName[6]!=':'))
            reject("device is not gfx936");
        if (prop.maxThreadsPerBlock<threads || prop.maxThreadsDim[0]<threads ||
            unsigned(nvec)>UINT_MAX/threads || size_t(nvec)>size_t(prop.maxGridSize[1]) ||
            size_t(std::max(4096,nvec))>size_t(prop.maxGridSize[0]) || sizing.used>prop.totalGlobalMem)
            reject("subspace exceeds device launch or memory limits");
        // Validate before leasing the operator: an invalid map must not
        // poison a shared H/S backend or touch any caller output.
        {
            std::vector<std::uint64_t> seen((size_t(volume)+63)/64,0);
            for (int i=0;i<n;++i) {
                if (map1[i]<1 || map1[i]>volume) reject("FFT index outside grid");
                const unsigned bit = map1[i]-1;
                auto &word = seen[bit/64]; const auto mask = std::uint64_t(1)<<(bit%64);
                if (word & mask) reject("duplicate FFT index");
                word |= mask;
                if (!std::isfinite(hdiag[i]) || !std::isfinite(sdiag[i])) reject("nonfinite preconditioner");
            }
        }
        // Explicit op_begin payload for k=alpha=0: map,V,T; when present B,D
        // and (only if nonzero) Q. No eigenvector padding is part of a copy.
        const bool has_q = nkb && std::any_of(q,q+size_t(nkb)*nkb,[](double a){return a!=0.0;});
        Stats z;
        const size_t operator_bytes = add(add(in[0].bytes,in[1].bytes),add(db,
                add(mul(width,nkb),add(matrix,has_q ? matrix : 0))));
        Host h(square,nvecx,nvec,device_diag); // device mode allocates no host H/S/V staging
        void *ctx = nullptr;
        const bool timed = c.solves == 0;
        hipEvent_t events[8]{};
        double stage_gpu[7]{}, stage_cpu[7]{};
        Clock::time_point stamp{};
        auto mark = [&](int i) {
            if (!timed) return;
            const auto now = Clock::now();
            if (i) stage_cpu[i-1] = std::chrono::duration<double>(now-stamp).count();
            stamp = now;
            CHECK(hipEventRecord(events[i],c.stream));
        };
        try {
            const auto prep0 = Clock::now();
            c.prepare(sizing.used);
            const auto prep1 = Clock::now();
            Arena arena{static_cast<char *>(c.slab)};
            Work w(arena,n,nvec,nvecx);
            check_op(qe_dcu_op_begin(&ctx,c.stream,nx,ny,nz,lda,n,nvec,0,nkb,map1,v,t,beta,d,q,nullptr,0.0),"op_begin");
            const auto prep2 = Clock::now();
            if (!ctx) fail("successful op_begin returned null");
            z.setup.bytes = operator_bytes; z.setup.copies = 3+(nkb ? 2 : 0)+int(has_q);
            copy(w.x,width,psi,pitch,width,nvec,hipMemcpyHostToDevice,c.stream,z.wave_up);
            put(w.hd,hdiag,db,c.stream,z.setup); put(w.sd,sdiag,db,c.stream,z.setup);
            CHECK(hipMemsetAsync(w.fault,0,sizeof(unsigned),c.stream));
            const auto prep3 = Clock::now();
            int base=nvec, m=nvec, iter=0;
            if (timed) for (auto &event : events) CHECK(hipEventCreate(&event));
            mark(0);
            hs(ctx,w,0,nvec,z);
            mark(1);
            project(c,w,base,0,z);
            mark(2);
            if (lrot) {
                identity<false><<<blocks(size_t(base)*base),threads,0,c.stream>>>(base,w.ld,w.hc,w.sc,w.vc,w.eval);
                check(hipGetLastError(),"lrot initial identity");
                get(h.previous.data(),w.eval,size_t(nvec)*sizeof(double),c.stream,z.ctrl_down);
                CHECK(hipStreamSynchronize(c.stream));
                for (double a : h.previous) if (!std::isfinite(a)) fail("nonfinite lrot energy");
            } else {
                device_diag ? diagonalize_device(c,w,base,h,z) : diagonalize(c,w,base,h,diag,z);
                std::copy_n(h.ew.data(),nvec,h.previous.data());
            }
            mark(3);
            for (int i=0;i<nvec;++i) h.active[i]=i;
            for (iter=1;iter<=maxter;++iter) {
                if (m<1 || m>nvecx-base) fail("invalid live subspace extent");
                expand(c,w,h,base,m,z);
                mark(4);
                hs(ctx,w,base,m,z);
                mark(5);
                project(c,w,base+m,base,z);
                base += m;
                mark(6);
                if (device_diag) diagonalize_device(c,w,base,h,z);
                else diagonalize(c,w,base,h,diag,z);
                // Retest EVERY root after EVERY RR solve, including roots that
                // previously converged. Rebuild the active list in band order.
                m = qe_dav_update_active(nvec,h.ew.data(),h.previous.data(),btype,ethr,h.previous.data(),h.active.data());
                const bool done = !m || iter==maxter;
                if (done || m>nvecx-base) {
                    rotate(c,w,base,w.x,!done,z);
                    if (done) break; // compact final Ritz vectors in w.rot
                    rotate(c,w,base,w.s,true,z);
                    rotate(c,w,base,w.h,true,z);
                    base=nvec; ++z.reboots;
                    identity<true><<<blocks(size_t(base)*base),threads,0,c.stream>>>(base,w.ld,w.hc,w.sc,w.vc,w.eval);
                    check(hipGetLastError(),"restart projected H/S/V");
                }
            }
            const size_t final_words = size_t(n)*nvec;
            check_ritz_vectors<<<blocks(final_words),threads,0,c.stream>>>(final_words,w.rot,w.fault);
            check(hipGetLastError(),"check final Ritz vectors");
            get(&h.fault,w.fault,sizeof(h.fault),c.stream,z.ctrl_down);
            void *finished=ctx; ctx=nullptr;
            check_op(qe_dcu_op_end(finished),"op_end"); // drains shared stream, exactly one end
            if (h.fault) fail("nonfinite final Ritz vector");
            copy(psi,pitch,w.rot,width,width,nvec,hipMemcpyDeviceToHost,c.stream,z.wave_down);
            CHECK(hipStreamSynchronize(c.stream));
            mark(7);
            if (timed) {
                for (auto event : events) CHECK(hipEventSynchronize(event));
                for (int i=0;i<7;++i) { float ms=0.0f; CHECK(hipEventElapsedTime(&ms,events[i],events[i+1])); stage_gpu[i] = 0.001*double(ms); }
                for (auto event : events) CHECK(hipEventDestroy(event));
            }
            const auto post = Clock::now();
            std::copy_n(h.previous.data(),nvec,e);
            *notcnv=m; *dav_iter=iter; *nhpsi=z.columns;
            const double wall=std::chrono::duration<double>(Clock::now()-start).count();
            // Explicit application payload only; excludes runtime internals,
            // launch arguments and D2D traffic. Control is NOT transfer-free.
            std::fprintf(stderr,"QE_DCU_DAV executed=resident_davidson solve=%llu device=0 arch=%s grid=%dx%dx%d "
                "diag_mode=%s device_diag_calls=%d device_diag_s=%.9f "
                "npw=%d lda=%d nvec=%d nvecx=%d nkb=%d lrot=%d peak_basis=%d dav_iter=%d notcnv=%d "
                "hs_calls=%d h_columns=%d s_columns=%d nhpsi=%d small_diags=%d small_diag_s=%.9f "
                "reboots=%d davidson_zgemms=%d wall_s=%.9f setup_H2D_copies=%llu setup_H2D_bytes=%llu "
                "entry_pw_H2D_copies=%llu entry_pw_H2D_bytes=%llu exit_pw_D2H_copies=%llu exit_pw_D2H_bytes=%llu "
                "inner_pw_H2D_copies=0 inner_pw_D2H_copies=0 inner_pw_H2D_bytes=0 inner_pw_D2H_bytes=0 "
                "reduced_H2D_copies=%llu reduced_H2D_bytes=%llu reduced_D2H_copies=%llu reduced_D2H_bytes=%llu "
                "diag_scratch_D2D_copies=%llu diag_scratch_D2D_bytes=%llu "
                "ctrl_H2D_copies=%llu ctrl_H2D_bytes=%llu ctrl_D2H_copies=%llu ctrl_D2H_bytes=%llu "
                "first_gpu_s=%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f "
                "first_cpu_s=%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f "
                "blas_create_s=%.9f blas_wait_s=%.9f blas_warmup_s=%.9f slab_alloc_s=%.9f op_begin_s=%.9f pw_upload_s=%.9f event_finish_s=%.9f\n",
                ++c.solves,prop.gcnArchName,nx,ny,nz,device_diag ? "rocsolver_zhegvx" : "host_callback",
                z.device_diags,z.device_diags ? z.diag_s : 0.0,n,lda,nvec,nvecx,nkb,lrot,z.peak,iter,m,z.hs,z.columns,
                z.columns,z.columns,z.diags,z.diag_s,z.reboots,z.gemms,wall,z.setup.copies,z.setup.bytes,
                z.wave_up.copies,z.wave_up.bytes,z.wave_down.copies,z.wave_down.bytes,z.reduced_up.copies,
                z.reduced_up.bytes,z.reduced_down.copies,z.reduced_down.bytes,z.diag_d2d.copies,z.diag_d2d.bytes,
                z.ctrl_up.copies,z.ctrl_up.bytes,z.ctrl_down.copies,z.ctrl_down.bytes,
                stage_gpu[0],stage_gpu[1],stage_gpu[2],stage_gpu[3],stage_gpu[4],stage_gpu[5],stage_gpu[6],
                stage_cpu[0],stage_cpu[1],stage_cpu[2],stage_cpu[3],stage_cpu[4],stage_cpu[5],stage_cpu[6],
                c.blas_create_s,c.blas_wait_s,c.blas_warmup_s,c.slab_alloc_s,std::chrono::duration<double>(prep2-prep1).count(),
                std::chrono::duration<double>(prep3-prep2).count(),std::chrono::duration<double>(post-stamp).count());
            return 0;
        } catch (...) {
            c.poison(ctx);
            message("solve failed after backend entry; no CPU replay",1);
            return 1;
        }
    } catch (const Unsupported &) { return -1; }
    catch (const Failure &) { return 1; }
    catch (const std::exception &e_) { return message(e_.what(),1); }
    catch (...) { return message("unexpected backend failure",1); }
}

// Frozen R4 ABI: callback is mandatory and remains the independent default.
extern "C" int qe_dcu_davidson(int nx,int ny,int nz,int lda,int n,int nvec,int nvecx,int nkb,
        const int *map1,const double *v,const double *t,const void *beta,const double *d,const double *q,
        const double *hdiag,const double *sdiag,const int *btype,double ethr,int lrot,int maxter,
        void *psi,double *e,int *notcnv,int *dav_iter,int *nhpsi,qe_dav_diag_fn diag)
{
    return davidson(nx,ny,nz,lda,n,nvec,nvecx,nkb,map1,v,t,beta,d,q,hdiag,sdiag,btype,
                    ethr,lrot,maxter,psi,e,notcnv,dav_iter,nhpsi,diag,false);
}

// Opt-in ABI selected only by QE_DCU_DAV_DEVICE_DIAG=1. diag is deliberately
// ignored; NULL is valid and no Fortran callback is entered after backend entry.
extern "C" int qe_dcu_davidson_device_diag(int nx,int ny,int nz,int lda,int n,int nvec,int nvecx,int nkb,
        const int *map1,const double *v,const double *t,const void *beta,const double *d,const double *q,
        const double *hdiag,const double *sdiag,const int *btype,double ethr,int lrot,int maxter,
        void *psi,double *e,int *notcnv,int *dav_iter,int *nhpsi,qe_dav_diag_fn diag)
{
    (void)diag;
    return davidson(nx,ny,nz,lda,n,nvec,nvecx,nkb,map1,v,t,beta,d,q,hdiag,sdiag,btype,
                    ethr,lrot,maxter,psi,e,notcnv,dav_iter,nhpsi,nullptr,true);
}

#ifdef QE_DCU_DAV_DEVICE_DIAG_CHECK
// Test-only compact adapter. It is compiled into the future checker target,
// never into the production DSO. Positive cases may reuse addresses after
// changing H/S; any fatal case poisons this checker's cache permanently.
extern "C" int qe_dcu_dav_device_diag_compact_check(int n,int roots,const void *hp,const void *sp,
                                                     double *ep,void *vp)
{
    try {
        if (n<1 || roots<1 || roots>n || !hp || !sp || !ep || !vp)
            reject("bad compact checker arguments");
        static Cache c;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) fail("checker backend failed previously; do not replay");
        int devices = 0;
        const auto rc = hipGetDeviceCount(&devices);
        if (rc == hipErrorNoDevice) reject("no visible DCU");
        check(rc,"hipGetDeviceCount");
        if (devices!=1) reject("need one visible gfx936");
        CHECK(hipSetDevice(0));
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop,0));
        if (std::strncmp(prop.gcnArchName,"gfx936",6) || (prop.gcnArchName[6] && prop.gcnArchName[6]!=':'))
            reject("device is not gfx936");
        Arena sizing{nullptr}; (void)Work(sizing,1,n,n);
        if (sizing.used>prop.totalGlobalMem) reject("checker exceeds device memory");
        Stats z; Host h(size_t(n)*n,n,n,true);
        try {
            c.prepare(sizing.used);
            Arena arena{static_cast<char *>(c.slab)}; Work w(arena,1,n,n);
            CHECK(hipMemsetAsync(w.fault,0,sizeof(unsigned),c.stream));
            put(w.diag_h,hp,size_t(n)*n*sizeof(Z),c.stream,z.diag_d2d);
            put(w.diag_s,sp,size_t(n)*n*sizeof(Z),c.stream,z.diag_d2d);
            // diagonalize_device expects projected storage as its source.
            CHECK(hipMemcpyAsync(w.hc,w.diag_h,size_t(n)*n*sizeof(Z),hipMemcpyDeviceToDevice,c.stream));
            CHECK(hipMemcpyAsync(w.sc,w.diag_s,size_t(n)*n*sizeof(Z),hipMemcpyDeviceToDevice,c.stream));
            diagonalize_device(c,w,n,h,z);
            copy(vp,size_t(n)*sizeof(Z),w.vc,size_t(n)*sizeof(Z),size_t(n)*sizeof(Z),roots,
                 hipMemcpyDeviceToHost,c.stream,z.reduced_down);
            CHECK(hipStreamSynchronize(c.stream));
            std::copy_n(h.ew.data(),roots,ep);
            return 0;
        } catch (...) {
            c.poison(nullptr);
            message("compact device checker failed; no CPU fallback",1);
            return 1;
        }
    } catch (const Unsupported &) { return -1; }
    catch (const Failure &) { return 1; }
    catch (const std::exception &e_) { return message(e_.what(),1); }
    catch (...) { return message("unexpected compact checker failure",1); }
}
#endif
