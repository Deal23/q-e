/* SPDX-License-Identifier: GPL-2.0-only
 * Full-grid scalar built-in PBE: PW v_xc + gradcorr and the non-Gamma
 * fft_gradient_g2r / fft_graddot conventions. The caller establishes the
 * physics eligibility; this TU does not implement any other functional.
 */
#include "dcu_vxc.h"
#include <hip/hip_runtime.h>
#include <hipfft/hipfft.h>
#include "dcu_pbe_point.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE PBE requires IEEE FP64 and finite-value checks"
#endif

namespace {
using Z = hipfftDoubleComplex;
using std::size_t;
static_assert(sizeof(int) == 4 && sizeof(size_t) >= 8 && sizeof(double) == 8 &&
              std::numeric_limits<double>::is_iec559 && sizeof(Z) == 2*sizeof(double),
              "expected QE interleaved complex(DP) and LP64");
constexpr int threads = 128;
struct Sums { double energy, potential, negative; };
struct Result { Sums sums; unsigned bad; };

// Inverse map has two jobs: reject duplicate scatter indices and project the
// divergence back onto the actual density cutoff (including zeroing all holes).
// Only integers are atomically updated, and only in validation/error reporting.
__global__ void preflight(int n, int ng, const int *map, const double *g, const Z *rho,
        const Z *coreg, const double *val, const double *core, int *inverse, unsigned *bad)
{
    unsigned flags = 0;
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(n);
         i += size_t(gridDim.x)*threads) {
        if (!isfinite(val[i]) || !isfinite(core[i]) || !isfinite(val[i]+core[i])) flags |= 1u;
        if (i < size_t(ng)) {
            const int m = map[i]; // one based on the host and the device
            if (m < 1 || m > n) flags |= 2u;
            else if (atomicCAS(inverse+m-1, -1, int(i)) != -1) flags |= 4u;
            const Z a = rho[i], b = coreg[i];
            if (!isfinite(a.x+b.x) || !isfinite(a.y+b.y) || !isfinite(g[3*i]) ||
                !isfinite(g[3*i+1]) || !isfinite(g[3*i+2])) flags |= 1u;
        }
    }
    if (flags) atomicOr(bad, flags);
    return;
}

__global__ void scatter_gradient(int n, int ng, const int *map, const double *g,
                                 const Z *rho, const Z *coreg, Z *grid)
{
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(ng);
         i += size_t(gridDim.x)*threads) {
        const size_t m = map[i]-1;
        const Z a = rho[i], b = coreg[i];
        const Z iz{-(a.y+b.y), a.x+b.x};
        #pragma unroll
        for (int j = 0; j < 3; ++j) {
            const double gj = g[3*i+j];
            grid[size_t(j)*n+m] = {gj*iz.x, gj*iz.y};
        }
    }
    return;
}

// Fixed pairwise tree. All lanes enter, including in the last partial tile.
// No floating-point atomics or dependency on CU scheduling.
template<int N> __device__ __forceinline__ void reduce_block(double (&x)[N])
{
    constexpr int width = 32, groups = threads/width;
    __shared__ double tmp[N][groups];
    const int t = threadIdx.x;
    #pragma unroll
    for (int d = width/2; d; d /= 2) {
        #pragma unroll
        for (int j = 0; j < N; ++j) x[j] += __shfl_down(x[j], d, width);
    }
    if (t%width == 0) {
        #pragma unroll
        for (int j = 0; j < N; ++j) tmp[j][t/width] = x[j];
    }
    __syncthreads();
    if (t < width) {
        #pragma unroll
        for (int j = 0; j < N; ++j) x[j] = t < groups ? tmp[j][t] : 0.0;
        #pragma unroll
        for (int d = groups/2; d; d /= 2) {
            #pragma unroll
            for (int j = 0; j < N; ++j) x[j] += __shfl_down(x[j], d, width);
        }
    }
    return;
}

__global__ void point_and_h(int n, double tpiba, double e2, double lda_min, double gga_min,
        double gr2_min, double *__restrict__ val, double *__restrict__ core_then_v,
        Z *__restrict__ grid, Sums *partial)
{
#pragma clang fp contract(off)
    double s[3] = {};
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(n);
         i += size_t(gridDim.x)*threads) {
        double grad[3];
        #pragma unroll
        for (int j = 0; j < 3; ++j) grad[j] = tpiba*grid[size_t(j)*n+i].x;
        const double grad2 = grad[0]*grad[0] + grad[1]*grad[1] + grad[2]*grad[2];
        const double core = core_then_v[i], rho_lda = val[i]+core;
        // v_xc restores its valence density by subtraction. gradcorr takes
        // that rounded value and adds/subtracts the core again. Do not mutate
        // either host input or take abs(valence) for the integral/diagnostic.
        const double val_lda = rho_lda-core, rho_gga = core+val_lda, val_gga = rho_gga-core;
        QePbePoint p = qe_pbe_point(rho_gga, grad2, lda_min, gga_min, gr2_min);
        if (rho_gga != rho_lda) {
            const QePbePoint lda = qe_pbe_point(rho_lda, 0.0, lda_min, gga_min, gr2_min);
            p.lda_eps = lda.lda_eps;
            p.lda_v = lda.lda_v;
        }
        core_then_v[i] = e2*(p.lda_v+p.gga_v1);
        const double coeff = e2*p.gga_v2;
        #pragma unroll
        for (int j = 0; j < 3; ++j) grid[size_t(j)*n+i] = {coeff*grad[j], 0.0};
        s[0] += e2*(p.lda_eps*rho_lda+p.gga_energy);
        s[1] += (e2*p.lda_v)*val_lda + (e2*p.gga_v1)*val_gga;
        if (val_lda < 0.0) s[2] -= val_lda;
        val[i] = val_gga;
    }
    reduce_block(s);
    if (!threadIdx.x) partial[blockIdx.x] = {s[0], s[1], s[2]};
    return;
}

// Replace plane 0 in place after the three forward transforms. Only this
// thread reads its three samples; all entries outside QE's nl are cleared.
__global__ void project_divergence(int n, const int *inverse, const double *g, double norm, Z *grid)
{
#pragma clang fp contract(off)
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(n);
         i += size_t(gridDim.x)*threads) {
        const int ig = inverse[i];
        Z z{0.0, 0.0};
        if (ig >= 0) {
            #pragma unroll
            for (int j = 0; j < 3; ++j) {
                const Z f = grid[size_t(j)*n+i];
                const double gj = g[3*size_t(ig)+j];
                z.x -= gj*(norm*f.y);
                z.y += gj*(norm*f.x);
            }
        }
        grid[i] = z;
    }
    return;
}

__global__ void subtract_divergence(int n, double tpiba, const Z *div, const double *val,
                                    double *v, Sums *partial, unsigned *bad)
{
#pragma clang fp contract(off)
    double s[1] = {};
    bool invalid = false;
    for (size_t i = size_t(blockIdx.x)*threads+threadIdx.x; i < size_t(n);
         i += size_t(gridDim.x)*threads) {
        const double dh = tpiba*div[i].x, potential = v[i]-dh;
        v[i] = potential;
        s[0] += dh*val[i];
        invalid |= !isfinite(potential);
    }
    if (invalid) atomicOr(bad, 8u);
    reduce_block(s);
    if (!threadIdx.x) partial[blockIdx.x].potential -= s[0];
    return;
}

__global__ void integrate(int blocks, int n, double omega, const Sums *partial,
                          const unsigned *bad, Result *out)
{
    double s[3] = {};
    for (int b = threadIdx.x; b < blocks; b += threads) {
        const Sums p = partial[b];
        s[0] += p.energy; s[1] += p.potential; s[2] += p.negative;
    }
    reduce_block(s);
    if (!threadIdx.x) {
        out->sums = {omega*s[0]/n, omega*s[1]/n, omega*s[2]/n};
        out->bad = *bad;
    }
    return;
}

int message(const char *why, int rc)
{
    std::fprintf(stderr, "qe_dcu_vxc_pbe: %s\n", why);
    return rc;
}
struct Failure {};
void check(hipError_t rc, const char *op)
{
    if (rc != hipSuccess) {
        std::fprintf(stderr, "qe_dcu_vxc_pbe: %s: HIP %d (%s)\n", op, int(rc), hipGetErrorString(rc));
        throw Failure{};
    }
    return;
}
void check(hipfftResult rc, const char *op)
{
    if (rc != HIPFFT_SUCCESS) {
        std::fprintf(stderr, "qe_dcu_vxc_pbe: %s: hipFFT %d\n", op, int(rc));
        throw Failure{};
    }
    return;
}
#define CHECK(call) check((call), #call)
struct Span { const void *ptr; size_t bytes; };
bool valid(Span v)
{
    return v.ptr && v.bytes && v.bytes <= size_t(std::numeric_limits<std::ptrdiff_t>::max()) &&
           v.bytes-1 <= std::numeric_limits<std::uintptr_t>::max()-reinterpret_cast<std::uintptr_t>(v.ptr);
}
bool overlaps(Span a, Span b)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a.ptr), y = reinterpret_cast<std::uintptr_t>(b.ptr);
    return x <= y ? y-x < a.bytes : x-y < b.bytes;
}

// n, ng and 3*n have already been bounded by INT_MAX. All counts/byte
// arithmetic below use LP64, including (n*3) complex FFT samples. Total
// storage is <160 bytes per point plus <=4096 partial triples and alignment.
struct Arena {
    char *base;
    size_t used = 0;
    template<class T> T *take(size_t n)
    {
        const size_t off = used+(alignof(T)-used%alignof(T))%alignof(T);
        used = off+n*sizeof(T);
        return base ? reinterpret_cast<T *>(base+off) : nullptr;
    }
};
struct Data {
    Z *grid, *rho, *coreg;
    double *g, *val, *core_then_v;
    int *map, *inverse;
    Sums *partial;
    Result *result;
    unsigned *bad;
    Data(Arena &a, size_t n, size_t ng, int blocks) : grid(a.take<Z>(3*n)), rho(a.take<Z>(ng)),
        coreg(a.take<Z>(ng)), g(a.take<double>(3*ng)), val(a.take<double>(n)), core_then_v(a.take<double>(n)),
        map(a.take<int>(ng)), inverse(a.take<int>(n)), partial(a.take<Sums>(blocks)),
        result(a.take<Result>(1)), bad(a.take<unsigned>(1)) {}
};
struct Allocation {
    void *ptr = nullptr;
    size_t capacity = 0;
    void reserve(size_t bytes)
    {
        if (bytes <= capacity) return;
        if (ptr) CHECK(hipFree(ptr));
        ptr = nullptr; capacity = 0;
        CHECK(hipMalloc(&ptr, bytes));
        capacity = bytes;
        return;
    }
};
struct Cache {
    std::mutex mutex;
    hipStream_t stream{};
    hipfftHandle b3{}, b1{};
    std::array<int,3> shape{};
    Allocation slab, work;
    bool poisoned = false;
    unsigned long long calls = 0;

    void plans(std::array<int,3> dims, int n)
    {
        if (dims == shape) return;
        if (b3) { CHECK(hipfftDestroy(b3)); b3 = {}; }
        if (b1) { CHECK(hipfftDestroy(b1)); b1 = {}; }
        size_t w3 = 0, w1 = 0;
        auto make = [&](hipfftHandle &h, int batch, size_t &bytes) {
            CHECK(hipfftCreate(&h));
            CHECK(hipfftSetAutoAllocation(h, 0));
            CHECK(hipfftMakePlanMany(h, 3, dims.data(), dims.data(), 1, n, dims.data(), 1, n,
                                     HIPFFT_Z2Z, batch, &bytes));
            CHECK(hipfftSetStream(h, stream));
            return;
        };
        make(b3, 3, w3);
        make(b1, 1, w1);
        work.reserve(std::max(w3, w1)); // exclusive on one stream
        if (w3) CHECK(hipfftSetWorkArea(b3, work.ptr));
        if (w1) CHECK(hipfftSetWorkArea(b1, work.ptr));
        shape = dims;
        return;
    }
    // No runtime calls from a process-exit destructor. Successful calls retain
    // one slab, one FFT work area and exactly two plans for one ordered shape.
    void abort_work() noexcept
    {
        poisoned = true;
        if (stream) (void)hipStreamSynchronize(stream); // drain copies against caller memory
        if (b3) (void)hipfftDestroy(b3);
        if (b1) (void)hipfftDestroy(b1);
        if (slab.ptr) (void)hipFree(slab.ptr);
        if (work.ptr) (void)hipFree(work.ptr);
        if (stream) (void)hipStreamDestroy(stream);
        b3 = {}; b1 = {}; slab = {}; work = {}; stream = nullptr;
        return;
    }
};
struct Activity {
    hipStream_t s;
    unsigned kernels = 0, execs = 0, inverse_fields = 0, forward_fields = 0;
    size_t h2d = 0, d2h = 0;
    void put(void *dst, const void *src, size_t bytes)
    {
        CHECK(hipMemcpyAsync(dst, src, bytes, hipMemcpyHostToDevice, s));
        h2d += bytes;
        return;
    }
    void get(void *dst, const void *src, size_t bytes)
    {
        CHECK(hipMemcpyAsync(dst, src, bytes, hipMemcpyDeviceToHost, s));
        d2h += bytes;
        return;
    }
    void launched(const char *name) { check(hipGetLastError(), name); ++kernels; return; }
    void fft(hipfftHandle plan, Z *z, int dir, int fields)
    {
        CHECK(hipfftExecZ2Z(plan, z, z, dir));
        ++execs;
        (dir == HIPFFT_FORWARD ? forward_fields : inverse_fields) += fields;
        return;
    }
};
int blocks_for(int n) { return std::min(4096, 1+(n-1)/threads); }
} // namespace

extern "C" int qe_dcu_vxc_pbe(int nx, int ny, int nz, int ng, const int *map, const double *gxyz,
        double tpiba, double omega, double e2, double lda_min, double gga_min, double gr2_min,
        const double *val, const double *core, const void *rhog, const void *coreg,
        double *v, double *etxc, double *vtxc, double *rhoneg)
{
    if (nx < 1 || ny < 1 || nz < 1 || nx > INT_MAX/ny || nx*ny > INT_MAX/nz)
        return message("invalid FFT dimensions", -1);
    const int n = nx*ny*nz;
    if (ng < 1 || ng > n || n > INT_MAX/3) return message("invalid G count or batch-3 FFT extent", -1);
    if (!std::isfinite(tpiba) || !std::isfinite(omega) || !std::isfinite(e2) || tpiba <= 0.0 ||
        omega <= 0.0 || e2 <= 0.0 || !std::isfinite(lda_min) || !std::isfinite(gga_min) ||
        !std::isfinite(gr2_min) || lda_min < 0.0 || gga_min < 0.0 || gr2_min < 0.0)
        return message("invalid cell, units or density/gradient thresholds", -1);
    const size_t rb = size_t(n)*sizeof(double), zb = size_t(ng)*sizeof(Z);
    const size_t gb = size_t(ng)*3*sizeof(double), mb = size_t(ng)*sizeof(int);
    const Span inputs[] = {{map,mb}, {gxyz,gb}, {val,rb}, {core,rb}, {rhog,zb}, {coreg,zb}};
    const Span outputs[] = {{v,rb}, {etxc,sizeof(double)}, {vtxc,sizeof(double)}, {rhoneg,sizeof(double)}};
    for (Span p : inputs) if (!valid(p)) return message("null input or overflowing input range", -1);
    for (int i = 0; i < 4; ++i) {
        if (!valid(outputs[i])) return message("null output or overflowing output range", -1);
        for (Span p : inputs) if (overlaps(outputs[i], p)) return message("output overlaps input", -1);
        for (int j = 0; j < i; ++j)
            if (overlaps(outputs[i], outputs[j])) return message("overlapping outputs", -1);
    }
    try {
        static Cache c;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return message("previous backend failure; do not replay", 1);
        // Host destinations for asynchronous metadata copies outlive the error drain.
        unsigned invalid = 0;
        Result result{};
        try {
            int devices = 0;
            const auto count_rc = hipGetDeviceCount(&devices);
            if (count_rc == hipErrorNoDevice) return message("no visible DCU", -1);
            check(count_rc, "hipGetDeviceCount");
            if (devices != 1) return message("need exactly one visible DCU", -1);
            CHECK(hipSetDevice(0));
            hipDeviceProp_t prop{};
            CHECK(hipGetDeviceProperties(&prop, 0));
            if (std::strncmp(prop.gcnArchName, "gfx936", 6) ||
                (prop.gcnArchName[6] && prop.gcnArchName[6] != ':')) return message("need gfx936", -1);
            const int blocks = blocks_for(n), gbks = blocks_for(ng);
            if (prop.maxThreadsPerBlock < threads || prop.maxThreadsDim[0] < threads ||
                size_t(prop.maxGridSize[0]) < size_t(blocks)) return message("unsupported launch size", -1);
            Arena size{nullptr};
            (void)Data(size, n, ng, blocks);
            if (size.used > prop.totalGlobalMem) return message("grid slab exceeds device memory", -1);
            if (!c.stream) CHECK(hipStreamCreateWithFlags(&c.stream, hipStreamNonBlocking));
            c.slab.reserve(size.used);
            Arena arena{static_cast<char *>(c.slab.ptr)};
            Data d(arena, n, ng, blocks);
            Activity a{c.stream};
            // Refresh ALL inputs, including geometry/map, even at identical addresses.
            a.put(d.map, map, mb); a.put(d.g, gxyz, gb);
            a.put(d.rho, rhog, zb); a.put(d.coreg, coreg, zb);
            a.put(d.val, val, rb); a.put(d.core_then_v, core, rb);
            CHECK(hipMemsetAsync(d.inverse, 0xff, size_t(n)*sizeof(int), c.stream));
            CHECK(hipMemsetAsync(d.bad, 0, sizeof(unsigned), c.stream));
            preflight<<<blocks,threads,0,c.stream>>>(n, ng, d.map, d.g, d.rho, d.coreg,
                    d.val, d.core_then_v, d.inverse, d.bad);
            a.launched("map and input validation");
            a.get(&invalid, d.bad, sizeof(invalid));
            CHECK(hipStreamSynchronize(c.stream));
            if (invalid) return message("nonfinite density/G or invalid non-unique map; outputs untouched", -1);

            c.plans({nz,ny,nx}, n); // Fortran x index is fastest, also for non-cubic grids
            CHECK(hipMemsetAsync(d.grid, 0, size_t(n)*3*sizeof(Z), c.stream));
            scatter_gradient<<<gbks,threads,0,c.stream>>>(n, ng, d.map, d.g, d.rho, d.coreg, d.grid);
            a.launched("scatter iG*rho");
            a.fft(c.b3, d.grid, HIPFFT_BACKWARD, 3); // unscaled synthesis
            point_and_h<<<blocks,threads,0,c.stream>>>(n, tpiba, e2, lda_min, gga_min, gr2_min,
                    d.val, d.core_then_v, d.grid, d.partial);
            a.launched("scalar PBE point and h");
            a.fft(c.b3, d.grid, HIPFFT_FORWARD, 3);
            project_divergence<<<blocks,threads,0,c.stream>>>(n, d.inverse, d.g, 1.0/double(n), d.grid);
            a.launched("normalized cutoff-projected divergence");
            a.fft(c.b1, d.grid, HIPFFT_BACKWARD, 1);
            subtract_divergence<<<blocks,threads,0,c.stream>>>(n, tpiba, d.grid, d.val, d.core_then_v,
                    d.partial, d.bad);
            a.launched("subtract divergence");
            integrate<<<1,threads,0,c.stream>>>(blocks, n, omega, d.partial, d.bad, d.result);
            a.launched("cell quadrature");
            a.get(&result, d.result, sizeof(result));
            CHECK(hipStreamSynchronize(c.stream));
            if (result.bad || !std::isfinite(result.sums.energy) || !std::isfinite(result.sums.potential) ||
                !std::isfinite(result.sums.negative)) {
                message("nonfinite PBE result", 1);
                throw Failure{};
            }
            // The physics is complete. A copy failure is fatal, never fallback
            // with a partially updated V. Publish scalars only after V is ready.
            a.get(v, d.core_then_v, rb);
            CHECK(hipStreamSynchronize(c.stream));
            *etxc = result.sums.energy; *vtxc = result.sums.potential; *rhoneg = result.sums.negative;
            ++c.calls;
            const char *trace = std::getenv("QE_DCU_VXC_TRACE");
            if (c.calls == 1 || (trace && std::strcmp(trace,"1")==0))
                std::fprintf(stderr, "QE_DCU_VXC executed=pbe effective_stage=gradient+pbe+divergence+integrals "
                             "calls=%llu grid=%dx%dx%d points=%d ng=%d hipfft_execs=%u forward_fields=%u "
                             "inverse_fields=%u kernels=%u h2d_bytes=%zu d2h_bytes=%zu device=0 arch=%s\n",
                             c.calls, nx, ny, nz, n, ng, a.execs, a.forward_fields, a.inverse_fields,
                             a.kernels, a.h2d, a.d2h, prop.gcnArchName);
            return 0;
        } catch (...) {
            c.abort_work();
            throw;
        }
    } catch (const Failure &) {
        return message("backend failure; no CPU replay", 1);
    } catch (const std::exception &e) {
        return message(e.what(), 1);
    } catch (...) {
        return message("unexpected backend failure; no CPU replay", 1);
    }
}
