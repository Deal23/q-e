/* SPDX-License-Identifier: GPL-2.0-only
 * See the file `License' in the root directory of Quantum ESPRESSO.
 * Whole-grid scalar, complex-k Sternheimer operator. All band matrices on
 * the device are compact and column-major; only the host B and E have lda.
 */
#include "dcu_response_device.h"
#include <hip/hip_runtime.h>
#include <hipfft/hipfft.h>
// Use rocBLAS's public HIP-complex ABI, also the representation used by hipFFT.
#ifndef ROCM_MATHLIBS_API_USE_HIP_COMPLEX
#define ROCM_MATHLIBS_API_USE_HIP_COMPLEX
#endif
#include <rocblas/rocblas.h>

#include <algorithm>
#include <array>
#include <chrono>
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
#include <random>
#include <type_traits>
#include <vector>

namespace {
using Z = hipfftDoubleComplex;
using std::size_t;
static_assert(std::is_same<Z, rocblas_double_complex>::value && sizeof(Z) == 16 &&
              sizeof(double) == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8,
              "expected DTK LP64 and interleaved QE complex(DP)");
constexpr int threads = 256;
constexpr int max_tile = 32;
constexpr size_t tile_target = 256u << 20;

__global__ void scatter(int n, int volume, const int *map, const Z *x, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < n) grid[b*volume + (map[i]-1)] = x[b*n + i];
    return;
}

__global__ void validate_coefficients(int count, int volume, int n, int k, int nkb,
                                      const double *v, const double *t, const double *d,
                                      const double *q, const Z *basis, const Z *ev, int *fault)
{
    const size_t i = size_t(blockIdx.x)*threads + threadIdx.x;
    if (i >= size_t(count)) return;
    bool bad = i < size_t(volume) && !isfinite(v[i]);
    if (i < size_t(n) && (!isfinite(t[i]) || t[i] < 0.0)) bad = true;
    if (i < size_t(nkb)*nkb && (!isfinite(d[i]) || (q && !isfinite(q[i])))) bad = true;
    if (i < size_t(n)*nkb) {
        const Z b = basis[i];
        if (!isfinite(b.x) || !isfinite(b.y)) bad = true;
    }
    if (i < size_t(n)*k) {
        const Z u = ev[i];
        if (!isfinite(u.x) || !isfinite(u.y)) bad = true;
    }
    if (bad) atomicExch(fault, 1);
    return;
}

struct DirectionSlot { int band, previous; double beta; };
static_assert(sizeof(DirectionSlot) == 16 && alignof(DirectionSlot) == 8,
              "DirectionSlot must match the scalar PCG Slot ABI");

// Exact copy of the accepted form_direction arithmetic, with the accepted
// sparse scatter folded into the same pass.  The full-grid memset stays separate.
__global__ void form_direction_scatter(int n, int volume, const int *map, int first,
                                       const DirectionSlot *selection, const Z *g,
                                       const double *diag, const double *e,
                                       const Z *previous, Z *packed, double *shifts,
                                       Z *grid)
{
    const size_t i = size_t(blockIdx.x)*threads + threadIdx.x;
    if (i >= size_t(n)) return;
    const int col = blockIdx.y;
    const DirectionSlot slot = selection[col];
    const size_t j = size_t(slot.band)*n+i;
    const Z r = g[j];
    const double d = diag[j];
    Z h{-(d*r.x), -(d*r.y)};
    if (!first) {
        const Z old = previous[size_t(slot.previous)*n+i];
        h.x += slot.beta*old.x;
        h.y += slot.beta*old.y;
    }
    packed[size_t(col)*n+i] = h;
    grid[size_t(col)*volume+map[i]-1] = h;
    if (i == 0) shifts[col] = e[slot.band];
    return;
}

__global__ void multiply_v(int volume, const double *v, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < volume) {
        Z &z = grid[size_t(blockIdx.y)*volume + i];
        z.x *= v[i];
        z.y *= v[i];
    }
    return;
}

__global__ void gather_kinetic(int n, int volume, const int *map, const double *t,
                               const double *e, const Z *x, const Z *grid, double norm, Z *y)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < n) {
        const Z g = grid[b*volume + (map[i]-1)], xi = x[b*n + i];
        const double h = t[i] - e[b];
        y[b*n + i] = {h*xi.x + norm*g.x, h*xi.y + norm*g.y};
    }
    return;
}

#ifdef QE_DCU_DAVIDSON
// Both hipFFT directions are unscaled. Normalize only the forward result;
// neither T*X nor the identity part of S gets an FFT factor or eigenvalue.
__global__ void gather_hs(int n, int volume, const int *map, const double *t,
                          const Z *x, const Z *grid, double norm, Z *h, Z *s)
{
    const size_t row = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (row < size_t(n)) {
        const size_t b = blockIdx.y, j = b*n+row;
        const Z xi = x[j], z = grid[b*volume+(map[row]-1)];
        h[j] = {t[row]*xi.x + norm*z.x, t[row]*xi.y + norm*z.y};
        s[j] = xi;
    }
    return;
}
#endif

// In a cold standalone PH process a library product can cost more to dispatch
// than to execute for short, narrow panels. Optional exact FP64 path: one
// block per conjugated dot and a coalesced plane-wave expansion. No host copy.
constexpr unsigned short_block = 128;
__global__ void short_project(int n, int r, const Z *basis, const Z *x, Z *c)
{
    const size_t row = blockIdx.x, col = blockIdx.y;
    const unsigned lane = threadIdx.x;
    double re = 0.0, im = 0.0;
    for (int i = int(lane); i < n; i += short_block) {
        const Z a = basis[row*n + i], b = x[col*n + i];
        re += a.x*b.x + a.y*b.y;
        im += a.x*b.y - a.y*b.x;
    }
    __shared__ double real_part[short_block], imag_part[short_block];
    real_part[lane] = re; imag_part[lane] = im;
    __syncthreads();
    for (unsigned d = short_block/2; d; d >>= 1) {
        if (lane < d) { real_part[lane] += real_part[lane+d]; imag_part[lane] += imag_part[lane+d]; }
        __syncthreads();
    }
    if (!lane) c[col*r+row] = {real_part[0], imag_part[0]};
    return;
}
__global__ void short_expand(int n, int r, const Z *basis, const Z *c, Z *y)
{
    const size_t col = blockIdx.y;
    const unsigned lane = threadIdx.x;
    __shared__ double re_c[short_block], im_c[short_block];
    if (lane < unsigned(r)) {
        const Z z = c[col*r+lane]; re_c[lane] = z.x; im_c[lane] = z.y;
    }
    __syncthreads(); // even the final partial block participates
    const int i = int(blockIdx.x*short_block+lane);
    if (i >= n) return;
    double re = 0.0, im = 0.0;
    for (int j=0; j<r; ++j) {
        const Z a = basis[size_t(j)*n+i];
        re += a.x*re_c[j] - a.y*im_c[j];
        im += a.x*im_c[j] + a.y*re_c[j];
    }
    const Z old = y[col*n+i]; y[col*n+i] = {old.x+re, old.y+im};
    return;
}

// Per apply column: diag(D - e[b]*Q, alpha*I) acting on [B,U]^H x.
// The coefficient pitch is rows; the dense real matrices have pitch nkb.
// At setup, rows=nkb, a=Q and shifted=false implements just Q*(B^H E).
template<bool shifted>
__global__ void weight_coeff(int rows, int nkb, double alpha, const double *a,
                             const double *q, const double *e, const Z *coeff, Z *weighted)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y, col = b*rows;
    if (i >= rows) return;
    if (i >= nkb) {
        const Z u = coeff[col + i];
        weighted[col + i] = {alpha*u.x, alpha*u.y};
        return;
    }
    Z ac{0.0, 0.0}, qc{0.0, 0.0};
    for (int j = 0; j < nkb; ++j) {
        const size_t ij = size_t(j)*nkb + i;
        const Z cj = coeff[col + j];
        ac.x += a[ij] * cj.x;
        ac.y += a[ij] * cj.y;
        if (shifted) {
            qc.x += q[ij] * cj.x;
            qc.y += q[ij] * cj.y;
        }
    }
    if (shifted) {
        ac.x -= e[b] * qc.x;
        ac.y -= e[b] * qc.y;
    }
    weighted[col + i] = ac;
    return;
}

int error(const char *why)
{
    std::fprintf(stderr, "qe_dcu_response_op: %s\n", why);
    return 1;
}
struct Failure {};
[[noreturn]] void fail(const char *why) { error(why); throw Failure{}; }
void check(hipError_t rc, const char *op)
{
    if (rc != hipSuccess) {
        std::fprintf(stderr, "qe_dcu_response_op: %s: HIP %d (%s)\n", op, int(rc), hipGetErrorString(rc));
        throw Failure{};
    }
}
void check(hipfftResult rc, const char *op)
{
    if (rc != HIPFFT_SUCCESS) {
        std::fprintf(stderr, "qe_dcu_response_op: %s: hipFFT %d\n", op, int(rc));
        throw Failure{};
    }
}
void check(rocblas_status rc, const char *op)
{
    if (rc != rocblas_status_success) {
        std::fprintf(stderr, "qe_dcu_response_op: %s: rocBLAS %d (%s)\n", op, int(rc), rocblas_status_to_string(rc));
        throw Failure{};
    }
}
#define CHECK(call) check((call), #call)

#include "dcu_response_columns.h"

constexpr size_t max_extent = std::numeric_limits<std::ptrdiff_t>::max();
size_t product(size_t a, size_t b)
{
    if (b && a > max_extent / b) fail("array size overflows ptrdiff_t");
    return a*b;
}
size_t sum(size_t a, size_t b)
{
    if (b > max_extent - a) fail("array extent overflows ptrdiff_t");
    return a+b;
}

// A sizing pass and a binding pass over one aligned allocation. Absent arrays
// always get null, even if the slab once contained an ultrasoft projector.
struct Arena {
    char *base;
    size_t used = 0;
    template<class T> T *take(size_t rows, size_t cols = 1)
    {
        if (!rows || !cols) return nullptr;
        const size_t off = sum(used, (alignof(T) - used % alignof(T)) % alignof(T));
        used = sum(off, product(product(rows, cols), sizeof(T)));
        return base ? reinterpret_cast<T *>(base + off) : nullptr;
    }
};
struct Block {
    void *ptr = nullptr;
    size_t capacity = 0;
    bool grow(size_t bytes)
    {
        if (bytes <= capacity) return false;
        if (bytes > max_extent) fail("device allocation extent overflows ptrdiff_t");
        if (ptr) CHECK(hipFree(ptr));
        ptr = nullptr;
        CHECK(hipMalloc(&ptr, bytes));
        capacity = bytes;
        return true;
    }
};

// Only valid between begin and end. No caller-owned host addresses survive begin.
struct Problem {
    hipStream_t stream{};
    hipfftHandle fft{};
    int n = 0, volume = 0, bands = 0, k = 0, nkb = 0, nproj = 0, tile = 0;
    bool overlap = false, short_products = false;
    std::uint64_t direct_kernels = 0;
    double alpha = 0.0;
    Z *grid{}, *sparse{}, *recip{}, *basis{}, *coeff{}, *weighted{};
    double *v{}, *t{}, *d{}, *q{};
    int *map{}, *fault{};
    int *input_map{}, *plane{}, *active{}, input_width = 0, active_count = 0;
    columns72::Table *twiddles{};
    bool columns = false;
    std::uint64_t local_columns = 0;
    std::uint64_t calls = 0, fft_execs = 0, apply_gemms = 0;
#ifdef QE_DCU_DAVIDSON
    bool hs_eligible = false, hs_owned = false, hs_failed = false;
    std::uint64_t hs_calls = 0, hs_projections = 0, hs_expansions = 0;
#endif

    void bind(Arena &a)
    {
        grid = a.take<Z>(volume, tile);
        sparse = a.take<Z>(input_width, tile);
        recip = a.take<Z>(volume, tile);
        basis = a.take<Z>(n, nproj); // one matrix [B,U], no gap between blocks
        coeff = a.take<Z>(nproj, tile);
        weighted = a.take<Z>(nproj, tile);
        v = a.take<double>(volume);
        t = a.take<double>(n);
        d = a.take<double>(nkb, nkb);
        q = a.take<double>(overlap ? nkb : 0, nkb);
        map = a.take<int>(n);
        if (columns) {
            input_map = a.take<int>(n);
            plane = a.take<int>(columns72::N);
            active = a.take<int>(active_count);
            twiddles = a.take<columns72::Table>(2);
        } else {
            input_map = map;
        }
        fault = a.take<int>(1);
        return;
    }
};

// One leased context per rank. Plans for this one shape
// share one explicit FFT work area. The slab, work area, handle and plans
// outlive solves; never invoke HIP from a process-finalization destructor.
struct Cache {
    std::mutex mutex;
    bool active = false, poisoned = false, traced_begin = false, traced_apply = false;
    Problem p;
    Block slab, work;
    rocblas_handle blas{};
    std::array<int, 3> shape{};
    std::array<hipfftHandle, 2*max_tile> plans{};
    std::array<size_t, 2*max_tile> work_sizes{};
    bool planar = false;
    columns72::Support support;
    columns72::Roots roots;
    hipStream_t fft_stream{};
    std::vector<std::uint64_t> seen;
#ifdef QE_DCU_DAVIDSON
    // Opaque, never-dereferenced lease cookie. A stale H/S caller must not
    // be able to enqueue into (or close) a subsequent PH/Davidson lease.
    std::uintptr_t generation = 0;
    void *owner() const { return reinterpret_cast<void *>(generation); }
#endif

    hipfftHandle prepare_fft(std::array<int, 3> dims)
    {
        // The forward transform uses all 72 planes. Prepare the largest
        // batch first; a smaller batch can still need more workspace.
        return prepare_fft(dims, p.columns ? 2*p.tile : p.tile);
    }
    hipfftHandle prepare_fft(std::array<int, 3> dims, int batch)
    {
        if (batch < 1 || batch > (p.columns ? 2*p.tile : p.tile))
            fail("FFT batch outside [1,tile]");
        // A previous lease has already synchronized before we replan or grow.
        if (shape != dims || planar != p.columns) {
            for (auto &h : plans) if (h) { CHECK(hipfftDestroy(h)); h = {}; }
            work_sizes.fill(0);
            shape = dims;
            planar = p.columns;
        }
        // One cached plan per exact batch count; begin still prepares tile.
        const int i = batch-1;
        auto &h = plans[i];
        if (!h) {
            CHECK(hipfftCreate(&h));
            CHECK(hipfftSetAutoAllocation(h, 0));
            const int dist = planar ? columns72::A : p.volume;
            const int count = planar ? columns72::packed_planes*batch : batch;
            CHECK(hipfftMakePlanMany(h, planar ? 2 : 3, dims.data(), dims.data(), 1, dist,
                                     dims.data(), 1, dist, HIPFFT_Z2Z, count, &work_sizes[i]));
            // hipFFT workspace sizes need not increase with the batch.
            // All cached plans use this stream. Drain it before replacing
            // an existing area, then bind every plan to the new allocation.
            if (work.ptr && work_sizes[i] > work.capacity)
                CHECK(hipStreamSynchronize(p.stream));
            if (work.grow(work_sizes[i])) {
                for (size_t j = 0; j < plans.size(); ++j)
                    if (plans[j] && work_sizes[j]) CHECK(hipfftSetWorkArea(plans[j], work.ptr));
            } else if (work_sizes[i]) {
                CHECK(hipfftSetWorkArea(h, work.ptr));
            }
            CHECK(hipfftSetStream(h, p.stream));
        }
        // Problem.stream is fixed for a lease.  Rebind cached plans only when
        // a later lease actually changes streams, not once per apply tile.
        if (fft_stream != p.stream) {
            for (auto &plan : plans) if (plan) CHECK(hipfftSetStream(plan, p.stream));
            fft_stream = p.stream;
        }
        return h;
    }
    void prepare_blas()
    {
        if (!blas) {
            CHECK(rocblas_create_handle(&blas));
            CHECK(rocblas_set_pointer_mode(blas, rocblas_pointer_mode_host));
        }
        CHECK(rocblas_set_stream(blas, p.stream));
        return;
    }
    void check_map(const int *map1)
    {
        seen.assign((size_t(p.volume)+63)/64, 0);
        for (int i = 0; i < p.n; ++i) {
            if (map1[i] < 1 || map1[i] > p.volume) fail("FFT map outside [1,nx*ny*nz]");
            const int j = map1[i]-1;
            const auto bit = std::uint64_t(1) << (j%64);
            if (seen[j/64] & bit) fail("FFT map contains duplicate scatter indices");
            seen[j/64] |= bit;
        }
    }
};

Cache &cache() { static Cache c; return c; }

template<class F> int entry(F f) noexcept
{
    try {
        Cache &c = cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        try {
            return f(c);
        } catch (...) {
#ifdef QE_DCU_DAVIDSON
            if (c.active && c.p.hs_owned) {
                // Only the owner can reach an H/S enqueue. Outputs may be
                // partial: drain and forbid replay, but keep the lease for
                // its matching end. Do not poison a future PH context.
                c.p.hs_failed = true;
                const auto rc = hipStreamSynchronize(c.p.stream);
                if (rc != hipSuccess) std::fprintf(stderr, "qe_dcu_op_hs: drain: %s\n", hipGetErrorString(rc));
                throw;
            }
#endif
            c.poisoned = true; // failure is fatal, never replay a partially written result
            if (c.active) {
                const hipError_t rc = hipStreamSynchronize(c.p.stream);
                if (rc != hipSuccess) std::fprintf(stderr, "qe_dcu_response_op: draining stream: %s\n", hipGetErrorString(rc));
                c.active = false;
                c.p = {};
            }
            throw;
        }
    } catch (const Failure &) {
        return 1; // already diagnosed
    } catch (const std::exception &e) {
        return error(e.what());
    } catch (...) {
        return error("unexpected exception");
    }
}

bool trace_enabled()
{
    const char *flag = std::getenv("QE_DCU_RESPONSE_TRACE");
    return flag && flag[0] == '1' && flag[1] == '\0';
}

void upload(void *dst, const void *src, size_t bytes, hipStream_t s)
{
    CHECK(hipMemcpyAsync(dst, src, bytes, hipMemcpyHostToDevice, s));
    return;
}
void upload_columns(Z *dst, const void *src, int n, int lda, int count, hipStream_t s)
{
    const size_t width = size_t(n)*sizeof(Z), pitch = size_t(lda)*sizeof(Z);
    if (count == 1 || lda == n) upload(dst, src, product(width, count), s);
    else CHECK(hipMemcpy2DAsync(dst, width, src, pitch, width, count, hipMemcpyHostToDevice, s));
    return;
}

// C(r,bands) = basis(n,r)^H X(n,bands).
void project(Cache &state, int n, int r, int bands, const Z *basis, const Z *x, Z *c,
             std::uint64_t &gemms)
{
    if (state.p.short_products) {
        short_project<<<dim3(r,bands),short_block,0,state.p.stream>>>(n,r,basis,x,c);
        check(hipGetLastError(), "short_project launch");
        ++state.p.direct_kernels;
        return;
    }
    const Z one{1.0, 0.0}, zero{0.0, 0.0};
    CHECK(rocblas_zgemm(state.blas, rocblas_operation_conjugate_transpose, rocblas_operation_none,
                        r, bands, n, &one, basis, n, x, n, &zero, c, r));
    ++gemms;
    return;
}
// Y(n,bands) += basis(n,r) C(r,bands). All weights are already in C.
void expand(Cache &state, int n, int r, int bands, const Z *basis, const Z *c, Z *y,
            std::uint64_t &gemms)
{
    if (state.p.short_products) {
        short_expand<<<dim3(1+(n-1)/short_block,bands),short_block,0,state.p.stream>>>(n,r,basis,c,y);
        check(hipGetLastError(), "short_expand launch");
        ++state.p.direct_kernels;
        return;
    }
    const Z one{1.0, 0.0};
    CHECK(rocblas_zgemm(state.blas, rocblas_operation_none, rocblas_operation_none,
                        n, bands, r, &one, basis, n, c, r, &one, y, n));
    ++gemms;
    return;
}

dim3 blocks(int rows, int cols) { return dim3(1+(rows-1)/threads, cols); }
void weight(Problem &p, int rows, int live, const double *a, const double *q, const double *e)
{
    const dim3 b = blocks(rows, live);
    if (q) weight_coeff<true><<<b, threads, 0, p.stream>>>(rows, p.nkb, p.alpha, a, q, e, p.coeff, p.weighted);
    else weight_coeff<false><<<b, threads, 0, p.stream>>>(rows, p.nkb, p.alpha, a, nullptr, nullptr, p.coeff, p.weighted);
    check(hipGetLastError(), "weight_coeff launch");
    return;
}

void setup(Cache &c, int nx, int ny, int nz, int lda, const int *map1, const double *v,
           const double *t, const void *beta, const double *d, const double *q, const void *ev)
{
    Problem &p = c.p;
    if (!map1 || !v || !t || (p.nkb && (!beta || !d || !q)) || (p.k && !ev)) fail("missing host input");
    if (p.k > INT_MAX - p.nkb) fail("combined projector count exceeds rocBLAS int32");
    p.nproj = p.nkb + p.k;
    const size_t width = size_t(p.n)*sizeof(Z), pitch = size_t(lda)*sizeof(Z);
    (void)product(width, p.bands); // compact apply buffers
    (void)product(width, p.nproj); // full columns of [B,U]
    // Bound the last active host byte, including padding between columns,
    // before planning, allocating, or dereferencing any input array.
    if (p.nkb) (void)sum(product(pitch, p.nkb-1), width);
    if (p.k) (void)sum(product(pitch, p.k-1), width);
    const size_t matrix_elems = product(p.nkb, p.nkb);
    const size_t matrix_bytes = product(matrix_elems, sizeof(double));
    c.check_map(map1);
    const char *option = std::getenv("QE_PH_COLUMN_FFT");
    p.columns = p.k && option && option[0]=='1' && !option[1] &&
                nx==columns72::N && ny==columns72::N && nz==columns72::N &&
                c.support.make(map1, p.n);
    p.input_width = p.columns ? columns72::packed_planes*columns72::A : p.volume;
    if (p.columns) p.active_count = int(c.support.active.size());
    p.overlap = p.nkb && std::any_of(q, q+matrix_elems, [](double a) { return a != 0.0; });
    const size_t per_lane = (size_t(p.volume) + 2*size_t(p.nproj))*sizeof(Z);
    p.tile = std::min({max_tile, p.bands, std::max(1, int(tile_target/per_lane))});
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    Arena sizing{nullptr};
    p.bind(sizing);
    const auto t1 = Clock::now();
    c.slab.grow(sizing.used);
    Arena arena{static_cast<char *>(c.slab.ptr)};
    p.bind(arena);
    const auto t2 = Clock::now();
    // The sparse input keeps its zero complement because both FFTs are
    // out-of-place.  Clear it once per lease, not once per operator apply.
    CHECK(hipMemsetAsync(p.sparse, 0, size_t(p.input_width)*p.tile*sizeof(Z), p.stream));
    p.fft = c.prepare_fft({nz, ny, nx}); // Fortran x index is contiguous
    if (p.columns) {
        c.roots.prepare(p.fft, p.stream, p.grid, p.recip, p.tile);
        upload(p.twiddles, c.roots.table, sizeof(c.roots.table), p.stream);
        upload(p.plane, c.support.slot.data(), columns72::N*sizeof(int), p.stream);
        upload(p.active, c.support.active.data(), p.active_count*sizeof(int), p.stream);
        upload(p.input_map, c.support.packed.data(), size_t(p.n)*sizeof(int), p.stream);
    }
    const auto t3 = Clock::now();
    const char *opt = std::getenv("QE_DCU_SHORT_PROJ");
    p.short_products = p.nproj && p.n <= 2048 && unsigned(p.nproj) <= short_block &&
                       opt && opt[0] == '1' && opt[1] == '\0';
    if (p.nproj && !p.short_products) c.prepare_blas();
    std::uint64_t setup_gemms = 0;

    // Never infer a cache hit on physics data from pointer, grid, or k identity.
    upload(p.map, map1, size_t(p.n)*sizeof(int), p.stream);
    upload(p.v, v, size_t(p.volume)*sizeof(double), p.stream);
    upload(p.t, t, size_t(p.n)*sizeof(double), p.stream);
    if (p.nkb) {
        upload_columns(p.basis, beta, p.n, lda, p.nkb, p.stream);
        upload(p.d, d, matrix_bytes, p.stream);
        if (p.overlap) upload(p.q, q, matrix_bytes, p.stream);
    }
    if (p.k) {
        Z *u0 = p.basis + size_t(p.n)*p.nkb;
        upload_columns(u0, ev, p.n, lda, p.k, p.stream);
    }
    CHECK(hipMemsetAsync(p.fault, 0, sizeof(int), p.stream));
    const int validation_count = int(std::max({size_t(p.volume), size_t(p.n)*p.nkb,
                                                size_t(p.n)*p.k, size_t(p.nkb)*p.nkb}));
    validate_coefficients<<<1+(validation_count-1)/threads, threads, 0, p.stream>>>(
        validation_count, p.volume, p.n, p.k, p.nkb, p.v, p.t, p.d, p.q, p.basis,
        p.basis + size_t(p.n)*p.nkb, p.fault);
    check(hipGetLastError(), "validate_coefficients launch");
    if (p.k && p.overlap) {
        Z *u0 = p.basis + size_t(p.n)*p.nkb;
        // U = E + B Q (B^H E): only the first nkb columns are the basis here.
        // These setup GEMMs and the Q kernel view scratch with pitch nkb, not nproj.
        for (int first = 0; first < p.k;) {
            const int live = std::min(p.tile, p.k-first);
            Z *u = u0 + size_t(first)*p.n;
            project(c, p.n, p.nkb, live, p.basis, u, p.coeff, setup_gemms);
            weight(p, p.nkb, live, p.q, nullptr, nullptr);
            expand(c, p.n, p.nkb, live, p.basis, p.weighted, u, setup_gemms);
            first += live;
        }
    }
    int coefficient_fault = 0;
    CHECK(hipMemcpyAsync(&coefficient_fault, p.fault, sizeof(int), hipMemcpyDeviceToHost, p.stream));
    CHECK(hipStreamSynchronize(p.stream)); // all begin inputs can be reused by the host now
    if (coefficient_fault) fail("nonfinite or negative operator coefficient");
    const auto t4 = Clock::now();
    if (!c.traced_begin && trace_enabled()) {
        hipDeviceProp_t dev{};
        CHECK(hipGetDeviceProperties(&dev, 0));
        std::fprintf(stderr, "QE_DCU_RESPONSE op=begin completed=1 arch=%s grid=%dx%dx%d n=%d max_bands=%d "
                     "nkb=%d k_active=%d nonzero_Q=%d tile=%d fft_work_bytes=%zu setup_zgemms=%llu "
                     "setup_slab_s=%.9f fft_plan_s=%.9f upload_sync_s=%.9f\n",
                     dev.gcnArchName, nx, ny, nz, p.n, p.bands, p.nkb, p.k, int(p.overlap), p.tile,
                     c.work_sizes[(p.columns ? 2*p.tile : p.tile)-1], static_cast<unsigned long long>(setup_gemms),
                     std::chrono::duration<double>(t2-t1).count(),
                     std::chrono::duration<double>(t3-t2).count(),
                     std::chrono::duration<double>(t4-t3).count());
        c.traced_begin = true;
    }
}

bool intersects(const void *a, size_t na, const void *b, size_t nb)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y-x < na : x-y < nb;
}
void local_product(Cache &c, hipfftHandle fft, int live)
{
    Problem &p = c.p;
    CHECK(hipfftExecZ2Z(fft, p.sparse, p.grid, HIPFFT_BACKWARD));
    if (p.columns) {
        const auto forward = c.prepare_fft(c.shape, 2*live);
        columns72::launch<1>(live, p.grid, p.recip, p.plane, p.v, p.active,
                             p.active_count, p.twiddles, p.stream);
        CHECK(hipfftExecZ2Z(forward, p.recip, p.grid, HIPFFT_FORWARD));
        columns72::launch<-1>(live, p.grid, p.recip, p.plane, p.v, p.active,
                              p.active_count, p.twiddles+1, p.stream);
    } else {
        multiply_v<<<blocks(p.volume, live), threads, 0, p.stream>>>(p.volume, p.v, p.grid);
        check(hipGetLastError(), "multiply_v launch");
        CHECK(hipfftExecZ2Z(fft, p.grid, p.recip, HIPFFT_FORWARD));
    }
    p.local_columns += live;
    return;
}

void apply_tile(Cache &c, int live, const Z *x, const double *e, Z *out)
{
    Problem &p = c.p;
    // One adjoint GEMM reads X before gather_kinetic writes out (x==out is safe).
    if (p.nproj) {
        project(c, p.n, p.nproj, live, p.basis, x, p.coeff, p.apply_gemms);
        weight(p, p.nproj, live, p.d, p.q, e);
    }

    // Keep the sparse input and both dense FFT extents separate.  The input
    // complement remains zero across applies, eliminating the full-grid clear.
    const hipfftHandle fft = c.prepare_fft(c.shape, live);
    const dim3 pw = blocks(p.n, live);
    scatter<<<pw, threads, 0, p.stream>>>(p.n, p.input_width, p.input_map, x, p.sparse);
    check(hipGetLastError(), "scatter launch");
    local_product(c, fft, live);
    gather_kinetic<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, p.t, e, x, p.recip, 1.0/p.volume, out);
    check(hipGetLastError(), "gather_kinetic launch");

    if (p.nproj) expand(c, p.n, p.nproj, live, p.basis, p.weighted, out, p.apply_gemms);
    p.fft_execs += 2;
    return;
}

void apply_direction_tile(Cache &c, int live, const Z *g, const double *diag,
                          const double *e, const Z *previous,
                          const DirectionSlot *selection, int first,
                          Z *direction, double *shifts, Z *applied)
{
    Problem &p = c.p;
    const hipfftHandle fft = c.prepare_fft(c.shape, live);
    const dim3 pw = blocks(p.n, live);
    form_direction_scatter<<<pw, threads, 0, p.stream>>>(p.n, p.input_width, p.input_map, first,
                                                         selection, g, diag, e, previous,
                                                         direction, shifts, p.sparse);
    check(hipGetLastError(), "form_direction_scatter launch");
    if (p.nproj) {
        project(c, p.n, p.nproj, live, p.basis, direction, p.coeff, p.apply_gemms);
        weight(p, p.nproj, live, p.d, p.q, shifts);
    }
    local_product(c, fft, live);
    gather_kinetic<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, p.t, shifts,
                                                 direction, p.recip, 1.0/p.volume, applied);
    check(hipGetLastError(), "gather_kinetic launch");
    if (p.nproj) expand(c, p.n, p.nproj, live, p.basis, p.weighted, applied, p.apply_gemms);
    p.fft_execs += 2;
    return;
}

#ifdef QE_DCU_DAVIDSON
void prepare_hs(Cache &c)
{
    // begin prepared the maximum batch-8 plan and its maximum workspace.
    // Smaller live-tail plans are created on first use. Their workspace
    // must fit that allocation: growing/rebinding while earlier tiles are
    // in flight would race, so prepare_fft rejects that case explicitly.
    Problem &p = c.p;
    // Unlike PH's opt-in short-panel experiment, H/S always uses rocBLAS.
    if (p.nkb && p.short_products) c.prepare_blas();
    return;
}

void expand_hs(Cache &c, int live, const double *matrix, Z *y)
{
    Problem &p = c.p;
    // weighted = matrix * coeff. The shared projection in coeff is intact
    // for the next expansion; use the same scratch in stream order.
    weight(p, p.nkb, live, matrix, nullptr, nullptr);
    const Z one{1.0, 0.0};
    CHECK(rocblas_zgemm(c.blas, rocblas_operation_none, rocblas_operation_none,
                        p.n, live, p.nkb, &one, p.basis, p.n, p.weighted, p.nkb, &one, y, p.n));
    ++p.hs_expansions;
    return;
}

void hs_tile(Cache &c, int live, const Z *x, Z *h, Z *s)
{
    Problem &p = c.p;
    if (p.nkb) {
        const Z one{1.0, 0.0}, zero{0.0, 0.0};
        CHECK(rocblas_zgemm(c.blas, rocblas_operation_conjugate_transpose, rocblas_operation_none,
                            p.nkb, live, p.n, &one, p.basis, p.n, x, p.n, &zero, p.coeff, p.nkb));
        ++p.hs_projections;
    }
    const auto fft = c.prepare_fft(c.shape, live);
    const dim3 pw = blocks(p.n, live);
    CHECK(hipMemsetAsync(p.grid, 0, size_t(live)*p.volume*sizeof(Z), p.stream));
    scatter<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, x, p.grid);
    check(hipGetLastError(), "hs scatter launch");
    CHECK(hipfftExecZ2Z(fft, p.grid, p.grid, HIPFFT_BACKWARD));
    multiply_v<<<blocks(p.volume, live), threads, 0, p.stream>>>(p.volume, p.v, p.grid);
    check(hipGetLastError(), "hs multiply_v launch");
    CHECK(hipfftExecZ2Z(fft, p.grid, p.grid, HIPFFT_FORWARD));
    p.fft_execs += 2;
    gather_hs<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, p.t, x, p.grid, 1.0/p.volume, h, s);
    check(hipGetLastError(), "gather_hs launch");
    if (p.nkb)     expand_hs(c, live, p.d, h); // NC D survives even when Q is zero
    if (p.overlap) expand_hs(c, live, p.q, s);
    return;
}

// On a failed H/S lease do not reuse possibly half-prepared plans/handles or
// work areas. No other lease is active. Report teardown errors, but never
// reset the caller's device or destroy the caller's stream. A fatal device
// fault may still require process termination; it is not a fallback signal.
void discard_hs_resources(Cache &c)
{
    const auto discard = [](auto rc, const char *what) {
        try { check(rc, what); } catch (const Failure &) {} // already diagnosed
    };
    for (auto &h : c.plans) if (h) { discard(hipfftDestroy(h), "hs discard FFT"); h = {}; }
    if (c.blas) { discard(rocblas_destroy_handle(c.blas), "hs discard BLAS"); c.blas = {}; }
    if (c.work.ptr) discard(hipFree(c.work.ptr), "hs discard work");
    if (c.slab.ptr) discard(hipFree(c.slab.ptr), "hs discard slab");
    c.work = {}; c.slab = {}; c.shape = {}; c.work_sizes.fill(0);
    return;
}
#endif
} // namespace

extern "C" int qe_dcu_op_begin(void **ctx, hipStream_t stream, int nx, int ny, int nz, int lda,
                               int n, int max_bands, int k, int nkb, const int *map1,
                               const double *v, const double *t, const void *beta,
                               const double *dmat, const double *qmat, const void *ev, double alpha)
{
    if (!ctx) return error("null context output");
    *ctx = nullptr;
    return entry([&](Cache &c) {
        if (c.poisoned) return error("backend disabled after fatal error");
        if (c.active) return error("another solve already owns the operator");
#ifdef QE_DCU_DAVIDSON
        if (c.generation == std::numeric_limits<std::uintptr_t>::max()) return error("lease counter exhausted");
#endif
        if (nx <= 0 || ny <= 0 || nz <= 0 || n < 0 || lda < n || max_bands < 0 || k < 0 || nkb < 0)
            return error("invalid dimensions");
        if (nx > INT_MAX/ny || nx*ny > INT_MAX/nz) return error("FFT distance exceeds int32");
        const int volume = nx*ny*nz;
        if (n > volume || !std::isfinite(alpha)) return error("invalid plane-wave count or projector shift");
        int devices = 0;
        CHECK(hipGetDeviceCount(&devices));
        if (devices != 1) return error("need exactly one visible HIP device per rank");
        CHECK(hipSetDevice(0));
        c.p = {};
        c.p.stream = stream;
        c.p.n = n;
        c.p.volume = volume;
        c.p.bands = max_bands;
        c.p.k = alpha == 0.0 ? 0 : k;
        c.p.nkb = nkb;
        c.p.alpha = alpha;
        c.active = true;
        if (n && max_bands) setup(c, nx, ny, nz, lda, map1, v, t, beta, dmat, qmat, ev);
#ifdef QE_DCU_DAVIDSON
        c.p.hs_eligible = k == 0 && alpha == 0.0;
        ++c.generation;
        *ctx = c.owner();
#else
        *ctx = &c;
#endif
        return 0;
    });
}

extern "C" int qe_dcu_op_apply(void *ctx, int m, const void *x_d, const double *e_d, void *out_d)
{
    return entry([&](Cache &c) {
#ifdef QE_DCU_DAVIDSON
        if (!c.active || ctx != c.owner()) return error("apply outside active solve");
        if (c.p.hs_owned) return error("cannot mix shifted apply with H/S in one lease");
#else
        if (!c.active || ctx != &c) return error("apply outside active solve");
#endif
        Problem &p = c.p;
        if (m < 0 || m > p.bands) fail("apply band count outside [0,max_bands]");
        if (!m || !p.n) return 0;
        if (!x_d || !e_d || !out_d) fail("null apply device buffer");
        const size_t bytes = size_t(p.n)*m*sizeof(Z); // bounded by setup
        if ((x_d != out_d && intersects(x_d, bytes, out_d, bytes)) ||
            intersects(e_d, size_t(m)*sizeof(double), out_d, bytes)) fail("overlapping apply buffers");
        for (int first = 0; first < m;) {
            const int live = std::min(p.tile, m-first);
            const size_t off = size_t(first)*p.n;
            apply_tile(c, live, static_cast<const Z *>(x_d)+off, e_d+first, static_cast<Z *>(out_d)+off);
            first += live;
        }
        ++p.calls;
        return 0; // asynchronous; the solver can immediately enqueue dependent work
    });
}


extern "C" int qe_dcu_op_apply_direction(void *ctx, int m, const void *g_d,
                                         const double *diag_d, const double *e_d,
                                         const void *previous_d,
                                         const void *selection_d, int first,
                                         void *direction_d, double *shifts_d,
                                         void *applied_d)
{
    return entry([&](Cache &c) {
#ifdef QE_DCU_DAVIDSON
        if (!c.active || ctx != c.owner()) return error("apply direction outside active solve");
        if (c.p.hs_owned) return error("cannot mix direction apply with H/S in one lease");
#else
        if (!c.active || ctx != &c) return error("apply direction outside active solve");
#endif
        Problem &p = c.p;
        if (m < 0 || m > p.bands) fail("direction apply band count outside [0,max_bands]");
        if (!m || !p.n) return 0;
        if (!g_d || !diag_d || !e_d || !previous_d || !selection_d || !direction_d ||
            !shifts_d || !applied_d) fail("null direction apply buffer");
        if (first != 0 && first != 1) fail("direction first flag must be 0 or 1");
        const size_t bytes = size_t(p.n)*m*sizeof(Z);
        if (direction_d != applied_d && intersects(direction_d, bytes, applied_d, bytes))
            fail("overlapping direction/applied panels");
        if (intersects(previous_d, bytes, direction_d, bytes))
            fail("overlapping previous/direction panels");
        for (int offset = 0; offset < m;) {
            const int live = std::min(p.tile, m-offset);
            const size_t off = size_t(offset)*p.n;
            apply_direction_tile(c, live, static_cast<const Z *>(g_d), diag_d, e_d,
                                 static_cast<const Z *>(previous_d)+off,
                                 static_cast<const DirectionSlot *>(selection_d)+offset,
                                 first, static_cast<Z *>(direction_d)+off, shifts_d+offset,
                                 static_cast<Z *>(applied_d)+off);
            offset += live;
        }
        ++p.calls;
        return 0;
    });
}

extern "C" int qe_dcu_op_project(void *ctx, int m, const void *x_d, void *c_d)
{
    return entry([&](Cache &c) {
#ifdef QE_DCU_DAVIDSON
        if (!c.active || ctx != c.owner()) return error("project outside active solve");
        if (c.p.hs_owned) return error("cannot mix projection with H/S in one lease");
#else
        if (!c.active || ctx != &c) return error("project outside active solve");
#endif
        Problem &p = c.p;
        if (m < 0 || m > p.bands) fail("project band count outside [0,max_bands]");
        if (!m || !p.n || !p.nkb) return 0;
        if (!x_d || !c_d) fail("null project device buffer");
        const size_t xb = size_t(p.n)*m*sizeof(Z), cb = size_t(p.nkb)*m*sizeof(Z);
        if (intersects(x_d, xb, c_d, cb)) fail("overlapping project buffers");
        for (int first = 0; first < m;) {
            const int live = std::min(p.tile, m-first);
            project(c, p.n, p.nkb, live, p.basis, static_cast<const Z *>(x_d)+size_t(first)*p.n,
                    static_cast<Z *>(c_d)+size_t(first)*p.nkb, p.apply_gemms);
            first += live;
        }
        return 0;
    });
}

#ifdef QE_DCU_DAVIDSON
extern "C" int qe_dcu_op_hs(void *ctx, int m, const void *x_d, void *h_d, void *s_d)
{
    return entry([&](Cache &c) {
        // All checks precede any enqueue or lease mutation. In particular,
        // a bad cookie, count or alias must not poison the actual owner.
        if (!c.active || ctx != c.owner()) return error("H/S outside active solve");
        Problem &p = c.p;
        if (!p.hs_eligible || p.calls) return error("H/S requires a fresh unshifted k=0 begin");
        if (p.hs_failed) return error("failed H/S lease; call end, do not retry");
        if (m < 0 || m > p.bands) return error("H/S band count outside [0,max_bands]");
        if (!m || !p.n) return 0;
        const size_t bytes = size_t(p.n)*m*sizeof(Z); // full extent bounded by setup
        const void *panels[] = {x_d, h_d, s_d};
        for (int i=0; i<3; ++i) {
            const void *a = panels[i];
            const auto address = reinterpret_cast<std::uintptr_t>(a);
            if (!a || address%alignof(Z)) return error("null or misaligned H/S panel");
            if (address > std::numeric_limits<std::uintptr_t>::max() - (bytes-1)) return error("H/S panel address wraps");
            if (intersects(a, bytes, c.slab.ptr, c.slab.capacity) ||
                (c.work.ptr && intersects(a, bytes, c.work.ptr, c.work.capacity)))
                return error("H/S panel overlaps operator storage");
            for (int j=0; j<i; ++j) if (intersects(a, bytes, panels[j], bytes))
                return error("overlapping H/S device panels");
        }
        if (!p.hs_owned) {
            p.hs_owned = true;
            prepare_hs(c);
        }
        for (int first=0; first<m;) {
            const int live = std::min(p.tile, m-first);
            const size_t off = size_t(first)*p.n;
            hs_tile(c, live, static_cast<const Z *>(x_d)+off,
                    static_cast<Z *>(h_d)+off, static_cast<Z *>(s_d)+off);
            first += live;
        }
        ++p.hs_calls;
        return 0; // async; results and scratch are ordered in the begin stream
    });
}
#endif

extern "C" int qe_dcu_op_end(void *ctx)
{
    return entry([&](Cache &c) {
#ifdef QE_DCU_DAVIDSON
        if (!c.active || ctx != c.owner()) return error("end outside active solve");
        if (c.p.hs_owned) {
            Problem &p = c.p;
            const auto rc = hipStreamSynchronize(p.stream);
            if (rc != hipSuccess) std::fprintf(stderr, "qe_dcu_op_hs: end: %s\n", hipGetErrorString(rc));
            const bool failed = p.hs_failed || rc != hipSuccess;
            if (failed) {
                discard_hs_resources(c);
            } else if (trace_enabled()) {
                std::fprintf(stderr, "QE_DCU_DAVIDSON op=hs completed=1 calls=%llu fft_execs=%llu "
                             "projection_zgemms=%llu expansion_zgemms=%llu host_array_bytes_per_hs=0\n",
                             static_cast<unsigned long long>(p.hs_calls), static_cast<unsigned long long>(p.fft_execs),
                             static_cast<unsigned long long>(p.hs_projections), static_cast<unsigned long long>(p.hs_expansions));
            }
            c.active = false;
            c.p = {};
            return failed ? 1 : 0;
        }
#else
        if (!c.active || ctx != &c) return error("end outside active solve");
#endif
        Problem &p = c.p;
        CHECK(hipStreamSynchronize(p.stream));
        if (p.calls && trace_enabled() && std::getenv("QE_PH_COLUMN_FFT"))
            std::fprintf(stderr, "QE_PH_COLUMN_FFT mode=%d calls=%llu columns=%llu active=%d\n",
                         int(p.columns), static_cast<unsigned long long>(p.calls),
                         static_cast<unsigned long long>(p.local_columns), p.active_count);
        if (p.calls && !c.traced_apply && trace_enabled()) {
            // Host bytes count explicit H2D/D2H array payload, not launch parameters.
            std::fprintf(stderr, "QE_DCU_RESPONSE op=apply completed=1 calls=%llu fft_execs=%llu "
                         "apply_zgemms=%llu downloaded_pw=0 host_bytes_per_apply=0 short_projection=%d direct_product_kernels=%llu\n",
                         static_cast<unsigned long long>(p.calls), static_cast<unsigned long long>(p.fft_execs),
                         static_cast<unsigned long long>(p.apply_gemms), int(p.short_products),
                         static_cast<unsigned long long>(p.direct_kernels));
            c.traced_apply = true;
        }
        c.active = false;
        c.p = {};
        return 0;
    });
}
