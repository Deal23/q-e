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
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>
#include <type_traits>
#include <vector>

namespace {
using Z = hipfftDoubleComplex;
using std::size_t;
static_assert(std::is_same<Z, rocblas_double_complex>::value && sizeof(Z) == 16 &&
              sizeof(double) == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8,
              "expected DTK LP64 and interleaved QE complex(DP)");
constexpr int threads = 256;
constexpr int max_tile = 8;
constexpr size_t tile_target = 64u << 20;

__global__ void scatter(int n, int volume, const int *map, const Z *x, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < n) grid[b*volume + (map[i]-1)] = x[b*n + i];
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
    bool overlap = false;
    double alpha = 0.0;
    Z *grid{}, *basis{}, *coeff{}, *weighted{};
    double *v{}, *t{}, *d{}, *q{};
    int *map{};
    std::uint64_t calls = 0, fft_execs = 0, apply_gemms = 0;

    void bind(Arena &a)
    {
        grid = a.take<Z>(volume, tile);
        basis = a.take<Z>(n, nproj); // one matrix [B,U], no gap between blocks
        coeff = a.take<Z>(nproj, tile);
        weighted = a.take<Z>(nproj, tile);
        v = a.take<double>(volume);
        t = a.take<double>(n);
        d = a.take<double>(nkb, nkb);
        q = a.take<double>(overlap ? nkb : 0, nkb);
        map = a.take<int>(n);
        return;
    }
};

// One leased context per rank. Plans for this one shape (at most max_tile)
// share one explicit FFT work area. The slab, work area, handle and plans
// outlive solves; never invoke HIP from a process-finalization destructor.
struct Cache {
    std::mutex mutex;
    bool active = false, poisoned = false, traced_begin = false, traced_apply = false;
    Problem p;
    Block slab, work;
    rocblas_handle blas{};
    std::array<int, 3> shape{};
    std::array<hipfftHandle, max_tile> plans{};
    std::array<size_t, max_tile> work_sizes{};
    std::vector<std::uint64_t> seen;

    hipfftHandle prepare_fft(std::array<int, 3> dims)
    {
        // A previous lease has already synchronized before we replan or grow.
        if (shape != dims) {
            for (auto &h : plans) if (h) { CHECK(hipfftDestroy(h)); h = {}; }
            work_sizes.fill(0);
            shape = dims;
        }
        const int i = p.tile-1;
        auto &h = plans[i];
        if (!h) {
            CHECK(hipfftCreate(&h));
            CHECK(hipfftSetAutoAllocation(h, 0));
            CHECK(hipfftMakePlanMany(h, 3, dims.data(), dims.data(), 1, p.volume,
                                     dims.data(), 1, p.volume, HIPFFT_Z2Z, p.tile, &work_sizes[i]));
            if (work.grow(work_sizes[i])) {
                for (int j = 0; j < max_tile; ++j)
                    if (plans[j] && work_sizes[j]) CHECK(hipfftSetWorkArea(plans[j], work.ptr));
            } else if (work_sizes[i]) {
                CHECK(hipfftSetWorkArea(h, work.ptr));
            }
        }
        CHECK(hipfftSetStream(h, p.stream));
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
void project(rocblas_handle h, int n, int r, int bands, const Z *basis, const Z *x, Z *c,
             std::uint64_t &gemms)
{
    const Z one{1.0, 0.0}, zero{0.0, 0.0};
    CHECK(rocblas_zgemm(h, rocblas_operation_conjugate_transpose, rocblas_operation_none,
                        r, bands, n, &one, basis, n, x, n, &zero, c, r));
    ++gemms;
    return;
}
// Y(n,bands) += basis(n,r) C(r,bands). All weights are already in C.
void expand(rocblas_handle h, int n, int r, int bands, const Z *basis, const Z *c, Z *y,
            std::uint64_t &gemms)
{
    const Z one{1.0, 0.0};
    CHECK(rocblas_zgemm(h, rocblas_operation_none, rocblas_operation_none,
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
    p.overlap = p.nkb && std::any_of(q, q+matrix_elems, [](double a) { return a != 0.0; });
    const size_t per_lane = (size_t(p.volume) + 2*size_t(p.nproj))*sizeof(Z);
    p.tile = std::min({max_tile, p.bands, std::max(1, int(tile_target/per_lane))});
    Arena sizing{nullptr};
    p.bind(sizing);
    c.slab.grow(sizing.used);
    Arena arena{static_cast<char *>(c.slab.ptr)};
    p.bind(arena);
    p.fft = c.prepare_fft({nz, ny, nx}); // Fortran x index is contiguous
    if (p.nproj) c.prepare_blas();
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
        // U = E + B Q (B^H E): only the first nkb columns are the basis here.
        // These setup GEMMs and the Q kernel view scratch with pitch nkb, not nproj.
        if (p.overlap) for (int first = 0; first < p.k;) {
            const int live = std::min(p.tile, p.k-first);
            Z *u = u0 + size_t(first)*p.n;
            project(c.blas, p.n, p.nkb, live, p.basis, u, p.coeff, setup_gemms);
            weight(p, p.nkb, live, p.q, nullptr, nullptr);
            expand(c.blas, p.n, p.nkb, live, p.basis, p.weighted, u, setup_gemms);
            first += live;
        }
    }
    CHECK(hipStreamSynchronize(p.stream)); // all begin inputs can be reused by the host now
    if (!c.traced_begin && trace_enabled()) {
        hipDeviceProp_t dev{};
        CHECK(hipGetDeviceProperties(&dev, 0));
        std::fprintf(stderr, "QE_DCU_RESPONSE op=begin completed=1 arch=%s grid=%dx%dx%d n=%d max_bands=%d "
                     "nkb=%d k_active=%d nonzero_Q=%d tile=%d fft_work_bytes=%zu setup_zgemms=%llu\n",
                     dev.gcnArchName, nx, ny, nz, p.n, p.bands, p.nkb, p.k, int(p.overlap), p.tile,
                     c.work_sizes[p.tile-1], static_cast<unsigned long long>(setup_gemms));
        c.traced_begin = true;
    }
}

bool intersects(const void *a, size_t na, const void *b, size_t nb)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y-x < na : x-y < nb;
}
void apply_tile(Cache &c, int live, const Z *x, const double *e, Z *out)
{
    Problem &p = c.p;
    // One adjoint GEMM reads X before gather_kinetic writes out (x==out is safe).
    if (p.nproj) {
        project(c.blas, p.n, p.nproj, live, p.basis, x, p.coeff, p.apply_gemms);
        weight(p, p.nproj, live, p.d, p.q, e);
    }

    // Clear both the sparse complement and padded final lanes; never access a
    // dummy column of a caller buffer. Both hipFFT transforms are unscaled.
    CHECK(hipMemsetAsync(p.grid, 0, size_t(p.tile)*p.volume*sizeof(Z), p.stream));
    const dim3 pw = blocks(p.n, live);
    scatter<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, x, p.grid);
    check(hipGetLastError(), "scatter launch");
    CHECK(hipfftExecZ2Z(p.fft, p.grid, p.grid, HIPFFT_BACKWARD));
    multiply_v<<<blocks(p.volume, live), threads, 0, p.stream>>>(p.volume, p.v, p.grid);
    check(hipGetLastError(), "multiply_v launch");
    CHECK(hipfftExecZ2Z(p.fft, p.grid, p.grid, HIPFFT_FORWARD));
    gather_kinetic<<<pw, threads, 0, p.stream>>>(p.n, p.volume, p.map, p.t, e, x, p.grid, 1.0/p.volume, out);
    check(hipGetLastError(), "gather_kinetic launch");

    if (p.nproj) expand(c.blas, p.n, p.nproj, live, p.basis, p.weighted, out, p.apply_gemms);
    p.fft_execs += 2;
    return;
}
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
        *ctx = &c;
        return 0;
    });
}

extern "C" int qe_dcu_op_apply(void *ctx, int m, const void *x_d, const double *e_d, void *out_d)
{
    return entry([&](Cache &c) {
        if (!c.active || ctx != &c) return error("apply outside active solve");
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

extern "C" int qe_dcu_op_end(void *ctx)
{
    return entry([&](Cache &c) {
        if (!c.active || ctx != &c) return error("end outside active solve");
        Problem &p = c.p;
        CHECK(hipStreamSynchronize(p.stream));
        if (p.calls && !c.traced_apply && trace_enabled()) {
            // Host bytes count explicit H2D/D2H array payload, not launch parameters.
            std::fprintf(stderr, "QE_DCU_RESPONSE op=apply completed=1 calls=%llu fft_execs=%llu "
                         "apply_zgemms=%llu downloaded_pw=0 host_bytes_per_apply=0\n", static_cast<unsigned long long>(p.calls),
                         static_cast<unsigned long long>(p.fft_execs), static_cast<unsigned long long>(p.apply_gemms));
            c.traced_apply = true;
        }
        c.active = false;
        c.p = {};
        return 0;
    });
}
