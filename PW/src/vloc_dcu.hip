/* SPDX-License-Identifier: GPL-2.0-only
 * See the file `License' in the root directory of Quantum ESPRESSO.
 */
#include <hip/hip_runtime.h>
#include <hipfft/hipfft.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>

namespace {
using Z = hipfftDoubleComplex;
using std::size_t;
static_assert(sizeof(int) == 4 && sizeof(size_t) >= 8 && sizeof(double) == 8 &&
              sizeof(Z) == 2 * sizeof(double), "expected DTK LP64 and QE complex(DP)");
constexpr int threads = 256;

// Each block row is one band. The caller supplies unique indices in [1,n].
__global__ void scatter(int npw, int n, const int *map, const Z *pw, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < npw) grid[b*n + (map[i]-1)] = pw[b*npw + i];
    return;
}

__global__ void multiply(int n, const double *v, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        Z &z = grid[size_t(blockIdx.y)*n + i];
        const double vi = v[i];
        z.x *= vi;
        z.y *= vi;
    }
    return;
}

__global__ void gather_add(int npw, int n, const int *map, const Z *grid, double scale, Z *hpw)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < npw) {
        const Z z = grid[b*n + (map[i]-1)];
        Z &h = hpw[b*npw + i];
        h.x += scale * z.x;
        h.y += scale * z.y;
    }
    return;
}

int error(const char *why)
{
    std::fprintf(stderr, "qe_dcu_vloc_k: %s\n", why);
    return 1;
}

struct BackendError {};
void check(hipError_t rc, const char *op)
{
    if (rc != hipSuccess) {
        const char *why = hipGetErrorString(rc);
        std::fprintf(stderr, "qe_dcu_vloc_k: %s: HIP %d (%s)\n", op, int(rc), why ? why : "unknown");
        throw BackendError{};
    }
}
void check(hipfftResult rc, const char *op)
{
    if (rc != HIPFFT_SUCCESS) {
        std::fprintf(stderr, "qe_dcu_vloc_k: %s: hipFFT %d\n", op, int(rc));
        throw BackendError{};
    }
}
#define CHECK(call) check((call), #call)

// A Krylov solve repeatedly changes the active band count on the SAME grid.
// Retain one plan per tile size but only one grid, one data allocation and one
// shared FFT work area. All plans use the same serialized stream. No HIP calls
// from destructors after runtime finalization.
constexpr int tile_limit = 8;
struct Cache {
    std::mutex mutex;
    bool poisoned = false, reported = false;
    hipStream_t stream{};
    std::array<hipfftHandle,tile_limit> plans{};
    std::array<size_t,tile_limit> work_bytes{};
    hipfftHandle plan{};
    std::array<int,3> shape{};
    void *slab = nullptr, *work = nullptr;
    size_t capacity = 0, work_capacity = 0;

    void prepare(std::array<int,3> dims, int n, int tile, size_t bytes, bool vloc_plan_trace = true)
    {
        if (!stream) CHECK(hipStreamCreateWithFlags(&stream, hipStreamNonBlocking));
        if (shape != dims) {
            for (auto &p : plans) if (p) { CHECK(hipfftDestroy(p)); p = {}; }
            work_bytes.fill(0);
            shape = dims;
        }
        auto &p = plans[tile-1];
        if (!p) {
            CHECK(hipfftCreate(&p));
            CHECK(hipfftSetAutoAllocation(p, 0));
            size_t &need = work_bytes[tile-1];
            CHECK(hipfftMakePlanMany(p, 3, dims.data(), dims.data(), 1, n,
                                     dims.data(), 1, n, HIPFFT_Z2Z, tile, &need));
            CHECK(hipfftSetStream(p, stream));
            if (need > work_capacity) {
                if (work) CHECK(hipFree(work));
                CHECK(hipMalloc(&work, need));
                work_capacity = need;
                // hipFFT handles remember their own pointer. Rebind after a grow.
                for (int i = 0; i < tile_limit; ++i)
                    if (plans[i] && work_bytes[i]) CHECK(hipfftSetWorkArea(plans[i], work));
            } else if (need) {
                CHECK(hipfftSetWorkArea(p, work));
            }
            const char *trace = vloc_plan_trace ? std::getenv("QE_DCU_VLOC_TRACE") : nullptr;
            if (trace && trace[0] == '1' && trace[1] == '\0')
                std::fprintf(stderr, "QE_DCU_VLOC plan_created grid=%dx%dx%d tile=%d work_bytes=%zu\n",
                             dims[2], dims[1], dims[0], tile, need);
        }
        plan = p;
        if (bytes > capacity) {
            if (slab) CHECK(hipFree(slab));
            CHECK(hipMalloc(&slab, bytes));
            capacity = bytes;
        }
        return;
    }
};

// Host pitches are in bytes. Copy no padding and never access host storage
// through a possibly over-aligned HIP complex type. Pageable copies may block.
hipError_t copy_pw(void *dst, size_t dp, const void *src, size_t sp, size_t width,
                   int count, hipMemcpyKind kind, hipStream_t stream)
{
    if (count == 1 || (dp == width && sp == width))
        return hipMemcpyAsync(dst, src, width * count, kind, stream);
    return hipMemcpy2DAsync(dst, dp, src, sp, width, count, kind, stream);
}

void apply(Cache &c, int nx, int ny, int nz, int n, size_t pitch, int npw, int bands,
           const int *map_one_based, const void *psi, const double *potential, void *hpsi)
{
    int devices = 0;
    CHECK(hipGetDeviceCount(&devices));
    if (devices != 1) {
        std::fprintf(stderr, "qe_dcu_vloc_k: need one visible DCU per rank; got %d\n", devices);
        throw BackendError{};
    }
    CHECK(hipSetDevice(0)); // current device is thread-local

    // At most 8 bands and a 64 MiB target for band-dependent buffers (at
    // least one band). n and npw are positive int32, so these sizes fit LP64.
    const size_t per_band = (size_t(n) + 2*size_t(npw)) * sizeof(Z);
    const int tile = std::min({bands, tile_limit, std::max(1, int((64u << 20) / per_band))});
    const size_t vbytes = size_t(n) * sizeof(double), mbytes = size_t(npw) * sizeof(int);
    // Fortran i + nx*(j + ny*k) is the C layout [nz][ny][nx], also for unequal axes.
    c.prepare({nz, ny, nx}, n, tile, per_band * tile + vbytes + mbytes);
    const hipStream_t s = c.stream;
    const size_t grid_size = size_t(n) * tile, pw_size = size_t(npw) * tile;
    Z *grid = static_cast<Z *>(c.slab), *in = grid + grid_size, *out = in + pw_size;
    double *v = reinterpret_cast<double *>(out + pw_size);
    int *map = reinterpret_cast<int *>(v + n);
    CHECK(hipMemcpyAsync(map, map_one_based, mbytes, hipMemcpyHostToDevice, s));
    CHECK(hipMemcpyAsync(v, potential, vbytes, hipMemcpyHostToDevice, s));

    const size_t width = size_t(npw) * sizeof(Z);
    int tiles = 0;
    for (int first = 0; first < bands;) {
        const int live = std::min(tile, bands - first);
        const size_t offset = size_t(first) * pitch;
        const char *src = static_cast<const char *>(psi) + offset;
        char *dst = static_cast<char *>(hpsi) + offset;
        CHECK(copy_pw(in, width, src, pitch, width, live, hipMemcpyHostToDevice, s));
        CHECK(copy_pw(out, width, dst, pitch, width, live, hipMemcpyHostToDevice, s));
        // Clear both the sparse complement and unused lanes in the last tile.
        CHECK(hipMemsetAsync(grid, 0, grid_size * sizeof(Z), s));
        const dim3 pw_blocks(1 + (npw-1)/threads, live), grid_blocks(1 + (n-1)/threads, live);
        scatter<<<pw_blocks, threads, 0, s>>>(npw, n, map, in, grid);
        check(hipGetLastError(), "scatter launch");
        CHECK(hipfftExecZ2Z(c.plan, grid, grid, HIPFFT_BACKWARD)); // + sign, unscaled
        multiply<<<grid_blocks, threads, 0, s>>>(n, v, grid);
        check(hipGetLastError(), "multiply launch");
        CHECK(hipfftExecZ2Z(c.plan, grid, grid, HIPFFT_FORWARD));  // - sign, unscaled
        gather_add<<<pw_blocks, threads, 0, s>>>(npw, n, map, grid, 1.0/n, out);
        check(hipGetLastError(), "gather_add launch");
        CHECK(copy_pw(dst, pitch, out, width, width, live, hipMemcpyDeviceToHost, s));
        CHECK(hipStreamSynchronize(s));
        ++tiles;
        first += live;
    }
    const char *flag = c.reported ? nullptr : std::getenv("QE_DCU_VLOC_TRACE");
    if (flag && flag[0] == '1' && flag[1] == '\0') {
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop, 0));
        std::fprintf(stderr, "QE_DCU_VLOC executed=scatter+hipfftExecZ2Z+multiply+hipfftExecZ2Z+gather_add "
                     "device=0 arch=%s grid=%dx%dx%d npw=%d bands=%d tile=%d tiles=%d "
                     "fft_execs=%lld downloaded_pw=%lld\n", prop.gcnArchName, nx, ny, nz, npw, bands,
                     tile, tiles, 2LL*tiles, 1LL*npw*bands);
        c.reported = true;
    }
    return;
}
} // namespace

// Nonzero is FATAL, never a request for CPU fallback: earlier tiles may have
// already updated hpsi. Eligibility (complex k, whole unpadded box on one FFT
// rank, etc.) is established by the Fortran caller, not inferred from pointers.
extern "C" int qe_dcu_vloc_k(int nx, int ny, int nz, int lda, int npw, int bands,
                             const int *map_one_based, const void *psi,
                             const double *potential, void *hpsi) noexcept
{
    if (nx <= 0 || ny <= 0 || nz <= 0 || npw < 0 || lda < npw || bands < 0)
        return error("invalid dimensions");
    if (nx > INT_MAX/ny || nx*ny > INT_MAX/nz) return error("FFT distance exceeds int32");
    const int n = nx*ny*nz;
    if (npw > n) return error("npw exceeds whole FFT box");
    if (!npw || !bands) return 0; // mathematical no-op; never trace this as execution
    if (!map_one_based || !psi || !potential || !hpsi) return error("null host array");
    const size_t pitch = size_t(lda) * sizeof(Z);
    if (size_t(bands) > size_t(std::numeric_limits<std::ptrdiff_t>::max()) / pitch)
        return error("host band array byte extent overflows");
    const auto p = reinterpret_cast<std::uintptr_t>(psi), h = reinterpret_cast<std::uintptr_t>(hpsi);
    if ((p < h ? h-p : p-h) < pitch * bands) return error("psi and hpsi must be disjoint");

    try {
        static Cache c;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return error("backend disabled after failure; do not retry hpsi");
        try {
            apply(c, nx, ny, nz, n, pitch, npw, bands, map_one_based, psi, potential, hpsi);
        } catch (...) {
            c.poisoned = true; // don't destroy/reuse a possibly invalid handle
            if (c.stream) CHECK(hipStreamSynchronize(c.stream)); // drain queued host copies
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        error(e.what());
    } catch (...) {
        // HIP/hipFFT failures have already reported the failing operation.
    }
    return error("operator failed; hpsi may be partially updated; no CPU fallback");
}

#ifdef QE_DCU_LR_GRID
#include <cstring>
#include <vector>

namespace {
enum class GridOp { dpot, drho };
const char *name(GridOp op) { return op == GridOp::dpot ? "dpot" : "drho"; }
int grid_error(GridOp op, const char *why)
{
    std::fprintf(stderr, "qe_dcu_%s_gamma: %s\n", name(op), why);
    return 1;
}

__global__ void multiply_dv(int n, const Z *dv, Z *grid)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        Z &g = grid[size_t(blockIdx.y)*n + i];
        const Z a = g, v = dv[i];  // a Gamma perturbation can still be complex
        g = {a.x*v.x - a.y*v.y, a.x*v.y + a.y*v.x};
    }
    return;
}

__global__ void gather_set(int npw, int n, const int *map, const Z *grid, double scale, Z *pw)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const size_t b = blockIdx.y;
    if (i < npw) {
        const Z z = grid[b*n + (map[i]-1)];
        pw[b*npw + i] = {scale*z.x, scale*z.y};
    }
    return;
}

// One writer per point, in the same ascending band order as incdrhoscf.
// Both inverse FFTs use QE's unscaled positive-sign synthesis.
__global__ void add_drho(int n, int bands, const Z *psi, const Z *dx, double w, Z *rho)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        Z r = rho[i];
        for (int b = 0; b < bands; ++b) {
            const size_t at = size_t(b)*n + i;
            const Z a = psi[at], d = dx[at];
            const double ar = w*a.x, ai = w*a.y;
            r.x += ar*d.x + ai*d.y;
            r.y += ar*d.y - ai*d.x;
        }
        rho[i] = r;
    }
    return;
}

// A separate cache from Vloc. The two LR operations can share stream, plans,
// FFT work area and slab because the lock spans the final synchronized copy.
// No map, field or orbital contents are presumed valid across calls.
struct GridCache {
    Cache fft;
    std::vector<std::uint64_t> seen;
    bool dpot_reported = false, drho_reported = false;
};

bool overlaps(const void *a, size_t na, const void *b, size_t nb)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y-x < na : x-y < nb;
}

void run_grid(GridCache &gc, GridOp op, int nx, int ny, int nz, int n, size_t pitch,
              int npw, int bands, const int *indices, const void *psi, const void *other,
              double w, void *result)
{
    Cache &c = gc.fft;
    int devices = 0;
    CHECK(hipGetDeviceCount(&devices));
    if (devices != 1) {
        grid_error(op, "need exactly one visible DCU per rank");
        throw BackendError{};
    }
    CHECK(hipSetDevice(0));  // the caller's current device is thread-local

    const bool density = op == GridOp::drho;
    const size_t width = size_t(npw)*sizeof(Z), field_bytes = size_t(n)*sizeof(Z);
    const size_t map_bytes = size_t(npw)*sizeof(int);
    // One or two wave grids and ONE compact PW buffer. Reuse PW storage after
    // scatter for either the next input or the projected output. At least one
    // band, at most 8, otherwise cap the band-dependent slab at 64 MiB.
    const size_t per_band = (density ? 2 : 1)*field_bytes + width;
    const int tile = std::min({bands, tile_limit, std::max(1, int((64u << 20)/per_band))});
    c.prepare({nz, ny, nx}, n, tile, per_band*tile + field_bytes + map_bytes, false);
    const hipStream_t s = c.stream;
    const size_t grid_elems = size_t(n)*tile, pw_elems = size_t(npw)*tile;
    Z *grid = static_cast<Z *>(c.slab), *next = grid + grid_elems;
    Z *pw = density ? next + grid_elems : next;
    Z *field = pw + pw_elems;  // dv (read only), or caller's accumulating drho
    int *map = reinterpret_cast<int *>(field + n);
    CHECK(hipMemcpyAsync(map, indices, map_bytes, hipMemcpyHostToDevice, s));
    CHECK(hipMemcpyAsync(field, density ? result : other, field_bytes, hipMemcpyHostToDevice, s));

    const int pw_blocks = 1 + (npw-1)/threads, grid_blocks = 1 + (n-1)/threads;
    int tiles = 0;
    for (int first = 0; first < bands;) {
        const int live = std::min(tile, bands-first);
        const size_t offset = size_t(first)*pitch;
        const dim3 pb(pw_blocks, live), gb(grid_blocks, live);
        // Also zero the unfilled lanes of the last fixed-size batch; the sparse
        // complement of both operands must be zero for every new wavefunction.
        CHECK(hipMemsetAsync(grid, 0, grid_elems*sizeof(Z), s));
        CHECK(copy_pw(pw, width, static_cast<const char *>(psi)+offset, pitch, width, live, hipMemcpyHostToDevice, s));
        scatter<<<pb, threads, 0, s>>>(npw, n, map, pw, grid);
        check(hipGetLastError(), "LR scatter launch");
        CHECK(hipfftExecZ2Z(c.plan, grid, grid, HIPFFT_BACKWARD));
        if (density) {
            CHECK(hipMemsetAsync(next, 0, grid_elems*sizeof(Z), s));
            CHECK(copy_pw(pw, width, static_cast<const char *>(other)+offset, pitch, width, live, hipMemcpyHostToDevice, s));
            scatter<<<pb, threads, 0, s>>>(npw, n, map, pw, next);
            check(hipGetLastError(), "LR dx scatter launch");
            CHECK(hipfftExecZ2Z(c.plan, next, next, HIPFFT_BACKWARD));
            add_drho<<<grid_blocks, threads, 0, s>>>(n, live, grid, next, w, field);
            check(hipGetLastError(), "add_drho launch");
        } else {
            multiply_dv<<<gb, threads, 0, s>>>(n, field, grid);
            check(hipGetLastError(), "multiply_dv launch");
            CHECK(hipfftExecZ2Z(c.plan, grid, grid, HIPFFT_FORWARD));
            gather_set<<<pb, threads, 0, s>>>(npw, n, map, grid, 1.0/n, pw);
            check(hipGetLastError(), "gather_set launch");
            CHECK(copy_pw(static_cast<char *>(result)+offset, pitch, pw, width, width, live, hipMemcpyDeviceToHost, s));
        }
        ++tiles;
        first += live;
    }
    if (density) CHECK(hipMemcpyAsync(result, field, field_bytes, hipMemcpyDeviceToHost, s));
    CHECK(hipStreamSynchronize(s));
    if (!density && pitch > width) {
        // The QE caller zeroes all of dvpsi, not just the projected PW rows.
        // Do not transfer padding to/from the accelerator or touch later bands.
        for (int b = 0; b < bands; ++b)
            std::memset(static_cast<char *>(result) + size_t(b)*pitch + width, 0, pitch-width);
    }
    bool &reported = density ? gc.drho_reported : gc.dpot_reported;
    if (!reported) {
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop, 0));
        std::fprintf(stderr, "QE_DCU_GRID executed=%s grid=%dx%dx%d npw=%d bands=%d tile=%d tiles=%d "
                     "fft_execs=%lld downloaded_complex=%lld device=0 arch=%s\n", name(op), nx, ny, nz,
                     npw, bands, tile, tiles, 2LL*tiles, density ? n : 1LL*npw*bands, prop.gcnArchName);
        reported = true;
    }
}

int grid_entry(GridOp op, int nx, int ny, int nz, int lda, int npw, int bands, const int *map,
               const void *psi, const void *other, double w, void *result) noexcept
{
    if (nx <= 0 || ny <= 0 || nz <= 0 || npw < 0 || lda < npw || bands < 0 ||
        nx > INT_MAX/ny || nx*ny > INT_MAX/nz) return grid_error(op, "invalid dimensions");
    const int n = nx*ny*nz;
    if (npw > n) return grid_error(op, "PW count exceeds whole FFT box");
    const size_t pitch = size_t(lda)*sizeof(Z);
    if (pitch && size_t(bands) > size_t(std::numeric_limits<std::ptrdiff_t>::max())/pitch)
        return grid_error(op, "host band array byte extent overflows");
    const size_t band_bytes = pitch*bands, field_bytes = size_t(n)*sizeof(Z);
    const bool density = op == GridOp::drho;
    // Empty mathematical cases are not executions. The Fortran dispatcher uses
    // the original routine for them; the standalone ABI preserves its padding.
    if (!bands || !npw) {
        if (!density && band_bytes) {
            if (!result) return grid_error(op, "null dpot output");
            std::memset(result, 0, band_bytes);
        }
        return 0;
    }
    if (!map || !psi || !other || !result) return grid_error(op, "null host array");
    const size_t out_bytes = density ? field_bytes : band_bytes;
    if (overlaps(result, out_bytes, psi, band_bytes) ||
        overlaps(result, out_bytes, other, density ? band_bytes : field_bytes) ||
        overlaps(result, out_bytes, map, size_t(npw)*sizeof(int))) return grid_error(op, "output aliases input");
    try {
        static GridCache gc;
        Cache &c = gc.fft;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return grid_error(op, "backend disabled after failure; do not replay");
        // Validate the composed one-based list before submitting a scatter.
        // A duplicate would create a write race even when both values agree.
        gc.seen.assign((size_t(n)+63)/64, 0);
        for (int i = 0; i < npw; ++i) {
            if (map[i] < 1 || map[i] > n) return grid_error(op, "FFT index out of range");
            const unsigned k = unsigned(map[i]-1);
            const auto bit = std::uint64_t(1) << (k%64);
            auto &word = gc.seen[k/64];
            if (word & bit) return grid_error(op, "duplicate FFT index");
            word |= bit;
        }
        try {
            run_grid(gc, op, nx, ny, nz, n, pitch, npw, bands, map, psi, other, w, result);
        } catch (...) {
            c.poisoned = true;
            if (c.stream) CHECK(hipStreamSynchronize(c.stream)); // drain any queued host copies
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        grid_error(op, e.what());
    } catch (...) {
        // The failing HIP operation was reported by check().
    }
    return grid_error(op, "operator failed; output may be partially updated; no CPU replay");
}
} // namespace

extern "C" int qe_dcu_dpot_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dv, void *out) noexcept
{
    return grid_entry(GridOp::dpot, nx, ny, nz, lda, n, bands, map, psi, dv, 0.0, out);
}

extern "C" int qe_dcu_drho_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dx, double w, void *drho) noexcept
{
    return grid_entry(GridOp::drho, nx, ny, nz, lda, n, bands, map, psi, dx, w, drho);
}
#endif // QE_DCU_LR_GRID
