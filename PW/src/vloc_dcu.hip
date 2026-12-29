/* SPDX-License-Identifier: GPL-2.0-only
 * See the file `License' in the root directory of Quantum ESPRESSO.
 */
#include <hip/hip_runtime.h>
#include <hipfft/hipfft.h>

#include "dcu_bandrho_sequence.h"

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
#include <utility>
#if defined(QE_DCU_LR_GRID) || defined(QE_DCU_BAND_RHO)
#include <vector>
#endif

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
#ifdef QE_DCU_BAND_RHO
    // The smooth charge accumulator is deliberately NOT part of slab: npw and
    // band tiling can change at every k and prepare() may replace slab/work.
    double *band_rho = nullptr;
    size_t band_rho_capacity = 0;
    std::vector<void *> band_retired_slabs;
    std::vector<qe_dcu_bandrho::HostStage<Z>> band_stages;
    size_t band_staging_bytes = 0;
    std::vector<std::uint64_t> band_seen;
    qe_dcu_bandrho::SequenceState band_sequence;
    bool band_plans_ready = false;
    int band_plan_n = 0;
    bool band_check_fail_next = false;
#endif

    void prepare(std::array<int,3> dims, int n, int tile, size_t bytes, bool vloc_plan_trace = true)
    {
        if (dims[0] <= 0 || dims[1] <= 0 || dims[2] <= 0 || n <= 0 || tile <= 0 || tile > tile_limit) {
            std::fprintf(stderr, "qe_dcu_vloc_k: invalid FFT plan extents\n");
            throw BackendError{};
        }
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

// Legacy PW operators finish all queued work before unlocking. The resident
// band-rho sequence deliberately spans calls and owns its host staging until
// end/decline. Share actual plans, stream, high-water slab and work area, never
// their physical contents.
Cache &pw_cache()
{
    static Cache c;
    return c;
}

#if defined(QE_DCU_LR_GRID) || defined(QE_DCU_BAND_RHO)
bool overlaps(const void *a, size_t na, const void *b, size_t nb)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y-x < na : x-y < nb;
}

const char *map_problem(int n, int npw, const int *map, std::vector<std::uint64_t> &seen)
{
    // A duplicate would race in scatter, even when the coefficients agree.
    seen.assign((size_t(n)+63)/64, 0);
    for (int i = 0; i < npw; ++i) {
        if (map[i] < 1 || map[i] > n) return "FFT index out of range";
        const unsigned k = unsigned(map[i]-1);
        const auto bit = std::uint64_t(1) << (k%64);
        auto &word = seen[k/64];
        if (word & bit) return "duplicate FFT index";
        word |= bit;
    }
    return nullptr;
}
#endif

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
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return error("backend disabled after failure; do not retry hpsi");
#ifdef QE_DCU_BAND_RHO
        if (c.band_sequence.active) return error("resident band-rho sequence is active; do not overlap PW work");
#endif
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
    const char *all_calls = std::getenv("QE_DCU_LR_ALL");
    if (!reported || (all_calls && all_calls[0] == '1' && all_calls[1] == '\0')) {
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
#if defined(QE_DCU_BAND_RHO)
        if (c.band_sequence.active) return grid_error(op, "resident band-rho sequence is active; do not overlap grid work");
#endif
        if (const char *why = map_problem(n, npw, map, gc.seen)) return grid_error(op, why);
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

#ifdef QE_DCU_BAND_RHO
namespace {
// One writer per smooth-grid point. The weights have already been divided
// by omega in QE. The input is ordinary complex k (not Hermitian-packed).
__global__ void add_band_rho(int n, int bands, const Z *grid, const double *weights, double *rho)
{
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        double r = rho[i];
        for (int b = 0; b < bands; ++b) {
            const Z psi = grid[size_t(b)*n + i];
            r += weights[b] * (psi.x*psi.x + psi.y*psi.y);
        }
        rho[i] = r;
    }
    return;
}

int band_error(const char *why)
{
    std::fprintf(stderr, "qe_dcu_band_rho_k: %s\n", why);
    return 1;
}

bool band_rho_trace()
{
    const char *flag = std::getenv("QE_DCU_BAND_RHO_TRACE");
    return flag && flag[0] == '1' && flag[1] == '\0';
}

void retire_band_slabs(Cache &c)
{
    for (void *old : c.band_retired_slabs) if (old) CHECK(hipFree(old));
    c.band_retired_slabs.clear();
}

// Called only after the end/decline fence: every queued H2D has completed.
size_t release_band_staging(Cache &c)
{
    const size_t bytes = c.band_staging_bytes;
    c.band_stages.clear();
    c.band_staging_bytes = 0;
    return bytes;
}

// During an active sequence, never free a slab that earlier queued kernels may
// still reference. Allocate first and retire the old slab until the end fence.
void ensure_band_slab(Cache &c, size_t bytes)
{
    if (bytes <= c.capacity) return;
    void *next = nullptr;
    CHECK(hipMalloc(&next, bytes));
    if (c.slab) c.band_retired_slabs.push_back(c.slab);
    c.slab = next;
    c.capacity = bytes;
}

void ensure_band_rho(Cache &c, size_t bytes)
{
    if (bytes <= c.band_rho_capacity) return;
    double *next = nullptr;
    CHECK(hipMalloc(reinterpret_cast<void **>(&next), bytes));
    if (c.band_rho) CHECK(hipFree(c.band_rho));
    c.band_rho = next;
    c.band_rho_capacity = bytes;
}

// Create every tile plan before the first sequence upload. Then changing band
// counts (including tails) cannot grow/rebind hipFFT's shared work area while
// earlier k work is still in flight. n is invariant within a sequence.
void prepare_band_plans(Cache &c, int nx, int ny, int nz, int n)
{
    if (c.band_plans_ready && c.band_plan_n == n && c.shape == std::array<int,3>{nz,ny,nx}) return;
    // Cache::shape is already in hipFFT order {nz,ny,nx}; never reverse it.
    const std::array<int,3> dims = {nz, ny, nx};
    // The first prepare establishes the shape (and may replace legacy plans).
    c.prepare(dims, n, 1, 0, false);
    for (int tile = 2; tile <= tile_limit; ++tile) c.prepare(dims, n, tile, 0, false);
    c.band_plans_ready = true;
    c.band_plan_n = n;
}

// Shared by legacy and resident paths: same kernels, FFT direction, tile order
// and tail plan. Only the accumulator pointer and transfer policy differ.
void launch_band_rho_inputs(Cache &c, hipfftHandle full_plan, hipfftHandle tail_plan,
                            int n, size_t pitch, int npw, int bands, const void *psi,
                            const int *map, Z *grid, Z *pw, double *w, double *r)
{
    const hipStream_t s = c.stream;
    const int tile = std::min({bands, tile_limit, std::max(1, int((64u << 20) /
                               (size_t(n)*sizeof(Z) + size_t(npw)*sizeof(Z))))});
    const size_t width = size_t(npw)*sizeof(Z);
    for (int first = 0; first < bands;) {
        const int live = std::min(tile, bands-first);
        const char *src = static_cast<const char *>(psi) + size_t(first)*pitch;
        CHECK(copy_pw(pw, width, src, pitch, width, live, hipMemcpyHostToDevice, s));
        CHECK(hipMemsetAsync(grid, 0, size_t(live)*n*sizeof(Z), s));
        const dim3 pb(1 + (npw-1)/threads, live);
        scatter<<<pb, threads, 0, s>>>(npw, n, map, pw, grid);
        check(hipGetLastError(), "band_rho scatter launch");
        CHECK(hipfftExecZ2Z(live == tile ? full_plan : tail_plan, grid, grid, HIPFFT_BACKWARD));
        add_band_rho<<<1 + (n-1)/threads, threads, 0, s>>>(n, live, grid, w + first, r);
        check(hipGetLastError(), "add_band_rho launch");
        first += live;
    }
}

void run_band_rho(Cache &c, bool &reported, int nx, int ny, int nz, int n, size_t pitch,
                  int npw, int bands, const int *map1, const void *psi, const double *weights, double *rho)
{
    int devices = 0;
    CHECK(hipGetDeviceCount(&devices));
    if (devices != 1) {
        band_error("need exactly one visible DCU per rank");
        throw BackendError{};
    }
    CHECK(hipSetDevice(0));

    const size_t width = size_t(npw)*sizeof(Z), per_band = size_t(n)*sizeof(Z) + width;
    const size_t rho_bytes = size_t(n)*sizeof(double), wbytes = size_t(bands)*sizeof(double);
    const size_t mbytes = size_t(npw)*sizeof(int);
    const int tile = std::min({bands, tile_limit, std::max(1, int((64u << 20)/per_band))});
    const size_t bytes = per_band*tile + rho_bytes + wbytes + mbytes;
    // Prepare BOTH plans before any copies (growing the common work area can
    // rebind handles). The last batch is exact: one inverse per real band,
    // no padded lanes transformed, no forward FFT.
    const std::array<int,3> dims = {nz, ny, nx};
    c.prepare(dims, n, tile, bytes, false);
    const hipfftHandle full_plan = c.plan;
    const int tail = bands % tile;
    if (tail) c.prepare(dims, n, tail, bytes, false);
    const hipfftHandle tail_plan = c.plan;

    const hipStream_t s = c.stream;
    Z *grid = static_cast<Z *>(c.slab), *pw = grid + size_t(n)*tile;
    double *r = reinterpret_cast<double *>(pw + size_t(npw)*tile), *w = r + n;
    int *map = reinterpret_cast<int *>(w + bands);
    CHECK(hipMemcpyAsync(map, map1, mbytes, hipMemcpyHostToDevice, s));
    CHECK(hipMemcpyAsync(w, weights, wbytes, hipMemcpyHostToDevice, s));
    CHECK(hipMemcpyAsync(r, rho, rho_bytes, hipMemcpyHostToDevice, s));

    launch_band_rho_inputs(c, full_plan, tail_plan, n, pitch, npw, bands, psi, map, grid, pw, w, r);
    CHECK(hipMemcpyAsync(rho, r, rho_bytes, hipMemcpyDeviceToHost, s));
    CHECK(hipStreamSynchronize(s));
    const char *all_calls = std::getenv("QE_DCU_BAND_ALL");
    if (!reported || (all_calls && all_calls[0] == '1' && all_calls[1] == '\0')) {
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop, 0));
        const int tiles = (bands + tile - 1) / tile;
        std::fprintf(stderr, "QE_DCU_BAND_RHO executed=scatter+hipfft_backward+add_band_rho grid=%dx%dx%d "
                     "npw=%d bands=%d tile=%d fft_execs=%d inverse_bands=%d uploaded_pw=%lld downloaded_rho=%d "
                     "device=0 arch=%s\n", nx, ny, nz, npw, bands, tile, tiles, bands, 1LL*npw*bands, n, prop.gcnArchName);
        reported = true;
    }
}
} // namespace

// map1: unique one-based indices in Fortran-order nx*ny*nz; psi: interleaved
// complex doubles, lda pitch, npw active rows; weights: this band slice's
// wg/omega; rho: real smooth-grid accumulator for ONE spin. 0: success
// (empty ranges are silent no-ops); -1: rejected before any work; >0: fatal.
extern "C" int qe_dcu_band_rho_k(int nx, int ny, int nz, int lda, int npw, int bands,
                                 const int *map1, const void *psi, const double *weights, double *rho) noexcept
{
    if (nx <= 0 || ny <= 0 || nz <= 0 || npw < 0 || lda < npw || bands < 0 ||
        nx > INT_MAX/ny || nx*ny > INT_MAX/nz) return -1;
    const int n = nx*ny*nz;
    if (npw > n) return -1;
    if (!bands || !npw) return 0;
    if (!map1 || !psi || !weights || !rho) return -1;
    const size_t pitch = size_t(lda)*sizeof(Z), width = size_t(npw)*sizeof(Z);
    if (size_t(bands-1) > (size_t(std::numeric_limits<std::ptrdiff_t>::max())-width)/pitch) return -1;
    const size_t rho_bytes = size_t(n)*sizeof(double);
    if (overlaps(rho, rho_bytes, psi, size_t(bands-1)*pitch + width) ||
        overlaps(rho, rho_bytes, weights, size_t(bands)*sizeof(double)) ||
        overlaps(rho, rho_bytes, map1, size_t(npw)*sizeof(int))) return -1;

    try {
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return band_error("backend disabled after failure; do not replay");
        if (c.band_sequence.active) return band_error("standalone band-rho call overlaps an active resident sequence");
        static std::vector<std::uint64_t> seen;
        static bool reported = false;  // independent of Vloc's trace and runtime switch
        if (map_problem(n, npw, map1, seen)) return -1;
        try {
            run_band_rho(c, reported, nx, ny, nz, n, pitch, npw, bands, map1, psi, weights, rho);
        } catch (...) {
            c.poisoned = true;
            if (c.stream) CHECK(hipStreamSynchronize(c.stream)); // drain queued copies before releasing host arrays
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        band_error(e.what());
    } catch (...) {
        // check() has already identified the failed HIP/hipFFT operation.
    }
    return band_error("operator failed; rho may be partially updated; no CPU replay");
}

void poison_band_cache(Cache &c)
{
    c.poisoned = true;
    c.band_sequence.poison();
    if (c.stream) {
        const hipError_t rc = hipStreamSynchronize(c.stream);
        if (rc != hipSuccess)
            std::fprintf(stderr, "qe_dcu_band_rho_seq: drain after failure: HIP %d (%s)\n",
                         int(rc), hipGetErrorString(rc));
    }
}

// Publish exactly the completed prefix and close before stock QE sees the
// declined/current k. Returns -1 after a successful publish, >0 on fatal HIP
// failure. The caller must not replay any completed k.
int decline_band_sequence(Cache &c, const char *why, std::uint64_t token, std::uint64_t ik)
{
    if (!c.band_sequence.active) return -1;
    const std::uint64_t completed = c.band_sequence.completed;
    c.band_sequence.decline_active();
    if (band_rho_trace())
        std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ decline token=%llu ik=%llu reason=%s completed=%llu publishing_prefix=1\n",
                     (unsigned long long)token, (unsigned long long)ik, why, (unsigned long long)completed);
    size_t released_host = 0;
    try {
        CHECK(hipMemcpyAsync(const_cast<double *>(c.band_sequence.host_rho), c.band_rho, c.band_sequence.rho_bytes,
                             hipMemcpyDeviceToHost, c.stream));
        CHECK(hipStreamSynchronize(c.stream));
        retire_band_slabs(c);
        released_host = release_band_staging(c);
    } catch (...) {
        poison_band_cache(c);
        if (band_rho_trace())
            std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ end token=%llu status=fatal completed=%llu\n",
                         (unsigned long long)token, (unsigned long long)completed);
        return band_error("resident prefix publish failed; no CPU fallback");
    }
    if (band_rho_trace())
        std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ end token=%llu status=declined completed=%llu "
                      "downloaded_rho=%zu fences=1 released_host=%zu\n", (unsigned long long)token,
                      (unsigned long long)completed, c.band_sequence.rho_bytes, released_host);
    return -1;
}

// Checker-only fault injection; never called by QE. It arms a fatal backend
// failure after a valid step preflight so future device tests can verify global
// poisoning without relying on an actual OOM or invalid device handle.
extern "C" void qe_dcu_band_rho_check_fail_next_step() noexcept
{
    try {
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (!c.poisoned && c.band_sequence.active) c.band_check_fail_next = true;
    } catch (...) {
        // A mutex failure is not a recoverable checker condition.
        std::fprintf(stderr, "qe_dcu_band_rho_seq: checker fault-arming failed\n");
    }
}

// Begin owns one persistent real-grid accumulator. The host contents are
// uploaded, never assumed zero: standalone callers and tests may accumulate a
// nonzero rho. Fortran sum_band explicitly makes its just-zeroed rho host
// authoritative before calling this API. Singleton/full-grid MPI scope is
// proven by dcu_bandr_iface's existing eligibility checks, not by pointers.
extern "C" int qe_dcu_band_rho_begin(int nx, int ny, int nz, int nks, int spin,
                                     const double *rho, std::uint64_t *token) noexcept
{
    qe_dcu_bandrho::Shape shape{};
    if (!token || *token != 0 || !rho || nks <= 0 || spin < 1 || spin > 2 ||
        !qe_dcu_bandrho::valid_shape(nx, ny, nz, shape)) return -1;
    try {
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return band_error("backend disabled after failure; do not begin");
        if (c.band_sequence.active) return -1;
        // Device-count eligibility is a preflight policy, not backend work.
        // Decline 0/multiple devices before activating a token or allocating.
        int devices = 0;
        const hipError_t count_rc = hipGetDeviceCount(&devices);
        if (count_rc == hipErrorNoDevice) {
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ preflight_decline reason=hip_no_device "
                         "token=0 active=0 uploaded_rho=0 fences=0\n");
            return -1;
        }
        if (count_rc != hipSuccess) {
            std::fprintf(stderr, "qe_dcu_band_rho_seq: hipGetDeviceCount: HIP %d (%s)\n",
                         int(count_rc), hipGetErrorString(count_rc));
            poison_band_cache(c);
            return band_error("resident device-count query failed; no CPU fallback");
        }
        if (devices != 1) {
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ preflight_decline reason=device_count devices=%d "
                         "token=0 active=0 uploaded_rho=0 fences=0\n", devices);
            return -1;
        }
        if (!c.band_sequence.begin(nx, ny, nz, std::uint64_t(nks), spin, rho, *token)) return -1;
        try {
            c.band_stages.clear();
            c.band_staging_bytes = 0;
            c.band_stages.reserve(std::size_t(nks));
            CHECK(hipSetDevice(0));
            c.band_plans_ready = false; // n alone does not distinguish reshaped boxes
            prepare_band_plans(c, nx, ny, nz, shape.n);
            ensure_band_rho(c, c.band_sequence.rho_bytes);
            CHECK(hipMemcpyAsync(c.band_rho, rho, c.band_sequence.rho_bytes, hipMemcpyHostToDevice, c.stream));
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ begin token=%llu nks=%d spin=%d grid=%dx%dx%d "
                         "uploaded_rho=%zu downloaded_rho=0 fences=0 staging_slots=%d\n", (unsigned long long)*token,
                         nks, spin, nx, ny, nz, c.band_sequence.rho_bytes, nks);
        } catch (...) {
            poison_band_cache(c);
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ begin token=%llu status=fatal\n",
                             (unsigned long long)*token);
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        band_error(e.what());
    } catch (...) {
        // check() already identified the HIP/hipFFT operation.
    }
    return band_error("resident begin failed; no CPU fallback");
}

// A step only queues map/weights/PW uploads and the ordinary R4 kernels. There
// is no rho transfer and no stream fence here. Any preflight decline after
// earlier queued work publishes that prefix and closes the sequence.
extern "C" int qe_dcu_band_rho_step(std::uint64_t token, int ik, int nx, int ny, int nz,
                                    int spin, int lda, int npw, int bands, const int *map1,
                                    const void *psi, const double *weights) noexcept
{
    try {
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return band_error("backend disabled after failure; do not step");
        auto &state = c.band_sequence;
        if (!state.step_matches(token, std::uint64_t(ik > 0 ? ik : 0), nx, ny, nz, spin))
            return decline_band_sequence(c, "ordered-k/shape/spin/token mismatch", token,
                                         std::uint64_t(ik > 0 ? ik : 0));
        std::size_t pitch = 0, pw_bytes = 0, weight_bytes = 0, band_bytes = 0;
        if (!qe_dcu_bandrho::step_extent(lda, npw, bands, pitch, pw_bytes, weight_bytes, band_bytes) ||
            npw > state.shape.n || !map1 || !psi || !weights)
            return decline_band_sequence(c, "step pointers/extents", token, std::uint64_t(ik));
        const std::size_t map_bytes = std::size_t(npw) * sizeof(int);
        if (qe_dcu_bandrho::overlaps(state.host_rho, state.rho_bytes, psi, band_bytes) ||
            qe_dcu_bandrho::overlaps(state.host_rho, state.rho_bytes, weights, weight_bytes) ||
            qe_dcu_bandrho::overlaps(state.host_rho, state.rho_bytes, map1, map_bytes) ||
            qe_dcu_bandrho::overlaps(psi, band_bytes, weights, weight_bytes) ||
            qe_dcu_bandrho::overlaps(psi, band_bytes, map1, map_bytes) ||
            qe_dcu_bandrho::overlaps(weights, weight_bytes, map1, map_bytes))
            return decline_band_sequence(c, "overlapping host buffers", token, std::uint64_t(ik));
        if (map_problem(state.shape.n, npw, map1, c.band_seen))
            return decline_band_sequence(c, "invalid/duplicate map", token, std::uint64_t(ik));
        try {
            if (c.band_check_fail_next) {
                c.band_check_fail_next = false;
                band_error("injected checker backend failure");
                throw BackendError{};
            }
            // Take stable host ownership before returning to Fortran. The
            // caller may immediately reuse evc/map/weights for the next k;
            // queued pageable H2D reads only these retained copies.
            qe_dcu_bandrho::HostStage<Z> staged;
            staged.capture(lda, npw, bands, map1, static_cast<const Z *>(psi), weights);
            c.band_stages.push_back(std::move(staged));
            c.band_staging_bytes += c.band_stages.back().h2h_bytes;
            const auto &owned = c.band_stages.back();
            CHECK(hipSetDevice(0));
            const int n = state.shape.n;
            const size_t width = size_t(npw)*sizeof(Z), per_band = size_t(n)*sizeof(Z) + width;
            const int tile = std::min({bands, tile_limit, std::max(1, int((64u << 20)/per_band))});
            const size_t bytes = per_band*tile + state.rho_bytes + weight_bytes + map_bytes;
            ensure_band_slab(c, bytes);
            const hipfftHandle full_plan = c.plans[tile-1];
            const int tail = bands % tile;
            const hipfftHandle tail_plan = tail ? c.plans[tail-1] : full_plan;
            Z *grid = static_cast<Z *>(c.slab), *pw = grid + size_t(n)*tile;
            double *w = reinterpret_cast<double *>(pw + size_t(npw)*tile);
            int *map = reinterpret_cast<int *>(w + bands);
            CHECK(hipMemcpyAsync(map, owned.map.data(), map_bytes, hipMemcpyHostToDevice, c.stream));
            CHECK(hipMemcpyAsync(w, owned.weights.data(), weight_bytes, hipMemcpyHostToDevice, c.stream));
            launch_band_rho_inputs(c, full_plan, tail_plan, n, width, npw, bands,
                                   owned.pw.data(), map, grid, pw, w, c.band_rho);
            state.step_queued();
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ step_return token=%llu ik=%d npw=%d bands=%d "
                         "uploaded_map=%zu uploaded_weights=%zu uploaded_pw=%zu uploaded_rho=0 "
                         "downloaded_rho=0 fences=0 staged_h2h=%zu retained_host=%zu completed=%llu\n",
                         (unsigned long long)token, ik, npw, bands, map_bytes, weight_bytes,
                         size_t(npw)*size_t(bands)*2*sizeof(double), owned.h2h_bytes,
                         c.band_staging_bytes, (unsigned long long)state.completed);
        } catch (...) {
            poison_band_cache(c);
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ step_return token=%llu ik=%d status=fatal\n",
                             (unsigned long long)token, ik);
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        band_error(e.what());
    } catch (...) {
    }
    return band_error("resident step failed; no CPU fallback");
}

// End publishes once and fences once. An incomplete end is a controlled decline:
// the completed prefix is published and -1 asks Fortran to use stock QE for the
// missing/current and later k. A bad token also publishes/closes an active
// sequence rather than leaving device-owned rho stranded.
extern "C" int qe_dcu_band_rho_end(std::uint64_t token) noexcept
{
    try {
        Cache &c = pw_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return band_error("backend disabled after failure; do not end");
        auto &state = c.band_sequence;
        bool incomplete = false;
        if (!state.end(token, incomplete)) {
            if (state.active)
                return decline_band_sequence(c, "end token mismatch", token, state.next_ik);
            return -1;
        }
        const std::uint64_t completed = state.completed;
        size_t released_host = 0;
        try {
            CHECK(hipMemcpyAsync(const_cast<double *>(state.host_rho), c.band_rho, state.rho_bytes,
                                 hipMemcpyDeviceToHost, c.stream));
            CHECK(hipStreamSynchronize(c.stream));
            retire_band_slabs(c);
            released_host = release_band_staging(c);
        } catch (...) {
            poison_band_cache(c);
            if (band_rho_trace())
                std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ end token=%llu status=fatal completed=%llu\n",
                             (unsigned long long)token, (unsigned long long)completed);
            throw;
        }
        if (band_rho_trace())
            std::fprintf(stderr, "QE_DCU_BAND_RHO_SEQ end token=%llu status=%s completed=%llu "
                     "downloaded_rho=%zu fences=1 released_host=%zu\n", (unsigned long long)token,
                     incomplete ? "incomplete" : "complete", (unsigned long long)completed,
                     state.rho_bytes, released_host);
        return incomplete ? -1 : 0;
    } catch (const std::exception &e) {
        band_error(e.what());
    } catch (...) {
    }
    return band_error("resident end failed; no CPU fallback");
}
#endif // QE_DCU_BAND_RHO
