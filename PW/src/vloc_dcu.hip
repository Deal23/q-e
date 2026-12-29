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
#include <unordered_map>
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
    void *resident_rho = nullptr;
    size_t resident_capacity = 0, resident_bytes = 0;
    int resident_fields = 0;
    bool resident_active = false;
};
GridCache &grid_cache() { static GridCache gc; return gc; }

void run_grid(GridCache &gc, GridOp op, int nx, int ny, int nz, int n, size_t pitch,
              int npw, int bands, const int *indices, const void *psi, const void *other,
              double w, void *result, bool resident = false, int field_index = 0)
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
    Z *field = resident ? static_cast<Z *>(gc.resident_rho) + size_t(field_index)*n : pw + pw_elems;
    int *map = reinterpret_cast<int *>(resident ? reinterpret_cast<char *>(pw)+size_t(pw_elems)*sizeof(Z) : reinterpret_cast<char *>(field+n));
    CHECK(hipMemcpyAsync(map, indices, map_bytes, hipMemcpyHostToDevice, s));
    if (!resident) CHECK(hipMemcpyAsync(field, density ? result : other, field_bytes, hipMemcpyHostToDevice, s));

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
    if (density && !resident) CHECK(hipMemcpyAsync(result, field, field_bytes, hipMemcpyDeviceToHost, s));
    // Keep the per-step synchronization: QE reuses its pageable dpsi/evc arrays
    // immediately after return.  The resident saving is the dense rho traffic.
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
        GridCache &gc = grid_cache();
        Cache &c = gc.fft;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return grid_error(op, "backend disabled after failure; do not replay");
#if defined(QE_DCU_BAND_RHO)
        if (c.band_sequence.active) return grid_error(op, "resident band-rho sequence is active; do not overlap grid work");
        if (gc.resident_active && op != GridOp::drho) return grid_error(op, "resident drho sequence is active; do not overlap grid work");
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

#if defined(QE_DCU_LR_GRID)
__device__ __forceinline__ double sym_add(double a, double b) { return __dadd_rn(a, b); }
__device__ __forceinline__ double sym_mul(double a, double b) { return __dmul_rn(a, b); }
__device__ __forceinline__ double sym_div(double a, double b) { return __ddiv_rn(a, b); }
__device__ __forceinline__ Z sym_rmul(double a, Z b)
{
    Z r; r.x=sym_mul(a,b.x); r.y=sym_mul(a,b.y); return r;
}
__device__ __forceinline__ Z sym_cmul(Z a, Z b)
{
    Z r;
    r.x = sym_add(sym_mul(a.x,b.x), -sym_mul(a.y,b.y));
    r.y = sym_add(sym_mul(a.x,b.y), sym_mul(a.y,b.x));
    return r;
}
__device__ __forceinline__ Z sym_cadd(Z a, Z b)
{
    Z r;
    r.x = sym_add(a.x,b.x); r.y = sym_add(a.y,b.y);
    return r;
}

// One thread owns one active real-space point.  The source map is zero-based
// in the padded Fortran grid.  Phases are exactly one on this strict path.
__global__ void symmetrize_points(int nr1, int nr2, int nr3, int nr1x, int nr2x, int nr3x,
                                  int npert, int nsym, const int *map,
                                  const Z *dv, Z *out, const int *t_rev,
                                  const Z *upert)
{
    const int p = blockIdx.x*blockDim.x + threadIdx.x;
    const int npoints = nr1*nr2*nr3;
    if (p >= npoints) return;
    const int i = p % nr1;
    const int j = (p / nr1) % nr2;
    const int k = p / (nr1*nr2);
    const size_t dst = size_t(i) + size_t(nr1x)*j + size_t(nr1x)*nr2x*k;
    const size_t volume = size_t(nr1x)*nr2x*nr3x;
    for (int ip = 0; ip < npert; ++ip) {
        Z total{0.0,0.0};
        for (int isym = 0; isym < nsym; ++isym) {
            const size_t src = size_t(map[size_t(p) + size_t(npoints)*isym]);
            Z add{0.0,0.0};
            for (int jp = 0; jp < npert; ++jp) {
                const Z u = upert[size_t(jp) + size_t(npert)*ip + size_t(npert)*npert*isym];
                const Z term = sym_cmul(u, dv[src + volume*jp]);
                add = sym_cadd(add, term);
            }
            if (t_rev[isym]) { add.y = -add.y; }
            total = sym_cadd(total, add);
        }
        out[dst + volume*ip].x = sym_div(total.x, double(nsym));
        out[dst + volume*ip].y = sym_div(total.y, double(nsym));
    }
    return;
}

int sym_error(const char *why)
{
    std::fprintf(stderr, "qe_dcu_symdvscf: %s\n", why);
    return 1;
}

struct SymCache {
    int generation=-1;
    int nr1=0, nr2=0, nr3=0, nr1x=0, nr2x=0, nr3x=0, nsym=0, npert=0;
    size_t map_cap=0, tr_cap=0, u_cap=0;
    int *map=nullptr, *tr=nullptr;
    Z *u=nullptr;
};

struct SymWorkspace {
    size_t dv_cap=0, out_cap=0;
    Z *dv=nullptr, *out=nullptr;
};

int run_symdvscf(int generation, int nr1, int nr2, int nr3, int nr1x, int nr2x, int nr3x,
                 int npert, int nsym, const int *map, const void *dv,
                 void *out, const int *t_rev, const void *upert)
{
    if (generation < 0 || nr1 <= 0 || nr2 <= 0 || nr3 <= 0 || nr1x < nr1 || nr2x < nr2 || nr3x < nr3 ||
        npert <= 0 || npert > 8 || nsym <= 1 || !map || !dv || !out || !t_rev || !upert)
        return -1;
    const size_t npoints = size_t(nr1)*nr2*nr3;
    const size_t volume = size_t(nr1x)*nr2x*nr3x;
    const size_t field_n = volume*npert;
    const size_t map_n = npoints*nsym;
    const size_t u_n = size_t(npert)*npert*nsym;
    if (volume && field_n/volume != size_t(npert)) return -1;
    if (npoints && map_n/npoints != size_t(nsym)) return -1;
    const size_t field_b = field_n*sizeof(Z), map_b = map_n*sizeof(int);
    const size_t u_b = u_n*sizeof(Z), tr_b = size_t(nsym)*sizeof(int);
    if (overlaps(out, field_b, dv, field_b) || overlaps(out, field_b, map, map_b) ||
        overlaps(out, field_b, upert, u_b) || overlaps(out, field_b, t_rev, tr_b)) return -1;
    int devices = 0;
    const hipError_t count_rc = hipGetDeviceCount(&devices);
    if (count_rc == hipErrorNoDevice) return -1;
    CHECK(count_rc);
    if (devices != 1) return -1;
    CHECK(hipSetDevice(0));
    static SymCache caches[8];
    static int next_cache = 0;
    static SymWorkspace w;
    int index = -1;
    for (int i = 0; i < 8; ++i) {
        SymCache &candidate = caches[i];
        if (candidate.generation == generation && candidate.nr1 == nr1 && candidate.nr2 == nr2 &&
            candidate.nr3 == nr3 && candidate.nr1x == nr1x && candidate.nr2x == nr2x &&
            candidate.nr3x == nr3x && candidate.nsym == nsym && candidate.npert == npert) {
            index = i;
            break;
        }
    }
    const bool refresh = index < 0;
    if (refresh) {
        index = next_cache;
        next_cache = (next_cache + 1) % 8;
    }
    SymCache &c = caches[index];
    auto ensure_map = [&](auto *&p, size_t &cap, size_t bytes) {
        if (bytes > cap) {
            if (p) CHECK(hipFree(p));
            CHECK(hipMalloc(reinterpret_cast<void **>(&p),bytes));
            cap = bytes;
        }
    };
    ensure_map(c.map,c.map_cap,map_b); ensure_map(c.tr,c.tr_cap,tr_b);
    ensure_map(c.u,c.u_cap,u_b);
    ensure_map(w.dv,w.dv_cap,field_b); ensure_map(w.out,w.out_cap,field_b);
    if (refresh) {
        for (size_t p = 0; p < map_n; ++p)
            if (map[p] < 0 || size_t(map[p]) >= volume) return -1;
        c.generation=generation; c.nr1=nr1; c.nr2=nr2; c.nr3=nr3;
        c.nr1x=nr1x; c.nr2x=nr2x; c.nr3x=nr3x; c.nsym=nsym; c.npert=npert;
        CHECK(hipMemcpy(c.map,map,map_b,hipMemcpyHostToDevice));
    }
    // t_rev and upert are tiny and may change between perturbations even when
    // the spatial map is reused; always refresh them.
    CHECK(hipMemcpy(c.tr,t_rev,tr_b,hipMemcpyHostToDevice));
    CHECK(hipMemcpy(c.u,upert,u_b,hipMemcpyHostToDevice));
    CHECK(hipMemcpy(w.dv,dv,field_b,hipMemcpyHostToDevice));
    const unsigned blocks = unsigned((npoints + size_t(threads)-1)/size_t(threads));
    symmetrize_points<<<blocks,threads>>>(nr1,nr2,nr3,nr1x,nr2x,nr3x,npert,nsym,
                                          c.map,w.dv,w.out,c.tr,c.u);
    check(hipGetLastError(),"symdvscf launch");
    CHECK(hipMemcpy(out,w.out,field_b,hipMemcpyDeviceToHost));
    CHECK(hipDeviceSynchronize());
    if (std::getenv("QE_DCU_SYM_TRACE"))
        std::fprintf(stderr,"QE_DCU_SYM executed=symmetrize grid=%dx%dx%d npoints=%zu nsym=%d npert=%d uploaded_bytes=%zu downloaded_bytes=%zu device=0\n",
          nr1,nr2,nr3,npoints,nsym,npert,field_b+u_b+tr_b+(refresh?map_b:0),field_b);
    return 0;
}
#endif
} // namespace

extern "C" int qe_dcu_dpot_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dv, void *out) noexcept
{
    return grid_entry(GridOp::dpot, nx, ny, nz, lda, n, bands, map, psi, dv, 0.0, out);
}

extern "C" int qe_dcu_drho_begin(int nx, int ny, int nz, int fields, int zero, const void *rho) noexcept
{
    try {
        if (nx <= 0 || ny <= 0 || nz <= 0 || fields <= 0 || nx > INT_MAX/ny || nx*ny > INT_MAX/nz || !rho)
            return grid_error(GridOp::drho, "invalid resident drho begin");
        const int n = nx*ny*nz;
        const size_t bytes = size_t(n)*fields*sizeof(Z);
        GridCache &gc = grid_cache();
        Cache &c = gc.fft;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return grid_error(GridOp::drho, "backend disabled after fatal error");
        if (gc.resident_active) return grid_error(GridOp::drho, "resident drho already active");
        CHECK(hipSetDevice(0));
        if (!c.stream) CHECK(hipStreamCreateWithFlags(&c.stream, hipStreamNonBlocking));
        if (bytes > gc.resident_capacity) {
            if (gc.resident_rho) CHECK(hipFree(gc.resident_rho));
            CHECK(hipMalloc(&gc.resident_rho, bytes));
            gc.resident_capacity = bytes;
        }
        gc.resident_bytes = bytes;
        gc.resident_fields = fields;
        gc.resident_active = true;
        if (zero == 1) CHECK(hipMemsetAsync(gc.resident_rho, 0, bytes, c.stream));
        else CHECK(hipMemcpyAsync(gc.resident_rho, rho, bytes, hipMemcpyHostToDevice, c.stream));
        return 0;
    } catch (const std::exception &e) { grid_error(GridOp::drho, e.what()); }
      catch (...) { grid_error(GridOp::drho, "resident drho begin failed"); }
    return -1;
}

extern "C" int qe_dcu_drho_step(int nx, int ny, int nz, int lda, int npw, int bands,
                                const int *map, const void *psi, const void *dx, double w,
                                int field_index) noexcept
{
    if (nx <= 0 || ny <= 0 || nz <= 0 || npw <= 0 || lda < npw || bands <= 0 ||
        nx > INT_MAX/ny || nx*ny > INT_MAX/nz || field_index < 0 || !map || !psi || !dx)
        return grid_error(GridOp::drho, "invalid resident drho step");
    const int n = nx*ny*nz;
    if (npw > n) return grid_error(GridOp::drho, "PW count exceeds whole FFT box");
    const size_t pitch = size_t(lda)*sizeof(Z), band_bytes = pitch*bands;
    if (pitch && size_t(bands) > size_t(std::numeric_limits<std::ptrdiff_t>::max())/pitch)
        return grid_error(GridOp::drho, "host band array byte extent overflows");
    if (overlaps(psi, band_bytes, dx, band_bytes) || overlaps(psi, band_bytes, map, size_t(npw)*sizeof(int)) ||
        overlaps(dx, band_bytes, map, size_t(npw)*sizeof(int)))
        return grid_error(GridOp::drho, "resident drho inputs alias");
    try {
        GridCache &gc = grid_cache();
        Cache &c = gc.fft;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return grid_error(GridOp::drho, "backend disabled after fatal error");
        if (!gc.resident_active) return grid_error(GridOp::drho, "no active resident drho sequence");
        if (field_index >= gc.resident_fields) return grid_error(GridOp::drho, "resident drho field index outside range");
        if (const char *why = map_problem(n, npw, map, gc.seen)) return grid_error(GridOp::drho, why);
        try {
            run_grid(gc, GridOp::drho, nx, ny, nz, n, pitch, npw, bands, map, psi, dx, w, nullptr, true, field_index);
        } catch (...) {
            c.poisoned = true;
            if (c.stream) CHECK(hipStreamSynchronize(c.stream));
            throw;
        }
        return 0;
    } catch (const std::exception &e) { grid_error(GridOp::drho, e.what()); }
      catch (...) { grid_error(GridOp::drho, "resident drho step failed; no CPU replay"); }
    return -1;
}

extern "C" int qe_dcu_drho_end(void *rho) noexcept
{
    try {
        if (!rho) return grid_error(GridOp::drho, "null resident drho output");
        GridCache &gc = grid_cache();
        Cache &c = gc.fft;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return grid_error(GridOp::drho, "backend disabled after fatal error");
        if (!gc.resident_active) return grid_error(GridOp::drho, "no active resident drho sequence");
        const size_t bytes = gc.resident_bytes;
        // The active lease's last step established this exact shape.
        if (bytes != gc.resident_bytes) return grid_error(GridOp::drho, "resident drho shape changed");
        CHECK(hipMemcpyAsync(rho, gc.resident_rho, bytes, hipMemcpyDeviceToHost, c.stream));
        CHECK(hipStreamSynchronize(c.stream));
        gc.resident_active = false;
        return 0;
    } catch (const std::exception &e) { grid_error(GridOp::drho, e.what()); }
      catch (...) { grid_error(GridOp::drho, "resident drho end failed"); }
    return -1;
}

extern "C" int qe_dcu_drho_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dx, double w, void *drho) noexcept
{
    return grid_entry(GridOp::drho, nx, ny, nz, lda, n, bands, map, psi, dx, w, drho);
}

extern "C" int qe_dcu_symdvscf(int generation, int nr1, int nr2, int nr3, int nr1x, int nr2x, int nr3x,
                               int npert, int nsym, const int *map, const void *dv,
                               void *out, const int *t_rev, const void *upert) noexcept
{
    try {
        return run_symdvscf(generation,nr1,nr2,nr3,nr1x,nr2x,nr3x,npert,nsym,map,dv,out,t_rev,upert);
    } catch (const std::exception &e) {
        return sym_error(e.what());
    } catch (...) {
        return sym_error("operator failed; no CPU replay");
    }
}

__device__ __forceinline__ Z dvanqq_conj(Z a) { a.y = -a.y; return a; }

__global__ void dvanqq_int2(int ngm, int nat, const int *nb_list, const Z *qgm,
                            const Z *phase, const Z *sk, const double *g,
                            const double *xq, Z *z9a)
{
    const int na = blockIdx.x;
    const int il = blockIdx.y;
    const int nb = nb_list[il]-1;
    const int tid = threadIdx.x;
    Z acc[9]{};
    for (int ig = tid; ig < ngm; ig += blockDim.x) {
        const Z aq = sym_cmul(qgm[ig], phase[size_t(ig)+size_t(ngm)*nb]);
        const Z s = dvanqq_conj(sk[size_t(ig)+size_t(ngm)*na]);
        const double q0=g[size_t(3)*size_t(ig)]+xq[0], q1=g[size_t(3)*size_t(ig)+1]+xq[1], q2=g[size_t(3)*size_t(ig)+2]+xq[2];
        const Z t1=sym_rmul(q0,s), t2=sym_rmul(q1,s), t3=sym_rmul(q2,s);
        Z t[9];
        t[0]=t1; t[1]=t2; t[2]=t3;
        t[3]=sym_cmul(t1,Z{q0,0.0}); t[4]=sym_cmul(t1,Z{q1,0.0}); t[5]=sym_cmul(t1,Z{q2,0.0});
        t[6]=sym_cmul(t2,Z{q1,0.0}); t[7]=sym_cmul(t2,Z{q2,0.0}); t[8]=sym_cmul(t3,Z{q2,0.0});
        for (int k=0;k<9;++k) acc[k]=sym_cadd(acc[k],sym_cmul(aq,t[k]));
    }
    __shared__ Z sh[9][threads];
    for (int k=0;k<9;++k) sh[k][tid]=acc[k];
    __syncthreads();
    for (int stride=blockDim.x/2;stride>0;stride>>=1) {
        if (tid<stride) for (int k=0;k<9;++k) sh[k][tid]=sym_cadd(sh[k][tid],sh[k][tid+stride]);
        __syncthreads();
    }
    if (tid==0) for (int k=0;k<9;++k)
        z9a[size_t(k)+size_t(9)*na+size_t(9)*nat*il]=sh[k][0];
    return;
}

__global__ void dvanqq_int1(int ngm, int nat, const int *nb_list, const Z *qgm,
                            const Z *phase, const Z *veffg, Z *z9b)
{
    const int il=blockIdx.x;
    const int nb=nb_list[il]-1;
    const int tid=threadIdx.x;
    Z acc[9]{};
    for (int ig=tid;ig<ngm;ig+=blockDim.x) {
        const Z aq=sym_cmul(qgm[ig],phase[size_t(ig)+size_t(ngm)*nb]);
        for (int k=0;k<9;++k) acc[k]=sym_cadd(acc[k],sym_cmul(aq,veffg[size_t(k)+size_t(9)*ig]));
    }
    __shared__ Z sh[9][threads];
    for (int k=0;k<9;++k) sh[k][tid]=acc[k];
    __syncthreads();
    for (int stride=blockDim.x/2;stride>0;stride>>=1) {
        if (tid<stride) for (int k=0;k<9;++k) sh[k][tid]=sym_cadd(sh[k][tid],sh[k][tid+stride]);
        __syncthreads();
    }
    if (tid==0) for (int k=0;k<9;++k) z9b[size_t(k)+size_t(9)*il]=sh[k][0];
    return;
}

int dvanqq_error(const char *why);

// C70: immutable augmentation inputs are uploaded once per dvanqq invocation.
// Every projector pair is constructed and reduced on the device; only the
// small symmetric tensors return to the host.
struct DvanqqCache {
    int ngm=0, nat=0, npair=0, nterm=0, nr=0, ncol=0, ny=0;
    size_t qcap=0, acap=0, bcap=0;
    double omega=0.0, dq=0.0;
    double *qmod=nullptr, *ylm=nullptr, *rad=nullptr, *g=nullptr, *xq=nullptr;
    double *cr=nullptr, *ci=nullptr;
    int *rowptr=nullptr, *harm=nullptr, *col=nullptr;
    Z *phase=nullptr, *sk=nullptr, *veffg=nullptr, *q=nullptr, *a=nullptr, *b=nullptr;
    int *nb=nullptr;
};

template<class T>
void dvanqq_slot(T *&slot, size_t &, size_t need)
{
    static std::unordered_map<void *,size_t> caps;
    const size_t bytes = need*sizeof(T);
    const auto found = caps.find(static_cast<void *>(slot));
    if (found != caps.end() && found->second >= bytes) return;
    if (slot) { CHECK(hipFree(slot)); caps.erase(static_cast<void *>(slot)); }
    CHECK(hipMalloc(reinterpret_cast<void **>(&slot), bytes));
    caps[static_cast<void *>(slot)] = bytes;
}

__global__ void dvanqq_qtable(int ngm, int first, int count, int nr,
                              const double *qmod, const double *ylm, const double *rad,
                              const int *rowptr, const int *harm, const int *col,
                              const double *cr, const double *ci, double omega, double dqi,
                              Z *q)
{
    const int pair = first + int(blockIdx.y);
    const size_t begin = size_t(rowptr[pair]), end = size_t(rowptr[pair+1]);
    for (int ig = int(blockIdx.x)*blockDim.x + int(threadIdx.x); ig < ngm;
         ig += int(gridDim.x)*blockDim.x) {
#pragma clang fp contract(off)
        const double qm = qmod[ig]*dqi;
        const int iq = int(qm);
        const double px = qm-double(iq), ux = 1.0-px, vx = 2.0-px, wx = 3.0-px;
        const double uvx = ux*vx*(1.0/6.0), pwx = px*wx*0.5;
        const size_t i0 = size_t(iq), i1 = i0+1, i2 = i0+2, i3 = i0+3;
        Z sum{0.0,0.0};
        for (size_t term = begin; term < end; ++term) {
            const double *r = rad + size_t(col[term])*nr;
            const double work = (r[i0]*uvx*wx + r[i1]*pwx*vx - r[i2]*pwx*ux +
                                 r[i3]*px*uvx) / omega;
            const double y = ylm[size_t(ig)+size_t(ngm)*harm[term]];
            sum.x += cr[term]*y*work;
            sum.y += ci[term]*y*work;
        }
        q[size_t(pair-first)*ngm+ig] = sum;
    }
    return;
}

__global__ void dvanqq_int2_batch(int ngm, int nat, int ntb_nat, const int *nb_list,
                                  const Z *q, const Z *phase, const Z *sk,
                                  const double *g, const double *xq, Z *out)
{
    const int il = int(blockIdx.x), na = int(blockIdx.y), pair = int(blockIdx.z);
    const int tid = int(threadIdx.x);
    Z acc[9]{};
    for (int ig = tid; ig < ngm; ig += int(blockDim.x)) {
        const int nb = nb_list[il]-1;
        const Z aq = sym_cmul(q[size_t(pair)*ngm+ig], phase[size_t(ig)+size_t(ngm)*nb]);
        const Z s = dvanqq_conj(sk[size_t(ig)+size_t(ngm)*na]);
        const double q0=g[size_t(3)*size_t(ig)]+xq[0];
        const double q1=g[size_t(3)*size_t(ig)+1]+xq[1];
        const double q2=g[size_t(3)*size_t(ig)+2]+xq[2];
        const Z t1=sym_rmul(q0,s), t2=sym_rmul(q1,s), t3=sym_rmul(q2,s);
        Z t[9];
        t[0]=t1; t[1]=t2; t[2]=t3;
        t[3]=sym_cmul(t1,Z{q0,0.0}); t[4]=sym_cmul(t1,Z{q1,0.0}); t[5]=sym_cmul(t1,Z{q2,0.0});
        t[6]=sym_cmul(t2,Z{q1,0.0}); t[7]=sym_cmul(t2,Z{q2,0.0}); t[8]=sym_cmul(t3,Z{q2,0.0});
        for (int k=0;k<9;++k) acc[k]=sym_cadd(acc[k],sym_cmul(aq,t[k]));
    }
    __shared__ Z sh[9][threads];
    for (int k=0;k<9;++k) sh[k][tid]=acc[k];
    __syncthreads();
    for (int stride=blockDim.x/2;stride>0;stride>>=1) {
        if (tid<stride) for (int k=0;k<9;++k) sh[k][tid]=sym_cadd(sh[k][tid],sh[k][tid+stride]);
        __syncthreads();
    }
    if (tid==0) {
        const size_t dst = ((size_t(pair)*ntb_nat+il)*nat+na)*9;
        for (int k=0;k<9;++k) out[dst+k]=sh[k][0];
    }
    return;
}

__global__ void dvanqq_int1_batch(int ngm, int ntb_nat, const int *nb_list,
                                  const Z *q, const Z *phase, const Z *veffg, Z *out)
{
    const int il=int(blockIdx.x), pair=int(blockIdx.y), tid=int(threadIdx.x);
    const int nb=nb_list[il]-1;
    Z acc[9]{};
    for (int ig=tid;ig<ngm;ig+=int(blockDim.x)) {
        const Z aq=sym_cmul(q[size_t(pair)*ngm+ig],phase[size_t(ig)+size_t(ngm)*nb]);
        for (int k=0;k<9;++k) acc[k]=sym_cadd(acc[k],sym_cmul(aq,veffg[size_t(k)+size_t(9)*ig]));
    }
    __shared__ Z sh[9][threads];
    for (int k=0;k<9;++k) sh[k][tid]=acc[k];
    __syncthreads();
    for (int stride=blockDim.x/2;stride>0;stride>>=1) {
        if (tid<stride) for (int k=0;k<9;++k) sh[k][tid]=sym_cadd(sh[k][tid],sh[k][tid+stride]);
        __syncthreads();
    }
    if (tid==0) {
        const size_t dst = size_t(pair)*ntb_nat*9 + size_t(il)*9;
        for (int k=0;k<9;++k) out[dst+k]=sh[k][0];
    }
    return;
}

int run_dvanqq_batch(int ngm, int nat, int npair, int nterm, int nr, int ncol, int ny,
                     int first, int count, int ntb_nat, int refresh, double omega, double dq,
                     const void *qmod, const void *ylm, const void *rad,
                     const void *rowptr, const void *harm, const void *col,
                     const void *cr, const void *ci, const int *nb_list,
                     const void *phase, const void *sk, const void *veffg,
                     const void *g, const void *xq, void *z9a, void *z9b)
{
    if (ngm<=0 || nat<=0 || npair<=0 || nterm<=0 || nr<4 || ncol<=0 || ny<=0 ||
        first<0 || count<=0 || first>npair-count || ntb_nat<=0 ||
        !qmod || !ylm || !rad || !rowptr || !harm || !col || !cr || !ci || !nb_list ||
        !phase || !sk || !veffg || !g || !xq || !z9a || !z9b) return -1;
    const int *rp = static_cast<const int *>(rowptr);
    const int *hm = static_cast<const int *>(harm);
    const int *cl = static_cast<const int *>(col);
    if (rp[0]!=0 || rp[npair]!=nterm) return -1;
    for (int p=0;p<npair;++p) if (rp[p+1]<rp[p] || rp[p+1]>nterm) return -1;
    for (int t=0;t<nterm;++t) if (hm[t]<0 || hm[t]>=ny || cl[t]<0 || cl[t]>=ncol) return -1;
    for (int i=0;i<ntb_nat;++i) if (nb_list[i]<1 || nb_list[i]>nat) return -1;
    int devices=0;
    const hipError_t count_rc=hipGetDeviceCount(&devices);
    if (count_rc==hipErrorNoDevice) return -1;
    CHECK(count_rc);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    static DvanqqCache c;
    if (refresh || c.ngm!=ngm || c.nat!=nat || c.npair!=npair || c.nterm!=nterm ||
        c.nr!=nr || c.ncol!=ncol || c.ny!=ny) {
        c.ngm=ngm; c.nat=nat; c.npair=npair; c.nterm=nterm; c.nr=nr; c.ncol=ncol; c.ny=ny;
        c.omega=omega; c.dq=dq;
        dvanqq_slot(c.qmod,c.qcap,size_t(ngm)); dvanqq_slot(c.ylm,c.qcap,size_t(ngm)*ny);
        dvanqq_slot(c.rad,c.qcap,size_t(nr)*ncol); dvanqq_slot(c.g,c.qcap,size_t(3)*ngm);
        dvanqq_slot(c.xq,c.qcap,3); dvanqq_slot(c.rowptr,c.qcap,size_t(npair)+1);
        dvanqq_slot(c.harm,c.qcap,nterm); dvanqq_slot(c.col,c.qcap,nterm);
        dvanqq_slot(c.cr,c.qcap,nterm); dvanqq_slot(c.ci,c.qcap,nterm);
        dvanqq_slot(c.phase,c.qcap,size_t(ngm)*nat); dvanqq_slot(c.sk,c.qcap,size_t(ngm)*nat);
        dvanqq_slot(c.veffg,c.qcap,size_t(9)*ngm);
        CHECK(hipMemcpy(c.qmod,qmod,size_t(ngm)*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.ylm,ylm,size_t(ngm)*ny*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.rad,rad,size_t(nr)*ncol*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.rowptr,rowptr,(size_t(npair)+1)*sizeof(int),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.harm,harm,size_t(nterm)*sizeof(int),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.col,col,size_t(nterm)*sizeof(int),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.cr,cr,size_t(nterm)*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.ci,ci,size_t(nterm)*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.phase,phase,size_t(ngm)*nat*sizeof(Z),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.sk,sk,size_t(ngm)*nat*sizeof(Z),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.veffg,veffg,size_t(9)*ngm*sizeof(Z),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.g,g,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipMemcpy(c.xq,xq,3*sizeof(double),hipMemcpyHostToDevice));
    }
    dvanqq_slot(c.nb,c.bcap,ntb_nat);
    CHECK(hipMemcpy(c.nb,nb_list,size_t(ntb_nat)*sizeof(int),hipMemcpyHostToDevice));
    dvanqq_slot(c.q,c.qcap,size_t(count)*ngm);
    dvanqq_slot(c.a,c.acap,size_t(count)*ntb_nat*nat*9);
    dvanqq_slot(c.b,c.bcap,size_t(count)*ntb_nat*9);
    const size_t blocks=(size_t(ngm)+threads-1)/threads;
    dim3 qgrid{unsigned(blocks),unsigned(count)};
    dvanqq_qtable<<<qgrid,threads>>>(ngm,first,count,nr,c.qmod,c.ylm,c.rad,c.rowptr,c.harm,c.col,
        c.cr,c.ci,omega,1.0/dq,c.q);
    check(hipGetLastError(),"dvanqq qtable launch");
    dim3 grid2(ntb_nat,nat,count);
    dvanqq_int2_batch<<<grid2,threads>>>(ngm,nat,ntb_nat,c.nb,c.q,c.phase,c.sk,c.g,c.xq,c.a);
    check(hipGetLastError(),"dvanqq int2 batch launch");
    dim3 grid1(ntb_nat,count);
    dvanqq_int1_batch<<<grid1,threads>>>(ngm,ntb_nat,c.nb,c.q,c.phase,c.veffg,c.b);
    check(hipGetLastError(),"dvanqq int1 batch launch");
    CHECK(hipMemcpy(z9a,c.a,size_t(count)*ntb_nat*nat*9*sizeof(Z),hipMemcpyDeviceToHost));
    CHECK(hipMemcpy(z9b,c.b,size_t(count)*ntb_nat*9*sizeof(Z),hipMemcpyDeviceToHost));
    CHECK(hipDeviceSynchronize());
    if (std::getenv("QE_DCU_DVANQQ_TRACE"))
        std::fprintf(stderr,"QE_DCU_DVANQQ executed=batch ngm=%d nat=%d npair=%d first=%d count=%d ntb_nat=%d refresh=%d device=0\n",
          ngm,nat,npair,first,count,ntb_nat,refresh);
    return 0;
}

extern "C" int qe_dcu_dvanqq_batch(int ngm, int nat, int npair, int nterm, int nr, int ncol, int ny,
                                   int first, int count, int ntb_nat, int refresh,
                                   double omega, double dq, const void *qmod, const void *ylm,
                                   const void *rad, const void *rowptr, const void *harm,
                                   const void *col, const void *cr, const void *ci,
                                   const int *nb_list, const void *phase, const void *sk,
                                   const void *veffg, const void *g, const void *xq,
                                   void *z9a, void *z9b) noexcept
{
    try {
        return run_dvanqq_batch(ngm,nat,npair,nterm,nr,ncol,ny,first,count,ntb_nat,refresh,
                                omega,dq,qmod,ylm,rad,rowptr,harm,col,cr,ci,nb_list,phase,sk,
                                veffg,g,xq,z9a,z9b);
    } catch (const std::exception &e) {
        return dvanqq_error(e.what());
    } catch (...) {
        return dvanqq_error("batch operator failed; no CPU replay");
    }
}

struct NewdqCache {
    int generation=-1, ngm=0, nat=0, nentries=0;
    size_t qcap=0, scap=0, omcap=0, qpgcap=0;
    Z *qgm=nullptr, *sk=nullptr, *out=nullptr;
    double *qpg=nullptr;
    int *nt_map=nullptr, *ijh_map=nullptr, *ityp=nullptr;
    int pulay_generation=-1;
};

NewdqCache &newdq_state()
{
    static NewdqCache c;
    return c;
}

bool ensure_newdq_geometry(int generation, int ngm, int nat, int nentries,
                           const int *ityp, const int *nt_map, const int *ijh_map,
                           const void *qgm, const void *sk)
{
    NewdqCache &c=newdq_state();
    if (c.generation==generation && c.ngm==ngm && c.nat==nat && c.nentries==nentries) return false;
    c.generation=generation; c.ngm=ngm; c.nat=nat; c.nentries=nentries;
    dvanqq_slot(c.qgm,c.qcap,size_t(ngm)*nentries);
    dvanqq_slot(c.sk,c.scap,size_t(ngm)*nat);
    dvanqq_slot(c.nt_map,c.scap,nentries);
    dvanqq_slot(c.ijh_map,c.scap,nentries);
    dvanqq_slot(c.ityp,c.scap,nat);
    CHECK(hipMemcpy(c.qgm,qgm,size_t(ngm)*nentries*sizeof(Z),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(c.sk,sk,size_t(ngm)*nat*sizeof(Z),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(c.nt_map,nt_map,size_t(nentries)*sizeof(int),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(c.ijh_map,ijh_map,size_t(nentries)*sizeof(int),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(c.ityp,ityp,size_t(nat)*sizeof(int),hipMemcpyHostToDevice));
    CHECK(hipDeviceSynchronize());
    return true;
}

bool ensure_pulay_geometry(int generation, int ngm, int nat, int nentries,
                           const int *ityp, const int *nt_map, const int *ijh_map,
                           const void *qpg, const void *qgm, const void *sk)
{
    NewdqCache &c=newdq_state();
    ensure_newdq_geometry(generation,ngm,nat,nentries,ityp,nt_map,ijh_map,qgm,sk);
    if (c.pulay_generation!=generation) {
        dvanqq_slot(c.qpg,c.qpgcap,size_t(3)*ngm);
        CHECK(hipMemcpy(c.qpg,qpg,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice));
        CHECK(hipDeviceSynchronize());
        c.pulay_generation=generation;
    }
    return true;
}

__global__ void newdq_reduce(int ngm, int nat, int nentries, int npert, int nspin,
                             const int *nt_map, const int *ityp, const Z *qgm,
                             const Z *sk, const Z *aux, double omega, Z *out)
{
    const int entry=int(blockIdx.x), atom=int(blockIdx.y), combo=int(blockIdx.z);
    const int pert=combo/nspin, is=combo%nspin;
    const size_t dst=size_t(entry)+size_t(nentries)*(size_t(atom)+size_t(nat)*combo);
    if (nt_map[entry] != ityp[atom]) { out[dst]=Z{0.0,0.0}; return; }
    Z acc{0.0,0.0};
    for (int ig=int(threadIdx.x);ig<ngm;ig+=int(blockDim.x)) {
        const Z q=qgm[size_t(ig)+size_t(ngm)*entry];
        const Z s=sk[size_t(ig)+size_t(ngm)*atom];
        const Z qs=sym_cmul(q,s);
        const Z v=aux[size_t(ig)+size_t(ngm)*(is+size_t(nspin)*pert)];
        acc=sym_cadd(acc,sym_cmul(dvanqq_conj(qs),v));
    }
    __shared__ Z sh[threads];
    sh[threadIdx.x]=acc;
    __syncthreads();
    for (int stride=blockDim.x/2;stride>0;stride>>=1) {
        if (int(threadIdx.x)<stride) sh[threadIdx.x]=sym_cadd(sh[threadIdx.x],sh[threadIdx.x+stride]);
        __syncthreads();
    }
    if (threadIdx.x==0) out[dst]=sym_rmul(omega,sh[0]);
    return;
}

int run_newdq(int generation, int ngm, int nat, int nentries, int npert, int nspin,
              const int *ityp, const int *nt_map, const int *ijh_map, const void *qgm, const void *sk,
              const void *aux, double omega, void *out)
{
    if (generation<0 || ngm<=0 || nat<=0 || nentries<=0 || npert<=0 || nspin<=0 ||
        !ityp || !nt_map || !ijh_map || !qgm || !sk || !aux || !out) return -1;
    int devices=0;
    const hipError_t count_rc=hipGetDeviceCount(&devices);
    if (count_rc==hipErrorNoDevice) return -1;
    CHECK(count_rc);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    NewdqCache &c=newdq_state();
    ensure_newdq_geometry(generation,ngm,nat,nentries,ityp,nt_map,ijh_map,qgm,sk);
    dvanqq_slot(c.out,c.omcap,size_t(nentries)*nat*npert*nspin);
    const size_t aux_bytes=size_t(ngm)*nspin*npert*sizeof(Z);
    Z *d_aux=nullptr;
    CHECK(hipMalloc(reinterpret_cast<void **>(&d_aux),aux_bytes));
    CHECK(hipMemcpy(d_aux,aux,aux_bytes,hipMemcpyHostToDevice));
    dim3 grid(nentries,nat,npert*nspin);
    newdq_reduce<<<grid,threads>>>(ngm,nat,nentries,npert,nspin,c.nt_map,c.ityp,c.qgm,c.sk,d_aux,omega,c.out);
    check(hipGetLastError(),"newdq reduction launch");
    CHECK(hipMemcpy(out,c.out,size_t(nentries)*nat*npert*nspin*sizeof(Z),hipMemcpyDeviceToHost));
    CHECK(hipDeviceSynchronize());
    CHECK(hipFree(d_aux));
    if (std::getenv("QE_DCU_NEWDQ_TRACE"))
        std::fprintf(stderr,"QE_DCU_NEWDQ executed=batched ngm=%d nat=%d entries=%d npert=%d nspin=%d generation=%d device=0\n",
          ngm,nat,nentries,npert,nspin,generation);
    return 0;
}

extern "C" int qe_dcu_newdq(int generation, int ngm, int nat, int nentries, int npert, int nspin,
                            const int *ityp, const int *nt_map, const int *ijh_map, const void *qgm,
                            const void *sk, const void *aux, double omega, void *out) noexcept
{
    try {
        return run_newdq(generation,ngm,nat,nentries,npert,nspin,ityp,nt_map,ijh_map,qgm,sk,aux,omega,out);
    } catch (const std::exception &e) {
        std::fprintf(stderr,"qe_dcu_newdq: %s\n",e.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr,"qe_dcu_newdq: operator failed; no CPU replay\n");
        return 1;
    }
}

Cache &lr_fft_state();

struct LrAugCache {
    size_t bcap=0, mcap=0;
    Z *dbec=nullptr;
    int *map=nullptr;
};

__global__ void lr_aug_accum(int ngm, int nat, int nentries, int nij, int npert, int nspin,
                             const int *nt_map, const int *ijh_map, const int *ityp,
                             const Z *qgm, const Z *sk, const Z *dbec, Z *aux)
{
    const int combo=int(blockIdx.y);
    const int pert=combo/nspin, is=combo%nspin;
    const int ig=int(blockIdx.x)*blockDim.x+int(threadIdx.x);
    if (ig<ngm) {
        Z sum{0.0,0.0};
        for (int entry=0;entry<nentries;++entry) {
            const int nt=nt_map[entry];
            for (int atom=0;atom<nat;++atom) {
                if (ityp[atom]!=nt) continue;
                const size_t di=size_t(ijh_map[entry]-1)+size_t(nij)*(atom+size_t(nat)*(is+size_t(nspin)*pert));
                const Z q=sym_rmul(2.0,qgm[size_t(ig)+size_t(ngm)*entry]);
                const Z qs=sym_cmul(q,sk[size_t(ig)+size_t(ngm)*atom]);
                sum=sym_cadd(sum,sym_cmul(qs,dbec[di]));
            }
        }
        aux[size_t(ig)+size_t(ngm)*combo]=sum;
    }
    return;
}

__global__ void lr_aug_scatter(int ngm, int nnr, int tile, const int *map, const Z *aux, Z *grid)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(ngm)) {
        const int g=int(map[i])-1;
        for (int combo=0;combo<tile;++combo)
            grid[size_t(combo)*nnr+g]=aux[size_t(combo)*ngm+i];
    }
    return;
}

__global__ void lr_aug_add_density(int nnr, int tile, const Z *grid, Z *drho)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(nnr)*tile) drho[i]=sym_cadd(drho[i],grid[i]);
    return;
}

int run_lr_addusddens(int generation, int ngm, int nat, int nentries, int nij,
                      int npert, int nspin, int nnr, int nr1, int nr2, int nr3,
                      const int *ityp, const int *nt_map, const int *ijh_map,
                      const void *qgm, const void *sk, const void *dbecsum,
                      const int *map, void *drhop)
{
    if (generation<0 || ngm<=0 || nat<=0 || nentries<=0 || nij<=0 || npert<=0 || nspin<=0 ||
        nnr<=0 || nr1<=0 || nr2<=0 || nr3<=0 || !ityp || !nt_map || !ijh_map || !qgm || !sk ||
        !dbecsum || !map || !drhop) return -1;
    if (nr1>nnr/nr2 || nr1*nr2>nnr/nr3 || nr1*nr2*nr3!=nnr) return -1;
    const int tile=npert*nspin;
    if (tile>tile_limit) return -1;
    int devices=0;
    const hipError_t count_rc=hipGetDeviceCount(&devices);
    if (count_rc==hipErrorNoDevice) return -1;
    CHECK(count_rc);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    NewdqCache &g=newdq_state();
    ensure_newdq_geometry(generation,ngm,nat,nentries,ityp,nt_map,ijh_map,qgm,sk);
    static LrAugCache c;
    dvanqq_slot(c.dbec,c.bcap,size_t(nij)*nat*nspin*npert);
    dvanqq_slot(c.map,c.mcap,ngm);
    Cache &f=lr_fft_state();
    const size_t wave=size_t(ngm)*tile, real=size_t(nnr)*tile;
    const size_t bytes=(wave+2*real)*sizeof(Z);
    f.prepare(std::array<int,3>{nr3,nr2,nr1},nnr,tile,bytes,false);
    Z *aux=static_cast<Z *>(f.slab);
    Z *grid=aux+wave;
    Z *drho=grid+real;
    const hipStream_t s=f.stream;
    CHECK(hipMemcpyAsync(c.dbec,dbecsum,size_t(nij)*nat*nspin*npert*sizeof(Z),hipMemcpyHostToDevice,s));
    CHECK(hipMemcpyAsync(c.map,map,size_t(ngm)*sizeof(int),hipMemcpyHostToDevice,s));
    CHECK(hipMemcpyAsync(drho,drhop,real*sizeof(Z),hipMemcpyHostToDevice,s));
    const dim3 lg(unsigned((size_t(ngm)+threads-1)/threads),tile);
    lr_aug_accum<<<lg,threads,0,s>>>(ngm,nat,nentries,nij,npert,nspin,g.nt_map,g.ijh_map,g.ityp,g.qgm,g.sk,c.dbec,aux);
    check(hipGetLastError(),"lr augmentation accumulation launch");
    CHECK(hipMemsetAsync(grid,0,real*sizeof(Z),s));
    const dim3 sg(unsigned((size_t(ngm)+threads-1)/threads));
    lr_aug_scatter<<<sg,threads,0,s>>>(ngm,nnr,tile,c.map,aux,grid);
    check(hipGetLastError(),"lr augmentation scatter launch");
    CHECK(hipfftExecZ2Z(f.plan,grid,grid,HIPFFT_BACKWARD));
    const dim3 ag(unsigned((real+threads-1)/threads));
    lr_aug_add_density<<<ag,threads,0,s>>>(nnr,tile,grid,drho);
    check(hipGetLastError(),"lr augmentation density add launch");
    CHECK(hipMemcpyAsync(drhop,drho,real*sizeof(Z),hipMemcpyDeviceToHost,s));
    CHECK(hipStreamSynchronize(s));
    if (std::getenv("QE_DCU_LR_AUG_TRACE"))
        std::fprintf(stderr,"QE_DCU_LR_AUG executed=full ngm=%d nat=%d entries=%d nnr=%d npert=%d nspin=%d generation=%d device=0\n",
          ngm,nat,nentries,nnr,npert,nspin,generation);
    return 0;
}

extern "C" int qe_dcu_lr_addusddens(int generation, int ngm, int nat, int nentries, int nij,
                                    int npert, int nspin, int nnr, int nr1, int nr2, int nr3,
                                    const int *ityp, const int *nt_map, const int *ijh_map,
                                    const void *qgm, const void *sk, const void *dbecsum,
                                    const int *map, void *drhop) noexcept
{
    try {
        return run_lr_addusddens(generation,ngm,nat,nentries,nij,npert,nspin,nnr,nr1,nr2,nr3,
                                 ityp,nt_map,ijh_map,qgm,sk,dbecsum,map,drhop);
    } catch (const std::exception &e) {
        std::fprintf(stderr,"qe_dcu_lr_addusddens: %s\n",e.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr,"qe_dcu_lr_addusddens: operator failed; no CPU replay\n");
        return 1;
    }
}

Cache &lr_fft_state()
{
    static Cache c;
    return c;
}

__device__ __forceinline__ Z dgrad_cadd(Z a, Z b) { return {a.x+b.x,a.y+b.y}; }
__device__ __forceinline__ Z dgrad_cmul(Z a, Z b)
{
    return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};
}
__device__ __forceinline__ Z dgrad_rmul(double a, Z b) { return {a*b.x,a*b.y}; }
__device__ __forceinline__ Z dgrad_conj(Z a) { a.y=-a.y; return a; }

__global__ void dgrad_multiply(int ngm, int ipol, double invn, const int *map, const double *g,
                               const double *xq, const Z *in, Z *out)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(ngm)) {
        const int p=map[i]-1;
        out[p]=dgrad_rmul(invn,dgrad_cmul(Z{0.0,xq[ipol]+g[size_t(3)*i+ipol]},in[p]));
    }
    return;
}

__global__ void dgrad_conj(int ngm, const int *map, const int *nlm, Z *out)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(ngm)) out[nlm[i]-1]=dgrad_conj(out[map[i]-1]);
    return;
}

__global__ void dgrad_response(int nnr, double tpiba, const double *rho, const double *grho,
                               const double *rr, const double *sr, const double *ss,
                               const double *s, const Z *drho, Z *dv, const Z *grad, Z *h)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=size_t(nnr)) return;
    const Z r=drho[i];
    const Z g0=dgrad_rmul(tpiba,grad[size_t(nnr)+i]), g1=dgrad_rmul(tpiba,grad[size_t(2)*nnr+i]), g2=dgrad_rmul(tpiba,grad[size_t(3)*nnr+i]);
    const double grho2=grho[size_t(3)*i]*grho[size_t(3)*i]+grho[size_t(3)*i+1]*grho[size_t(3)*i+1]+grho[size_t(3)*i+2]*grho[size_t(3)*i+2];
    Z s1{0.0,0.0};
    Z hh[3]={{0.0,0.0},{0.0,0.0},{0.0,0.0}};
    Z v=dv[i];
    if (fabs(rho[i])>1.0e-6 && grho2>1.0e-10) {
        s1=dgrad_cadd(dgrad_cadd(dgrad_rmul(grho[size_t(3)*i],g0),dgrad_rmul(grho[size_t(3)*i+1],g1)),
                      dgrad_rmul(grho[size_t(3)*i+2],g2));
        v=dgrad_cadd(dgrad_cadd(v,dgrad_rmul(rr[i],r)),dgrad_rmul(sr[i],s1));
        const Z a=dgrad_cadd(dgrad_rmul(sr[i],r),dgrad_rmul(ss[i],s1));
        hh[0]=dgrad_cadd(dgrad_rmul(grho[size_t(3)*i],a),dgrad_rmul(s[i],g0));
        hh[1]=dgrad_cadd(dgrad_rmul(grho[size_t(3)*i+1],a),dgrad_rmul(s[i],g1));
        hh[2]=dgrad_cadd(dgrad_rmul(grho[size_t(3)*i+2],a),dgrad_rmul(s[i],g2));
    }
    dv[i]=v;
    h[i]=hh[0]; h[size_t(nnr)+i]=hh[1]; h[size_t(2)*nnr+i]=hh[2];
    return;
}

__global__ void dgrad_diverge(int ngm, int nnr, double invn, const int *map, const double *g,
                              const double *xq, const Z *h, Z *out)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=size_t(ngm)) return;
    const int p=map[i]-1;
    Z sum{0.0,0.0};
    for (int ipol=0;ipol<3;++ipol)
        sum=dgrad_cadd(sum,dgrad_cmul(Z{0.0,xq[ipol]+g[size_t(3)*i+ipol]},h[size_t(ipol)*nnr+p]));
    out[p]=dgrad_rmul(invn,sum);
    return;
}

__global__ void dgrad_conj_one(int ngm, const int *map, const int *nlm, Z *out)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(ngm)) out[nlm[i]-1]=dgrad_conj(out[map[i]-1]);
    return;
}

__global__ void dgrad_subtract(int nnr, double tpiba, const Z *h, Z *dv)
{
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<size_t(nnr)) {
        const Z d=dgrad_rmul(tpiba,h[size_t(3)*nnr+i]);
        dv[i]={dv[i].x-d.x,dv[i].y-d.y};
    }
    return;
}

struct DgradCache {
    size_t rcap=0, gcap=0, tcap=0, xcap=0, mcap=0, zcap=0;
    double *rho=nullptr, *grho=nullptr, *tensors=nullptr, *g=nullptr, *xq=nullptr;
    int *map=nullptr, *nlm=nullptr;
    Z *drho=nullptr, *dv=nullptr;
    int nr1=0,nr2=0,nr3=0,ngm=0,nnr=0,lgamma=-1;
    double tpiba=0.0, qx=0.0,qy=0.0,qz=0.0;
};

int run_dgradcorr(int nr1,int nr2,int nr3,int ngm,int nnr,int lgamma,double tpiba,
                  const double *rho,const double *grho,const double *rr,const double *sr,
                  const double *ss,const double *s,const double *g,const double *xq,
                  const int *map,const int *nlm,const void *drho_host,void *dv_host)
{
    if (nr1<=0||nr2<=0||nr3<=0||ngm<=0||nnr<=0||nr1>nnr/nr2||nr1*nr2>nnr/nr3||nr1*nr2*nr3!=nnr||
        !rho||!grho||!rr||!sr||!ss||!s||!g||!xq||!map||!drho_host||!dv_host||
        (lgamma&&!nlm)||!std::isfinite(tpiba)) return -1;
    int devices=0;
    const hipError_t count_rc=hipGetDeviceCount(&devices);
    if (count_rc==hipErrorNoDevice) return -1;
    CHECK(count_rc);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    for (int i=0;i<ngm;++i) if (map[i]<1||map[i]>nnr||(lgamma&&(nlm[i]<1||nlm[i]>nnr))) return -1;
    Cache &f=lr_fft_state();
    f.prepare(std::array<int,3>{nr3,nr2,nr1},nnr,4,size_t(8)*nnr*sizeof(Z),false);
    static DgradCache c;
    auto slot=[&](auto *&p,size_t &cap,size_t n){ dvanqq_slot(p,cap,n); };
    slot(c.rho,c.rcap,size_t(nnr)); slot(c.grho,c.gcap,size_t(3)*nnr);
    slot(c.tensors,c.tcap,size_t(4)*nnr); slot(c.g,c.gcap,size_t(3)*ngm);
    slot(c.xq,c.xcap,3); slot(c.map,c.mcap,size_t(ngm)); slot(c.nlm,c.mcap,size_t(ngm));
    slot(c.drho,c.zcap,size_t(nnr)); slot(c.dv,c.zcap,size_t(nnr));
    const bool refresh=c.nr1!=nr1||c.nr2!=nr2||c.nr3!=nr3||c.ngm!=ngm||c.nnr!=nnr||
                       c.lgamma!=lgamma||c.tpiba!=tpiba||c.qx!=xq[0]||c.qy!=xq[1]||c.qz!=xq[2];
    const hipStream_t stream=f.stream;
    if (refresh) {
        c.nr1=nr1;c.nr2=nr2;c.nr3=nr3;c.ngm=ngm;c.nnr=nnr;c.lgamma=lgamma;c.tpiba=tpiba;
        c.qx=xq[0];c.qy=xq[1];c.qz=xq[2];
        CHECK(hipMemcpyAsync(c.rho,rho,size_t(nnr)*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.grho,grho,size_t(3)*nnr*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.tensors,rr,size_t(nnr)*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.tensors+nnr,sr,size_t(nnr)*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.tensors+size_t(2)*nnr,ss,size_t(nnr)*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.tensors+size_t(3)*nnr,s,size_t(nnr)*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.g,g,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.xq,xq,3*sizeof(double),hipMemcpyHostToDevice,stream));
        CHECK(hipMemcpyAsync(c.map,map,size_t(ngm)*sizeof(int),hipMemcpyHostToDevice,stream));
        if (lgamma) CHECK(hipMemcpyAsync(c.nlm,nlm,size_t(ngm)*sizeof(int),hipMemcpyHostToDevice,stream));
    }
    CHECK(hipMemcpyAsync(c.drho,drho_host,size_t(nnr)*sizeof(Z),hipMemcpyHostToDevice,stream));
    CHECK(hipMemcpyAsync(c.dv,dv_host,size_t(nnr)*sizeof(Z),hipMemcpyHostToDevice,stream));
    Z *grad=static_cast<Z *>(f.slab), *h=grad+size_t(4)*nnr;
    CHECK(hipMemcpyAsync(grad,c.drho,size_t(nnr)*sizeof(Z),hipMemcpyDeviceToDevice,stream));
    CHECK(hipMemsetAsync(grad+nnr,0,size_t(3)*nnr*sizeof(Z),stream));
    CHECK(hipMemsetAsync(h+size_t(3)*nnr,0,size_t(nnr)*sizeof(Z),stream));
    CHECK(hipfftExecZ2Z(f.plan,grad,grad,HIPFFT_FORWARD));
    const dim3 grid(unsigned((size_t(ngm)+threads-1)/threads));
    for (int ipol=0;ipol<3;++ipol) {
        dgrad_multiply<<<grid,threads,0,stream>>>(ngm,ipol,1.0/nnr,c.map,c.g,c.xq,grad,grad+size_t(ipol+1)*nnr);
        check(hipGetLastError(),"dgrad multiply launch");
    }
    if (lgamma) for (int ipol=0;ipol<3;++ipol) {
        dgrad_conj<<<grid,threads,0,stream>>>(ngm,c.map,c.nlm,grad+size_t(ipol+1)*nnr);
        check(hipGetLastError(),"dgrad conjugate launch");
    }
    CHECK(hipfftExecZ2Z(f.plan,grad,grad,HIPFFT_BACKWARD));
    const dim3 rgrid(unsigned((size_t(nnr)+threads-1)/threads));
    dgrad_response<<<rgrid,threads,0,stream>>>(nnr,tpiba,c.rho,c.grho,c.tensors,c.tensors+nnr,
        c.tensors+size_t(2)*nnr,c.tensors+size_t(3)*nnr,c.drho,c.dv,grad,h);
    check(hipGetLastError(),"dgrad response launch");
    CHECK(hipfftExecZ2Z(f.plan,h,h,HIPFFT_FORWARD));
    dgrad_diverge<<<grid,threads,0,stream>>>(ngm,nnr,1.0/nnr,c.map,c.g,c.xq,h,h+size_t(3)*nnr);
    check(hipGetLastError(),"dgrad divergence launch");
    if (lgamma) {
        dgrad_conj_one<<<grid,threads,0,stream>>>(ngm,c.map,c.nlm,h+size_t(3)*nnr);
        check(hipGetLastError(),"dgrad divergence conjugate launch");
    }
    CHECK(hipfftExecZ2Z(f.plan,h,h,HIPFFT_BACKWARD));
    dgrad_subtract<<<rgrid,threads,0,stream>>>(nnr,tpiba,h,c.dv);
    check(hipGetLastError(),"dgrad subtract launch");
    CHECK(hipMemcpyAsync(dv_host,c.dv,size_t(nnr)*sizeof(Z),hipMemcpyDeviceToHost,stream));
    CHECK(hipStreamSynchronize(stream));
    if (std::getenv("QE_DCU_DGRAD_TRACE"))
        std::fprintf(stderr,"QE_DCU_DGRAD executed=single_spin_pbe ngm=%d nnr=%d lgamma=%d device=0\n",ngm,nnr,lgamma);
    return 0;
}

extern "C" int qe_dcu_dgradcorr(int nr1,int nr2,int nr3,int ngm,int nnr,int lgamma,double tpiba,
                                const double *rho,const double *grho,const double *rr,const double *sr,
                                const double *ss,const double *s,const double *g,const double *xq,
                                const int *map,const int *nlm,const void *drho,void *dv) noexcept
{
    try {
        return run_dgradcorr(nr1,nr2,nr3,ngm,nnr,lgamma,tpiba,rho,grho,rr,sr,ss,s,g,xq,map,nlm,drho,dv);
    } catch (const std::exception &e) {
        std::fprintf(stderr,"qe_dcu_dgradcorr: %s\n",e.what());
    } catch (...) {
    }
    return 1;
}

int dvanqq_error(const char *why)
{
    std::fprintf(stderr,"qe_dcu_dvanqq_pair: %s\n",why);
    return 1;
}

int run_dvanqq_pair(int ngm, int nat, int ntb_nat, const int *nb_list,
                    const void *qgm, const void *phase, const void *sk,
                    const void *veffg, const void *g, const void *xq,
                    void *z9a, void *z9b)
{
    if (ngm<=0 || nat<=0 || ntb_nat<=0 || !nb_list || !qgm || !phase || !sk ||
        !veffg || !g || !xq || !z9a || !z9b) return -1;
    for (int i=0;i<ntb_nat;++i) if (nb_list[i]<1 || nb_list[i]>nat) return -1;
    int devices=0;
    const hipError_t cr=hipGetDeviceCount(&devices);
    if (cr==hipErrorNoDevice) return -1;
    CHECK(cr);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    const size_t gn=size_t(ngm), pn=gn*nat, vn=size_t(9)*gn;
    const size_t qb=gn*sizeof(Z), pb=pn*sizeof(Z), vb=vn*sizeof(Z), gb=size_t(3)*gn*sizeof(double);
    const size_t nb=size_t(ntb_nat)*sizeof(int), ab=size_t(9)*nat*ntb_nat*sizeof(Z), bb=size_t(9)*ntb_nat*sizeof(Z);
    Z *d_q=nullptr,*d_p=nullptr,*d_s=nullptr,*d_v=nullptr,*d_a=nullptr,*d_b=nullptr;
    double *d_g=nullptr,*d_x=nullptr; int *d_nb=nullptr;
    CHECK(hipMalloc(&d_q,qb)); CHECK(hipMalloc(&d_p,pb)); CHECK(hipMalloc(&d_s,pb));
    CHECK(hipMalloc(&d_v,vb)); CHECK(hipMalloc(&d_g,gb)); CHECK(hipMalloc(&d_x,size_t(3)*sizeof(double)));
    CHECK(hipMalloc(&d_nb,nb)); CHECK(hipMalloc(&d_a,ab)); CHECK(hipMalloc(&d_b,bb));
    CHECK(hipMemcpy(d_q,qgm,qb,hipMemcpyHostToDevice)); CHECK(hipMemcpy(d_p,phase,pb,hipMemcpyHostToDevice));
    CHECK(hipMemcpy(d_s,sk,pb,hipMemcpyHostToDevice)); CHECK(hipMemcpy(d_v,veffg,vb,hipMemcpyHostToDevice));
    CHECK(hipMemcpy(d_g,g,gb,hipMemcpyHostToDevice)); CHECK(hipMemcpy(d_x,xq,size_t(3)*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(d_nb,nb_list,nb,hipMemcpyHostToDevice));
    const dim3 grid2(nat,ntb_nat);
    dvanqq_int2<<<grid2,threads>>>(ngm,nat,d_nb,d_q,d_p,d_s,d_g,d_x,d_a);
    check(hipGetLastError(),"dvanqq int2 launch");
    dvanqq_int1<<<ntb_nat,threads>>>(ngm,nat,d_nb,d_q,d_p,d_v,d_b);
    check(hipGetLastError(),"dvanqq int1 launch");
    CHECK(hipMemcpy(z9a,d_a,ab,hipMemcpyDeviceToHost)); CHECK(hipMemcpy(z9b,d_b,bb,hipMemcpyDeviceToHost));
    CHECK(hipDeviceSynchronize());
    CHECK(hipFree(d_q)); CHECK(hipFree(d_p)); CHECK(hipFree(d_s)); CHECK(hipFree(d_v));
    CHECK(hipFree(d_g)); CHECK(hipFree(d_x)); CHECK(hipFree(d_nb)); CHECK(hipFree(d_a)); CHECK(hipFree(d_b));
    if (std::getenv("QE_DCU_DVANQQ_TRACE"))
        std::fprintf(stderr,"QE_DCU_DVANQQ executed=pair ngm=%d nat=%d ntb_nat=%d uploaded_bytes=%zu downloaded_bytes=%zu device=0\n",
          ngm,nat,ntb_nat,qb+2*pb+vb+gb+nb+size_t(3)*sizeof(double),ab+bb);
    return 0;
}

extern "C" int qe_dcu_dvanqq_pair(int ngm, int nat, int ntb_nat, const int *nb_list,
                                  const void *qgm, const void *phase, const void *sk,
                                  const void *veffg, const void *g, const void *xq,
                                  void *z9a, void *z9b) noexcept
{
    try {
        return run_dvanqq_pair(ngm,nat,ntb_nat,nb_list,qgm,phase,sk,veffg,g,xq,z9a,z9b);
    } catch (const std::exception &e) {
        return dvanqq_error(e.what());
    } catch (...) {
        return dvanqq_error("operator failed; no CPU replay");
    }
}

struct DvlocallCache {
    size_t nl_cap=0, ityp_cap=0, active_cap=0, g_cap=0, xq_cap=0;
    size_t vlocq_cap=0, phase_cap=0, fact_cap=0, u_cap=0;
    int *nl=nullptr, *ityp=nullptr, *active=nullptr;
    double *g=nullptr, *xq=nullptr, *vlocq=nullptr;
    Z *phase=nullptr, *fact=nullptr, *u=nullptr;
    bool reported=false;
};
template<class T> void dvlocall_slot(T *&slot,size_t &capacity,size_t count)
{
    const size_t bytes=count*sizeof(T); if(bytes<=capacity) return;
    T *next=nullptr; CHECK(hipMalloc(reinterpret_cast<void **>(&next),bytes));
    if(slot) CHECK(hipFree(slot)); slot=next; capacity=bytes;
}
__global__ void dvlocall_generate(int nnr,int ngms,int ngm,int nat,int nmodes,int first_mode,int live,
                                  const int *nl,const int *ityp,const double *g,const double *xq,
                                  const double *vlocq,const Z *phase,const Z *fact,const Z *u,
                                  const int *active,Z *grid)
{
    const int lane=int(blockIdx.y); if(lane>=live) return;
    const int mode=first_mode+lane; Z *dst=grid+size_t(lane)*nnr;
    for(int ig=int(blockIdx.x)*int(blockDim.x)+int(threadIdx.x);ig<ngms;
        ig+=int(blockDim.x)*int(gridDim.x)) {
        Z sum{0.0,0.0};
        for(int na=0;na<nat;++na) {
            if(!active[size_t(na)+size_t(nat)*mode]) continue;
            const int mu=3*na,nt=ityp[na]-1;
            const Z u1=u[size_t(mode)*nmodes+mu],u2=u[size_t(mode)*nmodes+mu+1],u3=u[size_t(mode)*nmodes+mu+2];
            const Z gu0=sym_cadd(sym_cadd(sym_rmul(xq[0],u1),sym_rmul(xq[1],u2)),sym_rmul(xq[2],u3));
            Z gu=sym_cadd(gu0,sym_rmul(g[size_t(3)*ig],u1));
            gu=sym_cadd(gu,sym_rmul(g[size_t(3)*ig+1],u2));
            gu=sym_cadd(gu,sym_rmul(g[size_t(3)*ig+2],u3));
            const Z gtau=phase[size_t(ig)+size_t(ngms)*na];
            const Z vl{vlocq[size_t(ig)+size_t(ngm)*nt],0.0};
            sum=sym_cadd(sum,sym_cmul(sym_cmul(sym_cmul(vl,gu),fact[na]),gtau));
        }
        dst[nl[ig]-1]=sum;
    }
    return;
}
int dvlocall_error(const char *why){std::fprintf(stderr,"qe_dcu_dvlocall_batch: %s\n",why);return 1;}
int run_dvlocall_batch(int nr1,int nr2,int nr3,int nnr,int ngms,int ngm,int nat,int ntyp,int nmodes,
                       const int *nl,const int *ityp,const double *g,const double *xq,
                       const double *vlocq_host,const Z *phase_host,const Z *fact,
                       const Z *u,const int *active,Z *out)
{
    if(nr1<=0||nr2<=0||nr3<=0||nnr<=0||ngm<=0||ngm>nnr||nat<=0||nat>INT_MAX/3||ntyp<=0||
       nmodes!=3*nat||ngms<1||ngms>ngm||nr1>INT_MAX/nr2||nr1*nr2>INT_MAX/nr3||nr1*nr2*nr3!=nnr||
       !nl||!ityp||!g||!xq||!vlocq_host||!phase_host||!fact||!u||!active||!out)
        return dvlocall_error("invalid dimensions or null host array");
    const size_t mode_count=size_t(nmodes),out_count=size_t(nnr)*mode_count;
    if(out_count>std::numeric_limits<size_t>::max()/sizeof(Z)||mode_count>std::numeric_limits<size_t>::max()/mode_count/sizeof(Z)||
       size_t(nat)>std::numeric_limits<size_t>::max()/size_t(ngms)/sizeof(Z)||
       size_t(ngm)>std::numeric_limits<size_t>::max()/size_t(ntyp)/sizeof(double))
        return dvlocall_error("array extent overflows");
    const size_t out_bytes=out_count*sizeof(Z),u_bytes=mode_count*mode_count*sizeof(Z),phase_bytes=size_t(ngms)*nat*sizeof(Z);
    if(overlaps(out,out_bytes,u,u_bytes)||overlaps(out,out_bytes,phase_host,phase_bytes)||overlaps(out,out_bytes,nl,size_t(ngm)*sizeof(int)))
        return dvlocall_error("output aliases input");
    for(int ig=0;ig<ngms;++ig) if(nl[ig]<1||nl[ig]>nnr) return dvlocall_error("FFT index out of range");
    static std::vector<std::uint64_t> seen;
    if(const char *why=map_problem(nnr,ngms,nl,seen)) return dvlocall_error(why);
    for(int na=0;na<nat;++na) {
        if(ityp[na]<1||ityp[na]>ntyp) return dvlocall_error("atom type out of range");
        for(int mode=0;mode<nmodes;++mode) {
            const int flag=active[size_t(na)+size_t(nat)*mode];
            if(flag!=0&&flag!=1) return dvlocall_error("invalid displacement gate");
        }
    }
    int devices=0; const hipError_t count_rc=hipGetDeviceCount(&devices);
    if(count_rc==hipErrorNoDevice) return -1; CHECK(count_rc); if(devices!=1) return -1; CHECK(hipSetDevice(0));
    Cache &f=lr_fft_state(); std::lock_guard<std::mutex> lock(f.mutex);
    if(f.poisoned) return dvlocall_error("backend disabled after failure; do not replay");
#ifdef QE_DCU_BAND_RHO
    if(f.band_sequence.active) return dvlocall_error("resident band-rho sequence is active");
#endif
    static DvlocallCache c;
    dvlocall_slot(c.nl,c.nl_cap,size_t(ngms)); dvlocall_slot(c.ityp,c.ityp_cap,size_t(nat));
    dvlocall_slot(c.g,c.g_cap,size_t(3)*ngm); dvlocall_slot(c.xq,c.xq_cap,3);
    dvlocall_slot(c.vlocq,c.vlocq_cap,size_t(ngm)*ntyp); dvlocall_slot(c.phase,c.phase_cap,size_t(ngms)*nat);
    dvlocall_slot(c.fact,c.fact_cap,size_t(nat)); dvlocall_slot(c.u,c.u_cap,mode_count*mode_count);
    dvlocall_slot(c.active,c.active_cap,size_t(nat)*nmodes);
    const int mode_tile=std::min({nmodes,tile_limit,std::max(1,int((32u<<20)/(size_t(nnr)*sizeof(Z))))});
    f.prepare({nr3,nr2,nr1},nnr,mode_tile,size_t(mode_tile)*nnr*sizeof(Z),false);
    const hipStream_t s=f.stream; Z *grid=static_cast<Z *>(f.slab); int tiles=0;
    try {
        CHECK(hipMemcpyAsync(c.nl,nl,size_t(ngms)*sizeof(int),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.ityp,ityp,size_t(nat)*sizeof(int),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.g,g,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.xq,xq,3*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.vlocq,vlocq_host,size_t(ngm)*ntyp*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.phase,phase_host,phase_bytes,hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.fact,fact,size_t(nat)*sizeof(Z),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.u,u,u_bytes,hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.active,active,size_t(nat)*nmodes*sizeof(int),hipMemcpyHostToDevice,s));
        const dim3 pg(unsigned((size_t(ngms)+threads-1)/threads),unsigned(mode_tile));
        for(int fm=0;fm<nmodes;fm+=mode_tile) {
            const int lm=std::min(mode_tile,nmodes-fm);
            CHECK(hipMemsetAsync(grid,0,size_t(mode_tile)*nnr*sizeof(Z),s));
            dvlocall_generate<<<pg,threads,0,s>>>(nnr,ngms,ngm,nat,nmodes,fm,lm,c.nl,c.ityp,c.g,c.xq,
                                                   c.vlocq,c.phase,c.fact,c.u,c.active,grid);
            check(hipGetLastError(),"dvlocall generate launch");
            CHECK(hipfftExecZ2Z(f.plan,grid,grid,HIPFFT_BACKWARD));
            CHECK(hipMemcpyAsync(out+size_t(fm)*nnr,grid,size_t(lm)*nnr*sizeof(Z),hipMemcpyDeviceToHost,s));
            ++tiles;
        }
        CHECK(hipStreamSynchronize(s));
    } catch(...) { f.poisoned=true; if(f.stream) CHECK(hipStreamSynchronize(f.stream)); throw; }
    const char *trace=std::getenv("QE_DCU_DVLOCALL_TRACE");
    if(!c.reported&&trace&&trace[0]=='1'&&trace[1]=='\0') {
        std::fprintf(stderr,"QE_DCU_DVLOCALL executed=batch_modes_atoms device=0 grid=%dx%dx%d ngms=%d ngm=%d nat=%d nmodes=%d mode_tile=%d tiles=%d downloaded_complex=%zu\n",
                     nr1,nr2,nr3,ngms,ngm,nat,nmodes,mode_tile,tiles,out_count); c.reported=true;
    }
    return 0;
}
extern "C" int qe_dcu_dvlocall_batch(int nr1,int nr2,int nr3,int nnr,int ngms,int ngm,int nat,int ntyp,int nmodes,
                                     const int *nl,const int *ityp,const double *g,const double *xq,
                                     const void *vlocq,const void *phase,const void *fact,
                                     const void *u,const int *active,void *out) noexcept
{
    try { return run_dvlocall_batch(nr1,nr2,nr3,nnr,ngms,ngm,nat,ntyp,nmodes,nl,ityp,g,xq,
                                   static_cast<const double *>(vlocq),static_cast<const Z *>(phase),
                                   static_cast<const Z *>(fact),static_cast<const Z *>(u),active,static_cast<Z *>(out)); }
    catch(const std::exception &e){return dvlocall_error(e.what());}
    catch(...){return dvlocall_error("operator failed; no CPU replay");}
}

__global__ void dvlocall_contract_resident(int nnr,int nmodes,int first_mode,int live,
                                           const Z *drhos,const Z *grid,double omega,Z *out)
{
    const int lane=int(blockIdx.y),pert=int(blockIdx.z);
    if(lane>=live||pert>=nmodes) return;
    const int mode=first_mode+lane;
    const Z *dv=grid+size_t(lane)*nnr,*rho=drhos+size_t(pert)*nnr;
    Z acc{0.0,0.0};
    for(int ir=int(threadIdx.x);ir<nnr;ir+=int(blockDim.x)) {
        const Z a=rho[ir],d=dv[ir];
        const Z product{sym_add(sym_mul(a.x,d.x),sym_mul(a.y,d.y)),
                        sym_add(sym_mul(a.x,d.y),-sym_mul(a.y,d.x))};
        acc=sym_cadd(acc,product);
    }
    __shared__ Z sh[threads];
    sh[threadIdx.x]=acc; __syncthreads();
    for(int stride=blockDim.x/2;stride>0;stride>>=1) {
        if(int(threadIdx.x)<stride) sh[threadIdx.x]=sym_cadd(sh[threadIdx.x],sh[threadIdx.x+stride]);
        __syncthreads();
    }
    if(threadIdx.x==0) {
        const Z scaled{sym_div(sym_mul(sh[0].x,omega),double(nnr)),
                       sym_div(sym_mul(sh[0].y,omega),double(nnr))};
        out[size_t(pert)*nmodes+mode]=scaled;
    }
    return;
}
int run_dvlocall_contract(int nr1,int nr2,int nr3,int nnr,int ngms,int ngm,int nat,int ntyp,int nmodes,
                          const int *nl,const int *ityp,const double *g,const double *xq,
                          const double *vlocq_host,const Z *phase_host,const Z *fact,
                          const Z *u,const int *active,double omega,Z *out)
{
    if(nr1<=0||nr2<=0||nr3<=0||nnr<=0||ngm<=0||ngm>nnr||nat<=0||nat>INT_MAX/3||ntyp<=0||
       nmodes!=3*nat||ngms<1||ngms>ngm||nr1>INT_MAX/nr2||nr1*nr2>INT_MAX/nr3||nr1*nr2*nr3!=nnr||
       !std::isfinite(omega)||!nl||!ityp||!g||!xq||!vlocq_host||!phase_host||!fact||!u||!active||!out)
        return dvlocall_error("invalid contraction dimensions or null host array");
    const size_t mode_count=size_t(nmodes),out_count=mode_count*mode_count;
    if(mode_count>std::numeric_limits<size_t>::max()/mode_count/sizeof(Z)||
       size_t(nat)>std::numeric_limits<size_t>::max()/size_t(ngms)/sizeof(Z)||
       size_t(ngm)>std::numeric_limits<size_t>::max()/size_t(ntyp)/sizeof(double))
        return dvlocall_error("contraction extent overflows");
    const size_t out_bytes=out_count*sizeof(Z),u_bytes=out_bytes,phase_bytes=size_t(ngms)*nat*sizeof(Z);
    if(overlaps(out,out_bytes,u,u_bytes)||overlaps(out,out_bytes,phase_host,phase_bytes)||overlaps(out,out_bytes,nl,size_t(ngm)*sizeof(int)))
        return dvlocall_error("contraction output aliases input");
    for(int ig=0;ig<ngms;++ig) if(nl[ig]<1||nl[ig]>nnr) return dvlocall_error("FFT index out of range");
    static std::vector<std::uint64_t> seen;
    if(const char *why=map_problem(nnr,ngms,nl,seen)) return dvlocall_error(why);
    for(int na=0;na<nat;++na) {
        if(ityp[na]<1||ityp[na]>ntyp) return dvlocall_error("atom type out of range");
        for(int mode=0;mode<nmodes;++mode) {
            const int flag=active[size_t(na)+size_t(nat)*mode];
            if(flag!=0&&flag!=1) return dvlocall_error("invalid displacement gate");
        }
    }
    int devices=0; const hipError_t count_rc=hipGetDeviceCount(&devices);
    if(count_rc==hipErrorNoDevice) return -1; CHECK(count_rc); if(devices!=1) return -1; CHECK(hipSetDevice(0));
    GridCache &gc=grid_cache(); Cache &f=gc.fft;
    std::lock_guard<std::mutex> lock(f.mutex);
    if(f.poisoned) return dvlocall_error("backend disabled after failure; do not replay");
    if(!gc.resident_active||gc.resident_fields!=nmodes||gc.resident_bytes!=size_t(nnr)*nmodes*sizeof(Z))
        return dvlocall_error("resident drhous extent mismatch");
    static DvlocallCache c;
    dvlocall_slot(c.nl,c.nl_cap,size_t(ngms)); dvlocall_slot(c.ityp,c.ityp_cap,size_t(nat));
    dvlocall_slot(c.g,c.g_cap,size_t(3)*ngm); dvlocall_slot(c.xq,c.xq_cap,3);
    dvlocall_slot(c.vlocq,c.vlocq_cap,size_t(ngm)*ntyp); dvlocall_slot(c.phase,c.phase_cap,size_t(ngms)*nat);
    dvlocall_slot(c.fact,c.fact_cap,size_t(nat)); dvlocall_slot(c.u,c.u_cap,mode_count*mode_count);
    dvlocall_slot(c.active,c.active_cap,size_t(nat)*nmodes);
    const int mode_tile=std::min({nmodes,tile_limit,std::max(1,int((32u<<20)/(size_t(nnr)*sizeof(Z))))});
    const size_t slab_count=size_t(mode_tile)*nnr+out_count;
    f.prepare({nr3,nr2,nr1},nnr,mode_tile,slab_count*sizeof(Z),false);
    const hipStream_t s=f.stream; Z *grid=static_cast<Z *>(f.slab),*small=grid+size_t(mode_tile)*nnr; int tiles=0;
    try {
        // The resident steps used this same stream; no cross-stream fence is needed.
        CHECK(hipMemcpyAsync(c.nl,nl,size_t(ngms)*sizeof(int),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.ityp,ityp,size_t(nat)*sizeof(int),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.g,g,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.xq,xq,3*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.vlocq,vlocq_host,size_t(ngm)*ntyp*sizeof(double),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.phase,phase_host,phase_bytes,hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.fact,fact,size_t(nat)*sizeof(Z),hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.u,u,u_bytes,hipMemcpyHostToDevice,s));
        CHECK(hipMemcpyAsync(c.active,active,size_t(nat)*nmodes*sizeof(int),hipMemcpyHostToDevice,s));
        const dim3 pg(unsigned((size_t(ngms)+threads-1)/threads),unsigned(mode_tile));
        const dim3 cg(1,unsigned(mode_tile),unsigned(nmodes));
        for(int fm=0;fm<nmodes;fm+=mode_tile) {
            const int lm=std::min(mode_tile,nmodes-fm);
            CHECK(hipMemsetAsync(grid,0,size_t(mode_tile)*nnr*sizeof(Z),s));
            dvlocall_generate<<<pg,threads,0,s>>>(nnr,ngms,ngm,nat,nmodes,fm,lm,c.nl,c.ityp,c.g,c.xq,
                                                   c.vlocq,c.phase,c.fact,c.u,c.active,grid);
            check(hipGetLastError(),"dvlocall contract generate launch");
            CHECK(hipfftExecZ2Z(f.plan,grid,grid,HIPFFT_BACKWARD));
            dvlocall_contract_resident<<<cg,threads,0,s>>>(nnr,nmodes,fm,lm,static_cast<const Z *>(gc.resident_rho),grid,omega,small);
            check(hipGetLastError(),"dvlocall resident contraction launch"); ++tiles;
        }
        CHECK(hipMemcpyAsync(out,small,out_bytes,hipMemcpyDeviceToHost,s));
        CHECK(hipStreamSynchronize(s));
    } catch(...) { f.poisoned=true; if(f.stream) CHECK(hipStreamSynchronize(f.stream)); throw; }
    const char *trace=std::getenv("QE_DCU_DVLOCALL_TRACE");
    if(!c.reported&&trace&&trace[0]=='1'&&trace[1]=='\0') {
        std::fprintf(stderr,"QE_DCU_DVLOCALL_CONTRACT executed=device_resident device=0 grid=%dx%dx%d ngms=%d ngm=%d nat=%d nmodes=%d mode_tile=%d tiles=%d downloaded_complex=%zu\n",
                     nr1,nr2,nr3,ngms,ngm,nat,nmodes,mode_tile,tiles,out_count); c.reported=true;
    }
    return 0;
}
extern "C" int qe_dcu_dvlocall_contract(int nr1,int nr2,int nr3,int nnr,int ngms,int ngm,int nat,int ntyp,int nmodes,
                                        const int *nl,const int *ityp,const double *g,const double *xq,
                                        const void *vlocq,const void *phase,const void *fact,
                                        const void *u,const int *active,double omega,void *out) noexcept
{
    try { return run_dvlocall_contract(nr1,nr2,nr3,nnr,ngms,ngm,nat,ntyp,nmodes,nl,ityp,g,xq,
                                       static_cast<const double *>(vlocq),static_cast<const Z *>(phase),
                                       static_cast<const Z *>(fact),static_cast<const Z *>(u),active,omega,static_cast<Z *>(out)); }
    catch(const std::exception &e){return dvlocall_error(e.what());}
    catch(...){return dvlocall_error("resident contraction failed; no CPU replay");}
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

namespace {
using PulayZ = hipfftDoubleComplex;

__device__ __forceinline__ double pulay_add(double a, double b) { return __dadd_rn(a, b); }
__device__ __forceinline__ double pulay_sub(double a, double b) { return __dsub_rn(a, b); }
__device__ __forceinline__ double pulay_mul(double a, double b) { return __dmul_rn(a, b); }

__device__ __forceinline__ PulayZ pulay_cadd(PulayZ a, PulayZ b)
{
    PulayZ r;
    r.x = pulay_add(a.x, b.x);
    r.y = pulay_add(a.y, b.y);
    return r;
}

__device__ __forceinline__ PulayZ pulay_rmul(double a, PulayZ b)
{
    PulayZ r;
    r.x = pulay_mul(a, b.x);
    r.y = pulay_mul(a, b.y);
    return r;
}

// Explicit round-to-nearest operations match the stock FP64 expression
// grouping without HIP FMA contraction.  There is deliberately no conjugation.
__device__ __forceinline__ PulayZ pulay_cmul(PulayZ a, PulayZ b)
{
    PulayZ r;
    r.x = pulay_sub(pulay_mul(a.x, b.x), pulay_mul(a.y, b.y));
    r.y = pulay_add(pulay_mul(a.x, b.y), pulay_mul(a.y, b.x));
    return r;
}

// Exactly one owner for every (ig,is,ipert).  A thread owns all spin channels
// for one (ig,ipert), which reuses sk and alpha without sharing writable state.
// The pair list is constructed in stock ientry/na order, so each owner replays
// the original ordered prefix of alpha additions followed by the separate zsum
// addition.  QE's nspin_mag is in 1..4; there are no atomics.
__global__ void pulay_accumulate(size_t total, int ngm, int nat, int nspin, int npe,
                                 int n_entries, int n_pairs, const double *qpg,
                                 const PulayZ *qgm, const PulayZ *sk,
                                 const int *pair_entry, const int *pair_atom,
                                 const PulayZ *u, const PulayZ *factbb,
                                 const PulayZ *zsum, const std::int8_t *active,
                                 PulayZ *aux)
{
    const size_t stride = size_t(blockDim.x) * size_t(gridDim.x);
    for (size_t t = size_t(blockIdx.x) * size_t(blockDim.x) + size_t(threadIdx.x);
         t < total; t += stride) {
        const int ip = int(t % size_t(npe));
        const size_t ig = t / size_t(npe);
        PulayZ value[4];
        for (int is = 0; is < nspin; ++is) value[is] = {0.0, 0.0};
        for (int p = 0; p < n_pairs; ++p) {
            const int na = pair_atom[p];
            const int ie = pair_entry[p];
            const size_t ui = size_t(na)*3 + size_t(3)*size_t(nat)*size_t(ip);
            const PulayZ u1 = u[ui], u2 = u[ui + 1], u3 = u[ui + 2];
            const PulayZ s = pulay_cmul(sk[size_t(ig) + size_t(ngm)*size_t(na)],
                                        qgm[size_t(ig) + size_t(ngm)*size_t(ie)]);
            const bool is_active = active[size_t(na) + size_t(nat)*size_t(ip)] != 0;
            PulayZ alpha{0.0, 0.0};
            if (is_active) {
                alpha = pulay_cadd(pulay_rmul(qpg[size_t(3)*size_t(ig)], u1),
                                   pulay_rmul(qpg[size_t(3)*size_t(ig)+1], u2));
                alpha = pulay_cadd(alpha, pulay_rmul(qpg[size_t(3)*size_t(ig)+2], u3));
            }
            for (int is = 0; is < nspin; ++is) {
                if (is_active) {
                    PulayZ term = pulay_cmul(factbb[size_t(p) + size_t(n_pairs)*size_t(is)], alpha);
                    term = pulay_cmul(term, s);
                    value[is] = pulay_cadd(value[is], term);
                }
                const PulayZ zs = zsum[size_t(p) + size_t(n_pairs)*size_t(is) +
                                       size_t(n_pairs)*size_t(nspin)*size_t(ip)];
                const PulayZ zterm = pulay_cmul(zs, s);
                value[is] = pulay_cadd(value[is], zterm);
            }
        }
        for (int is = 0; is < nspin; ++is)
            aux[size_t(ig) + size_t(ngm)*size_t(is) + size_t(ngm)*size_t(nspin)*size_t(ip)] = value[is];
    }
    return;
}

int pulay_error(const char *why)
{
    std::fprintf(stderr, "qe_dcu_pulay_k: %s\n", why);
    return 1;
}

bool pulay_overlaps(const void *a, size_t na, const void *b, size_t nb)
{
    const auto x = reinterpret_cast<std::uintptr_t>(a), y = reinterpret_cast<std::uintptr_t>(b);
    return x <= y ? y - x < na : x - y < nb;
}

bool pulay_product(size_t a, size_t b, size_t &out)
{
    if (a && b > std::numeric_limits<size_t>::max() / a) return false;
    out = a * b;
    return true;
}

struct PulayDevice {
    void *p = nullptr;
    size_t bytes = 0;
    PulayDevice() = default;
    PulayDevice(const PulayDevice &) = delete;
    PulayDevice &operator=(const PulayDevice &) = delete;
    ~PulayDevice() { if (p) hipFree(p); }
    bool alloc(size_t n)
    {
        bytes = n;
        return n == 0 || hipMalloc(&p, n) == hipSuccess;
    }
};

__device__ __forceinline__ PulayZ d2ion_cmul(PulayZ a, PulayZ b)
{
    PulayZ r;
    r.x = pulay_sub(pulay_mul(a.x,b.x),pulay_mul(a.y,b.y));
    r.y = pulay_add(pulay_mul(a.x,b.y),pulay_mul(a.y,b.x));
    return r;
}
__device__ __forceinline__ PulayZ d2ion_cadd(PulayZ a, PulayZ b)
{
    PulayZ r;
    r.x = pulay_add(a.x,b.x); r.y = pulay_add(a.y,b.y);
    return r;
}

__global__ void d2ion_g_off(int nat, int nat_l, int ngm, int nmodes,
                            const int *atomo_l, const int *ityp,
                            const double *tau, const double *g, const double *q,
                            const double *zv, const double *fac, const double *facq,
                            double tpi, PulayZ *dy3)
{
    const size_t t=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    const size_t total=size_t(nat_l)*nat*9;
    if (t>=total) return;
    const int nal=int(t/(size_t(nat)*9));
    const int nb=int((t/9)%size_t(nat));
    const int p=int(t%9), icart=p/3, jcart=p%3;
    const int na=(nat_l==nat ? nal+1 : atomo_l[nal]);
    const int na0=na-1, nb0=nb;
    const double d0=tau[3*na0]-tau[3*nb0];
    const double d1=tau[3*na0+1]-tau[3*nb0+1];
    const double d2=tau[3*na0+2]-tau[3*nb0+2];
    const double argq=tpi*(q[0]*d0+q[1]*d1+q[2]*d2);
    const double zvab=zv[ityp[na0]-1]*zv[ityp[nb0]-1];
    PulayZ sum{0.0,0.0};
    for (int ng=0;ng<ngm;++ng) {
        const double g0=g[3*ng],g1=g[3*ng+1],g2=g[3*ng+2];
        const double arg=tpi*(g0*d0+g1*d1+g2*d2);
        const double phase=arg+argq;
        const PulayZ fg{pulay_mul(pulay_mul(facq[ng],zvab),cos(phase)),
                        pulay_mul(pulay_mul(facq[ng],zvab),sin(phase))};
        const double gi=icart==0?g0:(icart==1?g1:g2);
        const double gj=jcart==0?g0:(jcart==1?g1:g2);
        const double qi=icart==0?q[0]:(icart==1?q[1]:q[2]);
        const double qj=jcart==0?q[0]:(jcart==1?q[1]:q[2]);
        PulayZ term=d2ion_cmul(fg,PulayZ{pulay_add(qi,gi),0.0});
        term=d2ion_cmul(term,PulayZ{pulay_add(qj,gj),0.0});
        sum=d2ion_cadd(sum,term);
    }
    const size_t elem=size_t(3*na0+icart)+size_t(3*nat)*(3*nb0+jcart);
    dy3[elem]=d2ion_cadd(dy3[elem],sum);
    return;
}

__global__ void d2ion_g_diag(int nat, int nat_l, int ngm,
                             const int *atomo_l, const int *ityp,
                             const double *tau, const double *g,
                             const double *zv, const double *fac,
                             double tpi, PulayZ *dy3)
{
    const size_t t=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (t>=size_t(nat_l)*9) return;
    const int nal=int(t/9), p=int(t%9), icart=p/3, jcart=p%3;
    const int na=(nat_l==nat ? nal+1 : atomo_l[nal]), na0=na-1;
    double sum=0.0;
    for (int nb=0;nb<nat;++nb) {
        const double d0=tau[3*na0]-tau[3*nb];
        const double d1=tau[3*na0+1]-tau[3*nb+1];
        const double d2=tau[3*na0+2]-tau[3*nb+2];
        const double zvab=zv[ityp[na0]-1]*zv[ityp[nb]-1];
        for (int ng=0;ng<ngm;++ng) {
            const double g0=g[3*ng],g1=g[3*ng+1],g2=g[3*ng+2];
            const double arg=tpi*(g0*d0+g1*d1+g2*d2);
            const double fnat=pulay_mul(pulay_mul(fac[ng],zvab),cos(arg));
            const double gi=icart==0?g0:(icart==1?g1:g2);
            const double gj=jcart==0?g0:(jcart==1?g1:g2);
            sum=pulay_add(sum,pulay_mul(pulay_mul(fnat,gi),gj));
        }
    }
    const size_t elem=size_t(3*na0+icart)+size_t(3*nat)*(3*na0+jcart);
    dy3[elem].x=pulay_sub(dy3[elem].x,sum);
    return;
}

int run_d2ion_g(int ntyp,int nat,int nat_l,int ngm,int nmodes,const int *atomo_l,
                const int *ityp,const double *tau,const double *g,const double *q,
                const double *zv,const double *fac,const double *facq,double tpi,
                void *dy3_host)
{
    if (ntyp<=0 || nat<=0 || nat_l<=0 || nat_l>nat || ngm<=0 || nmodes<3*nat ||
        !ityp || !tau || !g || !q || !zv || !fac || !facq || !dy3_host ||
        (nat_l<nat && !atomo_l)) return -1;
    int devices=0;
    const hipError_t rc_count=hipGetDeviceCount(&devices);
    if (rc_count==hipErrorNoDevice) return -1;
    CHECK(rc_count);
    if (devices!=1) return -1;
    CHECK(hipSetDevice(0));
    const size_t zbytes=size_t(3)*nat*nmodes*sizeof(PulayZ);
    PulayDevice da,dt,dg,dq,dz,df,dfq,dd,di;
    if (!da.alloc(size_t(nat_l)*sizeof(int)) || !dt.alloc(size_t(3)*nat*sizeof(double)) ||
        !dg.alloc(size_t(3)*ngm*sizeof(double)) || !dq.alloc(3*sizeof(double)) ||
        !dz.alloc(size_t(ntyp)*sizeof(double)) || !df.alloc(size_t(ngm)*sizeof(double)) ||
        !dfq.alloc(size_t(ngm)*sizeof(double)) || !dd.alloc(zbytes) ||
        !di.alloc(size_t(nat)*sizeof(int))) return 1;
    if (nat_l<nat) CHECK(hipMemcpy(da.p,atomo_l,size_t(nat_l)*sizeof(int),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dt.p,tau,size_t(3)*nat*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dg.p,g,size_t(3)*ngm*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dq.p,q,3*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dz.p,zv,size_t(ntyp)*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(df.p,fac,size_t(ngm)*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dfq.p,facq,size_t(ngm)*sizeof(double),hipMemcpyHostToDevice));
    CHECK(hipMemcpy(dd.p,dy3_host,zbytes,hipMemcpyHostToDevice));
    CHECK(hipMemcpy(di.p,ityp,size_t(nat)*sizeof(int),hipMemcpyHostToDevice));
    const size_t total1=size_t(nat_l)*nat*9,total2=size_t(nat_l)*9;
    d2ion_g_off<<<unsigned((total1+threads-1)/threads),threads>>>(nat,nat_l,ngm,nmodes,
        static_cast<const int *>(da.p),static_cast<const int *>(di.p),static_cast<const double *>(dt.p),static_cast<const double *>(dg.p),
        static_cast<const double *>(dq.p),static_cast<const double *>(dz.p),static_cast<const double *>(df.p),
        static_cast<const double *>(dfq.p),tpi,static_cast<PulayZ *>(dd.p));
    check(hipGetLastError(),"d2ion_g_off launch");
    d2ion_g_diag<<<unsigned((total2+threads-1)/threads),threads>>>(nat,nat_l,ngm,
        static_cast<const int *>(da.p),static_cast<const int *>(di.p),static_cast<const double *>(dt.p),static_cast<const double *>(dg.p),
        static_cast<const double *>(dz.p),static_cast<const double *>(df.p),tpi,static_cast<PulayZ *>(dd.p));
    check(hipGetLastError(),"d2ion_g_diag launch");
    CHECK(hipMemcpy(dy3_host,dd.p,zbytes,hipMemcpyDeviceToHost));
    CHECK(hipDeviceSynchronize());
    if (std::getenv("QE_DCU_D2ION_TRACE"))
        std::fprintf(stderr,"QE_DCU_D2ION executed=g_space_off_diag nat=%d nat_l=%d ngm=%d device=0\n",nat,nat_l,ngm);
    return 0;
}

extern "C" int qe_dcu_d2ion_g(int ntyp,int nat,int nat_l,int ngm,int nmodes,const int *atomo_l,
                              const int *ityp,const double *tau,const double *g,const double *q,
                              const double *zv,const double *fac,const double *facq,double tpi,
                              void *dy3) noexcept
{
    try {
        return run_d2ion_g(ntyp,nat,nat_l,ngm,nmodes,atomo_l,ityp,tau,g,q,zv,fac,facq,tpi,dy3);
    } catch (const std::exception &e) {
        std::fprintf(stderr,"qe_dcu_d2ion_g: %s\n",e.what());
    } catch (...) {
    }
    return 1;
}

struct PulayCache {
    std::mutex mutex;
    bool poisoned = false;
    bool reported = false;
};

bool pulay_trace()
{
    const char *flag = std::getenv("QE_DCU_PULAY_TRACE");
    return flag && flag[0] == '1' && flag[1] == '\0';
}

void run_pulay(PulayCache &cache, int generation, int ngm, int nat, int nspin, int npe,
               int n_entries, int n_pairs, const void *qpg, const void *qgm, const void *sk,
               const int *ityp, const int *nt_map, const int *ijh_map,
               const int *pair_entry, const int *pair_atom, const void *u,
               const void *factbb, const void *zsum, const std::int8_t *active, void *aux_host,
               const int *map_host = nullptr, void *drhop_host = nullptr,
               int nnr = 0, int nr1 = 0, int nr2 = 0, int nr3 = 0)
{
    int devices = 0;
    CHECK(hipGetDeviceCount(&devices));
    if (devices != 1) {
        std::fprintf(stderr, "qe_dcu_pulay_k: need exactly one visible DCU per rank; got %d\n", devices);
        throw BackendError{};
    }
    CHECK(hipSetDevice(0));
    if (!ityp || !nt_map || !ijh_map) throw BackendError{};
    ensure_pulay_geometry(generation,ngm,nat,n_entries,ityp,nt_map,ijh_map,qpg,qgm,sk);
    NewdqCache &geometry=newdq_state();

    size_t qpg_n = 0, qgm_n = 0, sk_n = 0, u_n = 0, fb_n = 0, zs_n = 0, aux_n = 0, owner_n = 0;
    size_t qpg_b = 0, qgm_b = 0, sk_b = 0, u_b = 0, fb_b = 0, zs_b = 0, aux_b = 0;
    size_t map_b = 0, active_b = 0, total_bytes = 0;
    const bool shapes = pulay_product(3, size_t(ngm), qpg_n) &&
        pulay_product(size_t(ngm), size_t(n_entries), qgm_n) &&
        pulay_product(size_t(ngm), size_t(nat), sk_n) &&
        pulay_product(size_t(3) * size_t(nat), size_t(npe), u_n) &&
        pulay_product(size_t(n_pairs), size_t(nspin), fb_n) &&
        pulay_product(fb_n, size_t(npe), zs_n) &&
        pulay_product(size_t(ngm), size_t(nspin), aux_n) &&
        pulay_product(aux_n, size_t(npe), aux_n) &&
        pulay_product(size_t(ngm), size_t(npe), owner_n);
    const bool bytes_ok = shapes &&
        pulay_product(qpg_n, sizeof(double), qpg_b) && pulay_product(qgm_n, sizeof(PulayZ), qgm_b) &&
        pulay_product(sk_n, sizeof(PulayZ), sk_b) && pulay_product(u_n, sizeof(PulayZ), u_b) &&
        pulay_product(fb_n, sizeof(PulayZ), fb_b) && pulay_product(zs_n, sizeof(PulayZ), zs_b) &&
        pulay_product(aux_n, sizeof(PulayZ), aux_b) && pulay_product(size_t(n_pairs), sizeof(int), map_b) &&
        pulay_product(size_t(nat), size_t(npe), active_b);
    if (!bytes_ok) {
        std::fprintf(stderr, "qe_dcu_pulay_k: coefficient/aux extent overflows\n");
        throw BackendError{};
    }
    const size_t terms[] = {qpg_b, qgm_b, sk_b, u_b, fb_b, zs_b, aux_b, size_t(2) * map_b, active_b};
    for (size_t term : terms) {
        if (term > (size_t(4) << 30) - std::min(total_bytes, size_t(4) << 30)) {
            if (pulay_trace()) std::fprintf(stderr, "qe_dcu_pulay_k: allocation breakdown qpg=%zu qgm=%zu sk=%zu u=%zu factbb=%zu zsum=%zu aux=%zu map=%zu active=%zu total_before=%zu rejected=%zu bound_bytes=%zu\n",
                qpg_b, qgm_b, sk_b, u_b, fb_b, zs_b, aux_b, map_b, active_b, total_bytes, term, size_t(4) << 30);
            std::fprintf(stderr, "qe_dcu_pulay_k: coefficient/aux allocation exceeds 4 GiB bound\n");
            throw BackendError{};
        }
        total_bytes += term;
    }
    const bool dense = map_host != nullptr;
    if (dense) {
        if (!drhop_host || nnr <= 0 || nr1 <= 0 || nr2 <= 0 || nr3 <= 0 ||
            nr1 > nnr / nr2 || nr1 * nr2 > nnr / nr3 || nr1 * nr2 * nr3 != nnr)
            throw BackendError{};
        for (int ig = 0; ig < ngm; ++ig)
            if (map_host[ig] < 1 || map_host[ig] > nnr) throw BackendError{};
    } else if (!aux_host) {
        throw BackendError{};
    }
    if (!qpg || !qgm || !sk || !u || !factbb || !zsum || !active ||
        (n_pairs && (!pair_entry || !pair_atom)))
        throw BackendError{}; // null pointers are rejected by the ABI before any output change
    if (!dense && (pulay_overlaps(aux_host, aux_b, qpg, qpg_b) || pulay_overlaps(aux_host, aux_b, qgm, qgm_b) ||
        pulay_overlaps(aux_host, aux_b, sk, sk_b) ||
        pulay_overlaps(aux_host, aux_b, u, u_b) || pulay_overlaps(aux_host, aux_b, factbb, fb_b) ||
        pulay_overlaps(aux_host, aux_b, zsum, zs_b) || pulay_overlaps(aux_host, aux_b, active, active_b) ||
        (map_b && (pulay_overlaps(aux_host, aux_b, pair_entry, map_b) ||
                   pulay_overlaps(aux_host, aux_b, pair_atom, map_b)))))
        throw BackendError{}; // aux is the only host output and must not alias an input
    if (dense) {
        const size_t real_b = size_t(nnr) * npe * nspin * sizeof(PulayZ);
        if (pulay_overlaps(drhop_host, real_b, qpg, qpg_b) || pulay_overlaps(drhop_host, real_b, qgm, qgm_b) ||
            pulay_overlaps(drhop_host, real_b, sk, sk_b) || pulay_overlaps(drhop_host, real_b, u, u_b) ||
            pulay_overlaps(drhop_host, real_b, factbb, fb_b) || pulay_overlaps(drhop_host, real_b, zsum, zs_b) ||
            pulay_overlaps(drhop_host, real_b, active, active_b) ||
            pulay_overlaps(drhop_host, real_b, map_host, size_t(ngm) * sizeof(int)))
            throw BackendError{};
    }

    PulayDevice d_u, d_fb, d_zs, d_aux, d_pe, d_pa, d_active, d_map;
    if (!d_u.alloc(u_b) || !d_fb.alloc(fb_b) || !d_zs.alloc(zs_b) || !d_aux.alloc(aux_b) ||
        !d_pe.alloc(map_b) || !d_pa.alloc(map_b) || !d_active.alloc(active_b) ||
        (dense && !d_map.alloc(size_t(ngm) * sizeof(int)))) {
        std::fprintf(stderr, "qe_dcu_pulay_k: HIP allocation failed\n");
        throw BackendError{};
    }
    // Geometry is resident per augmentation q-generation; only small
    // per-batch coefficients are copied here.
    CHECK(hipMemcpyAsync(d_u.p, u, u_b, hipMemcpyHostToDevice, nullptr));
    CHECK(hipMemcpyAsync(d_fb.p, factbb, fb_b, hipMemcpyHostToDevice, nullptr));
    CHECK(hipMemcpyAsync(d_zs.p, zsum, zs_b, hipMemcpyHostToDevice, nullptr));
    CHECK(hipMemcpyAsync(d_active.p, active, active_b, hipMemcpyHostToDevice, nullptr));
    if (map_b) {
        CHECK(hipMemcpyAsync(d_pe.p, pair_entry, map_b, hipMemcpyHostToDevice, nullptr));
        CHECK(hipMemcpyAsync(d_pa.p, pair_atom, map_b, hipMemcpyHostToDevice, nullptr));
    }
    if (dense)
        CHECK(hipMemcpyAsync(d_map.p, map_host, size_t(ngm) * sizeof(int), hipMemcpyHostToDevice, nullptr));
    const size_t blocks64 = (owner_n + size_t(threads) - 1) / size_t(threads);
    const unsigned blocks = unsigned(std::min(blocks64, size_t(65535)));
    pulay_accumulate<<<blocks, threads, 0, nullptr>>>(owner_n, ngm, nat, nspin, npe, n_entries, n_pairs,
        geometry.qpg, static_cast<const PulayZ *>(geometry.qgm), static_cast<const PulayZ *>(geometry.sk),
        static_cast<const int *>(d_pe.p), static_cast<const int *>(d_pa.p),
        static_cast<const PulayZ *>(d_u.p), static_cast<const PulayZ *>(d_fb.p),
        static_cast<const PulayZ *>(d_zs.p), static_cast<const std::int8_t *>(d_active.p),
        static_cast<PulayZ *>(d_aux.p));
    check(hipGetLastError(), "pulay_accumulate launch");
    // The ordered accumulator uses the legacy stream; dense FFT consumers use
    // lr_fft_state().stream.  Do not let scatter read aux before it is ready.
    if (dense) CHECK(hipStreamSynchronize(nullptr));
    size_t downloaded = aux_b;
    if (dense) {
        const int total_tile = npe * nspin;
        Cache &f = lr_fft_state();
        for (int offset = 0; offset < total_tile; offset += tile_limit) {
            const int tile = std::min(tile_limit, total_tile - offset);
            const size_t real = size_t(nnr) * tile;
            f.prepare(std::array<int, 3>{nr3, nr2, nr1}, nnr, tile, 2 * real * sizeof(PulayZ), false);
            PulayZ *grid = static_cast<PulayZ *>(f.slab);
            PulayZ *drho = grid + real;
            PulayZ *drhop_slice = static_cast<PulayZ *>(drhop_host) + size_t(offset) * nnr;
            const PulayZ *aux_slice = static_cast<const PulayZ *>(d_aux.p) + size_t(offset) * ngm;
            CHECK(hipMemcpyAsync(drho, drhop_slice, real * sizeof(PulayZ), hipMemcpyHostToDevice, f.stream));
            CHECK(hipMemsetAsync(grid, 0, real * sizeof(PulayZ), f.stream));
            const dim3 sg(unsigned((size_t(ngm) + threads - 1) / threads));
            lr_aug_scatter<<<sg, threads, 0, f.stream>>>(ngm, nnr, tile,
                static_cast<const int *>(d_map.p), aux_slice, grid);
            check(hipGetLastError(), "Pulay scatter launch");
            CHECK(hipfftExecZ2Z(f.plan, grid, grid, HIPFFT_BACKWARD));
            const dim3 ag(unsigned((real + threads - 1) / threads));
            lr_aug_add_density<<<ag, threads, 0, f.stream>>>(nnr, tile, grid, drho);
            check(hipGetLastError(), "Pulay density add launch");
            CHECK(hipMemcpyAsync(drhop_slice, drho, real * sizeof(PulayZ), hipMemcpyDeviceToHost, f.stream));
            CHECK(hipStreamSynchronize(f.stream));
        }
        downloaded = size_t(nnr) * total_tile * sizeof(PulayZ);
    } else {
        CHECK(hipMemcpyAsync(aux_host, d_aux.p, aux_b, hipMemcpyDeviceToHost, nullptr));
        CHECK(hipStreamSynchronize(nullptr));
    }

    const size_t uploaded = u_b + fb_b + zs_b + size_t(2) * map_b + active_b +
                            (dense ? size_t(ngm) * sizeof(int) : 0);
    if (!cache.reported || pulay_trace()) {
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop, 0));
        std::fprintf(stderr, "QE_DCU_PULAY executed=%s ngm=%d nat=%d nspin=%d npe=%d "
                      "entries=%d pairs=%d device=0 arch=%s uploaded=%zu downloaded=%zu bound_bytes=%zu\n",
                      dense ? "ordered_kernel+scatter+hipfft+density_add" : "one_ordered_kernel",
                      ngm, nat, nspin, npe, n_entries, n_pairs, prop.gcnArchName, uploaded, downloaded, total_bytes);
        cache.reported = true;
    }
}
} // namespace

// Geometry is resident per augmentation q-generation. Return -1 only for
// pre-work decline; >0 is fatal after a possible partial aux write.
extern "C" int qe_dcu_pulay_k(int generation, int ngm, int nat, int nspin, int npe,
                              int n_entries, int n_pairs, const void *qpg, const void *qgm, const void *sk,
                              const int *ityp, const int *nt_map, const int *ijh_map,
                              const int *pair_entry, const int *pair_atom, const void *u,
                              const void *factbb, const void *zsum, const std::int8_t *active,
                              void *aux) noexcept
{
    if (generation < 0 || ngm <= 0 || nat <= 0 || nspin <= 0 || nspin > 4 || npe <= 0 || n_entries <= 0 || n_pairs < 0)
        return -1;
    if (!qpg || !qgm || !sk || !ityp || !nt_map || !ijh_map || !u || !factbb || !zsum || !active || !aux ||
        (n_pairs && (!pair_entry || !pair_atom))) return -1;
    for (int p = 0; p < n_pairs; ++p)
        if (pair_entry[p] < 0 || pair_entry[p] >= n_entries || pair_atom[p] < 0 || pair_atom[p] >= nat)
            return -1;
    int devices = 0;
    const hipError_t count_rc = hipGetDeviceCount(&devices);
    if (count_rc == hipErrorNoDevice) return -1;
    if (count_rc != hipSuccess) return pulay_error("hipGetDeviceCount failed");
    if (devices != 1) return -1;
    try {
        static PulayCache cache;
        std::lock_guard<std::mutex> lock(cache.mutex);
        if (cache.poisoned) return pulay_error("backend disabled after failure; do not retry aux");
        try {
            run_pulay(cache, generation, ngm, nat, nspin, npe, n_entries, n_pairs, qpg, qgm, sk,
                      ityp, nt_map, ijh_map, pair_entry, pair_atom, u, factbb, zsum, active, aux);
        } catch (...) {
            cache.poisoned = true;
            const hipError_t rc = hipStreamSynchronize(nullptr);
            if (rc != hipSuccess)
                std::fprintf(stderr, "qe_dcu_pulay_k: drain after failure: HIP %d (%s)\n",
                             int(rc), hipGetErrorString(rc));
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        pulay_error(e.what());
    } catch (...) {
        // HIP failures have already named the failing operation.
    }
    return pulay_error("operator failed; aux may be partially updated; no CPU fallback");
}

extern "C" int qe_dcu_pulay_dense_k(int generation, int ngm, int nat, int nspin, int npe,
                                    int n_entries, int n_pairs, const void *qpg, const void *qgm, const void *sk,
                                    const int *ityp, const int *nt_map, const int *ijh_map,
                                    const int *pair_entry, const int *pair_atom, const void *u,
                                    const void *factbb, const void *zsum, const std::int8_t *active,
                                    const int *map, void *drhop, int nnr, int nr1, int nr2, int nr3) noexcept
{
    if (generation < 0 || ngm <= 0 || nat <= 0 || nspin <= 0 || nspin > 4 || npe <= 0 || n_entries <= 0 || n_pairs < 0)
        return -1;
    if (!qpg || !qgm || !sk || !ityp || !nt_map || !ijh_map || !u || !factbb || !zsum || !active ||
        !map || !drhop || (n_pairs && (!pair_entry || !pair_atom))) return -1;
    for (int p = 0; p < n_pairs; ++p)
        if (pair_entry[p] < 0 || pair_entry[p] >= n_entries || pair_atom[p] < 0 || pair_atom[p] >= nat)
            return -1;
    int devices = 0;
    const hipError_t count_rc = hipGetDeviceCount(&devices);
    if (count_rc == hipErrorNoDevice) return -1;
    if (count_rc != hipSuccess) return pulay_error("hipGetDeviceCount failed");
    if (devices != 1) return -1;
    try {
        static PulayCache cache;
        std::lock_guard<std::mutex> lock(cache.mutex);
        if (cache.poisoned) return pulay_error("backend disabled after failure; do not retry drhop");
        try {
            run_pulay(cache, generation, ngm, nat, nspin, npe, n_entries, n_pairs, qpg, qgm, sk,
                      ityp, nt_map, ijh_map, pair_entry, pair_atom, u, factbb, zsum, active, nullptr,
                      map, drhop, nnr, nr1, nr2, nr3);
        } catch (...) {
            cache.poisoned = true;
            const hipError_t rc = hipStreamSynchronize(nullptr);
            if (rc != hipSuccess)
                std::fprintf(stderr, "qe_dcu_pulay_dense_k: drain after failure: HIP %d (%s)\n",
                             int(rc), hipGetErrorString(rc));
            throw;
        }
        return 0;
    } catch (const std::exception &e) {
        pulay_error(e.what());
    } catch (...) {
    }
    return pulay_error("operator failed; drhop may be partially updated; no CPU fallback");
}
