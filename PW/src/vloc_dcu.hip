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

    void prepare(std::array<int,3> dims, int n, int tile, size_t bytes)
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
            const char *trace = std::getenv("QE_DCU_VLOC_TRACE");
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
