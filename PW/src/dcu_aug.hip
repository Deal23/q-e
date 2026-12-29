/* SPDX-License-Identifier: GPL-2.0-only
 * Scalar complex-k reciprocal USPP augmentation. Q and the atom phases are
 * immutable for the lifetime of this generation; V, rho and becsum are not.
 */
#include "dcu_aug.h"
#include "dcu_aug_table.h"
#ifdef QE_DCU_AUG_STREAM
#include "dcu_aug_stream_fd.h"
#endif
#include "dcu_aug_stream_core.hpp"
#include <cstdint>

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <vector>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE augmentation requires IEEE FP64 arithmetic and finite-value checks"
#endif

namespace {
using Z = double2;
using std::size_t;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(Z) == 16 &&
              sizeof(size_t) >= 8, "expected QE interleaved complex(DP) and LP64");
constexpr int threads = 128, pairs_per_tile = 4;
struct Atom { int first, count, packed; };
struct PairTile { int atom, first, count, packed; }; // at most four adjacent columns of one atom

__device__ __forceinline__ Z times(Z a, Z b)
{
    return {a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x};
}

// The wave walks contiguous G samples of a column. Weights are uniform loads
// across its lanes. Phase multiplication is outside the (often long) pair sum.
__device__ __forceinline__ Z atom_dot(int ng, size_t ig, Atom a, const Z *q, const double *w)
{
    Z z{0.0, 0.0};
    #pragma unroll 4
    for (int j = 0; j < a.count; ++j) {
        const Z v = q[size_t(a.first+j)*ng + ig];
        const double b = w[a.packed+j];
        z.x += b*v.x;
        z.y += b*v.y;
    }
    return z;
}

// One result per G; no (G,atom-pair) temporary. Keep a short species block
// in registers across atoms: e.g. all 20 H atoms use the same three Q's, but
// each has its own weights and phase. La/Ga use the streaming dot above.
__device__ __forceinline__ Z cell_sum(int ng, size_t ig, int nat, const Atom *atoms,
                                     const Z *q, const Z *phase, const double *w)
{
    constexpr int small = 4;
    Z saved[small] = {}, sum{0.0, 0.0};
    int cached = -1, length = 0;
    for (int a = 0; a < nat; ++a) {
        const Atom r = atoms[a];
        if (!r.count) continue;
        Z dot{0.0, 0.0};
        if (r.count <= small) {
            if (r.first != cached || r.count != length) {
                #pragma unroll
                for (int j = 0; j < small; ++j)
                    if (j < r.count) saved[j] = q[size_t(r.first+j)*ng + ig];
                cached = r.first;
                length = r.count;
            }
            #pragma unroll
            for (int j = 0; j < small; ++j) if (j < r.count) {
                dot.x += w[r.packed+j]*saved[j].x;
                dot.y += w[r.packed+j]*saved[j].y;
            }
        } else {
            dot = atom_dot(ng, ig, r, q, w);
        }
        const Z z = times(phase[size_t(a)*ng + ig], dot);
        sum.x += z.x;
        sum.y += z.y;
    }
    return sum;
}

__global__ void add_density(int ng, int nat, const Atom *atoms, const Z *q, const Z *phase,
                            const double *w, Z *__restrict__ rho)
{
    const size_t ig = size_t(blockIdx.x)*threads + threadIdx.x;
    if (ig < size_t(ng)) {
        const Z z = cell_sum(ng, ig, nat, atoms, q, phase, w);
        rho[ig].x += z.x;
        rho[ig].y += z.y;
    }
    return;
}

// Fixed 32-lane subgroups (two per gfx936 wave). Only thread zero consumes
// the final sums. All threads participate, including the tail of a G tile.
template<int N> __device__ __forceinline__ void block_sum(double (&s)[N])
{
    constexpr int lanes = 32, groups = threads/lanes;
    __shared__ double tmp[N][groups];
    const int t = threadIdx.x;
    #pragma unroll
    for (int d = lanes/2; d; d /= 2) {
        #pragma unroll
        for (int j = 0; j < N; ++j) s[j] += __shfl_down(s[j], d, lanes);
    }
    if (t % lanes == 0) {
        #pragma unroll
        for (int j = 0; j < N; ++j) tmp[j][t/lanes] = s[j];
    }
    __syncthreads();
    if (t < lanes) {
        #pragma unroll
        for (int j = 0; j < N; ++j) s[j] = t < groups ? tmp[j][t] : 0.0;
        #pragma unroll
        for (int d = groups/2; d; d /= 2) {
            #pragma unroll
            for (int j = 0; j < N; ++j) s[j] += __shfl_down(s[j], d, lanes);
        }
    }
    return;
}

// Partial real inner products over G, sharing conj(V)*S_a across adjacent
// packed pairs. Layout of partials: (G tile, pair within tile, pair tile).
__global__ void newd_partial(int ng, const PairTile *tasks, const Z *q, const Z *phase,
                             const Z *v, double *__restrict__ partial)
{
    const PairTile r = tasks[blockIdx.y];
    double s[pairs_per_tile] = {};
    for (size_t ig = size_t(blockIdx.x)*threads + threadIdx.x; ig < size_t(ng);
         ig += size_t(gridDim.x)*threads) {
        const Z b = v[ig], ph = phase[size_t(r.atom)*ng + ig];
        const Z c = times(Z{b.x, -b.y}, ph);
        #pragma unroll
        for (int j = 0; j < pairs_per_tile; ++j) if (j < r.count) {
            const Z z = q[size_t(r.first+j)*ng + ig];
            s[j] += c.x*z.x - c.y*z.y;
        }
    }
    block_sum(s);
    if (!threadIdx.x) {
        #pragma unroll
        for (int j = 0; j < pairs_per_tile; ++j) if (j < r.count)
            partial[(size_t(blockIdx.y)*pairs_per_tile+j)*gridDim.x + blockIdx.x] = s[j];
    }
    return;
}

// Force resolves the atom; stress uses linearity to sum all atoms at this G
// before forming one stress row. q is Q for force, dQ/dK_idir for stress.
template<bool stress> __global__ void moment_partial(int ng, int nat, int first_atom,
        const Atom *atoms, const Z *q, const Z *phase, const double *w, const Z *v,
        const double *g, double tpiba, double *__restrict__ partial)
{
    const int a = first_atom + int(blockIdx.y);
    const Atom r = stress ? Atom{} : atoms[a];
    double s[3] = {};
    if (stress || r.count) {
        for (size_t ig = size_t(blockIdx.x)*threads + threadIdx.x; ig < size_t(ng);
             ig += size_t(gridDim.x)*threads) {
            const Z z = stress ? cell_sum(ng, ig, nat, atoms, q, phase, w) :
                                 times(phase[size_t(a)*ng + ig], atom_dot(ng, ig, r, q, w));
            const Z b = v[ig];
            const double value = stress ? b.x*z.x + b.y*z.y : b.x*z.y - b.y*z.x;
            #pragma unroll
            for (int j = 0; j < 3; ++j) s[j] += (tpiba*g[3*ig+j])*value;
        }
    }
    block_sum(s);
    if (!threadIdx.x) {
        #pragma unroll
        for (int j = 0; j < 3; ++j)
            partial[(size_t(blockIdx.y)*3+j)*gridDim.x + blockIdx.x] = s[j];
    }
    return;
}

// No atomic summation or host replay. Padded pair slots were never written
// and are not read. Force/stress use consecutive Cartesian output components.
template<bool packed> __global__ void finish(int tiles, const PairTile *tasks, double scale,
                                            const double *partial, double *out)
{
    const unsigned row = blockIdx.x;
    size_t dst = row;
    if (packed) {
        const PairTile t = tasks[row/pairs_per_tile];
        const int j = row % pairs_per_tile;
        if (j >= t.count) return; // block-uniform
        dst = t.packed+j;
    }
    double s[1] = {};
    for (int g = threadIdx.x; g < tiles; g += threads) s[0] += partial[size_t(row)*tiles+g];
    block_sum(s);
    if (!threadIdx.x) out[dst] = scale*s[0];
    return;
}

int error(const char *why)
{
    std::fprintf(stderr, "qe_aug: %s\n", why);
    return 1;
}
struct Failure {};
[[noreturn]] void fail(const char *why) { error(why); throw Failure{}; }
int hip_error(hipError_t rc, const char *op)
{
    if (rc == hipSuccess) return 0;
    std::fprintf(stderr, "qe_aug: %s: HIP %d (%s)\n", op, int(rc), hipGetErrorString(rc));
    return 1;
}
void check(hipError_t rc, const char *op) { if (hip_error(rc, op)) throw Failure{}; }
#define CHECK(call) check((call), #call)
template<class F> int boundary(F f) noexcept
{
    try { return f(); }
    catch (const Failure &) { return 1; }
    catch (const std::exception &e) { return error(e.what()); }
    catch (...) { return error("unexpected backend failure"); }
}

constexpr size_t max_extent = std::numeric_limits<std::ptrdiff_t>::max();
size_t product(size_t a, size_t b)
{
    if (b && a > max_extent/b) fail("array byte extent overflows ptrdiff_t");
    return a*b;
}
size_t add(size_t a, size_t b)
{
    if (b > max_extent-a) fail("combined byte extent overflows ptrdiff_t");
    return a+b;
}
int tiles_for(int n, int tile) { return n ? 1 + (n-1)/tile : 0; }
struct Arena {
    char *base;
    size_t used = 0;
    explicit Arena(void *p = nullptr) : base(static_cast<char *>(p)) {}
    template<class T> T *take(size_t n, size_t cols = 1)
    {
        if (!n || !cols) return nullptr;
        const size_t off = add(used, (alignof(T)-used%alignof(T))%alignof(T));
        used = add(off, product(product(n, cols), sizeof(T)));
        return base ? reinterpret_cast<T *>(base+off) : nullptr;
    }
};
struct Transfers {
    hipStream_t stream;
    size_t up = 0, down = 0, hostdy_up = 0;
    unsigned long long hostdy_tiles=0, moment_batches=0, final_reductions=0;
#ifdef QE_DCU_AUG_STREAM
    unsigned long long fd_tiles=0;
#endif
    template<class T> void put(T *dst, const void *src, size_t n, size_t cols = 1)
    {
        const size_t bytes = product(product(n, cols), sizeof(T));
        CHECK(hipMemcpyAsync(dst, src, bytes, hipMemcpyHostToDevice, stream));
        up = add(up, bytes);
        return;
    }
    template<class T> void get(void *dst, const T *src, size_t n, size_t cols = 1)
    {
        const size_t bytes = product(product(n, cols), sizeof(T));
        CHECK(hipMemcpyAsync(dst, src, bytes, hipMemcpyDeviceToHost, stream));
        down = add(down, bytes);
        return;
    }
};

enum Op { density, newd, force, stress };
const char *const names[] = {"density", "newd", "force", "stress"};
struct Context {
    std::mutex mutex;
    bool poisoned = false;
    hipStream_t stream{};
    char arch[256]{};
    int ng, nat, npair, nterm, nr, ncol, ny;
    int packed = 0, ntask = 0, ng_new, ng_vec, batch_new, batch_vec;
    double omega, tpiba, dq;
    unsigned long long calls[4]{}, h2d = 0, d2h = 0;
    double host_wall[4]{}, open_wall = 0.0; // includes all runtime/stream waits in this C entry
    size_t partial_count = 0, derivative_bytes = 0;
    void *base = nullptr, *derivative_base = nullptr;
    // Shared by the legacy streamed stress and the independent host-dY stress.
    // Allocation remains lazy: merely opening a context allocates none of it.
    void *stream_base = nullptr;
    double *sgg{}, *sdy{}, *spart{}, *sacc{};
    unsigned *sfault{};
    int swidth{}, sbatch{}, symax{};
    size_t sbytes{};
    unsigned long long stensors{};
    void bind_stream(Arena &a) {
        sgg=a.take<double>(ng);
        sdy=a.take<double>(swidth,3*size_t(ny));
        spart=a.take<double>(9*size_t(tiles_for(swidth,threads)),sbatch);
        sacc=a.take<double>(9); sfault=a.take<unsigned>(1);
        return;
    }
    Z *q{}, *phase{}, *field{}, *derivative{};
    double *g{}, *qmod{}, *ylm{}, *rad{}, *cr{}, *ci{}, *dylm{}, *w{}, *out{}, *partial{};
    int *rowptr{}, *harm{}, *col{};
    Atom *atoms{};
    PairTile *tasks{};

    void bind(Arena &a)
    {
        q = a.take<Z>(ng, npair);
        phase = a.take<Z>(ng, nat);
        g = a.take<double>(3, ng);
        qmod = a.take<double>(ng);
        ylm = a.take<double>(ng, ny);
        rad = a.take<double>(nr, ncol);
        rowptr = a.take<int>(size_t(npair)+1);
        harm = a.take<int>(nterm);
        col = a.take<int>(nterm);
        cr = a.take<double>(nterm);
        ci = a.take<double>(nterm);
        atoms = a.take<Atom>(nat);
        tasks = a.take<PairTile>(ntask);
        field = a.take<Z>(ng); // rho or V; never a wavefunction
        w = a.take<double>(packed);
        out = a.take<double>(std::max(size_t(packed), size_t(3)*nat));
        partial = a.take<double>(partial_count);
        return;
    }
    void bind_derivative(Arena &a)
    {
        derivative = a.take<Z>(ng, npair);
        dylm = a.take<double>(ng, ny);
        return;
    }
    void table(int idir)
    {
        CHECK(qe_aug_table_launch(stream, ng, npair, nr, omega, tpiba, dq, g, qmod, ylm,
              idir < 0 ? nullptr : dylm, rad, rowptr, harm, col, cr, ci, idir,
              idir < 0 ? q : derivative));
        return;
    }
    void plan(int max_y)
    {
        // Only the two dense species tables scale as ng*npair. One shared
        // partial window, <=8 MiB even for very large atom/packed counts.
        constexpr int cap = (8 << 20)/sizeof(double);
        symax = max_y;
        swidth = std::min(qe_aug_stream::tile_g,ng);
        sbatch = std::min({max_y,qe_aug_stream::tasks_per_batch,ntask});
        ng_new = std::min(1024, tiles_for(ng, 8*threads));
        ng_vec = std::min(4096, tiles_for(ng, threads));
        batch_new = std::min({ntask, max_y, cap/(pairs_per_tile*ng_new)});
        batch_vec = std::min({nat, max_y, cap/(3*ng_vec)});
        partial_count = std::max(size_t(batch_new)*pairs_per_tile*ng_new,
                                 size_t(batch_vec)*3*ng_vec);
        return;
    }
    int dispose() noexcept
    {
        if (!stream && !base && !derivative_base) return 0;
        int rc = hip_error(hipSetDevice(0), "cleanup: select device");
        if (stream) rc |= hip_error(hipStreamSynchronize(stream), "cleanup: drain stream");
        if (stream_base) rc |= hip_error(hipFree(stream_base), "cleanup: free streamed stress workspace");
        stream_base = nullptr;
        if (derivative_base) rc |= hip_error(hipFree(derivative_base), "cleanup: free derivative");
        if (base) rc |= hip_error(hipFree(base), "cleanup: free context allocation");
        if (stream) rc |= hip_error(hipStreamDestroy(stream), "cleanup: destroy stream");
        derivative_base = base = nullptr;
        stream = nullptr;
        return rc;
    }
    ~Context() { dispose(); } // also drains incomplete opens before host inputs expire
};

// A full stress tensor is validated after its fence, before issuing any completion record.
template<class F> int run(void *ctx, Op op, F f, const double *tensor_result=nullptr, bool hostdy=false) noexcept
{
    if (!ctx) return error("null context");
    return boundary([&] {
        Context &c = *static_cast<Context *>(ctx);
        std::lock_guard<std::mutex> lock(c.mutex);
        if (c.poisoned) return error("context failed previously; do not replay");
        Transfers t{c.stream};
        const auto begin = std::chrono::steady_clock::now();
        try {
            CHECK(hipSetDevice(0)); // current device is thread-local
            f(c, t);
            CHECK(hipStreamSynchronize(c.stream));
            if (tensor_result) {
                for (int j=0;j<9;++j) if (!std::isfinite(tensor_result[j])) fail("invalid streamed stress");
                ++c.stensors;
                if (hostdy) {
                    std::fprintf(stderr,"QE_DCU_AUG_HOSTDY executed=stress3_dy tensors=%llu rows=3 ng=%d ny=%d npair=%d "
                            "nat=%d packed=%d pair_tiles=%d tile_g=%d task_batch=%d g_tiles=%d task_batches=%d "
                            "hostdy_tiles=%llu moment_batches=%llu final_reductions=%llu "
                            "workspace_bytes=%zu legacy_derivative_workspace_live_bytes=%zu shared_bare_Q_bytes=%zu "
                            "derivative_pair_table_bytes_for_hostdy=0 dylm_h2d_bytes=%zu h2d_bytes=%zu d2h_bytes=%zu device=0 arch=%s\n",
                            c.stensors,c.ng,c.ny,c.npair,c.nat,c.packed,c.ntask,c.swidth,c.sbatch,
                            tiles_for(c.ng,c.swidth),tiles_for(c.ntask,c.sbatch),t.hostdy_tiles,t.moment_batches,t.final_reductions,c.sbytes,
                            c.derivative_base ? c.derivative_bytes : size_t(0),sizeof(Z)*size_t(c.ng)*c.npair,
                            t.hostdy_up,t.up,t.down,c.arch);
                } else {
#ifdef QE_DCU_AUG_STREAM
                    std::fprintf(stderr,"QE_DCU_AUG_STREAM executed=stress3 tensors=%llu rows=3 ng=%d ny=%d npair=%d "
                            "nat=%d packed=%d pair_tiles=%d tile_g=%d task_batch=%d g_tiles=%d task_batches=%d "
                            "fd_tiles=%llu moment_batches=%llu final_reductions=%llu "
                            "workspace_bytes=%zu legacy_derivative_workspace_live_bytes=%zu shared_bare_Q_bytes=%zu "
                            "derivative_pair_table_bytes_for_stream=0 dylm_h2d_bytes=0 h2d_bytes=%zu d2h_bytes=%zu device=0 arch=%s\n",
                            c.stensors,c.ng,c.ny,c.npair,c.nat,c.packed,c.ntask,c.swidth,c.sbatch,
                            tiles_for(c.ng,c.swidth),tiles_for(c.ntask,c.sbatch),t.fd_tiles,t.moment_batches,t.final_reductions,c.sbytes,
                            c.derivative_base ? c.derivative_bytes : size_t(0),sizeof(Z)*size_t(c.ng)*c.npair,t.up,t.down,c.arch);
#endif
                }
            }
        } catch (...) {
            c.poisoned = true;
            hip_error(hipStreamSynchronize(c.stream), "draining after operator failure");
            error("operator failed; output may be incomplete; no CPU replay");
            throw;
        }
        // Every path here has a nonempty contraction, a result copy and a
        // successful fence. No setup, enqueue-only or error path emits this.
        c.host_wall[op] += std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        c.h2d += t.up;
        c.d2h += t.down;
        if (c.calls[op]++ == 0)
            std::fprintf(stderr, "QE_DCU_AUG executed=%s ng=%d nat=%d npair=%d packed=%d "
                         "h2d_bytes=%zu d2h_bytes=%zu device=0 arch=%s\n",
                         names[op], c.ng, c.nat, c.npair, c.packed, t.up, t.down, c.arch);
        return 0;
    });
}
} // namespace

extern "C" int qe_aug_open(void **ctx, int ng, int nat, int npair, int nterm, int nr, int ncol,
        int ny, double omega, double tpiba, double dq, const double *g, const double *qmod,
        const double *ylm, const double *rad, const int *rowptr, const int *harm, const int *col,
        const double *cr, const double *ci, const int *first, const int *count, const void *phase)
{
    if (!ctx) return error("null context output");
    *ctx = nullptr;
    if (ng <= 0 || nat <= 0 || npair <= 0 || nterm <= 0 || nr < 4 || ncol <= 0 || ny <= 0)
        return error("invalid augmentation dimensions");
    if (!(omega > 0 && tpiba > 0 && dq > 0) || !std::isfinite(omega) || !std::isfinite(tpiba) ||
        !std::isfinite(dq) || !std::isfinite(1.0/dq)) return error("invalid omega, tpiba or dq");
    if (!g || !qmod || !ylm || !rad || !rowptr || !harm || !col || !cr || !ci || !first ||
        !count || !phase) return error("absent immutable input");
    return boundary([&] {
        const auto begin = std::chrono::steady_clock::now();
        // These host staging maps must outlive even a failed queued copy.
        std::vector<Atom> atoms;
        std::vector<PairTile> tasks;
        std::unique_ptr<Context> p(new Context);
        Context &c = *p;
        c.ng = ng; c.nat = nat; c.npair = npair; c.nterm = nterm;
        c.nr = nr; c.ncol = ncol; c.ny = ny; c.omega = omega; c.tpiba = tpiba; c.dq = dq;
        Arena lower, derivative_size; // reject overflowing shapes before dereferencing any array
        c.bind(lower);
        c.bind_derivative(derivative_size);
        c.derivative_bytes = derivative_size.used;
        int devices = 0;
        CHECK(hipGetDeviceCount(&devices));
        if (devices != 1) fail("need exactly one visible gfx936 per rank");
        CHECK(hipSetDevice(0));
        hipDeviceProp_t prop{};
        CHECK(hipGetDeviceProperties(&prop, 0));
        if (std::strncmp(prop.gcnArchName, "gfx936", 6) ||
            (prop.gcnArchName[6] != '\0' && prop.gcnArchName[6] != ':')) fail("device is not gfx936");
        std::snprintf(c.arch, sizeof(c.arch), "%s", prop.gcnArchName);
        size_t available = 0, total = 0;
        CHECK(hipMemGetInfo(&available, &total));
        if (lower.used > available) fail("immutable generation exceeds free device memory");
        if (prop.maxGridSize[1] < 1 || prop.maxThreadsPerBlock < threads ||
            size_t(tiles_for(ng, threads)) > size_t(prop.maxGridSize[0])) fail("grid exceeds device limits");

        if (rowptr[0] != 0 || rowptr[npair] != nterm) fail("invalid term CSR endpoints");
        for (int i = 0; i < npair; ++i)
            if (rowptr[i+1] < rowptr[i] || rowptr[i+1] > nterm) fail("invalid term CSR range");
        for (int j = 0; j < nterm; ++j) {
            if (harm[j] < 0 || harm[j] >= ny || col[j] < 0 || col[j] >= ncol)
                fail("harmonic or radial column outside table");
            if (!std::isfinite(cr[j]) || !std::isfinite(ci[j])) fail("nonfinite term coefficient");
        }
        for (int a = 0; a < nat; ++a) {
            if (first[a] < 0 || first[a] > npair || count[a] < 0 || count[a] > npair-first[a])
                fail("invalid atom pair range");
            if (count[a] > INT_MAX-c.packed) fail("packed atom-pair count exceeds int32");
            c.packed += count[a];
            c.ntask += tiles_for(count[a], pairs_per_tile);
        }
        if (!c.packed) fail("no active atom pairs");
        const double dqi = 1.0/dq;
        for (int i = 0; i < ng; ++i) {
#pragma clang fp contract(off)
            // Both stock stencils must fit, including rounding of qm+4 in
            // dqvan2. Compare before converting to int, even for huge qmod.
            const double x = qmod[i], qm = x*dqi;
            if (!std::isfinite(x) || x < 0 || !(qm < nr-3 && qm+4.0 < double(nr)+1.0))
                fail("invalid qmod or four-point radial stencil");
            for (int j = 0; j < 3; ++j)
                if (!std::isfinite(g[3*size_t(i)+j])) fail("nonfinite G vector");
        }
        c.plan(int(std::min(65535u, unsigned(prop.maxGridSize[1]))));
        Arena need;
        c.bind(need);
        if (need.used > available) fail("context exceeds free device memory");
        atoms.reserve(nat);
        tasks.reserve(c.ntask);
        int offset = 0;
        for (int a = 0; a < nat; ++a) {
            atoms.push_back({first[a], count[a], offset});
            for (int j = 0; j < count[a];) {
                const int live = std::min(pairs_per_tile, count[a]-j);
                tasks.push_back({a, first[a]+j, live, offset+j});
                j += live;
            }
            offset += count[a];
        }
        CHECK(hipStreamCreateWithFlags(&c.stream, hipStreamNonBlocking));
        CHECK(hipMalloc(&c.base, need.used));
        Arena actual(c.base);
        c.bind(actual);
        Transfers t{c.stream};
        t.put(c.g, g, 3, ng);
        t.put(c.qmod, qmod, ng);
        t.put(c.ylm, ylm, ng, ny);
        t.put(c.rad, rad, nr, ncol);
        t.put(c.rowptr, rowptr, size_t(npair)+1);
        t.put(c.harm, harm, nterm);
        t.put(c.col, col, nterm);
        t.put(c.cr, cr, nterm);
        t.put(c.ci, ci, nterm);
        t.put(c.atoms, atoms.data(), nat);
        t.put(c.tasks, tasks.data(), c.ntask);
        t.put(c.phase, phase, ng, nat);
        c.table(-1);
        CHECK(hipStreamSynchronize(c.stream));
        c.h2d = t.up;
        c.open_wall = std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        *ctx = p.release();
        return 0;
    });
}

extern "C" int qe_aug_density(void *ctx, const double *w, void *rho_inout)
{
    if (!w || !rho_inout) return error("absent density argument");
    return run(ctx, density, [&](Context &c, Transfers &t) {
        t.put(c.w, w, c.packed);
        t.put(c.field, rho_inout, c.ng);
        add_density<<<tiles_for(c.ng, threads), threads, 0, c.stream>>>(c.ng, c.nat, c.atoms,
                c.q, c.phase, c.w, c.field);
        check(hipGetLastError(), "density launch");
        t.get(rho_inout, c.field, c.ng);
    });
}

extern "C" int qe_aug_newd(void *ctx, const void *v_g, double *packed_out)
{
    if (!v_g || !packed_out) return error("absent newd argument");
    return run(ctx, newd, [&](Context &c, Transfers &t) {
        t.put(c.field, v_g, c.ng);
        for (int first = 0; first < c.ntask;) {
            const int live = std::min(c.batch_new, c.ntask-first);
            const PairTile *tasks = c.tasks+first;
            newd_partial<<<dim3(c.ng_new, live), threads, 0, c.stream>>>(c.ng, tasks, c.q,
                    c.phase, c.field, c.partial);
            check(hipGetLastError(), "newd partial launch");
            finish<true><<<pairs_per_tile*live, threads, 0, c.stream>>>(c.ng_new, tasks, c.omega,
                    c.partial, c.out);
            check(hipGetLastError(), "newd finish launch");
            first += live;
        }
        t.get(packed_out, c.out, c.packed);
    });
}

extern "C" int qe_aug_force(void *ctx, const double *w, const void *v_g, double *out_3_nat)
{
    if (!w || !v_g || !out_3_nat) return error("absent force argument");
    return run(ctx, force, [&](Context &c, Transfers &t) {
        t.put(c.w, w, c.packed);
        t.put(c.field, v_g, c.ng);
        for (int first = 0; first < c.nat;) {
            const int live = std::min(c.batch_vec, c.nat-first);
            moment_partial<false><<<dim3(c.ng_vec, live), threads, 0, c.stream>>>(c.ng, c.nat,
                    first, c.atoms, c.q, c.phase, c.w, c.field, c.g, c.tpiba, c.partial);
            check(hipGetLastError(), "force partial launch");
            finish<false><<<3*live, threads, 0, c.stream>>>(c.ng_vec, nullptr, -c.omega,
                    c.partial, c.out+size_t(3)*first);
            check(hipGetLastError(), "force finish launch");
            first += live;
        }
        t.get(out_3_nat, c.out, 3, c.nat);
    });
}

extern "C" int qe_aug_stress(void *ctx, int idir, const double *dylm, const double *w,
                             const void *v_g, double *out_3)
{
    if (idir < 0 || idir > 2 || !dylm || !w || !v_g || !out_3) return error("invalid stress argument");
    return run(ctx, stress, [&](Context &c, Transfers &t) {
        if (!c.derivative_base) {
            CHECK(hipMalloc(&c.derivative_base, c.derivative_bytes));
            Arena scratch(c.derivative_base);
            c.bind_derivative(scratch);
        }
        t.put(c.dylm, dylm, c.ng, c.ny);
        t.put(c.w, w, c.packed);
        t.put(c.field, v_g, c.ng);
        c.table(idir); // overwrite the same derivative table, never the bare Q
        moment_partial<true><<<c.ng_vec, threads, 0, c.stream>>>(c.ng, c.nat, 0, c.atoms,
                c.derivative, c.phase, c.w, c.field, c.g, c.tpiba, c.partial);
        check(hipGetLastError(), "stress partial launch");
        finish<false><<<3, threads, 0, c.stream>>>(c.ng_vec, nullptr, -c.omega, c.partial, c.out);
        check(hipGetLastError(), "stress finish launch");
        t.get(out_3, c.out, 3);
    });
}

#include "dcu_aug_stream.inc"

extern "C" int qe_aug_close(void *ctx)
{
    if (!ctx) return error("null context at close");
    return boundary([&] {
        // As with any owning C handle, the caller must stop submitting work
        // before destroying it. No process-exit destructor calls HIP.
        std::unique_ptr<Context> c(static_cast<Context *>(ctx));
        std::lock_guard<std::mutex> lock(c->mutex);
        const int rc = c->dispose();
        std::fprintf(stderr, "QE_DCU_AUG stats=TOTAL ng=%d nat=%d npair=%d density_calls=%llu "
                     "newd_calls=%llu force_calls=%llu stress_calls=%llu h2d_bytes=%llu "
                     "d2h_bytes=%llu device=0 arch=%s\n", c->ng, c->nat, c->npair,
                     c->calls[density], c->calls[newd], c->calls[force], c->calls[stress],
                     c->h2d, c->d2h, c->arch);
        std::fprintf(stderr, "QE_DCU_AUG host_wall open_s=%.6f density_s=%.6f newd_s=%.6f force_s=%.6f stress_s=%.6f\n",
                     c->open_wall, c->host_wall[density], c->host_wall[newd],
                     c->host_wall[force], c->host_wall[stress]);
        return rc || c->poisoned ? 1 : 0;
    });
}


// Resident core-density contraction for PH dynmat_nlcc.  The host cache is
// uploaded once per q; each row uploads only dvaux and receives 66 scalars.
namespace {
struct CoreDotZ { double x, y; };
static_assert(sizeof(CoreDotZ) == 16, "expected interleaved complex binary64");
struct CoreDotCache {
    std::mutex mutex;
    CoreDotZ *core = nullptr;
    CoreDotZ *aux = nullptr;
    size_t core_bytes = 0, aux_bytes = 0;
};
CoreDotCache &core_dot_cache() { static CoreDotCache entry; return entry; }

__global__ void core_dot_kernel(int n, int cols, const CoreDotZ *a, const CoreDotZ *b,
                                CoreDotZ *out)
{
    const int col = blockIdx.x;
    if (col >= cols) return;
    CoreDotZ sum{0.0,0.0};
    for (int i = threadIdx.x; i < n; i += blockDim.x) {
        const size_t j = size_t(i) + size_t(col)*n;
        const CoreDotZ x = a[i], y = b[j];
        sum.x += x.x*y.x + x.y*y.y;
        sum.y += x.x*y.y - x.y*y.x;
    }
    __shared__ CoreDotZ partial[256];
    partial[threadIdx.x] = sum;
    __syncthreads();
    for (int step = blockDim.x/2; step > 0; step >>= 1) {
        if (threadIdx.x < step) {
            partial[threadIdx.x].x += partial[threadIdx.x+step].x;
            partial[threadIdx.x].y += partial[threadIdx.x+step].y;
        }
        __syncthreads();
    }
    if (threadIdx.x == 0) out[col] = partial[0];
}
}

extern "C" int qe_dcu_core_cache_sync(void *host, int n, int cols)
{
    if (!host || n <= 0 || cols <= 0) return 1;
    const size_t bytes = size_t(n)*cols*sizeof(CoreDotZ);
    try {
        auto &c = core_dot_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (bytes > c.core_bytes) {
            if (c.core) { hipFree(c.core); c.core = nullptr; }
            c.core_bytes = 0;
            if (hipMalloc(&c.core, bytes) != hipSuccess) return 2;
            c.core_bytes = bytes;
        }
        if (hipMemcpy(c.core, host, bytes, hipMemcpyHostToDevice) != hipSuccess) return 3;
        return hipDeviceSynchronize() == hipSuccess ? 0 : 4;
    } catch (...) { return 5; }
}

extern "C" int qe_dcu_core_dots(void *host_aux, int n, int cols, void *host_out)
{
    if (!host_aux || !host_out || n <= 0 || cols <= 0) return 1;
    const size_t bytes = size_t(n)*sizeof(CoreDotZ), out_bytes = size_t(cols)*sizeof(CoreDotZ);
    CoreDotZ *device_out = nullptr;
    try {
        auto &c = core_dot_cache();
        std::lock_guard<std::mutex> lock(c.mutex);
        if (!c.core || c.core_bytes < size_t(n)*cols*sizeof(CoreDotZ)) return 6;
        if (bytes > c.aux_bytes) {
            if (c.aux) { hipFree(c.aux); c.aux = nullptr; }
            c.aux_bytes = 0;
            if (hipMalloc(&c.aux, bytes) != hipSuccess) return 7;
            c.aux_bytes = bytes;
        }
        if (hipMalloc(&device_out, out_bytes) != hipSuccess) return 11;
        if (hipMemcpy(c.aux, host_aux, bytes, hipMemcpyHostToDevice) != hipSuccess) { hipFree(device_out); return 8; }
        core_dot_kernel<<<cols,256>>>(n, cols, c.aux, c.core, device_out);
        if (hipGetLastError() != hipSuccess) { hipFree(device_out); return 12; }
        if (hipMemcpy(host_out, device_out, out_bytes, hipMemcpyDeviceToHost) != hipSuccess) { hipFree(device_out); return 13; }
        if (hipFree(device_out) != hipSuccess) return 14;
        return hipDeviceSynchronize() == hipSuccess ? 0 : 4;
    } catch (...) {
        if (device_out) hipFree(device_out);
        return 10;
    }
}
