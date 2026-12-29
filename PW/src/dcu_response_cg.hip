/* SPDX-License-Identifier: GPL-2.0-only
 * One-rank, scalar complex-k implementation of LR_Modules/{cgsolve_all,cg_psi}.
 * The Fortran caller establishes operator eligibility; op_begin refreshes its
 * data for this solve. A nonzero return is an error, not a CPU fallback request.
 */
#include "dcu_response_device.h"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <mutex>
#include <vector>
#include <sys/resource.h>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE DCU PCG requires IEEE arithmetic and nonfinite checks"
#endif

namespace {
using std::size_t;
using Z = double2; // Fortran complex(DP) is transferred as bytes, never dereferenced on the host.
static_assert(sizeof(int) == 4 && sizeof(size_t) >= 8 && sizeof(double) == 8 &&
              std::numeric_limits<double>::is_iec559 && sizeof(Z) == 2*sizeof(double),
              "expected DTK LP64 and QE FP64 complex ABI");
constexpr unsigned threads = 256;

// A compact column retains its original QE band and its slot in the PREVIOUS
// direction array. Compaction never writes into the array being read.
struct Slot { int band, previous; double beta; };
enum : unsigned { nonzero = 1, bad_metric = 2, bad_vector = 4, bad_dots = 8,
                  bad_curvature = 16, bad_lambda = 32 };
struct Norm { double rho; unsigned flags; };
struct Dots { double hg, hah; };

__device__ inline double real_dot(Z u, Z v) { return u.x*v.x + u.y*v.y; }
__device__ inline bool finite_z(Z z) { return isfinite(z.x) && isfinite(z.y); }
__device__ inline Norm combine(Norm a, Norm b) { return {a.rho+b.rho, a.flags|b.flags}; }
__device__ inline Dots combine(Dots a, Dots b) { return {a.hg+b.hg, a.hah+b.hah}; }

template<class T>
__device__ inline T band_sum(T local, T *partial)
{
    const unsigned lane = threadIdx.x;
    partial[lane] = local;
    __syncthreads();
    for (unsigned d = threads/2; d; d /= 2) {
        if (lane < d) partial[lane] = combine(partial[lane], partial[lane+d]);
        __syncthreads();
    }
    return partial[0];
}

__device__ inline void add_norm(Norm &s, Z g, double diag)
{
    const bool nz = g.x != 0.0 || g.y != 0.0;
    if (nz) s.flags |= nonzero;
    if (!finite_z(g)) s.flags |= bad_vector;
    if (!isfinite(diag) || (nz && diag <= 0.0)) s.flags |= bad_metric;
    // cg_psi MULTIPLIES by h_diag. This is Re[(M^-1 g)^dagger g], not ||g||^2.
    const Z mg{diag*g.x, diag*g.y};
    s.rho += real_dot(mg, g);
    return;
}

__global__ void initial_residual(int n, const Z *x, const Z *rhs, const double *diag,
                                 Z *g, Norm *report)
{
    const size_t b = blockIdx.x, off = b*n;
    Norm sum{};
    for (size_t i = threadIdx.x; i < size_t(n); i += threads) {
        const size_t j = off+i;
        const Z r{g[j].x-rhs[j].x, g[j].y-rhs[j].y}; // g entered as A*x, even for a warm start
        g[j] = r;
        if (!finite_z(x[j])) sum.flags |= bad_vector;
        add_norm(sum, r, diag[j]);
    }
    __shared__ Norm partial[threads];
    sum = band_sum(sum, partial);
    if (threadIdx.x == 0) report[b] = sum;
    return;
}

__global__ void form_direction(int n, int m, bool first, const Slot *selection,
                               const Z *g, const double *diag, const double *e,
                               const Z *previous, Z *packed, double *shifts)
{
    const size_t i = size_t(blockIdx.x)*threads + threadIdx.x;
    if (i >= size_t(n)) return;
    for (size_t col = blockIdx.y; col < size_t(m); col += gridDim.y) {
        const Slot s = selection[col];
        const size_t j = size_t(s.band)*n+i;
        const Z r = g[j];
        const double d = diag[j];
        Z h{-(d*r.x), -(d*r.y)};
        if (!first) {
            const Z old = previous[size_t(s.previous)*n+i];
            h.x += s.beta*old.x;
            h.y += s.beta*old.y;
        }
        packed[col*n+i] = h;
        if (i == 0) shifts[col] = e[s.band];
    }
    return;
}

// One block owns a band (including its two real dot products). Fuse the
// update and the next rho to require just one control round trip per step.
__global__ void take_step(int n, const Slot *selection, const Z *h, const Z *ah,
                          Z *x, Z *g, const double *diag, Norm *report)
{
    const size_t col = blockIdx.x, src = col*n, dst = size_t(selection[col].band)*n;
    Dots dots{};
    for (size_t i = threadIdx.x; i < size_t(n); i += threads) {
        const Z p = h[src+i];
        dots.hg += real_dot(p, g[dst+i]);
        dots.hah += real_dot(p, ah[src+i]);
    }
    __shared__ Dots products[threads];
    dots = band_sum(dots, products);
    __shared__ double lambda;
    __shared__ unsigned fault;
    if (threadIdx.x == 0) {
        fault = 0;
        if (!isfinite(dots.hg) || !isfinite(dots.hah)) fault = bad_dots;
        else if (dots.hah <= 0.0) fault = bad_curvature;
        else {
            lambda = -dots.hg/dots.hah;
            if (!isfinite(lambda)) fault = bad_lambda;
        }
        if (fault) report[col] = {0.0, fault};
    }
    __syncthreads();
    if (fault) return; // uniform; exact convergence was handled BEFORE this operator

    Norm sum{};
    for (size_t i = threadIdx.x; i < size_t(n); i += threads) {
        const size_t j = dst+i;
        const Z p = h[src+i], a = ah[src+i];
        const Z xx{x[j].x+lambda*p.x, x[j].y+lambda*p.y};
        const Z r{g[j].x+lambda*a.x, g[j].y+lambda*a.y};
        x[j] = xx;
        g[j] = r;
        if (!finite_z(xx)) sum.flags |= bad_vector;
        add_norm(sum, r, diag[j]);
    }
    __shared__ Norm partial[threads];
    sum = band_sum(sum, partial);
    if (threadIdx.x == 0) report[col] = sum;
    return;
}

struct Failure {};
[[noreturn]] void fail(const char *why)
{
    std::fprintf(stderr, "qe_dcu_cgsolve: %s\n", why);
    throw Failure{};
}
void log_hip(hipError_t rc, const char *what)
{
    const char *why = hipGetErrorString(rc);
    std::fprintf(stderr, "qe_dcu_cgsolve: %s: HIP %d (%s)\n", what, int(rc), why ? why : "unknown");
    return;
}
void check(hipError_t rc, const char *what)
{
    if (rc != hipSuccess) { log_hip(rc, what); throw Failure{}; }
}
#define HIP_CHECK(call) check((call), #call)
void check_op(int rc, const char *what)
{
    if (rc) { std::fprintf(stderr, "qe_dcu_cgsolve: %s returned %d\n", what, rc); throw Failure{}; }
}
void check_norm(Norm s, int band, int steps)
{
    const char *why = nullptr;
    if (s.flags & bad_dots) why = "nonfinite direction dot product";
    else if (s.flags & bad_curvature) why = "nonpositive Re(h^dagger A h)";
    else if (s.flags & bad_lambda) why = "nonfinite step";
    else if (s.flags & bad_vector) why = "nonfinite x or residual";
    else if (s.flags & bad_metric) why = "invalid diagonal preconditioner";
    else if (!std::isfinite(s.rho) || s.rho < 0.0 || (s.rho == 0.0 && (s.flags & nonzero)))
        why = "invalid preconditioned residual norm";
    if (why) {
        std::fprintf(stderr, "qe_dcu_cgsolve: %s (band=%d step=%d rho=%.17g)\n", why, band+1, steps, s.rho);
        throw Failure{};
    }
}

constexpr size_t byte_limit = size_t(std::numeric_limits<std::ptrdiff_t>::max());
size_t product(size_t a, size_t b)
{
    if (b && a > byte_limit/b) fail("array byte extent overflows");
    return a*b;
}
bool overlap(const void *p, size_t np, const void *q, size_t nq)
{
    const auto a = reinterpret_cast<std::uintptr_t>(p), b = reinterpret_cast<std::uintptr_t>(q);
    return a <= b ? b-a < np : a-b < nq;
}

struct Work {
    Z *x, *g, *p, *ap, *bec;
    double *diag, *e, *eu;
    Slot *selection;
    Norm *report;
    Work(void *slab, size_t words, int nb, int nkb) :
        x(static_cast<Z *>(slab)), g(x+words), p(g+words), ap(p+words), bec(ap+words),
        diag(reinterpret_cast<double *>(bec+size_t(nkb)*nb)), e(diag+words), eu(e+nb),
        selection(reinterpret_cast<Slot *>(eu+nb)), report(reinterpret_cast<Norm *>(selection+nb)) {}

    static size_t bytes(size_t words, int nb, int nkb) {
        static_assert(alignof(Slot) <= alignof(double) && alignof(Norm) <= alignof(double), "slab alignment");
        const size_t waves = product(words, 4*sizeof(Z)+sizeof(double));
        const size_t bands = product(size_t(nb), 2*sizeof(double)+sizeof(Slot)+sizeof(Norm));
        const size_t becs = product(product(size_t(nkb), size_t(nb)), sizeof(Z));
        if (waves > byte_limit-bands || waves+bands > byte_limit-becs) fail("workspace extent overflows");
        return waves+bands+becs;
    }
};

bool enabled(const char *name)
{
    const char *flag = std::getenv(name);
    return flag && flag[0] == '1' && flag[1] == '\0';
}
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
double process_user_time()
{
    struct rusage times{};
    if (getrusage(RUSAGE_SELF, &times) != 0) return -1.0;
    return double(times.ru_utime.tv_sec) + 1.0e-6*double(times.ru_utime.tv_usec);
}
struct Result {
    int iterations = 0, operators = 0, kter = 0, conv = 0;
    double anorm = 0.0, norm_return_wall = 0.0;
    // Only explicit PCG control copies (Slot H2D, Norm D2H), including the
    // initial norm. Excludes once-per-solve wave/physics data and launch arguments.
    unsigned long long op_columns = 0, ctrl_h2d = 0, ctrl_d2h = 0;
};
struct Totals {
    unsigned long long solves = 0, converged = 0, operators = 0, columns = 0, h2d = 0, d2h = 0, user_samples = 0;
    double wall = 0.0, norm_returns = 0.0, user = 0.0;
    void add(const Result &r, double dt, double user_start) {
        ++solves; converged += r.conv; operators += r.operators; columns += r.op_columns;
        h2d += r.ctrl_h2d; d2h += r.ctrl_d2h; wall += dt; norm_returns += r.norm_return_wall;
        const double user_end = process_user_time();
        if (user_start >= 0.0 && user_end >= user_start) { user += user_end-user_start; ++user_samples; }
        return;
    }
    // Host-only, on normal process exit. The wall-clock interval for a norm
    // return includes outstanding stream work + the scalar D2H + sync. User
    // CPU time is for the entire process, not GPU time or an idle estimate.
    ~Totals() {
        if (solves) std::fprintf(stderr, "QE_DCU_CG stats=TOTAL completed_solves=%llu converged_solves=%llu "
                                 "operators=%llu operator_columns=%llu ctrl_H2D_bytes=%llu ctrl_D2H_bytes=%llu "
                                 "host_cg_wall_s=%.9f norm_return_wall_s=%.9f process_user_s=%.9f "
                                 "process_user_samples=%llu\n",
                                 solves, converged, operators, columns, h2d, d2h, wall, norm_returns, user, user_samples);
    }
};

// The stream and slab live until process exit. No HIP calls in static
// destructors. Only capacities are reusable: ALL numerical inputs are fresh.
struct Cache {
    std::mutex mutex;
    bool poisoned = false, reported = false;
    hipStream_t stream{};
    hipDeviceProp_t prop{};
    void *slab = nullptr;
    size_t capacity = 0;
    std::vector<Slot> slots;
    std::vector<Norm> norms;
    std::vector<double> rhoold;
    Totals totals;

    void prepare(size_t need, int n, int nb) {
        if (!stream) {
            int count = 0;
            HIP_CHECK(hipGetDeviceCount(&count));
            if (count != 1) fail("need exactly one visible device per rank");
        }
        HIP_CHECK(hipSetDevice(0)); // current device is thread-local
        if (!stream) {
            HIP_CHECK(hipGetDeviceProperties(&prop, 0));
            HIP_CHECK(hipStreamCreateWithFlags(&stream, hipStreamNonBlocking));
        }
        // A HIP dispatch dimension is at most UINT_MAX work-items, not just blocks.
        if (prop.maxThreadsPerBlock < int(threads) || prop.maxThreadsDim[0] < int(threads) ||
            unsigned(nb) > UINT_MAX/threads || unsigned(nb) > unsigned(prop.maxGridSize[0]) ||
            1+(unsigned(n)-1)/threads > unsigned(prop.maxGridSize[0]) || prop.maxGridSize[1] < 1)
            fail("PCG launch dimensions exceed device limits");
        if (capacity < need) {
            if (slab) {
                const auto rc = hipFree(slab); // stream was drained at the previous solve boundary
                if (rc != hipSuccess) poisoned = true;
                check(rc, "hipFree(old PCG slab)");
                slab = nullptr; capacity = 0;
            }
            HIP_CHECK(hipMalloc(&slab, need));
            capacity = need;
        }
        slots.resize(nb); norms.resize(nb); rhoold.resize(nb);
    }
};

void copy_columns(void *dst, size_t dp, const void *src, size_t sp, size_t width, int nb,
                  hipMemcpyKind kind, hipStream_t stream)
{
    if (nb == 1 || (dp == width && sp == width))
        HIP_CHECK(hipMemcpyAsync(dst, src, width*nb, kind, stream));
    else
        HIP_CHECK(hipMemcpy2DAsync(dst, dp, src, sp, width, nb, kind, stream));
    return;
}

Result solve(Cache &c, void *ctx, int lda, int n, int nb, int nkb, const double *e, const double *hdiag,
             const void *rhs, void *x, void *dbecq, double ethr, int maxter, bool measure)
{
    Work d(c.slab, size_t(n)*nb, nb, nkb);
    const auto s = c.stream;
    const size_t width = size_t(n)*sizeof(Z), pitch = size_t(lda)*sizeof(Z);
    copy_columns(d.x, width, x, pitch, width, nb, hipMemcpyHostToDevice, s);
    copy_columns(d.p, width, rhs, pitch, width, nb, hipMemcpyHostToDevice, s); // scratch until first norm
    copy_columns(d.diag, size_t(n)*sizeof(double), hdiag, size_t(lda)*sizeof(double),
                 size_t(n)*sizeof(double), nb, hipMemcpyHostToDevice, s);
    HIP_CHECK(hipMemcpyAsync(d.e, e, size_t(nb)*sizeof(double), hipMemcpyHostToDevice, s));
    Result result;
    check_op(qe_dcu_op_apply(ctx, nb, d.x, d.e, d.g), "initial op_apply");
    ++result.operators; result.op_columns += nb;
    initial_residual<<<nb, threads, 0, s>>>(n, d.x, d.p, d.diag, d.g, d.report);
    check(hipGetLastError(), "initial_residual launch");

    for (int j = 0; j < nb; ++j) c.slots[j].band = j;
    auto receive_norms = [&](int live, int steps) {
        const size_t bytes = size_t(live)*sizeof(Norm);
        const auto start = measure ? Clock::now() : Clock::time_point{};
        HIP_CHECK(hipMemcpyAsync(c.norms.data(), d.report, bytes, hipMemcpyDeviceToHost, s));
        HIP_CHECK(hipStreamSynchronize(s));
        if (measure) result.norm_return_wall += elapsed(start);
        result.ctrl_d2h += bytes;
        for (int j = 0; j < live; ++j) check_norm(c.norms[j], c.slots[j].band, steps);
    };
    receive_norms(nb, 0);
    double kter_eff = 0.0;
    int m = nb;
    for (int iter = 1; iter <= maxter; ++iter) {
        result.iterations = iter;
        kter_eff += double(m)/double(nb); // includes bands converging on THIS check
        // QE scans downwards: the last assignment is the lowest still-active
        // input band, not the largest norm or necessarily a nonconverged band.
        result.anorm = std::sqrt(c.norms[0].rho);
        int keep = 0;
        for (int j = 0; j < m; ++j) {
            const double rho = c.norms[j].rho;
            if (std::sqrt(rho) < ethr) continue;
            const int b = c.slots[j].band;
            double beta = 0.0;
            if (iter != 1) {
                if (!(c.rhoold[b] > 0.0) || !std::isfinite(c.rhoold[b])) fail("invalid previous rho");
                beta = rho/c.rhoold[b];
                if (!std::isfinite(beta)) fail("nonfinite direction coefficient");
            }
            c.rhoold[b] = rho;
            c.slots[keep++] = {b, j, beta}; // keep-1 <= j; stable order
        }
        m = keep;
        if (!m) { result.conv = 1; break; }

        const size_t bytes = size_t(m)*sizeof(Slot);
        HIP_CHECK(hipMemcpyAsync(d.selection, c.slots.data(), bytes, hipMemcpyHostToDevice, s));
        result.ctrl_h2d += bytes;
        const dim3 grid(1+(unsigned(n)-1)/threads, std::min(unsigned(m), unsigned(c.prop.maxGridSize[1])));
        // The operator forms the direction and scatters it in one pass.  The
        // old direction panel is then reused for A*h; swap restores the accepted
        // h=d.p, A*h=d.ap convention for take_step and the next iteration.
        check_op(qe_dcu_op_apply_direction(ctx, m, d.g, d.diag, d.e, d.p, d.selection,
                                           iter == 1, d.ap, d.eu, d.p), "direction op_apply");
        std::swap(d.p, d.ap);
        ++result.operators; result.op_columns += m;
        take_step<<<m, threads, 0, s>>>(n, d.selection, d.p, d.ap, d.x, d.g, d.diag, d.report);
        check(hipGetLastError(), "take_step launch");
        // Validate even the last update. On exhaustion QE returns x AFTER
        // that update but anorm/conv from BEFORE it: do not add a norm pass.
        receive_norms(m, iter);
    }
    result.kter = static_cast<int>(kter_eff); // truncate as in the Fortran assignment
    if (dbecq && nkb) {
        check_op(qe_dcu_op_project(ctx, nb, d.x, d.bec), "final beta projection");
        HIP_CHECK(hipMemcpyAsync(dbecq, d.bec, size_t(nkb)*nb*sizeof(Z), hipMemcpyDeviceToHost, s));
    }
    copy_columns(x, pitch, d.x, width, width, nb, hipMemcpyDeviceToHost, s);
    HIP_CHECK(hipStreamSynchronize(s));
    return result;
}
} // namespace

extern "C" int qe_dcu_cgsolve(int nx, int ny, int nz, int lda, int n, int nb, int k, int nkb,
                              const int *map1, const double *v, const double *t, const void *beta,
                              const double *dmat, const double *qmat, const void *ev, double alpha,
                              const double *e, const double *hdiag, const void *rhs, void *x,
                              double ethr, int maxter, int *kter, int *conv, double *anorm, void *dbecq)
{
    try {
        static Cache c;
        std::lock_guard<std::mutex> lock(c.mutex);
        if (!kter || !conv || !anorm || overlap(kter, sizeof(*kter), conv, sizeof(*conv)) ||
            overlap(kter, sizeof(*kter), anorm, sizeof(*anorm)) ||
            overlap(conv, sizeof(*conv), anorm, sizeof(*anorm))) fail("invalid/aliased scalar outputs");
        *kter = 0; *conv = 0; *anorm = std::numeric_limits<double>::quiet_NaN();
        if (nx <= 0 || ny <= 0 || nz <= 0 || n < 0 || lda < n || nb < 0 || k < 0 || nkb < 0 ||
            nx > INT_MAX/ny || nx*ny > INT_MAX/nz || n > nx*ny*nz) fail("invalid dimensions");
        if (maxter < 1 || maxter > 400 || !std::isfinite(ethr) || ethr <= 0.0 || !std::isfinite(alpha))
            fail("invalid iteration limit, threshold or alpha");
        if (!n || !nb) { *kter = nb ? 1 : 0; *conv = 1; *anorm = 0.0; return 0; } // no execution trace
        if (!x || !rhs || !hdiag || !e) fail("null PCG array");
        const size_t extent = product(product(size_t(lda), size_t(nb)), sizeof(Z));
        if (overlap(x, extent, rhs, extent)) fail("x and rhs must be disjoint");
        if (dbecq && nkb) {
            const size_t becbytes = product(product(size_t(nkb), size_t(nb)), sizeof(Z));
            if (overlap(dbecq, becbytes, x, extent) || overlap(dbecq, becbytes, rhs, extent) ||
                overlap(dbecq, becbytes, kter, sizeof(*kter)) || overlap(dbecq, becbytes, conv, sizeof(*conv)) ||
                overlap(dbecq, becbytes, anorm, sizeof(*anorm))) fail("dbecq aliases solver input/output");
        }
        const size_t need = Work::bytes(product(size_t(n), size_t(nb)), nb, nkb);
        for (int b = 0; b < nb; ++b) if (!std::isfinite(e[b])) fail("nonfinite band shift");

        if (c.poisoned) fail("backend unavailable after failed stream/context cleanup");
        void *ctx = nullptr;
        try {
            // Optional: no clocks, events, or extra synchronizations on the normal path.
            const bool measure = enabled("QE_DCU_CG_STATS");
            const auto start = measure ? Clock::now() : Clock::time_point{};
            const double user_start = measure ? process_user_time() : -1.0;
            c.prepare(need, n, nb);
            check_op(qe_dcu_op_begin(&ctx, c.stream, nx, ny, nz, lda, n, nb, k, nkb, map1, v, t,
                                     beta, dmat, qmat, ev, alpha), "op_begin");
            if (!ctx) fail("op_begin returned a null context");
            const Result r = solve(c, ctx, lda, n, nb, nkb, e, hdiag, rhs, x, dbecq, ethr, maxter, measure);
            void *finished = ctx;
            ctx = nullptr; // exactly one end for each successful begin
            const int rc = qe_dcu_op_end(finished);
            if (rc) c.poisoned = true;
            check_op(rc, "op_end");
            *kter = r.kter; *conv = r.conv; *anorm = r.anorm;
            if (measure) c.totals.add(r, elapsed(start), user_start);
            if (!c.reported && r.conv && r.operators > 1 && enabled("QE_DCU_CG_TRACE")) {
                std::fprintf(stderr, "QE_DCU_CG resident=PASS device=0 arch=%s npw=%d bands=%d "
                             "iterations=%d kter=%d operators=%d operator_columns=%llu "
                             "iter_wave_H2D=0 iter_wave_D2H=0 ctrl_H2D_bytes=%llu ctrl_D2H_bytes=%llu\n",
                             c.prop.gcnArchName, n, nb, r.iterations, r.kter, r.operators, r.op_columns,
                             r.ctrl_h2d, r.ctrl_d2h);
                c.reported = true;
            }
        } catch (...) {
            // Do not return while asynchronous copies can still access caller
            // memory, or leave the borrowed operator context locked.
            if (c.stream) {
                const auto rc = hipStreamSynchronize(c.stream);
                if (rc != hipSuccess) { c.poisoned = true; log_hip(rc, "draining failed solve"); }
            }
            if (ctx) {
                const int rc = qe_dcu_op_end(ctx);
                if (rc) { c.poisoned = true; std::fprintf(stderr, "qe_dcu_cgsolve: cleanup op_end returned %d\n", rc); }
            }
            throw;
        }
        return 0;
    } catch (const Failure &) {
        return 1; // the failing operation has been reported
    } catch (const std::exception &ex) {
        std::fprintf(stderr, "qe_dcu_cgsolve: %s\n", ex.what());
    } catch (...) {
        std::fprintf(stderr, "qe_dcu_cgsolve: unexpected backend failure\n");
    }
    return 1;
}
