// SPDX-License-Identifier: GPL-2.0-only
// From the QE root (no HIP headers needed):
//   g++ -std=c++14 -Wall -Wextra -pedantic -fsyntax-only PW/tests/dcu_cg_check.cpp
// For the numerical test, link with the objects/libraries providing qe_dcu_cgsolve
// and run ./dcu_cg_check with one visible DCU. No QE data files are needed.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>

extern "C" int qe_dcu_cgsolve(int nx, int ny, int nz, int lda, int n, int nb, int k, int nkb,
                              const int *map1, const double *v, const double *t, const void *beta,
                              const double *dmat, const double *qmat, const void *ev, double alpha,
                              const double *e, const double *hdiag, const void *rhs, void *x,
                              double ethr, int maxter, int *kter, int *conv, double *anorm, void *dbecq);

namespace {
using Z = std::complex<double>;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(Z) == 2 * sizeof(double) &&
              std::numeric_limits<double>::digits == 53, "expected QE interleaved complex(DP)");
constexpr int nx = 3, ny = 4, nz = 5, volume = nx*ny*nz;
constexpr int n = 8, lda = 13, max_nb = 11, max_k = 3, max_nkb = 4, guard = 5;
constexpr double alpha = 1.13, ethr = 1.e-13, tol = 1.e-10;
struct Shape { int nb, k, nkb; };
struct Data {
    std::array<int, n + guard> map;
    std::array<double, volume + guard> v;
    std::array<double, lda + guard> t;
    std::array<Z, lda*max_nkb + guard> beta;
    std::array<double, max_nkb*max_nkb + guard> d, q;
    std::array<Z, lda*max_k + guard> ev;
    std::array<double, max_nb + guard> e;
    std::array<double, lda*max_nb + guard> hdiag;
    std::array<Z, lda*max_nb + guard> rhs, x;
    std::array<Z, max_nkb*max_nb + guard> bec;
};
using Col = std::array<Z, n>;
using Matrix = std::array<Col, n>; // oracle only: [row][column], never passed to QE
using Matrices = std::array<Matrix, max_nb>;

Z sample(int i, int j, int salt, double scale)
{
    return scale * Z(((13*i + 7*j + 3*i*j + 17*salt) % 31 - 15) / 15.,
                     ((5*i + 11*j + 7*i*j + 13*salt) % 37 - 18) / 18.);
}

void init(Data &a, Shape s, bool ultrasoft)
{
    const int map1[n] = {60, 1, 17, 4, 29, 53, 12, 37};
    a.map.fill(-71);
    std::copy_n(map1, n, a.map.begin());
    a.v.fill(37.5);
    for (int r = 0; r < volume; ++r) {
        const int x = r % nx, y = r / nx % ny, z = r / (nx*ny);
        a.v[r] = 0.21 + 0.16*x + 0.03*y + 0.07*z + 0.019*(1+x)*(2+y)*(1+z)
                 + 0.055*((7*r + 3*y + 1) % 17); // positive, not inversion symmetric
    }
    a.t.fill(57.25);
    for (int i = 0; i < n; ++i) a.t[i] = 1.4 + 0.22*((3*i+1) % 11);
    a.beta.fill(Z(37.5, -51.25));
    a.d.fill(91.5); a.q.fill(-83.25);
    for (int p = 0; p < s.nkb; ++p) {
        for (int i = 0; i < n; ++i) a.beta[i + lda*p] = sample(i, p, 3, 0.46);
        for (int j = 0; j < s.nkb; ++j) {
            const double sign = (p+j) % 2 ? -1. : 1.;
            a.d[p + s.nkb*j] = p == j ? 0.70 + 0.08*p : 0.037*sign*(1+std::min(p,j));
            a.q[p + s.nkb*j] = !ultrasoft ? 0. :
                               (p == j ? 0.42 + 0.07*p : -0.024*sign*(1+std::max(p,j)));
        }
    }
    a.ev.fill(Z(-65.5, 74.25));
    for (int p = 0; p < s.k; ++p)
        for (int i = 0; i < n; ++i) a.ev[i + lda*p] = sample(i, p, 8, 0.35);
    a.e.fill(41.5); a.hdiag.fill(29.25);
    for (int b = 0; b < s.nb; ++b) {
        a.e[b] = -0.24 - 0.11*b;
        for (int i = 0; i < n; ++i) a.hdiag[i + lda*b] = 0.24 + 0.071*((7*i + 5*b + 3) % 11);
    }
    // D and the US Q are symmetric strictly diagonally dominant with positive
    // diagonal. Together with t,V > 0, e < 0, alpha > 0 this gives A_b > 0.
}

Col column(const Z *p)
{
    Col v;
    std::copy_n(p, n, v.begin());
    return v;
}

Col matvec(const Matrix &a, const Col &x)
{
    Col y{};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) y[i] += a[i][j] * x[j];
    return y;
}

Matrices dense_reference(const Data &a, Shape s)
{
    Matrix h{}, overlap{};
    // Explicit direct DFT: F_ri = exp(+i G_i.r); V_GG' = (F^H diag(V) F)_GG' / N.
    // Decode the one-based Fortran map with x fastest. No FFT or backend operator calls.
    const double twopi = 2*std::acos(-1.);
    for (int r = 0; r < volume; ++r) {
        const int x = r % nx, y = r / nx % ny, z = r / (nx*ny);
        Col f;
        for (int i = 0; i < n; ++i) {
            const int m = a.map[i] - 1, gx = m % nx, gy = m / nx % ny, gz = m / (nx*ny);
            f[i] = std::polar(1., twopi*(double(gx*x)/nx + double(gy*y)/ny + double(gz*z)/nz));
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) h[i][j] += (a.v[r]/volume) * std::conj(f[i]) * f[j];
    }
    for (int i = 0; i < n; ++i) {
        h[i][i] += a.t[i];
        overlap[i][i] = 1.;
        for (int j = 0; j < n; ++j)
            for (int p = 0; p < s.nkb; ++p)
                for (int q = 0; q < s.nkb; ++q) {
                    const Z outer = a.beta[i + lda*p] * std::conj(a.beta[j + lda*q]);
                    h[i][j]       += outer * a.d[p + s.nkb*q];
                    overlap[i][j] += outer * a.q[p + s.nkb*q];
                }
    }
    // Add alpha*(S E)*(S E)^H. In a US fixture neither factor S can be dropped.
    for (int p = 0; p < s.k; ++p) {
        const Col se = matvec(overlap, column(a.ev.data() + lda*p));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) h[i][j] += alpha * se[i] * std::conj(se[j]);
    }
    Matrices op{};
    for (int b = 0; b < s.nb; ++b)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) op[b][i][j] = h[i][j] - a.e[b] * overlap[i][j];
    return op;
}

Z inner(const Col &u, const Col &v)
{
    Z sum{};
    for (int i = 0; i < n; ++i) sum += std::conj(u[i]) * v[i];
    return sum;
}

double distance(const Col &u, const Col &v)
{
    double sum = 0.;
    for (int i = 0; i < n; ++i) sum += std::norm(u[i] - v[i]);
    return std::sqrt(sum); // absolute L2 error per band, not averaged over components
}

// Independent two-step PCG oracle, *not* the backend's recurrence. The second
// iterate minimizes the quadratic on x0 + span{P*r0, P*A*P*r0}, P=diag(hdiag).
// A-orthogonalize this small basis and minimize separately along each vector.
bool two_step(const Matrix &a, const Col &x0, const Col &rhs, const double *pre, Col &x2)
{
    const Col ax0 = matvec(a, x0);
    Col r, u, v;
    for (int i = 0; i < n; ++i) {
        r[i] = rhs[i] - ax0[i];
        u[i] = pre[i] * r[i];
    }
    const Col au = matvec(a, u);
    const double uau = inner(u, au).real();
    if (!(uau > 0.)) return false;
    for (int i = 0; i < n; ++i) v[i] = pre[i] * au[i];
    const Z proj = inner(au, v) / uau;
    for (int i = 0; i < n; ++i) v[i] -= u[i] * proj;
    const double vav = inner(v, matvec(a, v)).real();
    if (!(vav > 0.)) return false;
    const Z c1 = inner(u, r) / uau, c2 = inner(v, r) / vav;
    for (int i = 0; i < n; ++i) x2[i] = x0[i] + c1*u[i] + c2*v[i];
    return true;
}

template <class T, std::size_t N>
bool unchanged(const std::array<T, N> &a, const std::array<T, N> &b)
{
    return std::memcmp(a.data(), b.data(), N*sizeof(T)) == 0;
}

const char *modified_input(const Data &a, const Data &b)
{
    return !unchanged(a.map, b.map) ? "map" : !unchanged(a.v, b.v) ? "V" :
           !unchanged(a.t, b.t) ? "t" : !unchanged(a.beta, b.beta) ? "beta" :
           !unchanged(a.d, b.d) ? "D" : !unchanged(a.q, b.q) ? "Q" :
           !unchanged(a.ev, b.ev) ? "E" : !unchanged(a.e, b.e) ? "e" :
           !unchanged(a.hdiag, b.hdiag) ? "hdiag" : !unchanged(a.rhs, b.rhs) ? "rhs" : nullptr;
}

struct Output { int kter = -1, conv = -1; double anorm = std::numeric_limits<double>::quiet_NaN(); };
int invoke(Data &a, Shape s, int pitch, int maxter, Output &out)
{
    return qe_dcu_cgsolve(nx, ny, nz, pitch, n, s.nb, s.k, s.nkb, a.map.data(), a.v.data(),
                          a.t.data(), a.beta.data(), a.d.data(), a.q.data(), a.ev.data(), alpha,
                          a.e.data(), a.hdiag.data(), a.rhs.data(), a.x.data(), ethr, maxter,
                          &out.kter, &out.conv, &out.anorm, a.bec.data());
}

enum class Mode { solve, columns, limited };
struct Stats { int cases = 0; double residual = 0., forward = 0., prefix = 0., limited_residual = 0.; };

bool check(const char *label, Data &a, Shape s, Mode mode, bool zero_padding, Stats &stats)
{
    const Matrices op = dense_reference(a, s);
    std::array<Col, max_nb> truth{};
    const int exact_band = s.nb > 1 ? s.nb/2 : -1; // leave a hole in the middle of the active list
    a.x.fill(Z(-49.5, 61.25)); a.rhs.fill(Z(68.25, -91.5));
    for (int b = 0; b < s.nb; ++b) {
        for (int i = 0; i < n; ++i) {
            // columns: direct operator probes via the public initial-residual check.
            // Distinct target on each solve: a backend caching *both* A and rhs cannot pass.
            truth[b][i] = mode == Mode::columns ? (i == b%n ? Z(1., 0.04*b) : Z()) :
                          sample(i, b, 11 + stats.cases, 0.83);
            a.x[i + lda*b] = mode == Mode::columns || b == exact_band ? truth[b][i] :
                             sample(i, b, 29 + stats.cases, 0.23);
        }
        if (zero_padding) std::fill_n(a.x.begin() + lda*b + n, lda-n, Z{});
        const Col rhs = matvec(op[b], truth[b]);
        std::copy(rhs.begin(), rhs.end(), a.rhs.begin() + lda*b);
    }
    const Data before = a;
    const int maxter = mode == Mode::columns ? 1 : (mode == Mode::limited ? 2 : 100);
    Output out;
    const int rc = invoke(a, s, lda, maxter, out);
    const auto fail = [&]() -> std::ostream & {
        return std::cerr << std::setprecision(17) << "QE_DCU_CG numerics=FAIL case=" << label
                         << " nb=" << s.nb << " k=" << s.k << " nkb=" << s.nkb << " rc=" << rc
                         << " conv=" << out.conv << " kter=" << out.kter << " anorm=" << out.anorm;
    };
    if (const char *input = modified_input(before, a)) {
        fail() << " modified_input=" << input << '\n';
        return false;
    }
    for (int pos = 0; pos < int(a.x.size()); ++pos) {
        if ((pos/lda >= s.nb || pos%lda >= n) &&
            std::memcmp(&a.x[pos], &before.x[pos], sizeof(Z)) != 0) {
            fail() << " modified_x_padding_or_guard=" << pos << '\n';
            return false;
        }
    }
    const bool expect_conv = mode != Mode::limited;
    if (rc != 0 || out.conv != int(expect_conv) || out.kter < 0 || out.kter > maxter ||
        (mode != Mode::columns && out.kter == 0) || !(out.anorm >= 0.) || !std::isfinite(out.anorm) ||
        (expect_conv && out.anorm > ethr)) {
        fail() << " expected_conv=" << expect_conv << " maxter=" << maxter << " ethr=" << ethr << '\n';
        return false;
    }
    double largest_residual = 0.;
    for (int b = 0; b < s.nb; ++b) {
        const Col x = column(a.x.data() + lda*b), rhs = column(before.rhs.data() + lda*b);
        const double residual = distance(matvec(op[b], x), rhs), forward = distance(x, truth[b]);
        if (!std::isfinite(residual) || !std::isfinite(forward) ||
            (expect_conv && (residual > tol || forward > tol))) {
            fail() << " band=" << b+1 << " residual=" << residual << " forward=" << forward
                   << " abs_l2_tol=" << tol << '\n';
            return false;
        }
        largest_residual = std::max(residual, largest_residual);
        if (expect_conv) {
            stats.forward = std::max(stats.forward, forward);
        } else {
            const Col x0 = column(before.x.data() + lda*b);
            Col expected = x0; // initially exact column is already converged
            if (b != exact_band && !two_step(op[b], x0, rhs, before.hdiag.data() + lda*b, expected)) {
                fail() << " band=" << b+1 << " degenerate_two_step_fixture\n";
                return false;
            }
            const double error = distance(x, expected);
            if (!(error <= tol)) {
                fail() << " band=" << b+1 << " two_step_error=" << error << " abs_l2_tol=" << tol << '\n';
                return false;
            }
            stats.prefix = std::max(stats.prefix, error);
        }
    }
    if (expect_conv) {
        stats.residual = std::max(stats.residual, largest_residual);
    } else {
        if (!(largest_residual > tol)) {
            fail() << " truncated_system_unexpectedly_solved residual=" << largest_residual << '\n';
            return false;
        }
        stats.limited_residual = largest_residual;
    }
    if (s.nkb) {
        for (int b = 0; b < s.nb; ++b) for (int p = 0; p < s.nkb; ++p) {
            Z expected{};
            for (int i = 0; i < n; ++i) expected += std::conj(before.beta[i + lda*p])*a.x[i + lda*b];
            const Z got = a.bec[p + s.nkb*b];
            if (!(std::abs(got-expected) <= tol)) {
                fail() << " beta_projection band=" << b+1 << " projector=" << p+1
                       << " error=" << std::abs(got-expected) << " abs_tol=" << tol << '\n';
                return false;
            }
        }
        for (int pos = s.nkb*s.nb; pos < int(a.bec.size()); ++pos)
            if (std::memcmp(&a.bec[pos], &before.bec[pos], sizeof(Z)) != 0) {
                fail() << " modified_bec_padding_or_guard=" << pos << '\n';
                return false;
            }
    }
    ++stats.cases;
    return true;
}
} // namespace

int main()
{
    Data a{}; // all host addresses stay fixed for the entire test
    Stats stats;
    const Shape empty = {1, 1, 0}, nc = {4, 2, 3}, us = {max_nb, max_k, max_nkb};
    init(a, empty, false);
    if (!check("empty-beta", a, empty, Mode::solve, true, stats)) return 1;
    init(a, nc, false);
    if (!check("nc-zero-Q", a, nc, Mode::solve, false, stats)) return 1;
    init(a, us, true);
    if (!check("us-operator-columns", a, us, Mode::columns, false, stats) ||
        !check("us-mixed-bands", a, us, Mode::solve, true, stats)) return 1;

    // Same pointers AND dimensions. Change only one operator field between calls.
    for (int r = 0; r < volume; ++r) a.v[r] = 0.66*a.v[r] + 0.037*((7*r+4) % 19);
    if (!check("refresh-V", a, us, Mode::solve, false, stats)) return 1;
    for (int p = 0; p < us.nkb; ++p)
        for (int i = 0; i < n; ++i) a.beta[i + lda*p] += sample(i, p, 19, 0.23);
    if (!check("refresh-beta", a, us, Mode::solve, false, stats)) return 1;
    for (int i = 0; i < us.nkb*us.nkb; ++i) a.d[i] *= 1.34;
    if (!check("refresh-D", a, us, Mode::solve, false, stats)) return 1;
    for (int i = 0; i < us.nkb*us.nkb; ++i) a.q[i] *= 0.79;
    if (!check("refresh-Q", a, us, Mode::solve, false, stats)) return 1;
    for (int p = 0; p < us.k; ++p)
        for (int i = 0; i < n; ++i) a.ev[i + lda*p] += sample(i, p, 23, 0.17);
    if (!check("refresh-E", a, us, Mode::solve, false, stats)) return 1;
    for (int b = 0; b < us.nb; ++b) a.e[b] = 1.24*a.e[b] - 0.10;
    if (!check("refresh-e", a, us, Mode::solve, false, stats)) return 1;
    for (int b = 0; b < us.nb; ++b)
        for (int i = 0; i < n; ++i) a.hdiag[i + lda*b] = 0.33 + 0.063*((4*i + 9*b + 1) % 10);
    if (!check("maxter-two", a, us, Mode::limited, false, stats)) return 1;

    // Invalid pitch must be rejected, not mistaken for a successful solve. Last
    // because the test does not assume that a backend can be reused after an error.
    const Data before = a;
    Output out;
    const int rc = invoke(a, us, n-1, 2, out);
    const char *changed = modified_input(before, a);
    if (rc == 0 || changed || !unchanged(before.x, a.x)) {
        std::cerr << "QE_DCU_CG numerics=FAIL case=invalid-lda lda=" << n-1 << " n=" << n
                  << " rc=" << rc << " modified_input=" << (changed ? changed : "none")
                  << " modified_x=" << !unchanged(before.x, a.x) << '\n';
        return 1;
    }
    ++stats.cases;
    std::cout << "QE_DCU_CG numerics=PASS cases=" << stats.cases << std::scientific << std::setprecision(6)
              << " residual=" << stats.residual << " forward=" << stats.forward
              << " two_step_error=" << stats.prefix << " limited_residual=" << stats.limited_residual
              << " abs_l2_tol=" << tol << " ethr=" << ethr << '\n';
    return 0;
}
