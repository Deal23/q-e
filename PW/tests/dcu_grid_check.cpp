// SPDX-License-Identifier: GPL-2.0-only
// Host-only syntax check from the QE root:
//   g++ -std=c++14 -Wall -Wextra -pedantic -fsyntax-only PW/tests/dcu_grid_check.cpp
// Link with the two PH grid entry points, then run ./dcu_grid_check on one DCU.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>

extern "C" int qe_dcu_dpot_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dv, void *out);
extern "C" int qe_dcu_drho_gamma(int nx, int ny, int nz, int lda, int n, int bands,
                                 const int *map, const void *psi, const void *dx, double w, void *drho);

namespace {
using Z = std::complex<double>;
using Wide = std::complex<long double>;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(Z) == 2*sizeof(double),
              "expected QE interleaved complex(DP)");
constexpr int points = 60, n = 9, lda = 14, columns = 15, guard = 7;
constexpr long double tol = 1.e-11L; // absolute complex error at *every* active coefficient/grid point
struct Grid { int nx, ny, nz; }; // both test boxes contain exactly 'points' grid points
struct Span { int first, bands, dx_first; }; // zero-based psi/out offset; dx can start at a different column
struct Data {
    std::array<int, guard + n + guard> map;
    std::array<Z, guard + columns*lda + guard> psi, dx, out;
    std::array<Z, guard + points + guard> dv, rho;
};
struct Stats { int pot = 0, rho = 0; long double pot_error = 0., rho_error = 0.; };
constexpr int pw(int i, int b) { return guard + i + lda*b; }

Z coeff(int i, int b, int salt)
{
    return Z(((7*i + 3*b + i*b + 11*salt) % 29 - 14) / 37.,
             ((5*i + 9*b + 3*i*b + 17*salt) % 31 - 15) / 41.);
}

void init(Data &a, Grid g)
{
    const int map1[n] = {60, 1, 14, 4, 37, 2, 19, 53, 13};
    a.map.fill(23);
    std::copy_n(map1, n, a.map.begin() + guard);
    a.psi.fill(Z(71.5, -35.25)); a.dx.fill(Z(-19.5, 57.75)); a.out.fill(Z(53.5, -91.25));
    for (int b = 0; b < columns; ++b)
        for (int i = 0; i < n; ++i) {
            a.psi[pw(i,b)] = coeff(i, b, 3);
            a.dx[pw(i,b)] = coeff(i, b, 7) + Z(0.07*i, -0.013*b);
        }
    a.dv.fill(Z(-29.75, 83.5)); a.rho.fill(Z(63.25, -53.5));
    for (int r = 0; r < points; ++r) {
        const int x = r % g.nx, y = r / g.nx % g.ny, z = r / (g.nx*g.ny);
        a.dv[guard+r] = Z(0.16*x - 0.07*y + 0.049*((5*r + z) % 17),
                          -0.41 + 0.09*z + 0.037*(1+x)*(2+y) - 0.018*((3*r+1) % 13));
        a.rho[guard+r] = Z(1.72 - 0.033*r, -1.29 + 0.041*((13*r+4) % 43));
    }
}

using Row = std::array<Wide, n>;
using Phases = std::array<Row, points>;
Phases direct_phases(Grid g, const int *map1)
{
    // Positive-sign synthesis basis. Decode the linear Fortran map with x fastest;
    // do not use backend scatter/gather, an FFT library or an inferred Hermitian half-grid.
    Phases f;
    const long double twopi = 2*std::acos(-1.L);
    for (int r = 0; r < points; ++r) {
        const int x = r % g.nx, y = r / g.nx % g.ny, z = r / (g.nx*g.ny);
        for (int i = 0; i < n; ++i) {
            const int m = map1[i]-1, gx = m % g.nx, gy = m / g.nx % g.ny, gz = m / (g.nx*g.ny);
            const long double phase = twopi*(static_cast<long double>(gx*x)/g.nx +
                                             static_cast<long double>(gy*y)/g.ny +
                                             static_cast<long double>(gz*z)/g.nz);
            f[r][i] = Wide(std::cos(phase), std::sin(phase));
        }
    }
    return f;
}

Wide synth(const Row &f, const Z *p)
{
    Wide result{};
    for (int i = 0; i < n; ++i) result += f[i] * Wide(p[i]);
    return result;
}

template <class T, std::size_t N>
bool unchanged(const std::array<T, N> &a, const std::array<T, N> &b)
{
    return std::memcmp(a.data(), b.data(), N*sizeof(T)) == 0;
}
const char *modified_input(const Data &a, const Data &b)
{
    return !unchanged(a.map, b.map) ? "map" : !unchanged(a.psi, b.psi) ? "psi" :
           !unchanged(a.dx, b.dx) ? "dx" : !unchanged(a.dv, b.dv) ? "dv" : nullptr;
}
std::ostream &failure(const char *op, const char *label, Grid g, Span s)
{
    return std::cerr << std::setprecision(17) << "QE_DCU_GRID numerics=FAIL op=" << op << " case=" << label
                     << " grid=" << g.nx << 'x' << g.ny << 'x' << g.nz << " offset=" << s.first
                     << " bands=" << s.bands;
}

bool check_pot(const char *label, Grid g, Span s, Data &a, Stats &stats)
{
    const int start = pw(0,s.first), end = start + s.bands*lda;
    // Force an overwrite on *each* call, including the last tile and its padded rows.
    for (int pos = start; pos < end; ++pos) a.out[pos] = Z(98.5 + pos, -63.25 - stats.pot);
    const Data old = a;
    const int rc = qe_dcu_dpot_gamma(g.nx, g.ny, g.nz, lda, n, s.bands, a.map.data() + guard,
                                     a.psi.data() + start, a.dv.data() + guard, a.out.data() + start);
    const char *changed = modified_input(old, a);
    if (rc || changed) {
        failure("dpot", label, g, s) << " rc=" << rc << " modified_input=" << (changed ? changed : "none") << '\n';
        return false;
    }
    for (int pos = 0; pos < int(a.out.size()); ++pos) {
        if (pos < start || pos >= end) {
            if (std::memcmp(&a.out[pos], &old.out[pos], sizeof(Z)) == 0) continue;
            failure("dpot", label, g, s) << " modified_unpassed_out_offset=" << pos << '\n';
            return false;
        }
        if ((pos-start)%lda >= n && a.out[pos] != Z{}) {
            failure("dpot", label, g, s) << " uncleared_out_padding_at=" << pos << " got=" << a.out[pos] << '\n';
            return false;
        }
    }
    // out_i = (1/N) sum_r conj(F_ri) dv_r sum_j F_rj psi_j, with complex dv.
    const Phases f = direct_phases(g, old.map.data() + guard);
    for (int b = s.first; b < s.first + s.bands; ++b) {
        Row expected{};
        for (int r = 0; r < points; ++r) {
            const Wide product = Wide(old.dv[guard+r]) * synth(f[r], old.psi.data() + pw(0,b));
            for (int i = 0; i < n; ++i) expected[i] += std::conj(f[r][i]) * product;
        }
        for (int i = 0; i < n; ++i) {
            expected[i] /= points;
            const Z got = a.out[pw(i,b)];
            const long double error = std::abs(Wide(got) - expected[i]);
            if (!(error <= tol)) { // also rejects NaNs
                failure("dpot", label, g, s) << " band=" << b+1 << " row=" << i+1 << " got=" << got
                                            << " expected=" << expected[i] << " abs_error=" << error << '\n';
                return false;
            }
            stats.pot_error = std::max(stats.pot_error, error);
        }
    }
    ++stats.pot;
    return true;
}

bool check_rho(const char *label, Grid g, Span s, double w, Data &a, Stats &stats)
{
    const Data old = a;
    const int rc = qe_dcu_drho_gamma(g.nx, g.ny, g.nz, lda, n, s.bands, a.map.data() + guard,
                                     a.psi.data() + pw(0,s.first), a.dx.data() + pw(0,s.dx_first),
                                     w, a.rho.data() + guard);
    const char *changed = modified_input(old, a);
    if (rc || changed) {
        failure("drho", label, g, s) << " rc=" << rc << " modified_input=" << (changed ? changed : "none") << '\n';
        return false;
    }
    for (int pos = 0; pos < int(a.rho.size()); ++pos) {
        if ((pos < guard || pos >= guard+points) && std::memcmp(&a.rho[pos], &old.rho[pos], sizeof(Z))) {
            failure("drho", label, g, s) << " modified_density_guard_at=" << pos << '\n';
            return false;
        }
    }
    // Both syntheses are unnormalized. Only psi is conjugated, *after* synthesis.
    const Phases f = direct_phases(g, old.map.data() + guard);
    long double imag_signal = 0.;
    for (int r = 0; r < points; ++r) {
        Wide sum{};
        for (int b = 0; b < s.bands; ++b) {
            const Wide psi = synth(f[r], old.psi.data() + pw(0,s.first+b));
            const Wide dx = synth(f[r], old.dx.data() + pw(0,s.dx_first+b));
            sum += std::conj(psi) * dx;
        }
        const Wide delta = static_cast<long double>(w) * sum;
        const Wide expected = Wide(old.rho[guard+r]) + delta;
        const Z got = a.rho[guard+r];
        const long double error = std::abs(Wide(got) - expected);
        if (!(error <= tol)) {
            failure("drho", label, g, s) << " grid_index=" << r+1 << " w=" << w << " got=" << got
                                        << " expected=" << expected << " abs_error=" << error << '\n';
            return false;
        }
        imag_signal = std::max(imag_signal, std::abs(delta.imag()));
        stats.rho_error = std::max(stats.rho_error, error);
    }
    if (!(imag_signal > 1.e-5L)) { // ensure a no-op, real projection or reversed conjugation cannot pass
        failure("drho", label, g, s) << " degenerate_fixture imag_update=" << imag_signal << '\n';
        return false;
    }
    ++stats.rho;
    return true;
}

bool check_both(const char *label, Grid g, Span s, double w, Data &a, Stats &stats)
{
    return check_pot(label, g, s, a, stats) && check_rho(label, g, s, w, a, stats);
}
} // namespace

int main()
{
    const Grid g = {3, 4, 5}, reshaped = {5, 3, 4};
    const Span single = {columns-1, 1, 0}, many = {2, 11, 1}; // scalar offset, then two differently shifted ranges
    Data a{};
    Stats stats;
    init(a, g);
    if (!check_both("single-offset", g, single, 0.41, a, stats) ||
        !check_both("many-offset", g, many, -0.27, a, stats)) return 1;

    // Same pointers, same extents, different contents. Change one field at a time.
    for (int r = 0; r < points; ++r)
        a.dv[guard+r] = Z(-0.71, 0.43)*a.dv[guard+r] + Z(0.011*r, -0.027*((7*r+3) % 19));
    if (!check_pot("refresh-dv", g, many, a, stats)) return 1;
    const int map2[n] = {8, 59, 21, 1, 47, 16, 55, 31, 3};
    std::copy_n(map2, n, a.map.begin() + guard);
    if (!check_both("refresh-map", g, many, -0.27, a, stats)) return 1;
    for (int b = 0; b < columns; ++b)
        for (int i = 0; i < n; ++i) a.psi[pw(i,b)] += Z(0.35, 0.12)*coeff(i, b, 13);
    if (!check_both("refresh-psi", g, many, -0.27, a, stats)) return 1;
    for (int b = 0; b < columns; ++b)
        for (int i = 0; i < n; ++i) a.dx[pw(i,b)] -= Z(0.21, -0.49)*coeff(i, b, 17);
    if (!check_rho("refresh-dx", g, many, -0.27, a, stats)) return 1;
    // An external host contribution at the same density address must not be lost.
    for (int r = 0; r < points; ++r) a.rho[guard+r] += Z(-0.33 - 0.007*r, 0.57 + 0.003*r);
    if (!check_rho("refresh-accumulator", g, many, -0.27, a, stats) ||
        !check_both("reshape-same-volume", reshaped, many, 0.18, a, stats)) return 1;

    std::cout << "QE_DCU_GRID numerics=PASS cases=" << stats.pot + stats.rho
              << " dpot_calls=" << stats.pot << " drho_calls=" << stats.rho << std::scientific
              << std::setprecision(6) << " dpot_max_abs=" << stats.pot_error << " drho_max_abs=" << stats.rho_error
              << " abs_tol=" << tol << '\n';
    return 0;
}
