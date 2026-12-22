// SPDX-License-Identifier: GPL-2.0-only
// Host-only syntax check from the QE root (no HIP headers needed):
//   c++ -std=c++11 -Wall -Wextra -pedantic -fsyntax-only PW/tests/dcu_vloc_check.cpp
// Link this test with the backend that provides qe_dcu_vloc_k to check numerics.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>

extern "C" int qe_dcu_vloc_k(int nx, int ny, int nz, int lda, int npw, int bands,
                             const int *map_one_based, const void *psi,
                             const double *potential, void *hpsi);

namespace {
using Complex = std::complex<double>;
using Wide = std::complex<long double>;
static_assert(sizeof(double) == 8 && sizeof(Complex) == 2 * sizeof(double),
              "QE complex(DP) must be interleaved binary64");

constexpr int volume = 60, waves = 11, leading = 16, many_bands = 257;
constexpr int slots = leading * many_bands + 5; // guard after the last column
constexpr long double abs_tol = 1.0e-11L;
struct Grid { int nx, ny, nz; };
struct Buffers {
    std::array<int, waves> map;
    std::array<double, volume> v;
    std::array<Complex, slots> psi, hpsi;
};
struct Stats { int calls = 0, active_checks = 0; long double max_error = 0; };

// Evaluate the projected operator directly (no FFT library, plan or scatter):
// H_ij = sum_r V(r) exp(+2 pi i (G_j - G_i).r) / N, with fractional r.
// This is the positive-sign synthesis of psi followed by the normalized,
// negative-sign analysis at G_i. Both G indices come from the 1-based map.
using Matrix = std::array<std::array<Wide, waves>, waves>;
Matrix direct_matrix(Grid g, int npw, const Buffers &in)
{
    Matrix m{};
    const long double twopi = 2 * std::acos(-1.0L);
    for (int i = 0; i < npw; ++i) {
        const int ki = in.map[i] - 1;
        for (int j = 0; j < npw; ++j) {
            const int kj = in.map[j] - 1;
            const long double dx = static_cast<long double>(kj % g.nx - ki % g.nx) / g.nx;
            const long double dy = static_cast<long double>(kj / g.nx % g.ny - ki / g.nx % g.ny) / g.ny;
            const long double dz = static_cast<long double>(kj / (g.nx*g.ny) - ki / (g.nx*g.ny)) / g.nz;
            for (int z = 0; z < g.nz; ++z)
                for (int y = 0; y < g.ny; ++y)
                    for (int x = 0; x < g.nx; ++x) {
                        const int r = x + g.nx * (y + g.ny * z);
                        const long double angle = twopi * (dx*x + dy*y + dz*z);
                        m[i][j] += static_cast<long double>(in.v[r]) * Wide(std::cos(angle), std::sin(angle));
                    }
            m[i][j] /= g.nx * g.ny * g.nz;
        }
    }
    return m;
}

void fill_coefficients(Buffers &d, int lda, int npw, int bands)
{
    for (int k = 0; k < slots; ++k) {
        const int b = k / lda, i = k % lda;
        if (b < bands && i < npw) {
            d.psi[k] = Complex(((13*i + 3*b + 7) % 43 - 21) / 11.0,
                               ((5*i + 17*b + 2) % 47 - 23) / 13.0);
            d.hpsi[k] = Complex(0.37 + 0.001*b + 0.02*i, -0.23 - 0.005*b - 0.04*i);
        } else {
            d.psi[k] = Complex(64.5 + k, -32.25 - k);
            d.hpsi[k] = Complex(-80.25 - k, 96.5 + k);
        }
    }
}

template <class T, std::size_t N>
bool unchanged(const std::array<T, N> &a, const std::array<T, N> &b)
{
    return std::memcmp(a.data(), b.data(), N * sizeof(T)) == 0;
}

bool check(const char *label, Grid g, int lda, int npw, int bands, Buffers &d, Stats &s)
{
    const Buffers before = d;
    const int rc = qe_dcu_vloc_k(g.nx, g.ny, g.nz, lda, npw, bands,
                                 d.map.data(), d.psi.data(), d.v.data(), d.hpsi.data());
    const auto failure = [&]() -> std::ostream & {
        return std::cerr << "QE_DCU_VLOC numerics=FAIL case=" << label << " grid="
                         << g.nx << 'x' << g.ny << 'x' << g.nz << " lda=" << lda
                         << " npw=" << npw << " bands=" << bands;
    };
    if (rc != 0) {
        failure() << " rc=" << rc << '\n';
        return false;
    }
    const char *modified = !unchanged(before.map, d.map) ? "map" :
                           !unchanged(before.v, d.v) ? "potential" :
                           !unchanged(before.psi, d.psi) ? "psi" : nullptr;
    if (modified) {
        failure() << " modified_input=" << modified << '\n';
        return false;
    }
    const Matrix h = (npw && bands) ? direct_matrix(g, npw, before) : Matrix{};
    for (int k = 0; k < slots; ++k) {
        const int b = k / lda, i = k % lda;
        if (b >= bands || i >= npw) {
            // Includes inactive columns, inter-column padding and the end guard.
            if (std::memcmp(&before.hpsi[k], &d.hpsi[k], sizeof(Complex)) != 0) {
                failure() << " modified_inactive_hpsi_at_offset=" << k << '\n';
                return false;
            }
            continue;
        }
        Wide expected(before.hpsi[k]);
        for (int j = 0; j < npw; ++j)
            expected += h[i][j] * Wide(before.psi[b*lda + j]);
        const long double error = std::abs(Wide(d.hpsi[k]) - expected);
        if (!std::isfinite(error) || error > abs_tol) {
            failure() << std::setprecision(17) << " band=" << b+1 << " row=" << i+1
                      << " map=" << before.map[i] << " got=" << d.hpsi[k]
                      << " expected=" << expected << " abs_error=" << error << " abs_tol=" << abs_tol << '\n';
            return false;
        }
        s.max_error = std::max(s.max_error, error);
        ++s.active_checks;
    }
    ++s.calls;
    return true;
}
} // namespace

int main()
{
    const Grid first = {3, 4, 5}, reshaped = {5, 3, 4};
    Buffers d{};
    Stats s;
    d.map = {{60, 1, 14, 4, 37, 2, 19, 53, 13, 23, 57}};
    for (int r = 0; r < volume; ++r) {
        const int x = r % first.nx, y = r / first.nx % first.ny, z = r / (first.nx*first.ny);
        // Not inversion symmetric: reversing both transform signs must not pass.
        d.v[r] = 0.35 + 0.17*x - 0.11*y + 0.08*z + 0.03*(1+x)*(1+y)*(1+z) + 0.07*((5*r+3) % 13);
    }
    fill_coefficients(d, leading, waves, many_bands);
    if (!check("zero-bands", first, leading, waves, 0, d, s) ||
        !check("single-band", first, leading, waves, 1, d, s) ||
        !check("many-bands", first, leading, waves, many_bands, d, s)) return 1;

    // Fixed addresses and extents: first change ONLY V, then ONLY the map.
    // Each call adds to the caller's current hpsi, not to a freshly zeroed one.
    for (int r = 0; r < volume; ++r) d.v[r] = -0.65*d.v[r] + 0.031*((7*r + 9) % 17);
    if (!check("refresh-potential", first, leading, waves, many_bands, d, s)) return 1;
    d.map = {{45, 3, 24, 1, 14, 47, 7, 56, 2, 31, 60}};
    if (!check("refresh-map", first, leading, waves, many_bands, d, s)) return 1;

    d.psi[(many_bands-1)*leading + 3] += Complex(0.71, -0.41);
    d.hpsi[leading + 2] += Complex(0.24, 0.83);
    if (!check("refresh-coefficients", first, leading, waves, many_bands, d, s) ||
        !check("reshape-same-volume", reshaped, leading, waves, many_bands, d, s) ||
        !check("zero-waves", reshaped, leading, 0, many_bands, d, s)) return 1;

    // Change the volume as well; use compact columns and a partial band batch.
    d.map = {{24, 6, 1, 15, 8, 22, 4, 11, 5, 19, 10}};
    fill_coefficients(d, 7, 7, 3);
    if (!check("smaller-compact", {2, 3, 4}, 7, 7, 3, d, s)) return 1;

    std::cout << "QE_DCU_VLOC numerics=PASS cases=" << s.calls << " active_checks=" << s.active_checks
              << std::scientific << std::setprecision(6) << " max_abs_error=" << s.max_error
              << " abs_tol=" << abs_tol << '\n';
    return 0;
}
