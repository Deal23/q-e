// SPDX-License-Identifier: GPL-2.0-only
// Link to the actual QE_DCU_BAND_RHO HIP backend. The oracle below uses only
// scalar long-double trigonometry on signed G vectors, not an FFT or QE code.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <vector>
#include <cstdint>

extern "C" int qe_dcu_band_rho_k(int nx, int ny, int nz, int lda, int npw, int bands,
                                 const int *map1, const void *psi, const double *weights, double *rho) noexcept;
extern "C" int qe_dcu_band_rho_begin(int nx, int ny, int nz, int nks, int spin,
                                     const double *rho, std::uint64_t *token) noexcept;
extern "C" int qe_dcu_band_rho_step(std::uint64_t token, int ik, int nx, int ny, int nz,
                                    int spin, int lda, int npw, int bands, const int *map1,
                                    const void *psi, const double *weights) noexcept;
extern "C" int qe_dcu_band_rho_end(std::uint64_t token) noexcept;
extern "C" void qe_dcu_band_rho_check_fail_next_step() noexcept;

namespace {
using Z = std::complex<double>;
using Wide = std::complex<long double>;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(Z) == 2*sizeof(double), "expected QE complex(DP)");
constexpr int points = 60, npw = 11, padded = 16, columns = 21, guard = 7;
constexpr int dense_pitch = points + 19; // mock two spin columns on a larger USPP dense grid
constexpr long double tol = 1.e-12L;
struct G { int x, y, z; };
using Basis = std::array<G,npw>;
struct Shape { int nx, ny, nz; };
struct Span { int first, bands, spin; }; // zero-based slice of psi/weights; only one spin is passed
struct Data {
    std::array<int, guard + npw + guard> map;
    std::array<double, guard + columns + guard> w;
    std::array<Z, guard + padded*columns + guard> psi;
    std::array<double, guard + 2*dense_pitch + guard> rho;
};
struct Stats { int cases = 0; long double max_error = 0, mean_error = 0; };

int slot(int lda, int b, int i) { return guard + b*lda + i; }
int periodic(int k, int n) { return (k%n + n)%n; }
void set_map(Data &d, Shape s, const Basis &g)
{
    for (int i = 0; i < npw; ++i)
        d.map[guard+i] = 1 + periodic(g[i].x,s.nx) + s.nx*(periodic(g[i].y,s.ny) + s.ny*periodic(g[i].z,s.nz));
}

void init(Data &d, int lda, Shape s, const Basis &g)
{
    d.map.fill(-31); d.w.fill(-73.125); d.psi.fill(Z(104.125, -81.75)); d.rho.fill(103.375);
    set_map(d, s, g);
    const double occ[] = {2., 0., -0.37, 0.81, 1.93, 0.12, -0.05, 0., 1.31};
    const double wk = 0.375, omega = 67.25;
    for (int b = 0; b < columns; ++b) {
        d.w[guard+b] = wk*occ[b%9] / omega;
        double n2 = 0.;
        for (int i = 0; i < npw; ++i) {
            Z &c = d.psi[slot(lda,b,i)];
            c = Z(((13*i + 3*b + 5*i*b + 2) % 41 - 20)/23., ((7*i + 11*b + i*b + 9) % 37 - 18)/19.);
            n2 += std::norm(c);
        }
        for (int i = 0; i < npw; ++i) d.psi[slot(lda,b,i)] /= std::sqrt(n2); // NC normalization
    }
    for (int spin = 0; spin < 2; ++spin)
        for (int r = 0; r < points; ++r) d.rho[guard + spin*dense_pitch + r] = 0.03*(spin+1) - 0.0017*((3*r+7)%19);
}

template<class T, std::size_t N>
bool same(const std::array<T,N> &a, const std::array<T,N> &b)
{
    return std::memcmp(a.data(), b.data(), N*sizeof(T)) == 0;
}

bool check(const char *label, Shape s, const Basis &g, int lda, int n, Span p, Data &d, Stats &stats)
{
    const int base = guard + p.spin*dense_pitch;
    const Data old = d;
    const int rc = qe_dcu_band_rho_k(s.nx,s.ny,s.nz,lda,n,p.bands, d.map.data()+guard,
                                     d.psi.data()+slot(lda,p.first,0), d.w.data()+guard+p.first, d.rho.data()+base);
    const auto failure = [&]() -> std::ostream & {
        return std::cerr << std::setprecision(17) << "QE_DCU_BAND_RHO numerics=FAIL case=" << label
                         << " grid=" << s.nx << 'x' << s.ny << 'x' << s.nz << " first=" << p.first+1
                         << " bands=" << p.bands << " spin=" << p.spin+1;
    };
    if (rc || !same(old.map,d.map) || !same(old.psi,d.psi) || !same(old.w,d.w)) {
        failure() << " rc=" << rc << " or modified map/PW/weight input\n";
        return false;
    }
    for (int i = 0; i < int(d.rho.size()); ++i) {
        if ((i < base || i >= base + points) && std::memcmp(&d.rho[i], &old.rho[i], sizeof(double))) {
            failure() << " wrote outside smooth spin column at=" << i << '\n';
            return false;
        }
    }
    const long double twopi = 2*std::acos(-1.L);
    long double mean = 0., charge = 0.;
    // Expected unscaled, positive-sign synthesis in x-fastest order. The
    // reference never decodes the linear scatter map under test.
    for (int z = 0; z < s.nz; ++z) for (int y = 0; y < s.ny; ++y) for (int x = 0; x < s.nx; ++x) {
        const int r = base + x + s.nx*(y + s.ny*z);
        std::array<Wide,npw> phase;
        for (int i = 0; i < n; ++i) {
            const long double a = twopi*(static_cast<long double>(g[i].x*x)/s.nx +
                                         static_cast<long double>(g[i].y*y)/s.ny +
                                         static_cast<long double>(g[i].z*z)/s.nz);
            phase[i] = Wide(std::cos(a), std::sin(a));
        }
        long double want = old.rho[r];
        for (int b = p.first; b < p.first+p.bands; ++b) {
            Wide wave{};
            for (int i = 0; i < n; ++i) wave += phase[i] * Wide(old.psi[slot(lda,b,i)]);
            want += static_cast<long double>(old.w[guard+b])*std::norm(wave);
        }
        const long double err = std::abs(d.rho[r] - want);
        if (!(err <= tol)) { // also rejects NaN
            failure() << " xyz=" << x << ',' << y << ',' << z << " got=" << d.rho[r] << " expected=" << want
                      << " abs_error=" << err << '\n';
            return false;
        }
        stats.max_error = std::max(stats.max_error, err);
        mean += static_cast<long double>(d.rho[r]) - old.rho[r];
    }
    // Integrated charge is independent of the FFT dimensions and ordering.
    for (int b = p.first; b < p.first+p.bands; ++b)
        for (int i = 0; i < n; ++i) charge += old.w[guard+b]*std::norm(Wide(old.psi[slot(lda,b,i)]));
    const long double error = std::abs(mean/points - charge);
    if (!(error <= tol)) {
        failure() << " charge_mean_error=" << error << '\n';
        return false;
    }
    stats.mean_error = std::max(stats.mean_error, error);
    ++stats.cases;
    return true;
}

bool rejects_bad_map(Data &d, Shape s, int lda)
{
    // A preflight rejection may use stock QE; it must never consume rho.
    const auto rho0 = d.rho;
    const auto w0 = d.w;
    const auto psi0 = d.psi;
    const int saved = d.map[guard];
    for (const int bad : {0, points+1, d.map[guard+1]}) {
        d.map[guard] = bad;
        const auto map0 = d.map;
        const int rc = qe_dcu_band_rho_k(s.nx,s.ny,s.nz,lda,npw,1,d.map.data()+guard,d.psi.data()+guard,
                                         d.w.data()+guard,d.rho.data()+guard);
        if (rc != -1 || !same(rho0,d.rho) || !same(map0,d.map) || !same(psi0,d.psi) || !same(w0,d.w)) {
            std::cerr << "QE_DCU_BAND_RHO numerics=FAIL case=bad-map bad=" << bad << " rc=" << rc << '\n';
            return false;
        }
    }
    d.map[guard] = saved;
    return true;
}

// Future device validation for the resident ABI. This is intentionally part
// of the existing dcu_bandr_check executable, so no unbuildable extra target
// is introduced. It is not run by the host-only candidate validation.
constexpr int seq_guard = 6, seq_lda = 23, seq_maxnpw = 11, seq_maxbands = 17;
constexpr int seq_dense = 79, seq_points = 60;
constexpr int seq_npw[4] = {5, 11, 7, 9};
constexpr int seq_bands[4] = {1, 9, 17, 3};
struct SeqData {
    std::array<int, seq_guard + seq_maxnpw + seq_guard> map{};
    std::array<double, seq_guard + seq_maxbands + seq_guard> w{};
    std::array<Z, seq_guard + seq_lda*seq_maxbands + seq_guard> psi{};
    std::array<double, seq_guard + 2*seq_dense + seq_guard> rho{};
};
int seq_slot(int b, int i) { return seq_guard + b*seq_lda + i; }

void seq_init_rho(SeqData &d)
{
    d.rho.fill(103.375);
    for (int r = 0; r < seq_points; ++r) d.rho[seq_guard+r] = 0.37 + 0.0021*((7*r+3)%29);
    for (int r = 0; r < seq_points; ++r) d.rho[seq_guard+seq_dense+r] = -0.41 + 0.0017*((11*r+5)%31);
}

void seq_init_inputs(SeqData &d, int k, const Basis &basis)
{
    const int n = seq_npw[k], bands = seq_bands[k];
    d.map.fill(-31); d.w.fill(-73.125); d.psi.fill(Z(104.125, -81.75));
    for (int i = 0; i < n; ++i) {
        const G &g = basis[(i + 2*k) % npw];
        d.map[seq_guard+i] = 1 + periodic(g.x,3) + 3*(periodic(g.y,4) + 4*periodic(g.z,5));
    }
    for (int b = 0; b < bands; ++b) {
        d.w[seq_guard+b] = (0.013*(k+1) + 0.0011*b) * ((b%5) ? 1.0 : -0.7);
        double n2 = 0;
        for (int i = 0; i < n; ++i) {
            Z &c = d.psi[seq_slot(b,i)];
            c = Z(((13*i + 3*b + 5*i*b + 2*k + 2) % 41 - 20)/23.,
                  ((7*i + 11*b + i*b + 9 + 3*k) % 37 - 18)/19.);
            n2 += std::norm(c);
        }
        for (int i = 0; i < n; ++i) d.psi[seq_slot(b,i)] /= std::sqrt(n2);
    }
}

void seq_add_expected(const SeqData &d, int k, std::vector<long double> &expected)
{
    const int n = seq_npw[k], bands = seq_bands[k];
    const long double twopi = 2*std::acos(-1.L);
    for (int z = 0; z < 5; ++z) for (int y = 0; y < 4; ++y) for (int x = 0; x < 3; ++x) {
        std::array<Wide,seq_maxnpw> phase;
        for (int i = 0; i < n; ++i) {
            const int linear = d.map[seq_guard+i] - 1;
            const int gx = linear % 3, gy = (linear / 3) % 4, gz = linear / 12;
            const long double a = twopi*(static_cast<long double>(gx*x)/3 +
                                         static_cast<long double>(gy*y)/4 +
                                         static_cast<long double>(gz*z)/5);
            phase[i] = Wide(std::cos(a), std::sin(a));
        }
        for (int b = 0; b < bands; ++b) {
            Wide wave{};
            for (int i = 0; i < n; ++i) wave += phase[i] * Wide(d.psi[seq_slot(b,i)]);
            expected[x + 3*(y + 4*z)] += static_cast<long double>(d.w[seq_guard+b])*std::norm(wave);
        }
    }
}

bool seq_rho_matches(const SeqData &d, const std::vector<long double> &expected)
{
    for (int i = 0; i < seq_points; ++i) {
        const long double err = std::abs(static_cast<long double>(d.rho[seq_guard+i]) - expected[i]);
        if (!(err <= tol)) {
            std::cerr << "QE_DCU_BAND_RHO sequence numerics=FAIL at=" << i << " error=" << err << '\n';
            return false;
        }
    }
    return true;
}

bool sequence_four_k(const Basis &basis)
{
    SeqData d{}; seq_init_rho(d);
    std::vector<long double> expected(seq_points);
    for (int i = 0; i < seq_points; ++i) expected[i] = d.rho[seq_guard+i];
    std::uint64_t token = 0, nested = 0;
    if (qe_dcu_band_rho_begin(3,4,5,4,1,d.rho.data()+seq_guard,&token) != 0 || !token) return false;
    if (qe_dcu_band_rho_begin(3,4,5,4,1,d.rho.data()+seq_guard,&nested) != -1 || nested != 0) return false;
    const SeqData initial = d;
    for (int k = 0; k < 4; ++k) {
        seq_init_inputs(d,k,basis); // changed contents, identical addresses
        const auto map0 = d.map; const auto w0 = d.w; const auto psi0 = d.psi;
        seq_add_expected(d,k,expected);
        const int rc = qe_dcu_band_rho_step(token,k+1,3,4,5,1,seq_lda,seq_npw[k],seq_bands[k],
                                            d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),
                                            d.w.data()+seq_guard);
        if (rc != 0 || !same(map0,d.map) || !same(w0,d.w) || !same(psi0,d.psi)) {
            std::cerr << "QE_DCU_BAND_RHO sequence step=FAIL k=" << k+1 << " rc=" << rc << '\n';
            return false;
        }
        if (!same(initial.rho,d.rho)) {
            std::cerr << "QE_DCU_BAND_RHO sequence premature rho D2H at k=" << k+1 << '\n';
            return false;
        }
    }
    if (qe_dcu_band_rho_end(token) != 0 || !seq_rho_matches(d,expected)) return false;
    for (std::size_t i = 0; i < d.rho.size(); ++i)
        if ((i < std::size_t(seq_guard) || i >= std::size_t(seq_guard+seq_points)) &&
            std::memcmp(&d.rho[i], &initial.rho[i], sizeof(double))) {
            std::cerr << "QE_DCU_BAND_RHO sequence rho guard/other-spin write at=" << i << '\n';
            return false;
        }
    return true;
}

bool sequence_partial_decline(const Basis &basis)
{
    SeqData d{}; seq_init_rho(d);
    std::vector<long double> expected(seq_points);
    for (int i = 0; i < seq_points; ++i) expected[i] = d.rho[seq_guard+i];
    std::uint64_t token = 0;
    if (qe_dcu_band_rho_begin(3,4,5,4,1,d.rho.data()+seq_guard,&token) != 0) return false;
    for (int k = 0; k < 2; ++k) {
        seq_init_inputs(d,k,basis); seq_add_expected(d,k,expected);
        if (qe_dcu_band_rho_step(token,k+1,3,4,5,1,seq_lda,seq_npw[k],seq_bands[k],
                                 d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != 0)
            return false;
    }
    seq_init_inputs(d,2,basis);
    d.map[seq_guard+1] = d.map[seq_guard];
    if (qe_dcu_band_rho_step(token,3,3,4,5,1,seq_lda,seq_npw[2],seq_bands[2],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != -1)
        return false;
    if (!seq_rho_matches(d,expected)) return false; // completed prefix only
    const SeqData prefix = d;
    if (qe_dcu_band_rho_end(token) != -1 || !same(prefix.rho,d.rho)) return false;
    // Stock/standalone QE handles the declined and later k from the published prefix.
    for (int k = 2; k < 4; ++k) {
        seq_init_inputs(d,k,basis); seq_add_expected(d,k,expected);
        if (qe_dcu_band_rho_k(3,4,5,seq_lda,seq_npw[k],seq_bands[k],d.map.data()+seq_guard,
                              d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard,d.rho.data()+seq_guard) != 0)
            return false;
    }
    return seq_rho_matches(d,expected);
}

bool sequence_invalid_order(const Basis &basis)
{
    SeqData d{}; seq_init_rho(d); seq_init_inputs(d,0,basis);
    std::vector<long double> expected(seq_points);
    for (int i = 0; i < seq_points; ++i) expected[i] = d.rho[seq_guard+i];
    seq_add_expected(d,0,expected);
    std::uint64_t token = 0;
    if (qe_dcu_band_rho_begin(3,4,5,3,1,d.rho.data()+seq_guard,&token) != 0) return false;
    auto step = [&](int ik, int nx = 3, int ny = 4, int nz = 5, int spin = 1) {
        return qe_dcu_band_rho_step(token,ik,nx,ny,nz,spin,seq_lda,seq_npw[0],seq_bands[0],
                                    d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard);
    };
    if (step(1) != 0 || step(1) != -1 || !seq_rho_matches(d,expected)) return false;
    const SeqData prefix = d;
    if (qe_dcu_band_rho_end(token) != -1 || !same(prefix.rho,d.rho)) return false;

    std::uint64_t t2 = 0;
    if (qe_dcu_band_rho_begin(3,4,5,2,1,d.rho.data()+seq_guard,&t2) != 0 ||
        qe_dcu_band_rho_step(t2,1,3,4,5,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != 0)
        return false;
    if (qe_dcu_band_rho_step(t2,2,5,3,4,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != -1)
        return false;

    std::uint64_t t3 = 0;
    if (qe_dcu_band_rho_begin(3,4,5,2,1,d.rho.data()+seq_guard,&t3) != 0 ||
        qe_dcu_band_rho_step(t3,1,3,4,5,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != 0 ||
        qe_dcu_band_rho_step(t3,2,3,4,5,2,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != -1)
        return false;

    std::uint64_t t4 = 0;
    if (qe_dcu_band_rho_begin(3,4,5,3,1,d.rho.data()+seq_guard,&t4) != 0 ||
        qe_dcu_band_rho_step(t4,1,3,4,5,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != 0 ||
        qe_dcu_band_rho_end(t4) != -1)
        return false;
    return true;
}

bool sequence_failure_poison(const Basis &basis)
{
    SeqData d{}; seq_init_rho(d); seq_init_inputs(d,0,basis);
    std::uint64_t token = 0;
    if (qe_dcu_band_rho_begin(3,4,5,2,1,d.rho.data()+seq_guard,&token) != 0 ||
        qe_dcu_band_rho_step(token,1,3,4,5,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) != 0)
        return false;
    qe_dcu_band_rho_check_fail_next_step();
    if (qe_dcu_band_rho_step(token,2,3,4,5,1,seq_lda,seq_npw[0],seq_bands[0],
                             d.map.data()+seq_guard,d.psi.data()+seq_slot(0,0),d.w.data()+seq_guard) <= 0)
        return false;
    if (qe_dcu_band_rho_end(token) <= 0) return false;
    std::uint64_t retry = 0;
    return qe_dcu_band_rho_begin(3,4,5,2,1,d.rho.data()+seq_guard,&retry) > 0;
}
} // namespace

int main()
{
    const Shape g = {3,4,5}, reshaped = {5,3,4};
    Basis basis = {{{0,0,0}, {-1,-1,-1}, {0,1,-1}, {1,0,0}, {-1,1,0}, {0,0,-1},
                    {1,-1,1}, {0,1,0}, {-1,0,1}, {1,1,1}, {-1,0,0}}};
    const Span many = {2,17,1}; // two full eight-band tiles + one-band tail, on spin 2
    Data d{};
    Stats stats;
    // Fresh-process regression: c.shape is empty here. Resident begin must use
    // the caller's axes directly rather than reversing an uninitialized cache.
    if (!sequence_four_k(basis)) return 1;
    init(d,padded,g,basis);
    if (!rejects_bad_map(d,g,padded) ||
        !check("empty-range",g,basis,padded,npw,{columns,0,0},d,stats) ||
        !check("empty-basis",g,basis,padded,0,many,d,stats) ||
        !check("single-offset",g,basis,padded,npw,{columns-1,1,0},d,stats) ||
        !check("exact-tile",g,basis,padded,npw,{5,8,0},d,stats) ||
        !check("many-offset",g,basis,padded,npw,many,d,stats)) return 1;

    // Keep all addresses and extents fixed while changing one input at a time.
    std::rotate(basis.begin(),basis.begin()+3,basis.end());
    set_map(d,g,basis);
    if (!check("refresh-map",g,basis,padded,npw,many,d,stats)) return 1;
    for (int b = 0; b < columns; ++b) d.psi[slot(padded,b,(3*b+1)%npw)] += Z(0.12+0.007*b,-0.23+0.003*b);
    if (!check("refresh-pw",g,basis,padded,npw,many,d,stats)) return 1;
    for (int b = 0; b < columns; ++b) d.w[guard+b] = (b%4 ? -0.7 : 0.) * d.w[guard+b] + (b%3 ? 0. : 0.0011);
    if (!check("refresh-weights",g,basis,padded,npw,many,d,stats)) return 1;
    for (int r = 0; r < points; ++r) d.rho[guard+dense_pitch+r] += 0.011*((r+17)%23) - 0.09;
    if (!check("refresh-accumulator",g,basis,padded,npw,many,d,stats)) return 1;
    std::fill_n(d.w.begin()+guard, columns, 0.);
    if (!check("zero-weights",g,basis,padded,npw,many,d,stats)) return 1;
    init(d,npw,reshaped,basis);
    if (!check("reshape-compact",reshaped,basis,npw,npw,{1,11,0},d,stats)) return 1;

    if (!sequence_four_k(basis) || !sequence_partial_decline(basis) ||
        !sequence_invalid_order(basis) || !sequence_failure_poison(basis)) return 1;

    std::cout << "QE_DCU_BAND_RHO numerics=PASS cases=" << stats.cases << " rejected_maps=3 sequence_cases=4" << std::scientific
              << std::setprecision(6) << " max_abs_error=" << stats.max_error << " max_charge_mean_error=" << stats.mean_error
              << " abs_tol=" << tol << '\n';
    return 0;
}
