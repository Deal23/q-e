// SPDX-License-Identifier: GPL-2.0-only
// Synthetic response solves with a known sparse Fourier-space potential.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C" int qe_dcu_cgsolve(int, int, int, int, int, int, int, int,
                              const int *, const double *, const double *, const void *,
                              const double *, const double *, const void *, double, const double *,
                              const double *, const void *, void *, double, int, int *, int *,
                              double *, void *);

namespace {
using Z = std::complex<double>;
constexpr int N = 72, plane = N*N, volume = plane*N;

struct Answer {
    std::vector<Z> x;
    int iterations = -1;
    double norm = -1;
};

bool solve(const char *setting, int planes, int bands, Answer &answer)
{
    if (setting ? setenv("QE_PH_COLUMN_FFT", setting, 1) : unsetenv("QE_PH_COLUMN_FFT"))
        return false;
    const int n = 19*planes, lda = n+3;
    std::vector<int> map(n), slot(volume, -1);
    std::vector<double> v(volume), t(lda), e(bands), pre(lda*bands, 0.25);
    std::vector<Z> rhs(lda*bands), truth(lda*bands), ev(lda);
    const double step = 2*std::acos(-1.)/N;
    for (int g = 0; g < volume; ++g)
        v[g] = 2 + 0.25*std::cos(step*(g/plane)) + 0.125*std::cos(step*(g%N));
    // The z planes wrap across zero. Include both endpoints of the one-based
    // map and a partial block of 16 columns. Alternate low and high planes.
    for (int i = 0; i < planes; ++i) {
        const int k = (i%2 == 0 ? i/2 : planes-(i+1)/2);
        const int z = (k+N-planes/2)%N;
        for (int x = 0; x < 19; ++x) {
            const int pos = i*19 + x;
            const int g = z*plane + (x == 18 ? plane-1 : x);
            map[pos] = g+1;
            slot[g] = pos;
            t[pos] = 1.5 + (pos%5)*0.125;
        }
    }
    ev[0] = Z(0.5,0.);
    const Z guard(-71.,33.);
    answer.x.assign(lda*bands, guard);
    for (int b = 0; b < bands; ++b) {
        e[b] = -0.1*(b+1);
        for (int i = 0; i < n; ++i) {
            truth[b*lda+i] = Z(std::cos(0.17*i+b), std::sin(0.31*i-2*b))/std::sqrt(double(n));
            answer.x[b*lda+i] = Z();
        }
        auto at = [&](int g) { return slot[g] < 0 ? Z() : truth[b*lda+slot[g]]; };
        for (int i = 0; i < n; ++i) {
            const int g = map[i]-1, x = g%N;
            // k=1, beta empty: the rank-one projector adds 1/4 to entry zero.
            rhs[b*lda+i] = (t[i]+2-e[b]+(i==0 ? 0.25 : 0.))*at(g)
                + 0.125*(at((g+plane)%volume) + at((g+volume-plane)%volume))
                + 0.0625*(at(g-x+(x+1)%N) + at(g-x+(x+N-1)%N));
        }
    }
    int converged = 0;
    const int status = qe_dcu_cgsolve(N,N,N,lda,n,bands,1,0,map.data(),v.data(),t.data(),
        nullptr,nullptr,nullptr,ev.data(),1.,e.data(),pre.data(),rhs.data(),answer.x.data(),
        1.e-13,100,&answer.iterations,&converged,&answer.norm,nullptr);
    if (status || !converged || answer.iterations <= 0 || !(answer.norm >= 0 && answer.norm <= 1.e-13))
        return false;
    for (int i = 0; i < lda*bands; ++i) {
        if (i%lda >= n) {
            if (answer.x[i] != guard) return false;
        } else if (!(std::abs(answer.x[i] - truth[i]) <= 1.e-10)) return false;
    }
    return true;
}
} // namespace

int main()
{
    struct Test { int planes, bands; const char *option; };
    for (auto test : {Test{35,8,"1"}, Test{36,1,"1"}, Test{37,4,"1"},
                      Test{34,3,"10"}, Test{1,1,"0"}, Test{35,8,"1"}}) {
        Answer ref, result;
        if (!solve(nullptr, test.planes, test.bands, ref) ||
            !solve(test.option, test.planes, test.bands, result) ||
            ref.iterations != result.iterations || ref.norm != result.norm ||
            std::memcmp(ref.x.data(), result.x.data(), ref.x.size()*sizeof(Z))) {
            std::fprintf(stderr, "column FFT failed: planes=%d bands=%d option=%s\n",
                         test.planes, test.bands, test.option);
            return 1;
        }
    }
    std::puts("column FFT: six solve pairs passed");
}
