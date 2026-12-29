/* SPDX-License-Identifier: GPL-2.0-only
 * Single-G translation of Quantum ESPRESSO upflib/ylmr2.f90 (C) 2001-2024
 * and dylmr2.f90 (C) 2024 Quantum ESPRESSO Foundation. See FD.md for the
 * R3 reference objects, FP build contract and CPU-only comparison.
 */
#ifndef QE_AUG_STREAM_DCU_AUG_FD_HPP
#define QE_AUG_STREAM_DCU_AUG_FD_HPP

#include <math.h>
#include <cstddef>
#include <limits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) || \
    (defined(__USE_FAST_MATH__) && __USE_FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) || \
    defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__)
#error "QE angular FD requires precise FP64, signed zeros and no fast math"
#endif

#if defined(__HIPCC__) || defined(__HIP__) || defined(__CUDACC__)
#define QE_AUG_STREAM_FD_HD __host__ __device__
#else
#define QE_AUG_STREAM_FD_HD
#endif

// Also compile the including TU with -fno-fast-math -ffp-contract=off. FP
// flags are not all detectable by the preprocessor; do not rely on parens to
// prevent contraction or reassociation in a HIP device compilation.
#if defined(__clang__)
#define QE_AUG_STREAM_FD_FP _Pragma("clang fp reassociate(off) contract(off)")
#else
#define QE_AUG_STREAM_FD_FP
#endif
#if defined(__GNUC__) && !defined(__clang__) && !defined(__CUDACC__)
#pragma GCC push_options
#pragma GCC optimize ("no-fast-math", "fp-contract=off")
#endif

namespace qe_aug_stream {
namespace fd_detail {

static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53, "QE DP must be binary64");
constexpr int max_l = 6;
constexpr int max_nylm = (max_l + 1) * (max_l + 1);
constexpr double eps = 1.0e-9;
constexpr double delta = 1.0e-6;
constexpr double pi = 3.14159265358979323846; // upf_const.f90
constexpr double fpi = 4.0 * pi;

struct Angles { double cost, sent, phi; };
struct Trig { double sn, cs; };
struct QPair { double plus, minus; };

QE_AUG_STREAM_FD_HD inline double displaced_gg(double x, double y, double z)
{
    QE_AUG_STREAM_FD_FP
    return (x*x + y*y) + z*z;
}

QE_AUG_STREAM_FD_HD inline Angles angles(double x, double y, double z, double gg)
{
    QE_AUG_STREAM_FD_FP
    const double gmod = ::sqrt(gg);
    const double cost = gmod < eps ? 0.0 : z / gmod;
    const double sin2 = 1.0 - cost*cost;
    const double sent = ::sqrt(sin2 > 0.0 ? sin2 : 0.0);
    double phi;
    if (x > eps)       phi = ::atan(y / x);
    else if (x < -eps) phi = ::atan(y / x) + pi;
    else               phi = ::copysign(pi / 2.0, y); // SIGN, including -0
    return {cost, sent, phi};
}

QE_AUG_STREAM_FD_HD inline Angles shifted_angles(const double *g, int idir, double dg, bool plus)
{
    QE_AUG_STREAM_FD_FP
    // Do not add +0 to untouched components: that can erase a negative zero.
    double x = g[0], y = g[1], z = g[2];
    if (idir == 0)      x = plus ? x+dg : x-dg;
    else if (idir == 1) y = plus ? y+dg : y-dg;
    else                z = plus ? z+dg : z-dg;
    return angles(x, y, z, displaced_gg(x, y, z));
}

QE_AUG_STREAM_FD_HD inline Trig trig_pair(double angle)
{
    QE_AUG_STREAM_FD_FP
    Trig t;
#if defined(__CUDA_ARCH__) || (defined(__HIP_DEVICE_COMPILE__) && __HIP_DEVICE_COMPILE__) || \
    (defined(__GLIBC__) && defined(__USE_GNU))
    // R3's ylmr2 object calls sincos. Even on one CPU libm, sin(a) and
    // sincos(a).sin can differ by 1 ulp.
    ::sincos(angle, &t.sn, &t.cs);
#else
    t.cs = ::cos(angle);
    t.sn = ::sin(angle);
#endif
    return t;
}

QE_AUG_STREAM_FD_HD inline double centered(double plus, double minus, double inv_dg)
{
    QE_AUG_STREAM_FD_FP
    return (plus - minus) * 0.5 * inv_dg;
}

// Direct stock ylmr2, retained for the separate Y-vs-Fortran reference test;
// the streamed derivative below does not construct a complete Y array.
QE_AUG_STREAM_FD_HD inline void ylmr2_one(int lmax, const double *v, double gg, double *y)
{
    QE_AUG_STREAM_FD_FP
    if (lmax == 0) {
        y[0] = ::sqrt(1.0 / fpi);
        return;
    }
    const Angles a = angles(v[0], v[1], v[2], gg);
    const double cost = a.cost, sent = a.sent, sqrt2 = ::sqrt(2.0);

    // At this stage Q(l,m) occupies zero-based slot l*l+2*m, even
    // for m>0. Only after the complete recurrence may we reuse those slots.
    y[0] = 1.0;
    y[1] = cost;
    y[3] = -sent / sqrt2;
    for (int l = 2; l <= lmax; ++l) {
        const int ll = l*l, prev = (l-1)*(l-1), prev2 = (l-2)*(l-2);
        for (int m = 0; m <= l-2; ++m) {
            const int off = 2*m;
            const double den = ::sqrt(double(ll - m*m));
            y[ll+off] = cost*(2*l-1) / den * y[prev+off]
                      - ::sqrt(double(prev - m*m)) / den * y[prev2+off];
        }
        const double diag = y[prev + 2*(l-1)];
        const double root = ::sqrt(double(2*l-1));
        y[ll+2*(l-1)] = cost * root * diag;
        y[ll+2*l] = -root / ::sqrt(double(2*l)) * sent * diag;
    }

    y[0] /= ::sqrt(fpi);
    for (int l = 1; l <= lmax; ++l) {
        const double c = ::sqrt(double(2*l+1) / fpi);
        y[l*l] *= c;
        for (int m = 1; m <= l; ++m) {
            const int lm = l*l + 2*m;
            y[lm] = (c * sqrt2) * y[lm]; // recurrence finished: scale Q in its own slot
        }
    }
    // All l >= m use the same rounded m*phi at this displaced point.
    for (int m = 1; m <= lmax; ++m) {
        const Trig t = trig_pair(m * a.phi);
        for (int l = m; l <= lmax; ++l) {
            const int lm = l*l + 2*m;
            const double q = y[lm];
            y[lm-1] = q * t.cs; // positive m first; lm-1 is not a Q slot
            y[lm]   = q * t.sn; // negative m second
        }
    }
}
} // namespace fd_detail

// One dimensionless g[3], original QE gg (not reconstructed from qmod).
// Preconditions: 0<=lmax<=6, 0<=idir<=2 (Fortran ipol=idir+1), stride>0,
// finite QE inputs with gg>=0. out[lm*stride] must be writable for every
// 0<=lm<(lmax+1)^2 and must not alias g. stride is in doubles, not bytes.
QE_AUG_STREAM_FD_HD inline void angular_fd_strided(int lmax, const double *g, double gg,
                                                  int idir, double *out, int stride)
{
    QE_AUG_STREAM_FD_FP
    using namespace fd_detail;
    const double dg = delta * ::sqrt(gg);
    const double inv = gg > eps ? 1.0 / dg : 0.0; // stock gate on original gg
    const double y00 = lmax == 0 ? ::sqrt(1.0 / fpi) : 1.0 / ::sqrt(fpi);
    out[0] = centered(y00, y00, inv);
    if (lmax == 0) return;

    // Even with inv==+0 we must subtract the two signed values before scaling.
    const Angles p = shifted_angles(g, idir, dg, true);
    const Angles n = shifted_angles(g, idir, dg, false);
    const double sqrt2 = ::sqrt(2.0);
    const std::size_t pitch = static_cast<std::size_t>(stride);
    QPair diag{1.0, 1.0}; // Q(m,m) for plus and minus; never normalized to Y
    for (int m = 0; m <= lmax; ++m) {
        if (m == 1) {
            diag = {-p.sent / sqrt2, -n.sent / sqrt2}; // stock Q(1,1) seed
        } else if (m >= 2) {
            const double a = -::sqrt(double(2*m-1)) / ::sqrt(double(2*m));
            diag = {a * p.sent * diag.plus, a * n.sent * diag.minus};
        }
        // m=0 has no azimuth multiplication or libm call.
        const Trig tp = m ? trig_pair(m * p.phi) : Trig{0.0, 1.0};
        const Trig tn = m ? trig_pair(m * n.phi) : Trig{0.0, 1.0};
        QPair prev = diag, prev2{0.0, 0.0};
        for (int l = m; l <= lmax; ++l) {
            QPair q;
            if (l == m) {
                q = diag;
            } else if (l == m+1) {
                if (l == 1) {
                    q = {p.cost, n.cost}; // stock Q(1,0) seed
                } else {
                    const double root = ::sqrt(double(2*l-1));
                    q = {p.cost * root * prev.plus, n.cost * root * prev.minus};
                }
            } else {
                // Stock ylmr2.f90:87-88. In particular, do not predivide
                // (2*l-1) by den or replace the division with a reciprocal.
                const double den = ::sqrt(double(l*l - m*m));
                const double b = ::sqrt(double((l-1)*(l-1) - m*m)) / den;
                q = {p.cost*(2*l-1) / den * prev.plus  - b*prev2.plus,
                     n.cost*(2*l-1) / den * prev.minus - b*prev2.minus};
            }
            prev2 = prev;
            prev = q; // raw Q for the next degree, never use the scaled Y here
            if (l == 0) continue; // slot zero was emitted using its own normalization
            const double c = ::sqrt(double(2*l+1) / fpi);
            const int lm = l*l + 2*m;
            if (m == 0) {
                out[lm*pitch] = centered(q.plus * c, q.minus * c, inv);
            } else {
                const double yp = (c * sqrt2) * q.plus, yn = (c * sqrt2) * q.minus;
                out[(lm-1)*pitch] = centered(yp * tp.cs, yn * tn.cs, inv);
                out[lm*pitch]     = centered(yp * tp.sn, yn * tn.sn, inv);
            }
        }
    }
    return;
}

QE_AUG_STREAM_FD_HD inline void angular_fd(int lmax, const double *g, double gg,
                                          int idir, double *out)
{
    angular_fd_strided(lmax, g, gg, idir, out, 1);
    return;
}
} // namespace qe_aug_stream

#if defined(__GNUC__) && !defined(__clang__) && !defined(__CUDACC__)
#pragma GCC pop_options
#endif
#undef QE_AUG_STREAM_FD_FP
#undef QE_AUG_STREAM_FD_HD
#endif // QE_AUG_STREAM_DCU_AUG_FD_HPP
