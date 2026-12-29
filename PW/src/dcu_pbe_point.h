/* SPDX-License-Identifier: GPL-2.0-only
 * Scalar PBE from Quantum ESPRESSO XClib (Copyright (C) 2001-2014, 2020
 * Quantum ESPRESSO group). Built-in SLA + PW + PBX + PBC; no libxc.
 */
#ifndef QE_DCU_PBE_POINT_H
#define QE_DCU_PBE_POINT_H

#if defined(__HIP__) || defined(__HIPCC__)
#include <hip/hip_runtime.h>
#define QE_PBE_POINT_HD __host__ __device__
#else
#define QE_PBE_POINT_HD
#endif
#include <cmath>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "QE PBE point requires IEEE arithmetic, not fast-math"
#endif

// Hartree atomic units: LDA epsilon is per electron, GGA energy is the
// signed gradient correction per volume. v2 multiplies grad(rho), not grad2.
struct QePbePoint { double lda_eps, lda_v, gga_energy, gga_v1, gga_v2; };

QE_PBE_POINT_HD inline QePbePoint qe_pbe_point(double rho, double grad2,
        double lda_min, double gga_min, double gr2_min)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    const double n = std::fabs(rho), sign = std::copysign(1.0, rho);
    QePbePoint out{0.0, 0.0, std::copysign(0.0, rho), 0.0, 0.0};
    // xc_lda uses |rho|; xc_gcx passes |rho| and the SQUARED gradient
    // to gcxc. The cutoffs are independent; equality is inactive.
    const bool lda = n > lda_min;
    const bool gga = !(n <= gga_min || grad2 <= gr2_min);
    if (!lda && !gga) return out;

    constexpr double third = 1.0/3.0, pi34 = 0.6203504908994;
    const double n13 = std::pow(n, third), rs = pi34 / n13;
    // corr_lda::pw(rs,1): interpolation at ALL rs (also inside pbec).
    // The high/low-density asymptotic branches belong to iflag=2 only.
    constexpr double a = 0.031091, a1 = 0.21370, b1 = 7.5957, b2 = 3.5876,
                     b3 = 1.6382, b4 = 0.49294;
    const double rs12 = std::sqrt(rs), rs32 = rs*rs12, rs2 = rs*rs;
    const double om = 2.0*a*(b1*rs12 + b2*rs + b3*rs32 + b4*rs2);
    const double dom = 2.0*a*(0.5*b1*rs12 + b2*rs + 1.5*b3*rs32 + 2.0*b4*rs2);
    const double olog = std::log(1.0 + 1.0/om);
    const double ec = -2.0*a*(1.0+a1*rs)*olog;
    const double vc = -2.0*a*(1.0+(2.0/3.0)*a1*rs)*olog
                      - (2.0/3.0)*a*(1.0+a1*rs)*dom / (om*(om+1.0));
    if (lda) {
        // exch_lda::slater
        constexpr double f = -0.687247939924714, alpha = 2.0/3.0;
        out.lda_eps = f*alpha/rs + ec;
        out.lda_v = (4.0/3.0)*f*alpha/rs + vc;
    }
    if (!gga) return out;

    // exch_gga::pbex(rho,grho,1). Keep k-k/f2 at small s, as in QE.
    constexpr double pi = 3.14159265358979323846, c1 = 0.75/pi, c2 = 3.093667726280136;
    constexpr double k = 0.804, mu = 0.2195149727645171;
    const double grad = std::sqrt(grad2), kfx = c2*n13, dsg = 0.5/kfx;
    const double s = grad*dsg/n, s2 = s*s, f2 = 1.0 + s2*mu/k;
    const double fx = k-k/f2, exunif = -c1*kfx, sx_s = exunif*fx;
    const double ds = -(4.0*third)*s, dfx = 2.0*mu*s/(f2*f2);
    const double sx = sx_s*n;
    const double v1x = sx_s + (exunif*third)*fx + exunif*dfx*ds;
    const double v2x = exunif*dfx*dsg/grad;

    // corr_gga::pbec(rho,grho,1), including its own kf and PW(1) above.
    constexpr double ga = 0.0310906908696548950, be = 0.06672455060314922;
    constexpr double xkf = 1.919158292677513, xks = 1.128379167095513;
    const double kfc = xkf/rs, ks = xks*std::sqrt(kfc), t = grad/(2.0*ks*n);
    const double expe = std::exp(-ec/ga), af = (be/ga)*(1.0/(expe-1.0));
    const double bf = expe*(vc-ec), y = af*t*t, den = 1.0+y+y*y;
    const double xy = (1.0+y)/den, qy = y*y*(2.0+y)/(den*den);
    const double s1 = 1.0 + (be/ga)*t*t*xy, h0 = ga*std::log(s1);
    const double dh0 = be*t*t/s1 * (-(7.0/3.0)*xy - qy*(af*bf/be-7.0/3.0));
    const double sc = n*h0, v1c = h0+dh0, v2c = be/(2.0*ks*ks*n)*(xy-qy)/s1;

    // xc_gcx multiplies EACH energy by SIGN(1,rho), not the potentials.
    out.gga_energy = sx*sign + sc*sign;
    out.gga_v1 = v1x + v1c;
    out.gga_v2 = v2x + v2c;
    return out;
}

#undef QE_PBE_POINT_HD
#endif
