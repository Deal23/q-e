// SPDX-License-Identifier: GPL-2.0-only
// From the QE root: c++ -std=c++14 -Wall -Wextra -pedantic -fsyntax-only PW/tests/dcu_aug_check.cpp
// For numerics link the real qe_aug_* backend. No HIP headers, QE data files or FFT needed here.
#include "../src/dcu_aug.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
using R = long double; // ABI data are binary64; accumulate the scalar oracle at least as wide.
using Z = std::complex<double>;
using C = std::complex<R>;
using Vec = std::array<R, 3>;
static_assert(sizeof(int) == 4 && sizeof(double) == 8 && std::numeric_limits<double>::digits == 53 &&
              sizeof(Z) == 2*sizeof(double), "expected QE interleaved complex(DP)");
constexpr int ng = 259, half = ng/2, nat = 5, np = 4, nr = 24, nc = 6, ny = 16;
constexpr R direct_tol = 5.e-11L, fd_tol = 2.e-8L; // absolute, per output (never averaged)

R dot(const Vec &x, const Vec &y) { return x[0]*y[0] + x[1]*y[1] + x[2]*y[2]; }
C phase(const Vec &k, const Vec &r) { return std::polar(1.L, -dot(k,r)); }
struct Polar {
    R len;
    Vec u;
    explicit Polar(const Vec &k) : len(std::sqrt(dot(k,k))), u{{0,1,0}} {
        if (len > 0) for (int d = 0; d < 3; ++d) u[d] = k[d]/len;
    }
};

// Occupied real Y_lm columns in stock ordering. Differentiate the unit vector:
// dY/dk = (I-u*u^T) grad_u(Y) / |k|. At G=0 use stock's zero angular derivative.
struct Angular { R y; Vec dy; };
Angular angular(int h, const Polar &p)
{
    static const R c0 = 1/std::sqrt(4*std::acos(-1.L)), c1 = std::sqrt(3.L)*c0,
        c22 = std::sqrt(15.L)*c0/2, c32 = std::sqrt(105.L)*c0;
    const R x = p.u[0], y = p.u[1], z = p.u[2];
    Angular a{};
    Vec du{};
    switch (h) {
    case 0: a.y=c0; break;
    case 1: a.y=c1*z; du[2]=c1; break;
    case 2: a.y=-c1*x; du[0]=-c1; break;
    case 3: a.y=-c1*y; du[1]=-c1; break;
    case 7: a.y=c22*(x*x-y*y); du={{2*c22*x,-2*c22*y,0}}; break;
    case 8: a.y=2*c22*x*y; du={{2*c22*y,2*c22*x,0}}; break;
    case 13: a.y=c32*x*y*z; du={{c32*y*z,c32*x*z,c32*x*y}}; break;
    }
    if (p.len > 0) {
        const R along = dot(du,p.u);
        for (int d = 0; d < 3; ++d) a.dy[d] = (du[d] - along*p.u[d])/p.len;
    }
    return a;
}

struct Poly {
    R a, b, c, d;
    R value(R x) const { return a + x*(b + x*(c + x*d)); }
    R slope(R x) const { return b + x*(2*c + x*3*d); }
};
// Real ap of both signs. (-i)^L is real for even L, imaginary for odd L;
// several terms per row make Q genuinely complex. Terms are NOT in CSR order.
struct Term { int row, h, col; double ap; };
constexpr Term terms[] = {
    {3,2,2,.86}, {0,0,0,.79}, {2,7,3,.53}, {1,3,4,-.48}, {0,8,3,-.61},
    {3,0,1,-1.03}, {1,13,5,.74}, {2,0,1,.27}, {0,1,2,-.43}, {3,13,5,-.31}, {2,8,3,.36}
};
constexpr int nt = sizeof(terms)/sizeof(terms[0]);
constexpr int ell(int h) { return h < 1 ? 0 : h < 4 ? 1 : h < 9 ? 2 : 3; }
// Independent atom-specific packed slots, not a traversal of the ABI first/count.
struct Slot { int atom, row; };
constexpr Slot slots[] = {{0,3},{1,0},{1,1},{1,2},{3,0},{3,1},{3,2},{4,3}};
constexpr int nw = sizeof(slots)/sizeof(slots[0]);

struct Model {
    int generation;
    double omega, tpiba, dq;
    std::array<Vec,ng> k; // PHYSICAL wavevectors, K = tpiba*g
    std::array<Vec,nat> r; // Cartesian positions conjugate to K
    std::array<Poly,nc> poly;
    double ap(Term t) const { return t.ap*(1 + generation*(.17*t.col - .11*t.row - .38)); }
};

Model model(int gen)
{
    Model m{};
    m.generation = gen;
    m.omega = gen ? 5.37 : 9.61; m.tpiba = gen ? .83 : 1.69; m.dq = gen ? .19 : .17;
    const Poly base[] = {{.78,0,.063,-.017}, {-.42,0,.11,.014}, {0,.29,.10,-.027},
                         {0,0,.17,.041}, {0,-.38,.021,.017}, {0,0,0,.065}};
    for (int c = 0; c < nc; ++c) {
        const Poly &p = base[c];
        m.poly[c] = {p.a*(1+.31*gen), p.b*(1-.19*gen), p.c*(1+.27*gen), p.d*(1-.41*gen)};
    }
    const Vec r[] = {{.21,-1.14,.43},{-.72,.31,1.29},{.64,.87,-.19},
                     {1.38,-.26,-1.07},{-.61,.92,.37}};
    for (int a = 0; a < nat; ++a) for (int d = 0; d < 3; ++d)
        m.r[a][d] = r[a][d] + gen*(.12*(a+1) - .17*(d+1));
    for (int i = 1; i <= half; ++i) {
        const int x = 1+(i-1)/49, y = (i-1)%7-3, z = (i-1)/7%7-3;
        Vec k = {{(.38+.08*gen)*x + .041*y - .026*z, -.087*x + (.36-.05*gen)*y + .053*z,
                  .071*x - .037*y + (.33+.07*gen)*z}};
        if (i == 1) { // final negative G probes the last legal four-point stencil
            k = {{2.L+gen,-3.L,1.L}};
            const R scale = (nr-4+.375L)*m.dq/std::sqrt(dot(k,k));
            for (auto &v : k) v *= scale;
        }
        if (i == 2) k = {{0,0,.43L*m.dq}}; // first stencil, axis; G=0 is a separate point
        if (i == 3) k = {{5.L*m.dq,0,0}}; // knot
        m.k[i] = k;
        for (int d = 0; d < 3; ++d) m.k[ng-i][d] = -k[d];
    }
    return m;
}

struct Tables {
    std::array<double,3*ng> g;
    std::array<double,ng> mod;
    std::array<double,ng*ny> y;
    std::array<std::array<double,ng*ny>,3> dy;
    std::array<double,nr*nc> rad;
    std::array<int,np+1> rowptr;
    std::array<int,nt> harm, col;
    std::array<double,nt> cr, ci;
    std::array<int,nat> first, count;
    std::array<Z,ng*nat> ph;
};
void encode(const Model &m, Tables &b)
{
    for (int i = 0; i < ng; ++i) {
        Vec g{};
        for (int d = 0; d < 3; ++d) g[d] = b.g[d+3*i] = double(m.k[i][d]/m.tpiba);
        const Polar p(g); // dylmr2 differentiates wrt DIMENSIONLESS g, not physical K
        b.mod[i] = double(p.len*m.tpiba);
        for (int h = 0; h < ny; ++h) {
            const Angular a = angular(h,p);
            b.y[i+ng*h] = double(a.y);
            for (int d = 0; d < 3; ++d) b.dy[d][i+ng*h] = double(a.dy[d]);
        }
        for (int a = 0; a < nat; ++a) b.ph[i+ng*a] = Z(phase(m.k[i],m.r[a]));
    }
    for (int c = 0; c < nc; ++c) for (int j = 0; j < nr; ++j)
        b.rad[j+nr*c] = double(m.poly[c].value(R(j)*m.dq)); // no 1/omega in tab_qrad
    // A global cubic alone cannot distinguish a centered from QE's forward
    // stencil. Fingerprint the very last node of column 0 in generation two.
    if (m.generation) b.rad[nr-1] += .75;
    int n = 0;
    for (int p = 0; p < np; ++p) {
        b.rowptr[p] = n;
        for (Term t : terms) if (t.row == p) {
            const Z s = m.ap(t)*std::pow(Z(0,-1),ell(t.h));
            b.harm[n] = t.h; b.col[n] = t.col; b.cr[n] = s.real(); b.ci[n] = s.imag(); ++n;
        }
    }
    b.rowptr[np] = n;
    b.first = {{3,0,0,0,3}}; b.count = {{1,3,0,3,1}}; // NC atom in the middle; two shared row blocks
}

// The following oracle doesn't read ANY flattened input tables or do interpolation.
// A four-sample cubic and its derivative must reproduce P(|K|) and P'(|K|).
struct Form { C bare; std::array<C,3> grad; }; // omega*Q and its Cartesian gradient wrt PHYSICAL K
std::array<Form,np> form(const Model &m, const Vec &k)
{
    static const C minus_i_pow[] = {{1,0},{0,-1},{-1,0},{0,1}};
    const Polar p(k);
    std::array<Form,np> out{};
    for (Term t : terms) {
        const C c = R(m.ap(t))*minus_i_pow[ell(t.h)];
        const Angular a = angular(t.h,p);
        const Poly &f = m.poly[t.col];
        R radial = f.value(p.len), slope = f.slope(p.len);
        if (m.generation && t.col == 0 && p.len >= (nr-4)*m.dq) {
            // The alternative last-cell cubic agrees at x=0,1,2 and adds .75 at
            // x=3. All FD probes stay strictly inside their respective cells here.
            const R x = p.len/m.dq - (nr-4);
            radial += x*(x-1)*(x-2)/8;
            slope += ((3*x-6)*x+2)/(8*m.dq);
        }
        out[t.row].bare += c*(a.y*radial);
        for (int d = 0; d < 3; ++d)
            out[t.row].grad[d] += c*(a.dy[d]*radial + (p.len > 0 ? a.y*slope*p.u[d] : 0));
    }
    return out;
}

struct Dynamic { std::array<double,nw> w; std::array<Z,ng> v; };
struct Expected {
    std::array<C,ng> delta;
    std::array<R,nw> newd;
    std::array<R,3*nat> force;
    std::array<R,9> sus;
};
Expected direct(const Model &m, const Dynamic &x)
{
    Expected out{};
    const R volume = m.omega;
    for (int i = 0; i < ng; ++i) {
        const auto rows = form(m,m.k[i]);
        for (int s = 0; s < nw; ++s) {
            const int a = slots[s].atom;
            const Form &f = rows[slots[s].row];
            const C ph = phase(m.k[i],m.r[a]), q = f.bare/volume;
            const C cvph = std::conj(C(x.v[i]))*ph;
            const R w = x.w[s];
            out.delta[i] += ph*q*w;
            out.newd[s] += volume*std::real(cvph*q);
            for (int j = 0; j < 3; ++j) {
                const R kj = m.k[i][j];
                out.force[j+3*a] -= volume*w*kj*std::imag(cvph*q); // Re(+i*K_j*V* phi Q)
                for (int d = 0; d < 3; ++d)
                    out.sus[3*d+j] -= volume*w*kj*std::real(cvph*(f.grad[d]/volume));
            }
        }
    }
    return out;
}

// Scalar energy, reevaluated at displaced Cartesian positions or a strained metric.
// E = omega Re sum_G conj(V) sum_s w_s phi_s Q_s. Use only VALUES (omega*Q),
// never force, dY, dQ, density output, or the analytic derivative sums above.
R energy(const Model &m, const Dynamic &x, bool metric, int i, int j, R h)
{
    auto r = m.r;
    if (metric) {
        // K'=(I+h e_i e_j^T)K; R' transforms by the inverse transpose. The phase
        // stays fixed, including off-diagonal shear. For dilation omega' cancels 1/omega' in Q'.
        for (Vec &ra : r) ra[j] -= h*ra[i]/(1+(i == j ? h : 0));
    } else r[j][i] += h; // translate atom j along Cartesian axis i
    R total = 0;
    for (int g = 0; g < ng; ++g) {
        Vec k = m.k[g];
        if (metric) k[i] += h*k[j];
        const auto rows = form(m,k);
        C sum{};
        for (int s = 0; s < nw; ++s)
            sum += R(x.w[s])*phase(k,r[slots[s].atom])*rows[slots[s].row].bare;
        total += std::real(std::conj(C(x.v[g]))*sum);
    }
    return total;
}
R negative_derivative(const Model &m, const Dynamic &x, bool metric, int i, int j)
{
    // For translations F=-dE/dR. For a PLUS reciprocal strain the raw addusstress
    // row is -dE/dh (=-omega times the derivative of Q contracted with K_j).
    // It is NOT stres_knl's subsequently scaled/symmetrized stress.
    const R h = 4.e-4L;
    const auto diff = [&](R t) { return energy(m,x,metric,i,j,t) - energy(m,x,metric,i,j,-t); };
    return (diff(2*h)-8*diff(h))/(12*h);
}

// The ABI has compact outputs (no pitch). Pass a subspan: guard both sides and
// leave a full extra block of padding, including between separately returned stress rows.
template<class T> T marker(int i) { return T(725.25+i); }
template<> Z marker<Z>(int i) { return {725.25+i,-413.5-i}; }
template<class T,int N> struct Padded {
    static constexpr int left = 7, right = 257;
    std::array<T,left+N+right> buf;
    T *ptr() { return buf.data()+left; }
    void reset() { for (int i = 0; i < int(buf.size()); ++i) buf[i] = marker<T>(i); }
    void guards(const char *name) const {
        for (int i = 0; i < int(buf.size()); ++i) if ((i < left || i >= left+N) && buf[i] != marker<T>(i))
            throw std::runtime_error(std::string(name)+" modified guard at offset="+std::to_string(i-left));
    }
};
struct Outputs {
    Padded<Z,ng> rho;
    Padded<double,nw> newd;
    Padded<double,3*nat> force;
    std::array<Padded<double,3>,3> sus;
    std::array<double,ng*ny> dy; // reuse this address for every stress direction
};
struct Stats {
    std::string label;
    int sweeps = 0, fd_sweeps = 0, rejects = 0, checks = 0;
    R rho = 0, newd = 0, force = 0, sus = 0, adj = 0, ffd = 0, sfd = 0;
    template<class A,class B> void check(const char *name, int i, A got, B want, R &largest, R tol=direct_tol) {
        const R err = std::abs(C(got)-C(want));
        if (!(err <= tol)) { // also fails NaN/Inf
            std::ostringstream msg;
            msg << std::setprecision(17) << name << '[' << i << "]=" << got << " expected=" << want
                << " abs_error=" << err << " abs_tol=" << tol;
            throw std::runtime_error(msg.str());
        }
        largest = std::max(largest,err); ++checks;
    }
};
void success(const char *op, int rc)
{
    if (rc) throw std::runtime_error(std::string(op)+" rc="+std::to_string(rc));
}
int open_abi(void **ctx, const Model &m, const Tables &b, int n=ng, int nrad=nr)
{
    return qe_aug_open(ctx,n,nat,np,nt,nrad,nc,ny,m.omega,m.tpiba,m.dq,b.g.data(),b.mod.data(),
                       b.y.data(),b.rad.data(),b.rowptr.data(),b.harm.data(),b.col.data(),b.cr.data(),
                       b.ci.data(),b.first.data(),b.count.data(),b.ph.data());
}
struct Context {
    void *ptr = nullptr;
    void open(const Model &m, const Tables &b) {
        success("open",open_abi(&ptr,m,b));
        if (!ptr) throw std::runtime_error("open returned null on success");
    }
    void close() { void *p = ptr; ptr = nullptr; success("close",qe_aug_close(p)); }
    ~Context() { if (ptr) (void)qe_aug_close(ptr); }
};

void sweep(std::string label, void *ctx, const Model &m, const Tables &b, const Dynamic &x,
           Outputs &o, bool fd, Stats &s)
{
    s.label = label;
    const Dynamic before = x;
    const Expected ref = direct(m,before);
    std::array<Z,ng> initial;
    o.rho.reset(); o.newd.reset(); o.force.reset();
    for (int g = 0; g < ng; ++g) {
        initial[g] = Z(.27+.041*((3*g+5*s.sweeps)%29), -.51-.033*((11*g+7*s.sweeps)%23));
        o.rho.ptr()[g] = initial[g];
    }
    success("density",qe_aug_density(ctx,x.w.data(),o.rho.ptr()));
    success("newd",qe_aug_newd(ctx,x.v.data(),o.newd.ptr()));
    success("force",qe_aug_force(ctx,x.w.data(),x.v.data(),o.force.ptr()));
    for (int d : {2,0,1}) {
        o.dy = b.dy[d]; o.sus[d].reset();
        success("stress",qe_aug_stress(ctx,d,o.dy.data(),x.w.data(),x.v.data(),o.sus[d].ptr()));
        if (o.dy != b.dy[d]) throw std::runtime_error("modified dylm");
    }
    if (x.v != before.v || x.w != before.w) throw std::runtime_error("modified V or w");
    o.rho.guards("rho"); o.newd.guards("newd"); o.force.guards("force");
    for (const auto &row : o.sus) row.guards("stress");
    R lhs = 0, rhs = 0;
    for (int g = 0; g < ng; ++g) {
        const C rho(o.rho.ptr()[g]);
        s.check("rho",g,rho,C(initial[g])+ref.delta[g],s.rho);
        lhs += R(m.omega)*std::real(std::conj(C(x.v[g]))*(rho-C(initial[g])));
    }
    for (int p = 0; p < nw; ++p) {
        s.check("newd",p,o.newd.ptr()[p],ref.newd[p],s.newd);
        rhs += R(x.w[p])*o.newd.ptr()[p];
    }
    s.check("real-adjoint",0,lhs,rhs,s.adj);
    for (int a = 0; a < nat; ++a) for (int d = 0; d < 3; ++d) {
        const int i = d+3*a;
        s.check("force",i,o.force.ptr()[i],ref.force[i],s.force);
        if (fd) s.check("translation-FD",i,o.force.ptr()[i],negative_derivative(m,before,false,d,a),s.ffd,fd_tol);
    }
    for (int d = 0; d < 3; ++d) for (int j = 0; j < 3; ++j) {
        const int i = 3*d+j;
        s.check("sus",i,o.sus[d].ptr()[j],ref.sus[i],s.sus);
        if (fd) s.check("metric-FD",i,o.sus[d].ptr()[j],negative_derivative(m,before,true,d,j),s.sfd,fd_tol);
    }
    ++s.sweeps;
    if (fd) ++s.fd_sweeps;
}

void rejected_open(const char *name, const Model &m, const Tables &b, int n, int nrad, Stats &s)
{
    s.label = name;
    void *p = nullptr;
    if (open_abi(&p,m,b,n,nrad) == 0) {
        if (p) (void)qe_aug_close(p);
        throw std::runtime_error("accepted invalid open");
    }
    ++s.rejects; // no assumption about a usable handle after a failed open
}
} // namespace

int main()
{
    Stats s;
    try {
        Model m = model(0);
        Tables b{}; encode(m,b);
        Dynamic x{}; Outputs o{}; Context ctx;
        x.w = {{-.87,.51,-.29,.63,-.44,1.07,.38,.76}};
        x.v[0] = .93;
        for (int i = 1; i <= half; ++i) {
            x.v[i] = Z(((13*i+3)%31-15)/17., ((5*i+9)%37-18)/21.);
            x.v[ng-i] = std::conj(x.v[i]);
        }
        s.label = "open-first"; ctx.open(m,b);
        sweep("full-G",ctx.ptr,m,b,x,o,true,s);
        for (int p = 0; p < nw; ++p) x.w[p] = -.69*x.w[p] + .053*(p+1);
        sweep("refresh-w",ctx.ptr,m,b,x,o,false,s);
        // Independent complex probes on the full G-list: reconstructing -G or
        // doubling a half-grid must not pass. Same w, V and output addresses throughout.
        for (int i = 0; i < ng; ++i) x.v[i] = -.42*x.v[i] + Z(.071*((i+2)%9),-.037*((7*i+3)%13));
        sweep("refresh-V",ctx.ptr,m,b,x,o,true,s);
        ctx.close();

        m = model(1); encode(m,b); // same extents and pointers, changed cell, positions, harmonics, radial tables
        s.label = "open-second"; ctx.open(m,b);
        sweep("new-generation",ctx.ptr,m,b,x,o,true,s);
        const auto mixed_w = x.w;
        // Isolate each Q row in density; probe BOTH quadratures of dQ at the
        // tail G via stress. This catches errors masked by contraction over atoms/G.
        for (int p = 0; p < np; ++p) for (int im = 0; im < 2; ++im) {
            const int basis_slot[] = {1,2,3,0};
            x.w.fill(0.); x.w[basis_slot[p]] = 1.;
            x.v.fill(Z{}); x.v[ng-1] = im ? Z(0,1) : Z(1,0);
            sweep("tail-row-"+std::to_string(p)+(im ? "-imag" : "-real"),ctx.ptr,m,b,x,o,false,s);
        }
        x.w = mixed_w; x.v.fill(Z{}); x.v[0] = 1.37;
        sweep("G0-only-potential",ctx.ptr,m,b,x,o,false,s);
        s.label = "invalid-idir";
        if (!qe_aug_stress(ctx.ptr,3,o.dy.data(),x.w.data(),x.v.data(),o.sus[0].ptr()))
            throw std::runtime_error("accepted idir=3");
        o.sus[0].guards("invalid-stress"); ++s.rejects;
        ctx.close();
        rejected_open("negative-ng",m,b,-1,nr,s);
        rejected_open("short-radial-dimension",m,b,ng,3,s);
        // Shorten only the radial grid: the final legal stencil (floor=nr-4)
        // now lacks exactly its fourth point, though qmod is inside the grid.
        rejected_open("truncated-stencil",m,b,ng,nr-1,s);
        // No ABI guarantee that G is sorted by length. Make only an INTERIOR
        // pair exceed the last legal stencil, at the original table dimensions.
        for (int i : {half,ng-half}) {
            const R scale = (nr-3+.25L)*m.dq/std::sqrt(dot(m.k[i],m.k[i]));
            for (auto &v : m.k[i]) v *= scale;
        }
        encode(m,b);
        rejected_open("interior-invalid-stencil",m,b,ng,nr,s);
    } catch (const std::exception &e) {
        std::cerr << "QE_DCU_AUG numerics=FAIL case=" << s.label << " " << e.what() << '\n';
        return 1;
    }
    std::cout << "QE_DCU_AUG numerics=PASS cases=" << s.sweeps+s.rejects << " sweeps=" << s.sweeps
              << " fd_sweeps=" << s.fd_sweeps << " rejected=" << s.rejects << " checks=" << s.checks
              << std::scientific << std::setprecision(6) << " rho_err=" << s.rho << " newd_err=" << s.newd
              << " force_err=" << s.force << " stress_err=" << s.sus << " adjoint_err=" << s.adj
              << " force_fd_err=" << s.ffd << " stress_fd_err=" << s.sfd
              << " direct_abs_tol=" << direct_tol << " fd_abs_tol=" << fd_tol << '\n';
    return 0;
}
