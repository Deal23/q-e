// SPDX-License-Identifier: GPL-2.0-only
// Test inputs and independent scalar oracle. No HIP or candidate arithmetic here.
#ifndef QE_STRESS_STREAM_FIXTURE_HPP
#define QE_STRESS_STREAM_FIXTURE_HPP
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) || defined(__ASSOCIATIVE_MATH__)
#error "the stress checker requires IEEE FP64 arithmetic (no fast/finite-only/reassociated math)"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// External procedures in stock upflib, with the frozen GNU Fortran ABI.
extern "C" {
void ylmr2_(const int *, const int *, const double *, const double *, double *);
void dylmr2_(const int *, const int *, const double *, const double *, double *, const int *);
}
namespace stream_check {
using Real = long double;
using Complex = std::complex<Real>;
struct alignas(16) Z { double x, y; }; // interleaved complex(DP)
using Matrix = std::array<Real,9>;
static_assert(sizeof(int)==4 && sizeof(Z)==16 && sizeof(double)==8 &&
              std::numeric_limits<double>::is_iec559, "expected binary64 QE ABI");
constexpr Real direct_tol = 5e-11L; // fixed absolute per returned component; never a norm/relative test
constexpr int tile = 2048, main_ng = 2*tile+7;
inline void need(bool ok, const std::string &msg) { if (!ok) throw std::runtime_error(msg); }
inline Complex complex_value(Z z) { return {z.x,z.y}; }
template<class T> T marker(int i) { return T(7300+i%197); }
template<> inline Z marker<Z>(int i) { return {double(7300+i%197),double(-5200-i%103)}; }

// A nonzero subspan, including a full block of guards after a compact result.
template<class T> class Buffer {
    static constexpr int left=16, right=137;
    std::vector<T> store;
public:
    explicit Buffer(int n=0) : store(left+n+right) {
        for (int i=0;i<int(store.size());++i) store[i]=marker<T>(i);
    }
    int size() const { return int(store.size())-left-right; }
    T *data() { return store.data()+left; }
    const T *data() const { return store.data()+left; }
    T &operator[](int i) { return data()[i]; }
    const T &operator[](int i) const { return data()[i]; }
    void fill(T x) { std::fill_n(data(),size(),x); }
    void guards(const std::string &name) const {
        for (int i=0;i<int(store.size());++i) if (i<left || i>=left+size()) {
            const T m=marker<T>(i);
            if (std::memcmp(&store[i],&m,sizeof(T)))
                throw std::runtime_error(name+" guard offset="+std::to_string(i-left));
        }
    }
    void unchanged(const Buffer &before,const char *name) const {
        if (store.size()!=before.store.size() ||
            std::memcmp(store.data(),before.store.data(),store.size()*sizeof(T)))
            throw std::runtime_error(std::string("changed input/guard: ")+name);
    }
};
struct Term { int row,h,c; double re,im; };
struct Slot { int atom,row; };

inline std::vector<Term> terms_for(int ny,bool single) {
    // Deliberately ungrouped. Row 0 is radial-only, row 1 angular-only, row 3 empty.
    // Complex coefficients of either sign need not obey the physical (-i)^L restriction.
    std::vector<Term> t{{0,0,0,.83,-.41}};
    if (single) return t;
    t.push_back({1,ny>1?1:0,1,-.57,.92});
    const int mixed[]={6,2,8,5,4,7};
    for (int k=0;k<ny;++k) {
        // A permutation of all occupied harmonics for every square ny<=49.
        const int h=(53*k+7)%ny;
        t.push_back({mixed[k%6],h,2+(k*5+3)%6, ((k*7+2)%19-9)/11., ((k*13+9)%23-11)/12.});
    }
    t.push_back({8,ny-1,7,-.63,.59}); t.push_back({2,0,4,-.79,-.29});
    t.push_back({8,ny-1,7,.11,-.27}); // repeated (row,lm,radial column)
    return t;
}
inline std::vector<Slot> slots_for(int groups) {
    if (!groups) return {{0,0}};
    // Enumerated independently of the first/count/CSR passed to the ABI.
    const Slot one[]={{0,6},{0,7},{0,8},{1,0},{1,1},{1,2},{1,3},{1,4},{1,5},
                      {3,6},{3,7},{3,8},{5,0},{5,1},{5,2},{5,3},{5,4},{5,5}};
    std::vector<Slot> s;
    for (int group=0;group<groups;++group) for (Slot k:one) s.push_back({6*group+k.atom,k.row});
    return s;
}
struct Fixture {
    int ng,lmax,ny,nat,npair,nr=48,ncol=8,gen=0;
    double omega=0,tpiba=0,dq=0;
    std::vector<Term> terms;
    std::vector<Slot> slots;
    Buffer<double> g,gg,qmod,y,rad;
    std::array<Buffer<double>,3> dy;
    Buffer<int> ptr,harm,col,first,count;
    Buffer<double> cr,ci;
    Buffer<Z> phase;

    Fixture(int n,int l,int groups=1) : ng(n),lmax(l),ny((l+1)*(l+1)),nat(groups?6*groups:1),npair(groups?9:1),
        terms(terms_for(ny,!groups)),slots(slots_for(groups)),g(3*n),gg(n),qmod(n),y(n*ny),rad(nr*ncol),
        dy{{Buffer<double>(n*ny),Buffer<double>(n*ny),Buffer<double>(n*ny)}},ptr(npair+1),harm(int(terms.size())),
        col(int(terms.size())),first(nat),count(nat),cr(int(terms.size())),ci(int(terms.size())),phase(n*nat) { reset(0); }
    Z coeff(Term t) const {
        return gen ? Z{.71*t.re-.32*t.im,.23*t.re+1.09*t.im} : Z{t.re,t.im};
    }
    double node(int c,int k) const {
        if (c==0) return .73+(gen?-.67:.91)*(k*dq);
        if (c==1) return gen?1.31:-.87;
        // Non-global-cubics: a shifted cell or a replaced fourth node changes the slope.
        return std::sin(.13*(c+gen+1)*(k+1))+.077*((k*k+3*c*k+gen)%11-5)+.021*k;
    }
    Z phase_at(int a,int i) const {
        const double r[]={.19+.153*a-.22*gen, -.41+.117*(a%7)+.14*gen, .37-.083*(a%11)+.09*gen};
        double kr=0;
        for (int j=0;j<3;++j) kr+=tpiba*g[3*i+j]*r[j];
        return {std::cos(-kr),std::sin(-kr)};
    }
    void reset(int generation) { // refill the very same storage, including stock Y,dY
        gen=generation; omega=gen?5.37:9.61; tpiba=gen?.5:2.; dq=gen?.25:.125;
        terms=terms_for(ny,nat==1); slots=slots_for(nat/6);
        if (gen) {
            // New CSR addresses/columns and atom map as well as coefficients; all ABI extents stay fixed.
            for (int n=2;n<int(terms.size());++n) {
                auto &t=terms[n]; t.h=(t.h+3)%ny; t.c=2+(t.c+2)%6;
                if (n%11==0) t.row=7;
            }
            for (auto &s:slots) if (s.atom%6==5) --s.atom; // final A and NC exchange places
        }
        const auto set=[&](int i,double x,double yy,double z) {
            if (i<ng) { g[3*i]=x; g[3*i+1]=yy; g[3*i+2]=z; }
        };
        for (int i=0;i<ng;++i)
            set(i,((47*i+13)%211-106)/93.+.09*gen, ((31*i+19)%197-97)/107.-.21*gen,
                ((73*i+5)%223-110)/119.+.13*gen);
        set(0,0,0,0); set(1,.28+.1*gen,-.45,.34); set(2,-(.28+.1*gen),.45,-.34);
        // Strict dylmr2 cutoff is gg>eps, NOT sqrt(gg)>eps. Axis x gives an isolated d=2,j=0.
        const double cut=std::sqrt(1e-9);
        set(3,std::nextafter(cut,0.),0,0); set(4,cut,0,0); set(5,std::nextafter(cut,1.),0,0);
        set(6,1e-9,-.42,.53); set(7,std::nextafter(-1e-9,-1.),.27,-.38); set(8,-0.,-0.,.64);
        set(9,std::nextafter(5.,0.)*dq/tpiba,0,0); set(10,std::nextafter(5.,6.)*dq/tpiba,0,0);
        const double transverse=std::ldexp(.625,-41);
        set(11,cut,transverse,transverse); // TWO legitimate squared norms, same rounded sqrt
        if (ng>=main_ng) {
            set(tile-1,.61+.11*gen,.39,-.87); set(tile,-.52,-.91+.19*gen,.38);
            set(2*tile-1,.25,.91,-.46-.14*gen); set(2*tile,-.83,.36+.13*gen,.52);
            const double z=(nr-4+.375)*dq/(tpiba*std::sqrt(14.));
            set(ng-1,2*z,-3*z,z); // last legal four radial nodes, in the partial third tile
        }
        for (int i=0;i<ng;++i) {
            const double *u=g.data()+3*i;
            gg[i]=(u[0]*u[0]+u[1]*u[1])+u[2]*u[2]; qmod[i]=tpiba*std::sqrt(gg[i]);
            need(qmod[i]*(1./dq)<nr-3,"fixture outside cubic table");
        }
        if (ng>10) {
            need(gg[3]<1e-9 && gg[4]==1e-9 && gg[5]>1e-9,"missing strict gg cutoff probes");
            const double x=qmod[9]*(1./dq);
            need(x==std::nextafter(5.,0.) && int(x+4)!=int(x)+4,"missing coherent vs stock knot");
        }
        const auto gv=g, gs=gg;
        ylmr2_(&ny,&ng,g.data(),gg.data(),y.data()); y.guards("stock Y");
        for (int d=0;d<3;++d) {
            const int ipol=d+1;
            dylmr2_(&ny,&ng,g.data(),gg.data(),dy[d].data(),&ipol); dy[d].guards("stock dY");
        }
        g.unchanged(gv,"stock input g"); gg.unchanged(gs,"stock input gg");
        for (int a=0;a<nat;++a) {
            const int f[]={6,0,9,6,9,0}, c[]={3,6,0,3,0,6}; // B A NC B NC A
            const int atom=a%6, type_slot=gen && atom>=4?9-atom:atom;
            first[a]=nat==1?0:f[type_slot]; count[a]=nat==1?1:c[type_slot];
            for (int i=0;i<ng;++i) phase[a*ng+i]=phase_at(a,i);
        }
        for (int c=0;c<ncol;++c) for (int k=0;k<nr;++k) rad[c*nr+k]=node(c,k);
        int n=0;
        for (int p=0;p<npair;++p) {
            ptr[p]=n;
            for (Term t:terms) if (t.row==p) {
                const Z z=coeff(t); harm[n]=t.h; col[n]=t.c; cr[n]=z.x; ci[n]=z.y; ++n;
            }
        }
        ptr[npair]=n; need(n==int(terms.size()),"fixture term count");
    }
    void alternate_norm() {
        // Change ONLY the original gg read by dylmr2/stress3. Both orders are
        // rounded sums of the SAME three squares. |g|, qmod and stock bare Y
        // are bit-identical, so the two open generation contexts remain valid.
        constexpr int i=11, one=1;
        const double *v=g.data()+3*i;
        const double other=v[0]*v[0]+(v[1]*v[1]+v[2]*v[2]);
        need(gg[i]==1e-9 && other==std::nextafter(1e-9,1.) && tpiba*std::sqrt(other)==qmod[i],
             "missing supplied-gg refresh witness");
        gg[i]=other;
        std::array<double,49> tmp;
        ylmr2_(&ny,&one,v,&gg[i],tmp.data());
        for (int h=0;h<ny;++h) need(!std::memcmp(&tmp[h],&y[h*ng+i],sizeof(double)),"bare Y changed");
        for (int d=0;d<3;++d) {
            const int ipol=d+1;
            dylmr2_(&ny,&one,v,&gg[i],tmp.data(),&ipol);
            for (int h=0;h<ny;++h) dy[d][h*ng+i]=tmp[h];
        }
    }
    void unchanged(const Fixture &b) const {
#define STREAM_SAME(k) k.unchanged(b.k,#k)
        STREAM_SAME(g); STREAM_SAME(gg); STREAM_SAME(qmod); STREAM_SAME(y); STREAM_SAME(rad);
        STREAM_SAME(ptr); STREAM_SAME(harm); STREAM_SAME(col); STREAM_SAME(cr); STREAM_SAME(ci);
        STREAM_SAME(first); STREAM_SAME(count); STREAM_SAME(phase);
        for (int d=0;d<3;++d) dy[d].unchanged(b.dy[d],"stock dY");
#undef STREAM_SAME
    }
};
struct Dynamic {
    Buffer<double> w;
    Buffer<Z> v;
    explicit Dynamic(const Fixture &f) : w(int(f.slots.size())),v(f.ng) {
        for (int s=0;s<w.size();++s) w[s]=((7*s+2)%29-14)/13.;
        // In particular V(-G_1) != conj(V(G_1)); do not double, reconstruct or symmetrize.
        for (int i=0;i<f.ng;++i) v[i]={((19*i+5)%103-51)/53.,((43*i+13)%107-53)/57.};
    }
    void impulse(int slot,int ig,Z value) {
        w.fill(0); w[slot]=1.; v.fill({0,0}); v[ig]=value;
    }
    void unchanged(const Dynamic &before) const { w.unchanged(before.w,"w"); v.unchanged(before.v,"V"); }
};

// Four-node Lagrange polynomials and derivatives by products of linear factors,
// not the candidate's expanded stencil. First round q*(1/dq) in binary64: at a
// knot neither extended precision nor separately truncating x+1,...,x+4 is equivalent.
struct Basis { int base; Real value[4],slope[4]; };
inline Basis basis(double q,double dq) {
    const double qm=q*(1./dq);
    Basis b{}; b.base=int(qm); const Real x=qm-b.base;
    for (int n=0;n<4;++n) {
        Real den=1,num=1,der=0;
        for (int k=0;k<4;++k) if (k!=n) {
            den*=n-k; num*=x-k;
            Real v=1;
            for (int m=0;m<4;++m) if (m!=n && m!=k) v*=x-m;
            der+=v;
        }
        b.value[n]=num/den; b.slope[n]=der/(den*Real(dq));
    }
    return b;
}
inline Matrix scalar(const Fixture &f,const Dynamic &x) {
    Matrix out{};
    for (int i=0;i<f.ng;++i) {
        if (!x.v[i].x && !x.v[i].y) continue;
        const Basis b=basis(f.qmod[i],f.dq);
        std::array<Real,8> val{},slope{};
        for (int c=0;c<f.ncol;++c) for (int n=0;n<4;++n) {
            const Real sample=f.node(c,b.base+n);
            val[c]+=b.value[n]*sample; slope[c]+=b.slope[n]*sample;
        }
        std::array<std::array<Complex,3>,9> grad{}; // d(omega*Q)/dK per species row
        std::array<Real,3> k{};
        for (int d=0;d<3;++d) k[d]=Real(f.tpiba)*f.g[3*i+d];
        for (Term t:f.terms) {
            const Complex z=complex_value(f.coeff(t)); const int h=i+f.ng*t.h;
            for (int d=0;d<3;++d) {
                const Real ang=Real(f.dy[d][h])*val[t.c]/f.tpiba;
                const Real rad=f.qmod[i]>1e-9 ? Real(f.y[h])*slope[t.c]*k[d]/f.qmod[i] : 0;
                grad[t.row][d]+=z*(ang+rad);
            }
        }
        for (int s=0;s<int(f.slots.size());++s) if (x.w[s]) {
            const Slot slot=f.slots[s];
            const Complex vph=std::conj(complex_value(x.v[i]))*complex_value(f.phase_at(slot.atom,i));
            for (int d=0;d<3;++d) {
                const Real contraction=Real(x.w[s])*std::real(vph*grad[slot.row][d]);
                for (int j=0;j<3;++j) out[d+3*j]-=k[j]*contraction;
            }
        }
    }
    return out;
}
struct Errors {
    int components=0;
    Real max_abs=0, tol;
    explicit Errors(Real tolerance=direct_tol) : tol(tolerance) {}
    void component(const std::string &label,int d,int j,Real got,Real expected) {
        const Real err=std::abs(got-expected);
        if (!(err<=tol)) { // includes nonfinite output OR reference
            std::ostringstream s;
            s<<std::setprecision(17)<<label<<" d="<<d<<" j="<<j<<" offset="<<(d+3*j)
             <<" got="<<got<<" expected="<<expected<<" abs_error="<<err<<" abs_tol="<<tol;
            throw std::runtime_error(s.str());
        }
        max_abs=std::max(max_abs,err); ++components;
    }
    template<class A,class B> void matrix(const std::string &label,const A &got,const B &expected) {
        for (int j=0;j<3;++j) for (int d=0;d<3;++d) component(label,d,j,got[d+3*j],expected[d+3*j]);
    }
};

// Driver.begin/end delimit a generation; sample gets the exact same ABI storage
// on successive calls. Two independent backend contexts keep a control upload of
// V/w/dY from accidentally preparing any inputs for the all-row implementation.
template<class Driver> void suite(Driver &driver) {
    Fixture f(main_ng,6); Dynamic x(f);
    driver.begin("first",f); driver.sample("mixed",f,x);
    for (int s=0;s<x.w.size();++s) x.w[s]=-.61*x.w[s]+.071*((s+3)%8-4);
    driver.sample("fresh-w",f,x);
    for (int i=0;i<f.ng;++i) x.v[i]={-.37*x.v[i].x+.07*((i+1)%13),.52*x.v[i].y-.11*((3*i+2)%11)};
    driver.sample("fresh-V",f,x); driver.end(f);
    f.reset(1); driver.begin("second",f); driver.sample("new-generation-same-addresses",f,x);
    struct Probe { const char *name; int slot,ig; Z v; };
    const Probe probes[]={
        {"G0",0,0,{.89,-1.2}}, {"cut-below",4,3,{.6,-.7}}, {"cut-equal",4,4,{.6,-.7}},
        {"cut-above",4,5,{.6,-.7}}, {"x-eps",2,6,{.4,.8}}, {"x-negative-eps",2,7,{-.7,.9}},
        {"axis",11,8,{1.,-.4}}, {"knot-left",3,9,{.9,.4}}, {"knot-right",3,10,{.9,.4}},
        {"first-tile-end",0,tile-1,{.4,.9}}, {"second-tile-start",10,tile,{-.2,1.}},
        {"second-tile-end",5,2*tile-1,{.75,-.61}}, {"tail-start",17,2*tile,{-.45,-.9}},
        {"tail-last-real",11,main_ng-1,{1.,0}}, {"tail-last-imag",11,main_ng-1,{0,1.}},
        {"empty-row",6,main_ng-1,{-.36,.87}}
    };
    for (const auto &p:probes) { x.impulse(p.slot,p.ig,p.v); driver.sample(p.name,f,x); }
    x.impulse(4,11,{.6,-.7}); driver.sample("same-g-cut-equal",f,x);
    f.alternate_norm(); driver.refresh_gg(f); driver.sample("fresh-gg-only",f,x);
    driver.end(f);
    for (int l=0;l<6;++l) { // small cardinalities, including the nat=packed=npair=1 output extent
        Fixture small(l==0?3:17,l,l==0?0:1); Dynamic field(small);
        const std::string name="lmax"+std::to_string(l);
        driver.begin(name,small); driver.sample(name,small,field); driver.end(small);
    }
    // A second task batch is needed even on a short G grid: 43*(1+2+0+1+0+2)=258 tiles.
    Fixture many(17,2,43); Dynamic last(many); last.impulse(last.w.size()-1,12,{.9,-.8});
    driver.begin("task-batch",many); driver.sample("last-task-only",many,last); driver.end(many);
}
constexpr int generations=9, sweeps=29; // 3 + (1+16+2) + 6 + 1
} // namespace stream_check
#endif
