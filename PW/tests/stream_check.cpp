// SPDX-License-Identifier: GPL-2.0-only
// Future device target: link directly to qe_pw_dcu_vloc AND stock qe_upflib.
// QE_STREAM_HOST_TEST is a separate test executable, never a device backend.
#include "stream_fixture.hpp"
#include <iostream>
#include <memory>
#if defined(QE_STREAM_HOST_TEST) && defined(QE_DCU_AUG_STREAM)
#error "the host unit driver is not the production checker target"
#endif
#ifdef QE_STREAM_HOST_TEST
#include "dcu_aug_stream_core.hpp"
#include "dcu_aug_fd.hpp"
#else
#include "dcu_aug.h" // the installed candidate header, including qe_aug_stress3
#endif

namespace sc = stream_check;
namespace {
using namespace stream_check;
const double poison=std::numeric_limits<double>::quiet_NaN();

#ifndef QE_STREAM_HOST_TEST
struct Context {
    void *p=nullptr;
    Context()=default;
    Context(const Context &)=delete;
    Context &operator=(const Context &)=delete;
    static void success(const std::string &name,int rc) {
        if (rc) throw std::runtime_error(name+" rc="+std::to_string(rc));
    }
    void open(const Fixture &f) {
        need(!p,"context already open");
        success("qe_aug_open",qe_aug_open(&p,f.ng,f.nat,f.npair,f.ptr[f.npair],f.nr,f.ncol,f.ny,
            f.omega,f.tpiba,f.dq,f.g.data(),f.qmod.data(),f.y.data(),f.rad.data(),f.ptr.data(),
            f.harm.data(),f.col.data(),f.cr.data(),f.ci.data(),f.first.data(),f.count.data(),f.phase.data()));
        need(p,"successful open returned null");
    }
    void close() { void *old=p; p=nullptr; success("qe_aug_close",qe_aug_close(old)); }
    ~Context() { if (p) (void)qe_aug_close(p); }
};
struct Card {
    Context candidate,control;
    std::unique_ptr<Fixture> original;
    Buffer<double> out{9},row{3};
    std::unique_ptr<Buffer<double>> stock_dy;
    int gens=0,cases=0,all_rc0=0,row_rc0=0,rejects=0,start=0;
    std::string where;
    Errors fused,rows,paired;
    void begin(const std::string &name,const Fixture &f) {
        where="open-"+name; start=cases; original.reset(new Fixture(f));
        stock_dy.reset(new Buffer<double>(f.ng*f.ny));
        candidate.open(f); f.unchanged(*original); control.open(f); f.unchanged(*original);
        need(control.p!=candidate.p,"control and candidate share a live handle");
    }
    void refresh_gg(const Fixture &f) { original->alternate_norm(); f.unchanged(*original); }
    void reject_bad_args(const Fixture &f,const Dynamic &x) {
        // Preflight-only failures must not emit real returns, alter output or poison the next call.
        out.fill(poison); const auto before=out;
        need(qe_aug_stress3(candidate.p,nullptr,x.w.data(),x.v.data(),out.data())!=0,"accepted null gg");
        out.unchanged(before,"rejected output"); ++rejects;
        Dynamic copy=x;
        need(copy.w.size()>=10,"alias probe shape");
        need(qe_aug_stress3(candidate.p,f.gg.data(),copy.w.data(),copy.v.data(),copy.w.data()+1)!=0,
             "accepted partial output/weight overlap");
        copy.unchanged(x); ++rejects;
    }
    void sample(const std::string &label,const Fixture &f,const Dynamic &x) {
        where=label; const Dynamic before=x;
        const Matrix expected=scalar(*original,before); // computed before either ABI call
        if (label=="new-generation-same-addresses") {
            reject_bad_args(f,x); f.unchanged(*original); x.unchanged(before);
        }
        out.fill(poison);
        Context::success("qe_aug_stress3",qe_aug_stress3(candidate.p,f.gg.data(),x.w.data(),x.v.data(),out.data()));
        ++all_rc0; out.guards("stress3"); f.unchanged(*original); x.unchanged(before);
        Matrix control9{};
        for (int d:{2,0,1}) { // same host dY and output addresses, stock Fortran direction is 1-based
            std::copy_n(f.dy[d].data(),stock_dy->size(),stock_dy->data()); row.fill(poison);
            Context::success("qe_aug_stress",qe_aug_stress(control.p,d,stock_dy->data(),x.w.data(),x.v.data(),row.data()));
            ++row_rc0; row.guards("stress row"); stock_dy->unchanged(f.dy[d],"stock row dY");
            x.unchanged(before); f.unchanged(*original);
            for (int j=0;j<3;++j) control9[d+3*j]=row[j];
        }
        rows.matrix(label+" control vs scalar",control9,expected);
        fused.matrix(label+" stress3 vs scalar",out,expected);
        paired.matrix(label+" stress3 vs control",out,control9);
        ++cases;
    }
    void end(const Fixture &f) {
        candidate.close(); f.unchanged(*original); control.close(); f.unchanged(*original); ++gens;
        // These are checker-side successful C calls, not post-fence HIP execution markers.
        std::cout<<"STREAM_CHECK generation="<<gens<<" ng="<<f.ng<<" nat="<<f.nat<<" ny="<<f.ny
                 <<" sweeps="<<(cases-start)<<" stress3_rc0="<<(cases-start)<<" row_rc0="<<3*(cases-start)<<'\n';
        original.reset(); stock_dy.reset();
    }
};
#else // host-only numerical unit tests. No qe_aug_* definitions, imports, dlopen or marker emulation.
struct Task { int atom,first,count,packed; };
struct Host {
    bool shared_fd;
    std::unique_ptr<Fixture> original;
    Errors errors;
    int gens=0,cases=0;
    explicit Host(bool fd) : shared_fd(fd) {}
    void begin(const std::string &,const Fixture &f) { original.reset(new Fixture(f)); ++gens; }
    void refresh_gg(const Fixture &f) { original->alternate_norm(); f.unchanged(*original); }
    void end(const Fixture &f) { f.unchanged(*original); original.reset(); }
    void sample(const std::string &label,const Fixture &f,const Dynamic &x) {
        namespace qs=qe_aug_stream;
        static_assert(qs::tile_g==tile,"revise tile-boundary fixtures for a changed tile capacity");
        const auto before=x; const Matrix expected=scalar(*original,before);
        qs::View<Z> view{f.ng,f.ny,f.nr,f.omega,f.tpiba,1./f.dq,f.g.data(),f.qmod.data(),f.y.data(),
            f.rad.data(),f.cr.data(),f.ci.data(),x.w.data(),f.ptr.data(),f.harm.data(),f.col.data(),
            f.phase.data(),x.v.data()};
        std::vector<Task> tasks;
        int off=0;
        for (int a=0;a<f.nat;++a) {
            for (int j=0;j<f.count[a];j+=4)
                tasks.push_back({a,f.first[a]+j,std::min(4,f.count[a]-j),off+j});
            off+=f.count[a];
        }
        need(off==x.w.size(),"packed host task extent");
        const int pitch=std::min(f.ng,qs::tile_g);
        Matrix sum{};
        for (int first=0;first<f.ng;first+=pitch) {
            const int live=std::min(pitch,f.ng-first);
            std::vector<double> dy(3*f.ny*pitch,poison); // inactive last-tile columns stay poisoned
            for (int i=0;i<live;++i) for (int d=0;d<3;++d) {
                const int ig=first+i;
                double buf[49];
                if (shared_fd) qs::angular_fd(f.lmax,f.g.data()+3*ig,f.gg[ig],d,buf);
                for (int h=0;h<f.ny;++h)
                    dy[(d*f.ny+h)*pitch+i]=shared_fd?buf[h]:f.dy[d][h*f.ng+ig];
            }
            for (int batch=0;batch<int(tasks.size());batch+=qs::tasks_per_batch) {
                const int end=std::min(batch+qs::tasks_per_batch,int(tasks.size()));
                for (int t=batch;t<end;++t) for (int i=0;i<live;++i) {
                    double s9[9]={};
                    qs::moment9(view,tasks[t],first+i,i,pitch,dy.data(),s9);
                    for (int c=0;c<9;++c) sum[c]+=s9[c]; // wider serial sum; NOT a HIP reduction test
                }
            }
        }
        Buffer<double> got(9); got.fill(poison);
        for (int c=0;c<9;++c) got[c]=double(-f.omega*sum[c]);
        f.unchanged(*original); x.unchanged(before); got.guards("host result");
        errors.matrix(label,got,expected); ++cases;
    }
};

template<class F> void must_fail(const std::string &name,F test) {
    try { test(); } catch (const std::runtime_error &) { return; }
    throw std::runtime_error("negative control not detected: "+name);
}
void must_differ(const std::string &name,const Matrix &a,const Matrix &b) {
    must_fail(name,[&]{ Errors e; e.matrix(name,a,b); });
}
void closed_forms() {
    Fixture f(17,6); Dynamic x(f); Errors e;
    const Real pi=std::acos(-1.L), y00=1/std::sqrt(4*pi), c10=std::sqrt(3/(4*pi));
    for (int gen:{0,1}) {
        f.reset(gen);
        for (int i:{3,4,5}) {
            x.impulse(4,i,{.6,-.7}); // atom 1's h=1, constant radial column
            Matrix closed{};
            if (i==5) {
                const Real gx=f.g[3*i], dg=1e-6L*std::sqrt(Real(f.gg[i]));
                // Y10=c10*z/r; at (+gx,0,+/-dg), the two radii are identical.
                const Real dz=c10/std::sqrt(gx*gx+dg*dg);
                const Complex z=std::conj(complex_value(x.v[i]))*complex_value(f.phase_at(1,i))*
                                complex_value(f.coeff(f.terms[1]));
                closed[2]=-gx*std::real(z)*f.node(1,0)*dz; // ONLY d=2,j=0, no tpiba left
                need(std::abs(closed[2])>.01,"weak cutoff/layout probe");
            }
            e.matrix("strict-dY-cutoff",scalar(f,x),closed);
        }
        for (int i:{9,10}) {
            x.impulse(3,i,{.9,.4}); // h=0 constant Y; exact dR/dq for a line
            Matrix closed{};
            const Complex z=std::conj(complex_value(x.v[i]))*complex_value(f.phase_at(1,i))*
                            complex_value(f.coeff(f.terms[0]));
            const Real factor=-Real(f.tpiba)*f.g[3*i]*std::real(z)*y00;
            closed[0]=factor*(gen?-.67L:.91L);
            const Matrix actual=scalar(f,x); e.matrix("radial-sign-and-knot",actual,closed);
            if (i==9) {
                // The frozen, unpatched dqvan2-style fourth address was base+4 here.
                const Basis b=basis(f.qmod[i],f.dq);
                Matrix legacy=closed; legacy[0]+=factor*b.slope[3]*(f.node(0,b.base+4)-f.node(0,b.base+3));
                must_differ("58874 incoherent radial address",actual,legacy);
            }
        }
    }
    std::cout<<"host_only=closed-forms components="<<e.components<<" max_abs="<<e.max_abs<<'\n';
}
void sensitivity() {
    Fixture f(main_ng,6); Dynamic x(f);
    const Matrix mixed=scalar(f,x);
    Matrix trans{},neg=mixed;
    for (int d=0;d<3;++d) for (int j=0;j<3;++j) { trans[d+3*j]=mixed[j+3*d]; neg[d+3*j]*=-1; }
    must_differ("transpose",mixed,trans); must_differ("overall sign",mixed,neg);
    for (int i=0;i<x.w.size();++i) x.w[i]=-.61*x.w[i]+.071*((i+3)%8-4);
    const Matrix fresh_w=scalar(f,x); must_differ("stale w",mixed,fresh_w);
    for (int i=0;i<f.ng;++i) x.v[i]={-.37*x.v[i].x+.07*((i+1)%13),.52*x.v[i].y-.11*((3*i+2)%11)};
    const Matrix fresh_v=scalar(f,x); must_differ("stale V",fresh_w,fresh_v);
    for (int i=0;i<f.ng;++i) x.v[i].y=-x.v[i].y;
    must_differ("wrong V conjugation",fresh_v,scalar(f,x));
    for (int i=0;i<f.ng;++i) x.v[i].y=-x.v[i].y;
    f.reset(1); must_differ("stale generation",fresh_v,scalar(f,x));
    for (int i:{tile-1,tile,2*tile-1,2*tile,main_ng-1}) {
        x.impulse(11,i,{.67,-.83}); const Matrix want=scalar(f,x);
        must_differ("dropped boundary G",want,{});
        x.impulse(11,i<tile?0:i%tile,{.67,-.83}); must_differ("wrong global G offset",want,scalar(f,x));
    }
    x.impulse(4,11,{.6,-.7}); const Matrix before_gg=scalar(f,x); f.alternate_norm();
    must_differ("ignored or reconstructed supplied gg",before_gg,scalar(f,x));
    Fixture many(17,2,43); Dynamic end(many); end.impulse(end.w.size()-1,12,{.9,-.8});
    must_differ("dropped last task",scalar(many,end),{});
    Buffer<double> a(9); a.fill(poison); Errors err; Matrix zero{};
    must_fail("no write/NaN",[&]{err.matrix("poison",a,zero);});
    for (int c=0;c<9;++c) {
        a.fill(0); a[c]=double(2*direct_tol);
        must_fail("per-component threshold",[&]{err.matrix("one component",a,zero);});
    }
    for (int i:{-1,9}) { Buffer<double> out(9); out.data()[i]=.3; must_fail("guard",[&]{out.guards("out");}); }
    std::cout<<"host_only=sensitivity transpose/sign/freshness/G-offset/task-tail/guards detected\n";
}
#endif
} // namespace

int main(int argc,char **argv) {
    std::cout<<std::scientific<<std::setprecision(10);
#ifdef QE_STREAM_HOST_TEST
    try {
        sc::need(argc==2,"expected one host unit-test mode"); const std::string mode=argv[1];
        if (mode=="closed-forms") closed_forms();
        else if (mode=="sensitivity") sensitivity();
        else {
            sc::need(mode=="moment-stock" || mode=="fd+moment","unknown host unit test");
            Host h(mode=="fd+moment"); sc::suite(h);
            sc::need(h.gens==sc::generations && h.cases==sc::sweeps && h.errors.components==9*h.cases,"incomplete host suite");
            std::cout<<"host_only="<<mode<<" generations="<<h.gens<<" cases="<<h.cases
                     <<" components="<<h.errors.components<<" max_abs="<<h.errors.max_abs<<" abs_tol="<<sc::direct_tol<<'\n';
        }
    } catch (const std::exception &e) { std::cerr<<"host-only test failure: "<<e.what()<<'\n'; return 1; }
#else
    (void)argv; Card c;
    try {
        sc::need(argc==1,"device checker takes no mode switches"); sc::suite(c);
        sc::need(c.gens==sc::generations && c.cases==sc::sweeps && c.rejects==2 && c.all_rc0==c.cases &&
                 c.row_rc0==3*c.cases && c.fused.components==9*c.cases && c.rows.components==9*c.cases &&
                 c.paired.components==9*c.cases,"incomplete device-checker comparisons");
        std::cout<<"STREAM_CHECK numerics=PASS generations="<<c.gens<<" sweeps="<<c.cases<<" rejected="<<c.rejects
                 <<" stress3_rc0="<<c.all_rc0<<" row_rc0="<<c.row_rc0<<" components_per_comparison="<<c.fused.components
                 <<" stress3_scalar_abs="<<c.fused.max_abs<<" row_scalar_abs="<<c.rows.max_abs
                 <<" paired_abs="<<c.paired.max_abs<<" direct_abs_tol="<<sc::direct_tol<<'\n';
    } catch (const std::exception &e) {
        std::cerr<<"STREAM_CHECK numerics=FAIL case="<<c.where<<" stress3_rc0="<<c.all_rc0<<" row_rc0="<<c.row_rc0
                 <<" "<<e.what()<<'\n'; return 1;
    }
#endif
    return 0;
}
