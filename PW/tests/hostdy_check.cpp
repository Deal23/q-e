// SPDX-License-Identifier: GPL-2.0-only
// Future device target: link to the real qe_pw_dcu_vloc and stock qe_upflib.
// QE_HOSTDY_HOST_TEST is a separate one-core arithmetic driver, never a backend.
#include "stream_fixture.hpp"
#include <iostream>
#include <memory>
#if defined(QE_HOSTDY_HOST_TEST) && defined(QE_DCU_AUG_STREAM)
#error "the host unit driver is not the production checker target"
#endif
#ifdef QE_HOSTDY_HOST_TEST
#include "dcu_aug_stream_core.hpp"
#include "dcu_aug_hostdy_index.hpp"
#else
#include "dcu_aug.h"
#endif

namespace sc = stream_check;
namespace {
using namespace stream_check;
const double poison=std::numeric_limits<double>::quiet_NaN();

#ifndef QE_HOSTDY_HOST_TEST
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
    Buffer<double> out{9},device_out{9},row{3},dy3,stock_dy;
    int gens=0,cases=0,all_rc0=0,row_rc0=0,rejects=0,start=0;
    std::string where;
    Errors fused,rows,paired;
    void load_stock_dy(const Fixture &f) {
        if (dy3.size()!=3*f.ng*f.ny) dy3=Buffer<double>(3*f.ng*f.ny);
        for (int d=0;d<3;++d) std::copy_n(f.dy[d].data(),f.ng*f.ny,dy3.data()+d*f.ng*f.ny);
    }
    void begin(const std::string &name,const Fixture &f) {
        where="open-"+name; start=cases; original.reset(new Fixture(f)); load_stock_dy(f);
        if (stock_dy.size()!=f.ng*f.ny) stock_dy=Buffer<double>(f.ng*f.ny);
        candidate.open(f); f.unchanged(*original); control.open(f); f.unchanged(*original);
        need(control.p!=candidate.p,"control and candidate share a live handle");
    }
    void refresh_gg(const Fixture &f) { original->alternate_norm(); load_stock_dy(f); f.unchanged(*original); }
    void reject_bad_args(const Fixture &f,const Dynamic &x) {
        // Preflight-only failures must not emit real returns, alter output or poison the next call.
        out.fill(poison); const auto before=out; const auto dy_before=dy3;
        need(qe_aug_stress3_dy(candidate.p,nullptr,x.w.data(),x.v.data(),out.data())!=0,"accepted null dy3");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),nullptr,x.v.data(),out.data())!=0,"accepted null w");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),x.w.data(),nullptr,out.data())!=0,"accepted null V");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),x.w.data(),x.v.data(),nullptr)!=0,"accepted null out9");
        need(qe_aug_stress3_dy(nullptr,dy3.data(),x.w.data(),x.v.data(),out.data())!=0,"accepted null ctx");
        Dynamic copy=x;
        need(copy.w.size()>=10,"alias probe shape");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),copy.w.data(),copy.v.data(),copy.w.data()+1)!=0,
             "accepted partial output/weight overlap");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),copy.w.data(),copy.v.data(),
             reinterpret_cast<double *>(copy.v.data())+1)!=0,"accepted output/V overlap");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),copy.w.data(),copy.v.data(),dy3.data()+1)!=0,
             "accepted output/dY overlap");
        need(qe_aug_stress3_dy(candidate.p,dy3.data(),copy.w.data(),copy.v.data(),
             dy3.data()+f.ng*f.ny)!=0,"accepted output/second-dY-plane overlap");
        copy.unchanged(x); dy3.unchanged(dy_before,"rejected dY"); out.unchanged(before,"rejected output");
        rejects+=9;
    }
    void sample(const std::string &label,const Fixture &f,const Dynamic &x) {
        where=label; const Dynamic before=x; const auto dy_before=dy3;
        const Matrix expected=scalar(*original,before); // independent, before either ABI call
        if (label=="new-generation-same-addresses") {
            reject_bad_args(f,x); f.unchanged(*original); x.unchanged(before); dy3.unchanged(dy_before,"host-dY input");
        }
        out.fill(poison);
        Context::success("qe_aug_stress3_dy",qe_aug_stress3_dy(candidate.p,dy3.data(),x.w.data(),x.v.data(),out.data()));
        ++all_rc0; out.guards("host-dY stress3"); dy3.guards("host-dY input");
        device_out.fill(poison);
        Context::success("qe_aug_stress3_g",qe_aug_stress3_g(candidate.p,f.g.data(),f.gg.data(),x.w.data(),x.v.data(),device_out.data()));
        device_out.guards("device-dY stress3");
        Errors device_pair(1.e-7); // GPU/CPU libm differences amplified by the 1e-6 finite difference
        device_pair.matrix(label+" device-dY vs host-dY",device_out,out);
        f.unchanged(*original); x.unchanged(before); dy3.unchanged(dy_before,"host-dY input");
        Matrix control9{};
        for (int d:{2,0,1}) { // original three-row control, same host dY/output addresses
            std::copy_n(f.dy[d].data(),stock_dy.size(),stock_dy.data()); row.fill(poison);
            Context::success("qe_aug_stress",qe_aug_stress(control.p,d,stock_dy.data(),x.w.data(),x.v.data(),row.data()));
            ++row_rc0; row.guards("stress row"); stock_dy.unchanged(f.dy[d],"stock row dY");
            x.unchanged(before); f.unchanged(*original);
            for (int j=0;j<3;++j) control9[d+3*j]=row[j];
        }
        rows.matrix(label+" control vs scalar",control9,expected);
        fused.matrix(label+" host-dY vs scalar",out,expected);
        paired.matrix(label+" host-dY vs control",out,control9);
        ++cases;
    }
    void end(const Fixture &f) {
        candidate.close(); f.unchanged(*original); control.close(); f.unchanged(*original); ++gens;
        std::cout<<"HOSTDY_CHECK generation="<<gens<<" ng="<<f.ng<<" nat="<<f.nat<<" ny="<<f.ny
                 <<" sweeps="<<(cases-start)<<" hostdy_rc0="<<(cases-start)<<" row_rc0="<<3*(cases-start)<<'\n';
        original.reset();
    }
};
void nonfinite_case(int kind) {
    Fixture f(17,2); Dynamic x(f); Context c; c.open(f);
    Buffer<double> dy(3*f.ng*f.ny);
    for (int d=0;d<3;++d) std::copy_n(f.dy[d].data(),f.ng*f.ny,dy.data()+d*f.ng*f.ny);
    const double *dp=dy.data(); const double *wp=x.w.data(); const void *vp=x.v.data();
    if (kind==0) dy[3*f.ng*f.ny-1]=poison; // final live value of direction 3
    if (kind==1) x.w[x.w.size()-1]=poison;
    if (kind==2) reinterpret_cast<Z *>(x.v.data())[f.ng-1].x=poison;
    Buffer<double> out(9); out.fill(poison); const auto before=out;
    need(qe_aug_stress3_dy(c.p,dp,wp,vp,out.data())!=0,"accepted nonfinite input");
    out.unchanged(before,"nonfinite output"); out.guards("nonfinite guards");
    need(qe_aug_stress3_dy(c.p,dp,wp,vp,out.data())!=0,"poisoned context accepted replay");
    void *old=c.p; c.p=nullptr;
    need(qe_aug_close(old)!=0,"poisoned context closed as healthy");
}
#else
struct Task { int atom,first,count,packed; };
struct Host {
    std::unique_ptr<Fixture> original;
    Errors errors;
    int gens=0,cases=0;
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
        std::vector<Task> tasks; int off=0;
        for (int a=0;a<f.nat;++a) {
            for (int j=0;j<f.count[a];j+=4)
                tasks.push_back({a,f.first[a]+j,std::min(4,f.count[a]-j),off+j});
            off+=f.count[a];
        }
        need(off==x.w.size(),"packed host task extent");
        const int pitch=std::min(f.ng,qs::tile_g); Matrix sum{};
        for (int first=0;first<f.ng;first+=pitch) {
            const int live=std::min(pitch,f.ng-first);
            std::vector<double> dy(3*f.ny*pitch,poison); // inactive last-tile columns stay poisoned
            for (int d=0;d<3;++d) for (int h=0;h<f.ny;++h) for (int i=0;i<live;++i)
                dy[(d*f.ny+h)*pitch+i]=f.dy[d][h*f.ng+first+i]; // stock Fortran dY only
            for (int batch=0;batch<int(tasks.size());batch+=qs::tasks_per_batch) {
                const int end=std::min(batch+qs::tasks_per_batch,int(tasks.size()));
                for (int t=batch;t<end;++t) for (int i=0;i<live;++i) {
                    double s9[9]={}; qs::moment9(view,tasks[t],first+i,i,pitch,dy.data(),s9);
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
            x.impulse(4,i,{.6,-.7}); Matrix closed{};
            if (i==5) {
                const Real gx=f.g[3*i], dg=1e-6L*std::sqrt(Real(f.gg[i]));
                const Real dz=c10/std::sqrt(gx*gx+dg*dg);
                const Complex z=std::conj(complex_value(x.v[i]))*complex_value(f.phase_at(1,i))*complex_value(f.coeff(f.terms[1]));
                closed[2]=-gx*std::real(z)*f.node(1,0)*dz;
                need(std::abs(closed[2])>.01,"weak cutoff/layout probe");
            }
            e.matrix("strict-dY-cutoff",scalar(f,x),closed);
        }
        for (int i:{9,10}) {
            x.impulse(3,i,{.9,.4}); Matrix closed{};
            const Complex z=std::conj(complex_value(x.v[i]))*complex_value(f.phase_at(1,i))*complex_value(f.coeff(f.terms[0]));
            const Real factor=-Real(f.tpiba)*f.g[3*i]*std::real(z)*y00;
            closed[0]=factor*(gen?-.67L:.91L);
            const Matrix actual=scalar(f,x); e.matrix("radial-sign-and-knot",actual,closed);
            if (i==9) {
                const Basis b=basis(f.qmod[i],f.dq); Matrix legacy=closed;
                legacy[0]+=factor*b.slope[3]*(f.node(0,b.base+4)-f.node(0,b.base+3));
                must_differ("58874 incoherent radial address",actual,legacy);
            }
        }
    }
    std::cout<<"host_only=closed-forms components="<<e.components<<" max_abs="<<e.max_abs<<'\n';
}
void finite_index_coverage() {
    struct Case { int live, pitch; };
    const Case cases[]={{1,2048},{1,17},{7,2048},{13,2048},{2047,2048},{2048,2048},{3,17},{17,17}};
    constexpr int ny=49;
    std::size_t live_entries=0,padding_entries=0;
    int old_defects=0;
    for (const Case c:cases) {
        std::vector<int> visits(3*ny*c.pitch,0);
        for (int k=0;k<c.live*ny;++k) {
            const int harmonic=k/c.live, local=k%c.live;
            for (int d=0;d<3;++d) {
                const int index=qe_aug_hostdy::live_index(d,harmonic,local,ny,c.pitch);
                need(index>=0 && index<int(visits.size()),"finite index outside workspace");
                ++visits[index]; ++live_entries;
            }
        }
        for (int d=0;d<3;++d) for (int h=0;h<ny;++h) for (int ig=0;ig<c.pitch;++ig) {
            const int index=qe_aug_hostdy::live_index(d,h,ig,ny,c.pitch);
            const int expected=ig<c.live ? 1 : 0;
            need(visits[index]==expected,"finite preflight missed live entry or visited padding");
            if (!expected) ++padding_entries;
        }
        if (c.live<c.pitch) {
            std::vector<int> old(visits.size(),0);
            for (int i=0;i<3*c.live*ny;++i) ++old[i];
            bool same=true;
            for (std::size_t i=0;i<visits.size();++i) if (old[i]!=visits[i]) same=false;
            if (same) throw std::runtime_error("old contiguous finite scan unexpectedly covered pitched planes");
            ++old_defects;
        }
    }
    std::cout<<"host_only=finite-index cases="<<(sizeof(cases)/sizeof(cases[0]))
             <<" live_entries="<<live_entries<<" padding_excluded="<<padding_entries
             <<" old_contiguous_defects_detected="<<old_defects<<'\n';
}
void sensitivity() {
    Fixture f(main_ng,6); Dynamic x(f); const Matrix mixed=scalar(f,x);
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
    f.reset(1); must_differ("stale generation/dY",fresh_v,scalar(f,x));
    for (int i:{-1,9}) { Buffer<double> out(9); out.data()[i]=.3; must_fail("guard",[&]{out.guards("out");}); }
    std::cout<<"host_only=sensitivity transpose/sign/freshness/dY/guards detected\n";
}
#endif
} // namespace

int main(int argc,char **argv) {
    std::cout<<std::scientific<<std::setprecision(10);
#ifdef QE_HOSTDY_HOST_TEST
    try {
        sc::need(argc==2,"expected one host unit-test mode"); const std::string mode=argv[1];
        if (mode=="closed-forms") closed_forms();
        else if (mode=="finite-index") finite_index_coverage();
        else if (mode=="sensitivity") sensitivity();
        else {
            sc::need(mode=="moment-stock","unknown host unit test"); Host h; sc::suite(h);
            sc::need(h.gens==sc::generations && h.cases==sc::sweeps && h.errors.components==9*h.cases,"incomplete host suite");
            std::cout<<"host_only="<<mode<<" generations="<<h.gens<<" cases="<<h.cases
                     <<" components="<<h.errors.components<<" max_abs="<<h.errors.max_abs<<" abs_tol="<<sc::direct_tol<<'\n';
        }
    } catch (const std::exception &e) { std::cerr<<"host-only test failure: "<<e.what()<<'\n'; return 1; }
#else
    (void)argv; Card c;
    try {
        sc::need(argc==1,"device checker takes no mode switches"); sc::suite(c);
        sc::need(c.gens==sc::generations && c.cases==sc::sweeps && c.rejects==9 && c.all_rc0==c.cases &&
                 c.row_rc0==3*c.cases && c.fused.components==9*c.cases && c.rows.components==9*c.cases &&
                 c.paired.components==9*c.cases,"incomplete device-checker comparisons");
        for (int kind=0;kind<3;++kind) nonfinite_case(kind);
        std::cout<<"HOSTDY_CHECK numerics=PASS generations="<<c.gens<<" sweeps="<<c.cases<<" rejected="<<c.rejects
                 <<" nonfinite_cases=3 hostdy_rc0="<<c.all_rc0<<" row_rc0="<<c.row_rc0
                 <<" components_per_comparison="<<c.fused.components
                 <<" hostdy_scalar_abs="<<c.fused.max_abs<<" row_scalar_abs="<<c.rows.max_abs
                 <<" paired_abs="<<c.paired.max_abs<<" direct_abs_tol="<<sc::direct_tol<<'\n';
    } catch (const std::exception &e) {
        std::cerr<<"HOSTDY_CHECK numerics=FAIL case="<<c.where<<" hostdy_rc0="<<c.all_rc0<<" row_rc0="<<c.row_rc0
                 <<" "<<e.what()<<'\n'; return 1;
    }
#endif
}
