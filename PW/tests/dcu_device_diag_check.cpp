// SPDX-License-Identifier: GPL-2.0-only
// FUTURE DCU checker; not a host PASS. Run only on an authorized single DCU.
// Positive modes compare all roots/vectors against stock LP64 zhegv and a
// known spectrum. Negative modes must return fatal and remain fatal on replay.
#include "dcu_davidson.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z = std::complex<double>;
using Col = std::vector<Z>;
using Reals = std::vector<double>;
constexpr int guard = 11;
extern "C" int qe_dcu_dav_device_diag_compact_check(int,int,const void*,const void*,double*,void*);
extern "C" void zhegv_(const int*,const char*,const char*,const int*,Z*,const int*,Z*,const int*,double*,
                       Z*,const int*,double*,int*,std::size_t,std::size_t);
void require(bool ok,const std::string &why) { if (!ok) throw std::runtime_error(why); }
bool finite(Z z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
struct Mat {
    int n; Col a;
    explicit Mat(int n_):n(n_),a(n*n) {}
    Z &operator()(int i,int j) { return a[i+n*j]; }
    Z operator()(int i,int j) const { return a[i+n*j]; }
};
Mat spectrum(int n,bool diagonal,int revision,bool wide=false) {
    Mat h(n),s(n); const double pi = std::acos(-1.0);
    for (int j=0;j<n;++j) for (int i=0;i<n;++i) {
        for (int k=0;k<n;++k) {
            const Z u = diagonal ? Z(i==k?1.0:0.0,0.0) : std::polar(1.0/std::sqrt(double(n)),2*pi*i*k/n);
            const Z v = diagonal ? Z(j==k?1.0:0.0,0.0) : std::polar(1.0/std::sqrt(double(n)),2*pi*j*k/n);
            // Change values at the SAME caller addresses between invocations.
            const double ha = wide ? -1.78640174979246e6+365753.605*k : -1.75+0.37*k+0.11*k*k+0.013*revision*k;
            const double sa = 0.65+0.19*k+0.007*k*k+0.003*revision;
            h(i,j) += u*ha*std::conj(v); s(i,j) += u*sa*std::conj(v);
        }
    }
    return h;
}
Mat metric(int n,bool diagonal,int revision,bool wide=false) {
    Mat s(n); const double pi = std::acos(-1.0);
    for (int j=0;j<n;++j) for (int i=0;i<n;++i) {
        for (int k=0;k<n;++k) {
            const Z u = diagonal ? Z(i==k?1.0:0.0,0.0) : std::polar(1.0/std::sqrt(double(n)),2*pi*i*k/n);
            const Z v = diagonal ? Z(j==k?1.0:0.0,0.0) : std::polar(1.0/std::sqrt(double(n)),2*pi*j*k/n);
            s(i,j) += u*(wide ? 0.0045*std::pow(1.0/0.0045,double(k)/(n-1)) : 0.65+0.19*k+0.007*k*k+0.003*revision)*std::conj(v);
        }
    }
    return s;
}
int host_lowest(int n,Mat h,Mat s,Reals &e,Mat &v) {
    const int type=1,lwork=std::max(1,4*n); const char job='V',lower='L'; int info=-1;
    std::vector<Z> work(lwork); Reals rwork(3*n); e.resize(n); v=Mat(n);
    zhegv_(&type,&job,&lower,&n,h.a.data(),&n,s.a.data(),&n,e.data(),
           work.data(),&lwork,rwork.data(),&info,1,1);
    v=h; // A is overwritten by all original generalized eigenvectors.
    return info;
}
void compare_all(int n,const Mat &h,const Mat &s,const Reals &de,const Mat &dv,bool wide=false) {
    Reals he; Mat hv(n); require(host_lowest(n,h,s,he,hv)==0,"stock host zhegv failed");
    for (int i=0;i<n;++i) {
        require(std::isfinite(de[i]) && (!i || de[i]>=de[i-1]),"device roots nonfinite/unordered");
        require(std::abs(de[i]-he[i])<=2.e-10*std::max(1.0,std::abs(he[i])),"device/host root mismatch");
    }
    Mat expected(n);
    if(wide) {
        std::vector<int> order(n); for(int k=0;k<n;++k) order[k]=k;
        const double pi=std::acos(-1.0);
        auto root=[&](int k) { double ha=-1.78640174979246e6+365753.605*k; double sa=0.0045*std::pow(1.0/0.0045,double(k)/(n-1)); return ha/sa; };
        std::sort(order.begin(),order.end(),[&](int a,int b){return root(a)<root(b);});
        for(int rank=0;rank<n;++rank) for(int i=0;i<n;++i) expected(i,rank)=std::polar(1.0/std::sqrt(double(n)*0.0045*std::pow(1.0/0.0045,double(order[rank])/(n-1))),2*pi*i*order[rank]/n);
    }
    const Mat &ov=wide?expected:hv;
    Mat sd(n);
    for (int i=0;i<n;++i) for (int b=0;b<n;++b) {
        Z x{}; for (int k=0;k<n;++k) x+=s(i,k)*dv(k,b); sd(i,b)=x;
    }
    double projector=0.0,gram=0.0,residual=0.0,scale=1.0,maxe=0.0;
    for (int i=0;i<n;++i) maxe=std::max(maxe,std::abs(de[i]));
    for (int i=0;i<n*n;++i) scale=std::max(scale,std::abs(h.a[i])+maxe*std::abs(s.a[i]));
    for (int b=0;b<n;++b) {
        double rn=0.0;
        for (int i=0;i<n;++i) {
            Z hs{}; for (int j=0;j<n;++j) hs+=h(i,j)*dv(j,b);
            const Z r=hs-de[b]*sd(i,b);
            require(std::isfinite(r.real()) && std::isfinite(r.imag()),"nonfinite residual");
            rn+=std::norm(r);
        }
        residual=std::max(residual,std::sqrt(rn));
        for (int a=0;a<n;++a) {
            Z cross{},g{};
            for (int j=0;j<n;++j) { cross+=std::conj(ov(j,a))*sd(j,b); g+=std::conj(dv(j,a))*sd(j,b); }
            const Z phase=(a==b && std::abs(cross)>0.0)?cross/std::abs(cross):Z(1.0,0.0);
            projector+=std::norm(cross-(a==b?phase:Z(0.0,0.0)));
            gram+=std::norm(g-Z(a==b?1.0:0.0,0.0));
        }
    }
    require(std::sqrt(projector)<=(wide?2.e-8:2.e-9),"device/host vector projector mismatch");
    require(std::sqrt(gram)<=(wide?2.e-8:2.e-9),"device S-normalization mismatch");
    require(residual<=(wide?2.e-10*scale:2.e-9),"device generalized residual mismatch");
    std::cout<<"comparison=all_roots_vectors host=zhegv roots="<<n<<" projector_l2="<<std::scientific
             <<std::sqrt(projector)<<" S_gram_l2="<<std::sqrt(gram)<<" max_residual="<<residual
             <<" scale="<<scale<<" vector_oracle="<<(wide?"analytic_unitary":"zhegv")<<'\n';
}
struct IO {
    Col h,s,v; Reals e; std::vector<int> counters;
    IO():h(2*guard),s(2*guard),v(2*guard),e(2*guard),counters(2*guard,-91) {}
    Z *hp() { return h.data()+guard; } Z *sp() { return s.data()+guard; }
    Z *vp() { return v.data()+guard; } double *ep() { return e.data()+guard; }
};
template<class T> bool same(const std::vector<T> &a,const std::vector<T> &b) {
    return a.size()==b.size() && !std::memcmp(a.data(),b.data(),a.size()*sizeof(T));
}
void positive(int n,bool diagonal,bool wide=false) {
    IO io; io.h.resize(2*guard+n*n); io.s.resize(2*guard+n*n); io.v.resize(2*guard+n*n); io.e.resize(2*guard+n+512);
    for (int revision=0;revision<2;++revision) {
        const Mat h=spectrum(n,diagonal,revision,wide),s=metric(n,diagonal,revision,wide);
        std::copy(h.a.begin(),h.a.end(),io.hp()); std::copy(s.a.begin(),s.a.end(),io.sp());
        const IO before=io;
        const int rc=qe_dcu_dav_device_diag_compact_check(n,n,io.hp(),io.sp(),io.ep(),io.vp());
        require(rc==0,"positive compact device check returned "+std::to_string(rc));
        require(same(io.h,before.h) && same(io.s,before.s),"modified compact input/guard");
        require(same(io.counters,before.counters),"modified output guard");
        for (int i=0;i<guard;++i) require(io.e[i]==before.e[i] && io.v[i]==before.v[i],"output prefix guard");
        for (int i=guard+n;i<int(io.e.size());++i) require(io.e[i]==before.e[i],"eigenvalue suffix guard");
        for (int i=guard+n*n;i<int(io.v.size());++i) require(io.v[i]==before.v[i],"vector suffix guard");
        Mat dv(n); std::copy_n(io.vp(),n*n,dv.a.begin());
        compare_all(n,h,s,Reals(io.ep(),io.ep()+n),dv,wide);
    }
    std::cout<<"changed_inputs_same_addresses=2 input_guards=OK output_guards=OK"<<'\n';
}
void negative(const std::string &mode) {
    const int n=5; IO io; io.h.resize(2*guard+n*n); io.s.resize(2*guard+n*n); io.v.resize(2*guard+n*n); io.e.resize(2*guard+n+512);
    Mat h=spectrum(n,true,0),s=metric(n,true,0);
    if (mode=="non-spd") s(0,0)=Z(-0.25,0.0);
    else h(n-1,n-1)=Z(std::numeric_limits<double>::quiet_NaN(),0.0);
    std::copy(h.a.begin(),h.a.end(),io.hp()); std::copy(s.a.begin(),s.a.end(),io.sp());
    const IO before=io;
    for (int i=0;i<2;++i) {
        const int rc=qe_dcu_dav_device_diag_compact_check(n,n,io.hp(),io.sp(),io.ep(),io.vp());
        require(rc>0,"expected fatal compact result for "+mode+", got "+std::to_string(rc));
        require(same(io.e,before.e) && same(io.v,before.v),"fatal result published outputs");
    }
    std::cout<<"negative_case="<<mode<<" fatal=2 poisoned_replay=fatal outputs=untouched"<<'\n';
}
} // namespace
int main(int argc,char **argv) {
    try {
        require(argc==2,"usage: qe_dcu_device_diag_check known|diagonal|wide|non-spd|nan");
        const std::string mode=argv[1];
        if (mode=="known") positive(7,false);
        else if (mode=="diagonal") positive(9,true);
        else if (mode=="wide") positive(64,false,true);
        else if (mode=="non-spd" || mode=="nan") negative(mode);
        else require(false,"unknown mode");
        std::cout<<"QE_DCU_DAV_DEVICE_DIAG_CHECK backend=device mode="<<mode<<" numerics=PASS"<<'\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr<<"QE_DCU_DAV_DEVICE_DIAG_CHECK FAILED: "<<e.what()<<'\n'; return 1;
    }
}
