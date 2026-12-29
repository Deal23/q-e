// SPDX-License-Identifier: GPL-2.0-only
// Link with the library exporting dcu_davidson.h and stock host LP64 LAPACK.
// A CPU-only build needs no device object: c++ -std=c++14 -DQE_DCU_DAV_REFERENCE_ONLY
// dcu_davidson_check.cpp -llapack -lblas -o ref. Run ref --reference-only on one CPU.
// --reference-only never calls the device ABI and cannot print a device PASS.
#include "dcu_davidson.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z = std::complex<double>;
using Reals = std::vector<double>;
using Col = std::vector<Z>;
static_assert(sizeof(int)==4 && sizeof(double)==8 && sizeof(Z)==16 && std::numeric_limits<double>::digits==53,
              "LP64 LAPACK / interleaved binary64 QE ABI required");
#if defined(__GNUC__) && defined(__ELF__)
// Optional on systems where qe_lapack supplies Netlib instead of OpenBLAS.
extern "C" void openblas_set_num_threads(int) __attribute__((weak));
#endif
extern "C" void zhegv_(const int*,const char*,const char*,const int*,Z*,const int*,Z*,const int*,double*,
                       Z*,const int*,double*,int*,std::size_t,std::size_t);
// Stock zhegv destroys both matrices. ITYPE=1, A X = B X diag(e), X^H B X=I.
int hegv(int n,Z *a,Z *b,double *e) {
    const int type=1,lwork=std::max(1,4*n); const char job='V',lower='L'; int info=-1;
    Col work(lwork); Reals rwork(3*n);
    zhegv_(&type,&job,&lower,&n,a,&n,b,&n,e,work.data(),&lwork,rwork.data(),&info,1,1);
    return info;
}
std::string label;
void require(bool ok,const std::string &why) { if(!ok) throw std::runtime_error(why); }
void measure(const char *what,double err,double tol,double &largest,int index=-1) {
    if (!(err>=0 && err<=tol)) {
        std::ostringstream s; s<<std::setprecision(16)<<what<<" index="<<index<<" error="<<err<<" tol="<<tol;
        throw std::runtime_error(s.str());
    }
    largest=std::max(largest,err);
}
bool finite(Z z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
struct Mat {
    int r,c; Col a;
    Mat(int r_=0,int c_=0):r(r_),c(c_),a(r*c) {}
    Z &operator()(int i,int j) { return a[i+r*j]; }
    Z operator()(int i,int j) const { return a[i+r*j]; }
    void append(const Col &x) { require(int(x.size())==r,"internal column extent"); a.insert(a.end(),x.begin(),x.end()); ++c; }
};
Mat mul(const Mat &a,const Mat &x) {
    Mat y(a.r,x.c);
    for(int j=0;j<x.c;++j) for(int k=0;k<a.c;++k) for(int i=0;i<a.r;++i) y(i,j)+=a(i,k)*x(k,j);
    return y;
}
Mat adjmul(const Mat &a,const Mat &x) {
    Mat y(a.c,x.c);
    for(int j=0;j<x.c;++j) for(int i=0;i<a.c;++i) for(int k=0;k<a.r;++k) y(i,j)+=std::conj(a(k,i))*x(k,j);
    return y;
}
struct Ops { Mat h,s; };
struct Ritz { Mat x; Reals e; };
Ritz lowest(Ops op,int roots) {
    const int n=op.h.r; Reals e(n);
    require(hegv(n,op.h.a.data(),op.s.a.data(),e.data())==0,"reference zhegv failed (check positive definite metric)");
    e.resize(roots); op.h.c=roots; op.h.a.resize(n*roots);
    return {op.h,e};
}
Ritz ritz(const Ops &op,const Mat &basis,int roots) {
    Ritz small=lowest({adjmul(basis,mul(op.h,basis)),adjmul(basis,mul(op.s,basis))},roots);
    return {mul(basis,small.x),small.e};
}
struct Data {
    int nx,ny,nz,lda,n,m,cap,nb,maxter; bool lrot; double ethr;
    std::vector<int> map,bt; Reals v,t,d,q,hd,sd; Col beta;
};
Z sample(int i,int j,int salt) {
    return {((17*i+7*j+3*i*j+5*salt)%37-18)/19.,((11*i+19*j+2*i*j+7*salt)%41-20)/21.};
}
Data fixture(bool us,bool shape2,bool lrot,bool mixed,int cap,int limit) {
    Data a{}; a.nx=shape2?5:3; a.ny=shape2?3:4; a.nz=shape2?7:5; a.n=15; a.lda=19;
    a.m=3; a.nb=3; a.cap=cap; a.maxter=limit; a.ethr=2.2e-12; a.lrot=lrot;
    const int vol=a.nx*a.ny*a.nz;
    a.map.resize(a.n); a.v.resize(vol); a.bt={1,mixed?0:1,1};
    for(int i=0;i<a.n;++i) a.map[i]=1+((shape2?19:17)*i+(shape2?8:59))%vol;
    for(int k=0;k<vol;++k) {
        int x=k%a.nx,y=k/a.nx%a.ny,z=k/(a.nx*a.ny);
        a.v[k]=.41+.13*x-.075*y+.11*z+.032*(1+x)*(1+y)*(2+z)+.038*((7*k+3*y+5*z)%19);
    }
    a.t.resize(a.lda,314.25); a.hd.resize(a.lda,328.75); a.sd.resize(a.lda,412.5);
    a.beta.resize(a.lda*a.nb,Z(43.25,-89.5)); a.d.resize(a.nb*a.nb); a.q.resize(a.nb*a.nb);
    for(int i=0;i<a.n;++i) {
        a.t[i]=.23+1.04*i+.07*(i%4); a.hd[i]=a.t[i]+.44+.31*((3*i+4)%7);
        a.sd[i]=1.+(us?.042*((5*i+1)%7):0.); // caller's g_psi diagonals, do not substitute T,I
        for(int p=0;p<a.nb;++p) a.beta[i+a.lda*p]=.31*sample(i,p,shape2?3:8);
    }
    for(int j=0;j<a.nb;++j) for(int i=0;i<a.nb;++i) {
        a.d[i+a.nb*j]=i==j ? .78+.39*i : .13*(i+j==2?-1.:1.);
        a.q[i+a.nb*j]=!us?0.:(i==j ? .32+.091*i : -.044); // strictly diagonally dominant positive Q
    }
    return a;
}
Ops dense(const Data &a) {
    // Positive synthesis F_ri at one-based sparse bins; normalized negative analysis.
    // Construct every (G,G') from a direct real-space quadrature, not two backend FFTs.
    const int n=a.n,vol=a.nx*a.ny*a.nz; const double twopi=2*std::acos(-1.);
    Mat f(vol,n);
    for(int j=0;j<n;++j) for(int r=0;r<vol;++r) {
        const int k=a.map[j]-1;
        const double phase=double((r%a.nx)*(k%a.nx))/a.nx+double((r/a.nx%a.ny)*(k/a.nx%a.ny))/a.ny+
                           double((r/(a.nx*a.ny))*(k/(a.nx*a.ny)))/a.nz;
        f(r,j)=std::polar(1.,twopi*phase);
    }
    Ops op{Mat(n,n),Mat(n,n)};
    for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
        op.h(i,j)=(i==j?a.t[i]:0.); op.s(i,j)=(i==j?1.:0.);
        for(int r=0;r<vol;++r) op.h(i,j)+=std::conj(f(r,i))*f(r,j)*(a.v[r]/vol);
        for(int p=0;p<a.nb;++p) for(int q=0;q<a.nb;++q) {
            const Z outer=a.beta[i+a.lda*p]*std::conj(a.beta[j+a.lda*q]);
            op.h(i,j)+=outer*a.d[p+a.nb*q]; op.s(i,j)+=outer*a.q[p+a.nb*q];
        }
    }
    return op;
}
Mat start(const Data &a,const Ops &op) {
    Mat x(a.n,a.m);
    for(int b=0;b<a.m;++b) for(int i=0;i<a.n;++i)
        x(i,b)=.094*sample(i,b,4)+(i==b?Z(1.07+.06*b,.09*b):Z());
    x(1,0)+=Z(.21,-.19); x(2,1)+=Z(-.18,.13);
    // lrot means EXACTLY S-normalized and H-diagonal in THIS trial subspace.
    // No full-space eigenvector is used to manufacture any trial vector.
    return a.lrot?ritz(op,x,a.m).x:x;
}
struct Frame { int n; Reals e; };
struct Path { Ritz last; std::vector<Frame> frames; int iter=0,nh=0,left=0,resets=0,mixed=0; double mincorr=1.e99; };
double threshold(const Data &a,int b) { return a.bt[b]==1?a.ethr:std::max(5*a.ethr,1.e-5); }
// Independent dense subspace model: project all H/S blocks afresh instead of
// updating stored Hpsi/Spsi or packed triangles. QE tests Ritz ENERGY CHANGES,
// not residual norms. Fresh correction columns have Euclidean (not S) norm one.
Path dense_path(const Data &a,const Ops &op,Mat basis) {
    Path p; const int m=a.m; p.nh=m;
    if(a.lrot) {
        const Mat hh=adjmul(basis,mul(op.h,basis)),ss=adjmul(basis,mul(op.s,basis));
        Reals e(m); for(int i=0;i<m;++i) {
            e[i]=hh(i,i).real();
            for(int j=0;j<m;++j) require(std::abs(ss(i,j)-(i==j?1.:0.))<1.e-12 &&
                                         (i==j || std::abs(hh(i,j))<2.e-12),"lrot fixture not rotated");
        }
        p.last={basis,e};
    } else {
        p.last=ritz(op,basis,m); p.frames.push_back({m,p.last.e});
    }
    std::vector<int> active; for(int b=0;b<m;++b) active.push_back(b);
    for(int it=1;it<=a.maxter;++it) {
        const Mat hx=mul(op.h,p.last.x),sx=mul(op.s,p.last.x); Reals old=p.last.e;
        for(int b:active) {
            Col c(a.n); double norm=0.;
            for(int i=0;i<a.n;++i) {
                const double x=a.hd[i]-old[b]*a.sd[i],den=.5*(1.+x+std::hypot(1.,x-1.)); // stock g_psi
                c[i]=(hx(i,b)-old[b]*sx(i,b))/den; norm+=std::norm(c[i]);
            }
            norm=std::sqrt(norm); require(norm>1.e-10 && std::isfinite(norm),"degenerate correction fixture");
            p.mincorr=std::min(p.mincorr,norm); for(Z &v:c) v/=norm; basis.append(c);
        }
        p.nh+=int(active.size()); p.iter=it; p.last=ritz(op,basis,m); p.frames.push_back({basis.c,p.last.e});
        active.clear();
        for(int b=0;b<m;++b) {
            const double delta=std::abs(p.last.e[b]-old[b]);
            if(delta>=threshold(a,b)) active.push_back(b);
            else if(a.bt[b]!=1 && delta>=a.ethr) ++p.mixed;
        }
        p.left=int(active.size()); if(!p.left || it==a.maxter) break;
        if(basis.c+p.left>a.cap) { ++p.resets; basis=p.last.x; }
    }
    return p;
}

struct Trace {
    int m=0,cap=0,maxcalls=0; std::vector<Frame> f; std::string failure;
    const Ops *first=nullptr; double initial_projection_error=0;
};
Trace *watch=nullptr;
#ifndef QE_DCU_DAV_REFERENCE_ONLY
int callback(int n,int roots,void *hp,void *sp,double *e,void *vp) noexcept {
    try {
        if(!watch) return 1;
        require(n>=roots && roots==watch->m && n<=watch->cap && hp && sp && e && vp &&
                int(watch->f.size())<watch->maxcalls,"bad reduced callback shape/count/pointer");
        auto *h=static_cast<Z*>(hp),*s=static_cast<Z*>(sp),*v=static_cast<Z*>(vp);
        for(const Z *a:{h,s}) for(int j=0;j<n;++j) for(int i=0;i<n;++i)
            require(finite(a[i+n*j]) && std::abs(a[i+n*j]-std::conj(a[j+n*i]))<2.e-10,"invalid compact Hermitian input");
        if(watch->first && watch->f.empty()) {
            const Ops &want=*watch->first;
            require(n==want.h.r,"wrong initial subspace dimension");
            for(int k=0;k<n*n;++k) {
                measure("initial H projection",std::abs(h[k]-want.h.a[k]),2.e-10,watch->initial_projection_error,k);
                measure("initial S projection",std::abs(s[k]-want.s.a[k]),2.e-10,watch->initial_projection_error,k);
            }
        }
        require(hegv(n,h,s,e)==0,"callback zhegv failed");
        if(v!=h) std::copy_n(h,n*roots,v); // only the requested eigenvector columns are promised
        watch->f.push_back({n,Reals(e,e+roots)});
        return 0;
    } catch(const std::exception &e) { if(watch) watch->failure=e.what(); return 1; }
}
#endif
struct Stats {
    int cases=0,rejected=0,callbacks=0,resets=0,mixed=0,iterations=0,nhpsi=0,limited_iter=0,limited_nh=0,limited_left=0;
    double eig[2]{},res[2]{},space[2]{},gram=0,ritz=0,path=0,initial_proj=0,full_res=0,full_gram=0;
    double limited_e=0,limited_x=0,limited_res=0,mincorr=1.e99;
};
constexpr double etol[]={2.e-10,2.e-5},rtol[]={4.e-6,1.e-2},utol[]={3.e-6,5.e-3};
constexpr double gram_tol=5.e-10,trace_tol=2.e-8,one_step_tol=3.e-9;
void eigen_checks(const Data &a,const Ops &op,const Ritz &full,const Path &path,const Ritz &got,bool limited,Stats &s) {
    const Mat hx=mul(op.h,got.x),sx=mul(op.s,got.x),gram=adjmul(got.x,sx),ray=adjmul(got.x,hx);
    const Mat &target=limited?path.last.x:full.x;
    // S-metric projector onto the requested lowest subspace, invariant to phases/rotations.
    const Mat weights=adjmul(target,sx),projection=mul(target,weights);
    for(int b=0;b<a.m;++b) {
        require(std::isfinite(got.e[b]) && (!b || got.e[b]>=got.e[b-1]),"nonfinite/unsorted roots");
        double rsq=0.; Mat outside(a.n,1),line(a.n,1);
        for(int i=0;i<a.n;++i) {
            require(finite(got.x(i,b)),"nonfinite wavefunction");
            rsq+=std::norm(hx(i,b)-got.e[b]*sx(i,b)); outside(i,0)=got.x(i,b)-projection(i,b);
            line(i,0)=got.x(i,b)-target(i,b)*weights(b,b); // individual nondegenerate Ritz line
        }
        const auto snorm=[&](const Mat &x) {
            const double square=adjmul(x,mul(op.s,x))(0,0).real();
            require(std::isfinite(square) && square>=-1.e-25,"invalid S norm"); return std::sqrt(std::max(0.,square));
        };
        for(int j=0;j<a.m;++j) {
            measure("X^H S X",std::abs(gram(j,b)-(j==b?1.:0.)),gram_tol,s.gram,b);
            measure("X^H H X",std::abs(ray(j,b)-(j==b?got.e[b]:0.)),2.e-9,s.ritz,b);
        }
        if(limited) {
            measure("limited root",std::abs(got.e[b]-path.last.e[b]),one_step_tol,s.limited_e,b);
            measure("limited Ritz line",snorm(line),one_step_tol,s.limited_x,b);
            require(got.e[b]>=full.e[b]-etol[0],"variational bound violated");
            s.limited_res=std::max(s.limited_res,std::sqrt(rsq));
        } else {
            const int empty=a.bt[b]!=1;
            measure("eigenvalue",std::abs(got.e[b]-full.e[b]),etol[empty],s.eig[empty],b);
            measure("generalized residual",std::sqrt(rsq),rtol[empty],s.res[empty],b);
            measure("S subspace leakage",snorm(outside),utol[empty],s.space[empty],b);
        }
    }
    if(limited) require(s.limited_res>.001,"limited fixture was already solved");
}
void audit(const Data &a,const Ops &op,const Mat &initial,const Path &p,const std::vector<Frame> &f,
           const Reals &e,int notcnv,int iter,int nh,Stats &s) {
    require(f.size()==p.frames.size(),"wrong number of reduced solves (initial lrot / stopping)");
    Reals prev(a.m); int at=0,base=a.m,left=a.m,count=a.m,steps=0,resets=0,mixed=0;
    if(a.lrot) { const Mat hh=adjmul(initial,mul(op.h,initial)); for(int b=0;b<a.m;++b) prev[b]=hh(b,b).real(); }
    else { require(!f.empty() && f[0].n==a.m,"missing initial reduced solve"); prev=f[at++].e; }
    for(int k=0;k<int(f.size());++k) {
        require(f[k].n==p.frames[k].n,"wrong reduced basis dimension");
        for(int b=0;b<a.m;++b) measure("reduced Ritz trajectory",std::abs(f[k].e[b]-p.frames[k].e[b]),trace_tol,s.path,k);
    }
    while(at<int(f.size())) {
        const Frame &next=f[at++]; int dim=base+left; ++steps; count+=left;
        require(dim==next.n && dim<=a.cap && left>0 && steps<=a.maxter,"non-QE basis expansion");
        left=0;
        for(int b=0;b<a.m;++b) {
            const double delta=std::abs(next.e[b]-prev[b]);
            if(delta>=threshold(a,b)) ++left; else if(a.bt[b]!=1 && delta>=a.ethr) ++mixed;
        }
        prev=next.e; base=dim;
        if(left && steps<a.maxter && base+left>a.cap) { base=a.m; ++resets; }
    }
    require((!left || steps==a.maxter) && notcnv==left && iter==steps && nh==count,"incorrect notcnv/dav_iter/nhpsi");
    require(resets==p.resets && p.iter==iter && p.nh==nh && p.left==left,"stock trajectory counters differ");
    for(int b=0;b<a.m;++b) measure("returned eigenvalue vs last callback",std::abs(e[b]-prev[b]),3.e-11,s.path,b);
    s.resets+=resets; s.mixed+=mixed; s.iterations+=iter; s.nhpsi+=nh;
    if(a.maxter==1) { s.limited_iter=iter; s.limited_nh=nh; s.limited_left=notcnv; }
}

constexpr int guard=7;
struct IO { Col psi; Reals e; std::vector<int> status; };
IO prepare(const Data &a,const Mat &trial) {
    IO o; o.psi.resize(guard+a.lda*(a.m+2)+guard); o.e.resize(guard+a.m+guard); o.status.resize(3*(2*guard+1));
    for(int i=0;i<int(o.psi.size());++i) o.psi[i]=Z(219.25+i,-113.75-i);
    for(int i=0;i<int(o.e.size());++i) o.e[i]=712.25+i;
    for(int i=0;i<int(o.status.size());++i) o.status[i]=-231-i;
    for(int b=0;b<a.m;++b) for(int i=0;i<a.n;++i) o.psi[guard+i+a.lda*b]=trial(i,b);
    return o;
}
int invoke(const Data &a,int lda,int cap,IO &o) {
#ifdef QE_DCU_DAV_REFERENCE_ONLY
    (void)a; (void)lda; (void)cap; (void)o;
    throw std::runtime_error("device ABI unavailable in reference-only build");
#else
    int *p=o.status.data()+guard; constexpr int pitch=2*guard+1;
    return qe_dcu_davidson(a.nx,a.ny,a.nz,lda,a.n,a.m,cap,a.nb,a.map.data(),a.v.data(),a.t.data(),a.beta.data(),
                a.d.data(),a.q.data(),a.hd.data(),a.sd.data(),a.bt.data(),a.ethr,int(a.lrot),a.maxter,
                o.psi.data()+guard,o.e.data()+guard,p,p+pitch,p+2*pitch,callback);
#endif
}
template<class T> bool same_bytes(const std::vector<T> &x,const std::vector<T> &y) {
    return x.size()==y.size() && std::memcmp(x.data(),y.data(),x.size()*sizeof(T))==0;
}
void unchanged(const Data &a,const Data &old) {
    require(a.map==old.map && a.bt==old.bt && a.v==old.v && a.t==old.t && a.beta==old.beta && a.d==old.d &&
            a.q==old.q && a.hd==old.hd && a.sd==old.sd,"modified const input");
}
void run(const char *name,Data a,bool host,Stats &s) {
    label=name; const bool limited=a.maxter==1;
    const Ops op=dense(a); const Ritz full=lowest(op,a.n); const Mat trial=start(a,op); const Path p=dense_path(a,op,trial);
    const Mat hfull=mul(op.h,full.x),sfull=mul(op.s,full.x),gram=adjmul(full.x,sfull);
    for(int b=0;b<a.n;++b) {
        double norm2=0.; for(int i=0;i<a.n;++i) {
            norm2+=std::norm(hfull(i,b)-full.e[b]*sfull(i,b));
            measure("full reference Gram",std::abs(gram(i,b)-(i==b?1.:0.)),1.e-11,s.full_gram,b);
        }
        measure("full reference residual",std::sqrt(norm2),1.e-11,s.full_res,b);
    }
    for(int b=0;b<a.m;++b) require(full.e[b+1]-full.e[b]>.025,"degenerate fixture");
    require(limited ? p.left>0 : p.left==0,"fixture did not have required convergence state");
    if(a.cap==2*a.m && !limited) require(p.resets>0,"fixture did not force a restart");
    if(a.bt[1]!=1) require(p.mixed>0,"empty-band threshold not exercised");
    s.mincorr=std::min(s.mincorr,p.mincorr);
    // Only the first m columns constitute the target subspace.
    Ritz target=full; target.e.resize(a.m); target.x.c=a.m; target.x.a.resize(a.n*a.m);
    if(host) {
        audit(a,op,trial,p,p.frames,p.last.e,p.left,p.iter,p.nh,s);
        eigen_checks(a,op,target,p,p.last,limited,s);
    } else {
        IO o=prepare(a,trial); const IO before=o; const Data original=a;
        const Ops projected{adjmul(trial,mul(op.h,trial)),adjmul(trial,mul(op.s,trial))};
        Trace tr; tr.m=a.m; tr.cap=a.cap; tr.maxcalls=a.maxter+(a.lrot?0:1);
        if(!a.lrot) tr.first=&projected;
        watch=&tr;
        const int rc=invoke(a,a.lda,a.cap,o); watch=nullptr;
        require(rc==0 && tr.failure.empty(),"device rc="+std::to_string(rc)+" "+tr.failure);
        unchanged(a,original);
        for(int j=0;j<int(o.psi.size());++j) {
            const int k=j-guard;
            if(k<0 || k/a.lda>=a.m || k%a.lda>=a.n) require(o.psi[j]==before.psi[j],"modified inactive psi / lda padding");
        }
        for(int j=0;j<int(o.e.size());++j) if(j<guard || j>=guard+a.m) require(o.e[j]==before.e[j],"e guard");
        for(int j=0;j<int(o.status.size());++j) if(j%(2*guard+1)!=guard) require(o.status[j]==before.status[j],"counter guard");
        Ritz got{Mat(a.n,a.m),Reals(o.e.begin()+guard,o.e.begin()+guard+a.m)};
        for(int b=0;b<a.m;++b) for(int i=0;i<a.n;++i) got.x(i,b)=o.psi[guard+i+a.lda*b];
        audit(a,op,trial,p,tr.f,got.e,o.status[guard],o.status[3*guard+1],o.status[5*guard+2],s);
        eigen_checks(a,op,target,p,got,limited,s); s.callbacks+=int(tr.f.size());
        s.initial_proj=std::max(s.initial_proj,tr.initial_projection_error);
    }
    ++s.cases;
}
void invalid(Data a,Stats &s) {
    IO o=prepare(a,start(a,dense(a))); const IO before=o; const Data original=a;
    for(int i=0;i<2;++i) {
        label=i?"invalid-cap":"invalid-lda";
        Trace tr; watch=&tr;
        const int rc=invoke(a,i?a.lda:a.n-1,i?2*a.m-1:a.cap,o); watch=nullptr;
        require(rc==-1 && tr.failure.empty() && tr.f.empty(),"expected preflight -1 with no callback");
        require(same_bytes(o.psi,before.psi) && same_bytes(o.e,before.e) && same_bytes(o.status,before.status),
                "invalid shape touched outputs");
        unchanged(a,original); ++s.rejected;
    }
}
} // namespace

int main(int argc,char **argv) {
    try {
        const bool host=argc==2 && std::string(argv[1])=="--reference-only";
        require(argc==1 || host,"usage: [--reference-only]");
#ifdef QE_DCU_DAV_REFERENCE_ONLY
        require(host,"reference-only build: use --reference-only (no device ABI linked)");
#endif
#if defined(__GNUC__) && defined(__ELF__)
        if(openblas_set_num_threads) openblas_set_num_threads(1);
#endif
        Stats s;
        run("NC-nonzero-D",fixture(false,false,false,false,9,20),host,s);
        run("US-minimum-cap",fixture(true,true,false,false,6,20),host,s);
        run("US-already-rotated",fixture(true,false,true,false,8,20),host,s);
        run("US-mixed-occupied-empty",fixture(true,true,false,true,6,20),host,s);
        run("one-update-not-converged",fixture(true,false,false,false,6,1),host,s);
        if(!host) {
            invalid(fixture(true,false,false,false,6,20),s);
            require(s.cases==5 && s.rejected==2 && s.callbacks>0 && s.resets>0 && s.mixed>0,"incomplete device coverage");
        }
        std::cout<<(host?"QE_DCU_DAV reference_only":"QE_DCU_DAV numerics=PASS")<<" cases="<<s.cases+s.rejected
                 <<" rejected="<<s.rejected<<" device_callbacks="<<s.callbacks<<" restarts="<<s.resets<<" empty_early="<<s.mixed
                 <<" total_iter="<<s.iterations<<" total_nhpsi="<<s.nhpsi<<" limited_iter="<<s.limited_iter
                 <<" limited_nhpsi="<<s.limited_nh<<" limited_notcnv="<<s.limited_left
                 <<std::scientific<<std::setprecision(5)<<" occ_res="<<s.res[0]<<"/"<<rtol[0]<<" empty_res="<<s.res[1]<<"/"<<rtol[1]
                 <<" occ_eval="<<s.eig[0]<<"/"<<etol[0]<<" empty_eval="<<s.eig[1]<<"/"<<etol[1]
                 <<" occ_subspace="<<s.space[0]<<"/"<<utol[0]<<" empty_subspace="<<s.space[1]<<"/"<<utol[1]
                 <<" S_gram="<<s.gram<<"/"<<gram_tol<<" projected_H="<<s.ritz<<"/2e-9"<<" trajectory="<<s.path<<"/"<<trace_tol
                 <<" limited_eval="<<s.limited_e<<"/"<<one_step_tol<<" limited_line="<<s.limited_x<<"/"<<one_step_tol
                 <<" limited_res="<<s.limited_res<<" min_correction="<<s.mincorr<<" initial_proj="<<s.initial_proj<<"/2e-10"
                 <<" full_ref_res="<<s.full_res<<"/1e-11 full_ref_gram="<<s.full_gram<<"/1e-11"<<'\n';
    } catch(const std::exception &e) {
        std::cerr<<"QE_DCU_DAV check failed: "<<label<<" "<<e.what()<<'\n'; return 1;
    }
    return 0;
}
