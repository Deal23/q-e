// SPDX-License-Identifier: GPL-2.0-only
// One-core host-only state-policy test. No HIP/rocSOLVER symbols or execution.
#include "dcu_dav_control.h"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
void require(bool ok,const char *why) { if (!ok) throw std::runtime_error(why); }
}
int main() {
    try {
        constexpr int n=5; const double ethr=1.0/1099511627776.0;
        const std::array<int,n> type{{1,1,1,0,0}};
        const std::array<double,n> previous{{0.5,-0.2,1.0,3.0,-4.0}};
        std::array<double,n> next{},e{{0.5+0.5*ethr,-0.2+ethr,1.0+2.0*ethr,
                                       3.0+0.5e-5,-4.0+2.0e-5}};
        std::array<int,n+2> active; active.fill(-77);
        int m=qe_dav_update_active(n,e.data(),previous.data(),type.data(),ethr,next.data(),active.data()+1);
        require(m==3 && active[0]==-77 && active[4]==-77,"active-list guards/count");
        require(active[1]==1 && active[2]==2 && active[3]==4,"strict occupied/empty threshold order");
        for (int i=0;i<n;++i) require(next[i]==e[i],"previous/control plane was not advanced");
        // Changed values at identical addresses; root 0 had converged but must
        // be retested. Roots 1/2 remain exactly at their active thresholds.
        e[0]=next[0]+ethr; e[1]=next[1]; e[2]=next[2]+ethr;
        e[3]=previous[3]; e[4]=next[4];
        m=qe_dav_update_active(n,e.data(),next.data(),type.data(),ethr,next.data(),active.data()+1);
        require(m==2 && active[1]==0 && active[2]==2,"every-root retest or aliased control state");
        e[0]=std::numeric_limits<double>::quiet_NaN();
        m=qe_dav_update_active(n,e.data(),next.data(),type.data(),ethr,next.data(),active.data()+1);
        require(m==1 && active[1]==0,"NaN must not silently converge");
        std::cout<<"QE_DCU_DAV_DEVICE_DIAG_POLICY backend=host_fake numerics=PASS cases=3 active_rules=stock\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr<<"QE_DCU_DAV_DEVICE_DIAG_POLICY FAILED: "<<e.what()<<'\n'; return 1;
    }
}
