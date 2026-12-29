! SPDX-License-Identifier: GPL-2.0-only
! Oracle: stock PW/src/{v_of_rho,gradcorr,force_cc}, Modules/gradutils and XClib.
! No FFT library, device formulas, PBE reimplementation, QE solver or input files.
! Link with qe_xclib and the library exporting the frozen dcu_vxc.h entry point.
! --reference-only checks the host oracle but can NEVER emit a device numerics PASS.
program dcu_vxc_check
  use iso_c_binding, only: c_int,c_int64_t,c_double,c_double_complex
  use iso_fortran_env, only: error_unit
  use ieee_arithmetic, only: ieee_is_finite
  use xc_lib, only: xc,xc_gcx,xclib_set_dft_from_name,xclib_get_ID,xclib_dft_is_libxc,xclib_set_threshold
  implicit none
  integer, parameter :: dp=c_double, mx=140, pad=7, nm=7
  real(dp), parameter :: twopi=2*acos(-1._dp), vtol=3.e-10_dp, itol=3.e-10_dp, fdtol=3.e-7_dp
  complex(dp), parameter :: eye=(0._dp,1._dp)
  real(dp), parameter :: recip(3,3)=reshape([.93_dp,.18_dp,-.09_dp,-.17_dp,1.13_dp,.15_dp,.09_dp,-.22_dp,.84_dp],[3,3])
  real(dp), parameter :: vamp(nm)=[.082_dp,-.075_dp,.056_dp,.046_dp,-.037_dp,.042_dp,.051_dp]
  real(dp), parameter :: camp(nm)=[.027_dp,.019_dp,-.012_dp,.011_dp,-.008_dp,.007_dp,.006_dp]
  interface
    integer(c_int) function device(nx,ny,nz,ng,map,g,tpiba,omega,e2,lmin,rmin,gmin,val,core,rg,cg,v,e,t,neg) &
        bind(c,name='qe_dcu_vxc_pbe')
      import c_int,c_double,c_double_complex
      integer(c_int), value :: nx,ny,nz,ng
      integer(c_int), intent(in) :: map(*)
      real(c_double), intent(in) :: g(3,*),val(*),core(*)
      real(c_double), value :: tpiba,omega,e2,lmin,rmin,gmin
      complex(c_double_complex), intent(in) :: rg(*),cg(*)
      ! Preflight rejections must leave ALL outputs untouched; not INTENT(OUT).
      real(c_double), intent(inout) :: v(*),e,t,neg
    end function
  end interface
  type test_data
    integer(c_int) :: sz(3), ng, map(mx)=0
    real(dp) :: g(3,mx)=0, tpiba=1.79_dp, omega=53.71_dp, e2=2._dp
    real(dp) :: lmin=1.e-10_dp, rmin=1.e-6_dp, gmin=1.e-10_dp ! gmin applies to |grad rho|^2
    real(dp) :: val(mx)=0, core(mx)=0
    complex(dp) :: rg(mx)=0, cg(mx)=0
    integer :: mills(3,nm)
  end type
  type answer
    real(dp) :: v(mx)=0, e=0, t=0, neg=0
  end type
  type(test_data) :: a,saved
  type(answer) :: q,prev,base
  real(dp) :: vbuf(pad+mx+257),sc(2*pad+1,3),ve=0,ee=0,te=0,ne=0,fde=0,forcee=0,quade=0
  integer :: nhost=0,nabi=0,nreject=0,npt=0,i,n
  logical :: hostonly
  character(len=64) :: arg,label='setup'

  hostonly=.false.
  if (command_argument_count()/=0) then
    call get_command_argument(1,arg)
    if (command_argument_count()/=1 .or. arg/='--reference-only') call fail('usage: [--reference-only]')
    hostonly=.true.
  endif
  call xclib_set_dft_from_name('PBE')
  if (xclib_dft_is_libxc('ANY')) call fail('expected QE built-in, not Libxc')
  if (any([xclib_get_ID('LDA','EXCH'),xclib_get_ID('LDA','CORR'),xclib_get_ID('GGA','EXCH'), &
           xclib_get_ID('GGA','CORR')]/=[1,4,3,4])) call fail('not stock SLA+PW+PBX+PBC')

  ! All calls, including the perturbations, pass the SAME actual array addresses.
  call geometry([5,3,7],.false.,0,0)
  call fields(.false.,0,1._dp)
  call evaluate('smooth-sparse',base)
  call derivatives(base)
  call fields(.false.,0,1.48_dp) ! only NLCC real and Fourier data change
  call evaluate('refresh-NLCC',q)
  call fields(.false.,1,1.48_dp)
  call evaluate('refresh-valence',prev)
  call geometry([5,3,7],.false.,0,5); call fields(.false.,1,1.48_dp)
  call evaluate('same-fields-permuted',q)
  call near('pure permutation V',1,maxval(abs(q%v(:product(a%sz))-prev%v(:product(a%sz)))),0._dp,vtol,quade)
  ! Intentional channel-isolation probes, NOT variational fixtures: do not
  ! rederive these supplied Fourier inputs by transforming the unchanged real inputs.
  do i=1,a%ng
    if (a%map(i)/=1) a%cg(i)=a%cg(i)*exp(-eye*.38_dp*a%g(3,i))
  enddo
  call evaluate('coreg-only',q)
  a%rg(:a%ng)=.63_dp*a%rg(:a%ng)
  call evaluate('rhog-only',q)

  call geometry([5,3,7],.false.,0,3) ! permute row order; refill coefficients by the new map
  call fields(.true.,1,1._dp)
  call evaluate('signed-permuted',q)
  a%g(1,:a%ng)=.73_dp*a%g(1,:a%ng)+.19_dp*a%g(3,:a%ng)
  call evaluate('refresh-Cartesian-g',q)
  call geometry([5,3,7],.false.,1,6) ! change a pair in the actual support at fixed extents
  call fields(.true.,1,1._dp)
  call evaluate('new-cutoff',q)
  ! Non-default thresholds chosen with substantial populations on BOTH sides.
  a%lmin=.037_dp; a%rmin=.095_dp; a%gmin=.051_dp
  call evaluate('signed-thresholds',q,.true.)
  prev=q; a%omega=.68_dp*a%omega; a%e2=1.37_dp*a%e2
  call evaluate('cell-and-energy-units',q)
  n=product(a%sz)
  do i=1,n
    call near('e2 V',i,q%v(i),1.37_dp*prev%v(i),vtol,quade)
  enddo
  call near('e2*omega E',1,q%e,.68_dp*1.37_dp*prev%e,itol,quade)
  call near('e2*omega V*rho',1,q%t,.68_dp*1.37_dp*prev%t,itol,quade)
  call near('omega deficit',1,q%neg,.68_dp*prev%neg,itol,quade)

  a%lmin=1.e-10_dp; a%rmin=1.e-6_dp; a%gmin=1.e-10_dp; a%tpiba=1.23_dp
  call geometry([7,5,3],.false.,0,2) ! same N, reshaped axes
  call fields(.false.,1,0._dp) ! empty core
  call evaluate('reshaped-no-NLCC',prev)
  call geometry([7,5,3],.true.,0,2) ! full map, empty FFT complement
  call fields(.false.,1,0._dp)
  call evaluate('full-map-empty-complement',q)
  ! Density is representable on both supports. Only the nonlinear divergence
  ! can differ. Check that this fixture really discriminates full-grid vs cutoff.
  call near('unchanged E with larger cutoff',1,q%e,prev%e,itol,quade)
  if (maxval(abs(q%v(:n)-prev%v(:n)))<1.e-7_dp) call fail('cutoff probe degenerate')

  call geometry([4,5,7],.false.,1,4) ! changed N, even x, no Nyquist derivatives in the sparse support
  call fields(.true.,0,.79_dp)
  call evaluate('different-volume-grid',q)
  a%ng=1; a%map(1)=1; a%g(:,1)=0
  a%val=-.125_dp; a%core=.0625_dp; a%rg(1)=-.125_dp; a%cg(1)=.0625_dp
  a%lmin=.0625_dp; a%rmin=.09_dp
  call evaluate('G0-only-at-LDA-threshold',q)
  call near('exact threshold V',1,maxval(abs(q%v(:product(a%sz)))),0._dp,vtol,quade)
  call near('signed valence deficit',1,q%neg,a%omega*.125_dp,itol,quade)

  if (hostonly) then
    write(*,'(a,i0,3(a,es12.4))') 'QE_DCU_VXC reference_only cases=',nhost, &
         ' quadrature_err=',quade,' directional_fd_err=',fde,' NLCC_force_fd_err=',forcee
  else
    call geometry([5,3,7],.false.,0,1); call fields(.false.,1,1._dp)
    call rejected('zero-nx',0_c_int)
    a%map(a%ng)=a%map(2)
    call rejected('duplicate-map',a%sz(1))
    if (nabi/=nhost .or. nreject/=2 .or. npt<=0) call fail('incomplete ABI coverage')
    write(*,'(a,i0,a,i0,a,i0,a,i0,7(a,es12.4))') 'QE_DCU_VXC numerics=PASS cases=',nabi+nreject, &
         ' device_calls=',nabi,' rejected=',nreject,' points=',npt,' V_err=',ve,' etxc_err=',ee, &
         ' vtxc_err=',te,' rhoneg_err=',ne,' quadrature_err=',quade,' directional_fd_err=',fde,' NLCC_force_fd_err=',forcee
  endif
contains
  subroutine fail(why)
    character(len=*),intent(in)::why
    write(error_unit,'(4a)') 'QE_DCU_VXC check failed: ',trim(label),' ',why
    error stop 1
  end subroutine
  subroutine near(what,idx,got,want,tol,largest)
    character(len=*), intent(in) :: what
    integer, intent(in) :: idx
    real(dp), intent(in) :: got,want,tol
    real(dp), intent(inout) :: largest
    real(dp) :: err
    err=abs(got-want)
    if (.not.ieee_is_finite(err) .or. err>tol) then
      write(error_unit,'(2a,i0,3(a,es24.15))') what,' index=',idx,' got=',got,' expected=',want,' abs_tol=',tol
      call fail('numerical comparison')
    endif
    largest=max(largest,err)
  end subroutine
  pure function coords(index,sz) result(k)
    integer,intent(in)::index,sz(3)
    integer :: k(3),j
    j=index-1; k=[mod(j,sz(1)),mod(j/sz(1),sz(2)),j/(sz(1)*sz(2))]
  end function
  subroutine geometry(sz,full,which,shift)
    integer,intent(in)::sz(3),which,shift
    logical,intent(in)::full
    integer::keys(mx),j,k(3),q1
    a%sz=sz; a%mills=reshape([1,0,0, 0,1,0, 0,0,1, 1,-1,0, 0,1,1, 1,0,1, 1,1,-1],[3,nm])
    if(which==1) a%mills(:,nm)=[1,-1,1]
    if(full) then
      a%ng=product(sz); keys(:a%ng)=[(j,j=1,a%ng)]
    else
      a%ng=2*nm+1; keys(1)=1
      do j=1,nm
        k=modulo(a%mills(:,j),sz); keys(2*j)=1+k(1)+sz(1)*(k(2)+sz(2)*k(3))
        k=modulo(-a%mills(:,j),sz); keys(2*j+1)=1+k(1)+sz(1)*(k(2)+sz(2)*k(3))
      enddo
    endif
    do j=1,a%ng ! 11 coprime to both 15 and 105
      q1=keys(1+mod(11*(j-1)+shift,a%ng)); a%map(j)=q1
      k=coords(q1,sz); where (2*k>sz) k=k-sz
      a%g(:,j)=matmul(recip,real(k,dp)) ! Cartesian g differs from FFT integer bins
    enddo
  end subroutine
  subroutine basis(f)
    complex(dp),allocatable,intent(out)::f(:,:)
    integer::r,j,k(3)
    real(dp)::u(3),theta
    allocate(f(product(a%sz),a%ng))
    do j=1,a%ng
      k=coords(a%map(j),a%sz); where(2*k>a%sz) k=k-a%sz
      do r=1,product(a%sz)
        u=real(coords(r,a%sz),dp)/a%sz; theta=twopi*dot_product(real(k,dp),u)
        f(r,j)=cmplx(cos(theta),sin(theta),dp) ! positive synthesis, x-fastest
      enddo
    enddo
  end subroutine
  subroutine project(f,x,xg)
    complex(dp),intent(in)::f(:,:)
    real(dp),intent(in)::x(:)
    complex(dp),intent(out)::xg(:)
    integer::j,nn
    nn=product(a%sz); xg=0
    do j=1,a%ng
      xg(j)=sum(conjg(f(:nn,j))*x(:nn))/nn ! normalized negative-sign analysis
    enddo
  end subroutine
  subroutine fields(signed,gen,corescale)
    logical,intent(in)::signed
    integer,intent(in)::gen
    real(dp),intent(in)::corescale
    integer::r,j
    real(dp)::phi,u(3)
    complex(dp),allocatable::f(:,:)
    do r=1,product(a%sz)
      u=real(coords(r,a%sz),dp)/a%sz
      a%val(r)=merge(-.109_dp,.53_dp,signed); a%core(r)=.113_dp
      do j=1,nm
        phi=twopi*dot_product(real(a%mills(:,j),dp),u)
        a%val(r)=a%val(r)+vamp(j)*cos(phi+.43_dp*j+gen*(.61_dp-.17_dp*j))
        a%core(r)=a%core(r)+camp(j)*sin(phi-.27_dp*j)
      enddo
      a%core(r)=corescale*a%core(r)
    enddo
    call basis(f); call project(f,a%val,a%rg); call project(f,a%core,a%cg)
  end subroutine

  subroutine reference(out,populations)
    type(answer),intent(out)::out
    logical,intent(in)::populations
    integer::nn
    nn=product(a%sz)
    block
      real(dp)::rho(nn,1),grad(3,nn,1),h(3,nn),div(nn),gr2(nn)
      real(dp)::ex(nn),ec(nn),vx(nn,1),vc(nn,1),sx(nn),sgc(nn),v1x(nn,1),v1c(nn,1),v2x(nn,1),v2c(nn,1)
      complex(dp)::z,divg(mx),hg(mx)
      complex(dp),allocatable::f(:,:)
      integer::j,r,d
      real(dp)::dv,expected(3),theta,u(3)
      call basis(f); grad=0._dp
      do j=1,a%ng
        z=eye*a%tpiba*(a%rg(j)+a%cg(j))
        do r=1,nn
          grad(:,r,1)=grad(:,r,1)+a%g(:,j)*real(z*f(r,j),dp)
        enddo
      enddo
      if (label=='smooth-sparse') then
        ! Differentiate the two defining trigonometric fields without any DFT or map.
        ! Even simultaneous sign reversals in the gradient and divergence cannot hide here.
        do r=1,nn
          u=real(coords(r,a%sz),dp)/a%sz; expected=0
          do j=1,nm
            theta=twopi*dot_product(real(a%mills(:,j),dp),u)
            expected=expected+a%tpiba*matmul(recip,real(a%mills(:,j),dp))* &
                (-vamp(j)*sin(theta+.43_dp*j)+camp(j)*cos(theta-.27_dp*j))
          enddo
          do d=1,3
            call near('analytic grad(total)',3*(r-1)+d,grad(d,r,1),expected(d),3.e-13_dp,quade)
          enddo
        enddo
      endif
      rho(:,1)=a%val(:nn)+a%core(:nn)
      if(populations) then
        gr2=sum(grad(:,:,1)**2,dim=1)
        if (minval(rho)>=-a%rmin .or. maxval(rho)<=a%rmin .or. all(abs(rho)>a%lmin) .or. &
            .not.any(abs(rho)>a%lmin.and.abs(rho)<a%rmin) .or. &
            .not.any(gr2<a%gmin.and.abs(rho(:,1))>a%rmin) .or. &
            .not.any(gr2>a%gmin.and.abs(rho(:,1))>a%rmin)) call fail('threshold/sign coverage missing')
      endif
      call xclib_set_threshold('LDA',a%lmin)
      call xclib_set_threshold('GGA',a%rmin,a%gmin)
      ! Signed total density: let these stock wrappers handle absolute values, signs and floors.
      call xc(nn,1,1,rho,ex,ec,vx,vc,gpu_args_=.false.)
      call xc_gcx(nn,1,rho,grad,sx,sgc,v1x,v2x,v1c,v2c,gpu_args_=.false.)
      divg(:a%ng)=0
      do d=1,3
        h(d,:)=a%e2*(v2x(:,1)+v2c(:,1))*grad(d,:,1)
        call project(f,h(d,:),hg)
        do j=1,a%ng ! ONLY the passed sparse cutoff: never differentiate h's FFT complement
          divg(j)=divg(j)+eye*a%tpiba*a%g(d,j)*hg(j)
        enddo
      enddo
      do r=1,nn
        div(r)=real(sum(f(r,:a%ng)*divg(:a%ng)),dp)
      enddo
      out%v(:nn)=a%e2*(vx(:,1)+vc(:,1)+v1x(:,1)+v1c(:,1))-div
      dv=a%omega/nn
      if (label/='coreg-only'.and.label/='rhog-only') then
        call near('spectral integration by parts',1,dv*dot_product(rho(:,1),div),-dv*sum(h*grad(:,:,1)),itol,quade)
      endif
      out%e=a%e2*dv*sum((ex+ec)*rho(:,1)+sx+sgc)
      out%t=dv*dot_product(out%v(:nn),a%val(:nn)) ! NOT total density
      out%neg=dv*sum(max(-a%val(:nn),0._dp)) ! no e2, positive deficit of VALENCE
      if (.not.all(ieee_is_finite(out%v(:nn))) .or. .not.all(ieee_is_finite([out%e,out%t,out%neg]))) &
        call fail('nonfinite XClib reference')
    end block
  end subroutine

  subroutine paint()
    integer::j,k
    do j=1,size(vbuf); vbuf(j)=3001.25_dp+j; enddo
    do k=1,3
      do j=1,size(sc,1); sc(j,k)=5001.75_dp+31*k+j; enddo
    enddo
  end subroutine
  subroutine guards(active)
    integer,intent(in)::active ! -1: reject; all bytes including active outputs must survive
    integer::j,k
    do j=1,size(vbuf)
      if (j>pad.and.j<=pad+active) cycle
      if (transfer(vbuf(j),0_c_int64_t)/=transfer(3001.25_dp+j,0_c_int64_t)) call fail('V guard/reject write')
    enddo
    do k=1,3
      do j=1,size(sc,1)
        if (active>=0.and.j==pad+1) cycle
        if (transfer(sc(j,k),0_c_int64_t)/=transfer(5001.75_dp+31*k+j,0_c_int64_t)) call fail('scalar guard/reject write')
      enddo
    enddo
  end subroutine
  integer(c_int) function invoke(nx)
    integer(c_int),intent(in)::nx
    invoke=device(nx,a%sz(2),a%sz(3),a%ng,a%map,a%g,a%tpiba,a%omega,a%e2,a%lmin,a%rmin,a%gmin, &
                  a%val,a%core,a%rg,a%cg,vbuf(pad+1:),sc(pad+1,1),sc(pad+1,2),sc(pad+1,3))
  end function
  subroutine evaluate(name,out,populations)
    character(len=*),intent(in)::name
    type(answer),intent(out)::out
    logical,optional,intent(in)::populations
    logical::pop
    integer::nn,r,rc
    type(answer)::ref
    label=name; pop=.false.; if(present(populations)) pop=populations
    call reference(ref,pop); nhost=nhost+1
    if (hostonly) then
      out=ref; return
    endif
    call paint(); nn=product(a%sz); saved=a
    rc=invoke(a%sz(1)); call guards(nn)
    if (rc/=0) then
      write(error_unit,'(a,i0)') 'valid ABI call returned ',rc
      call fail('device unavailable, refused, or failed')
    endif
    if (any(a%map/=saved%map) .or. any(a%g/=saved%g) .or. any(a%val/=saved%val) .or. &
        any(a%core/=saved%core) .or. any(a%rg(:a%ng)/=saved%rg(:a%ng)) .or. any(a%cg(:a%ng)/=saved%cg(:a%ng))) &
      call fail('modified const input')
    out%v(:nn)=vbuf(pad+1:pad+nn); out%e=sc(pad+1,1); out%t=sc(pad+1,2); out%neg=sc(pad+1,3)
    do r=1,nn
      call near('V',r,out%v(r),ref%v(r),vtol,ve)
    enddo
    call near('etxc',1,out%e,ref%e,itol,ee); call near('vtxc',1,out%t,ref%t,itol,te)
    call near('rhoneg',1,out%neg,ref%neg,itol,ne)
    call near('integral of returned V*val',1,out%t,a%omega/nn*dot_product(out%v(:nn),a%val(:nn)),itol,quade)
    nabi=nabi+1; npt=npt+nn
  end subroutine
  subroutine rejected(name,nx)
    character(len=*),intent(in)::name
    integer(c_int),intent(in)::nx
    integer(c_int)::rc
    label=name; call paint(); rc=invoke(nx); call guards(-1)
    if(rc/=-1) call fail('expected untouched preflight return -1')
    nreject=nreject+1
  end subroutine

  subroutine derivatives(center)
    type(answer),intent(in)::center
    real(dp),parameter::step=2.e-4_dp
    real(dp)::direction(mx),x0(mx),core0(mx),dv,fd,integral,energy(2),t
    complex(dp)::vg(mx),c0(mx),rg0(mx)
    complex(dp),allocatable::f(:,:)
    type(answer)::trial
    integer::j,r,k,d,nn
    nn=product(a%sz); dv=a%omega/nn; call basis(f)
    x0=a%val; core0=a%core; c0(:a%ng)=a%cg(:a%ng); rg0(:a%ng)=a%rg(:a%ng)
    ! A zero-mean density direction entirely within the cutoff. The derivative
    ! is meaningful ONLY on the smooth positive fixture, not across XClib thresholds.
    do r=1,nn
      direction(r)=.13_dp*real(f(r,2),dp)-.19_dp*aimag(f(r,4))+.08_dp*aimag(f(r,5))
    enddo
    if (minval(a%val(:nn)+a%core(:nn)-step*abs(direction(:nn)))<.1_dp) call fail('nonsmooth FD fixture')
    do k=1,2
      t=(2*k-3)*step; a%val(:nn)=x0(:nn)+t*direction(:nn); call project(f,a%val,a%rg)
      call evaluate('positive-valence-direction',trial); energy(k)=trial%e
    enddo
    fd=(energy(2)-energy(1))/(2*step); integral=dv*dot_product(center%v(:nn),direction(:nn))
    if(abs(integral)<1.e-5_dp) call fail('degenerate valence derivative')
    call near('dE/dalpha vs integral V*direction',1,fd,integral,fdtol,fde)
    a%val=x0; a%rg(:a%ng)=rg0(:a%ng)

    ! NLCC force has no ABI slot. Derive it from returned V: stock full-G
    ! force_cc contracts i*K*rho_core(G)*conjg(V(G)) times omega, with NO 2x.
    ! Compare with -dE/dR for an actual translated core, valence fixed.
    call project(f,center%v,vg)
    do d=1,3
      integral=a%omega*sum(real(conjg(vg(:a%ng))*eye*a%tpiba*a%g(d,:a%ng)*c0(:a%ng),dp))
      do k=1,2
        t=(2*k-3)*step
        do j=1,a%ng
          a%cg(j)=c0(j)*exp(-eye*a%tpiba*a%g(d,j)*t)
        enddo
        do r=1,nn
          a%core(r)=real(sum(f(r,:a%ng)*a%cg(:a%ng)),dp)
        enddo
        call evaluate('NLCC-Cartesian-translation',trial); energy(k)=trial%e
      enddo
      fd=-(energy(2)-energy(1))/(2*step)
      if (abs(integral)<1.e-5_dp) call fail('degenerate translated-core derivative')
      call near('NLCC force vs -dE/dR',d,integral,fd,fdtol,forcee)
    enddo
    a%core=core0; a%cg(:a%ng)=c0(:a%ng)
  end subroutine
end program dcu_vxc_check
