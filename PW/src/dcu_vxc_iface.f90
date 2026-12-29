! SPDX-License-Identifier: GPL-2.0-only
! Full unpolarized built-in PBE V_xc for an ordinary dense non-Gamma FFT.
! All inputs are authoritative host values. No physical values survive an invocation.
MODULE dcu_vxc_iface
  USE, INTRINSIC :: iso_c_binding, ONLY : c_double,c_double_complex,c_int
  USE kinds, ONLY : dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: try_dcu_vxc
  INTERFACE
     FUNCTION dispatch(nx,ny,nz,ng,map,g,tpiba,omega,e2,rmin,gmin,grad2min,val,core,rg,cg,v,ex,ev,neg) &
          BIND(C,NAME='qe_dcu_vxc_pbe') RESULT(rc)
       IMPORT :: c_int,c_double,c_double_complex
       INTEGER(c_int), VALUE :: nx,ny,nz,ng
       INTEGER(c_int), INTENT(IN) :: map(*)
       REAL(c_double), VALUE :: tpiba,omega,e2,rmin,gmin,grad2min
       REAL(c_double), INTENT(IN) :: g(*),val(*),core(*)
       COMPLEX(c_double_complex), INTENT(IN) :: rg(*),cg(*)
       REAL(c_double), INTENT(OUT) :: v(*),ex,ev,neg
       INTEGER(c_int) :: rc
     END FUNCTION
  END INTERFACE
CONTAINS
  LOGICAL FUNCTION try_dcu_vxc(rho,core,coreg,v,etxc,vtxc) RESULT(done)
    USE fft_base, ONLY : d=>dfftp
    USE gvect, ONLY : ngm,g
    USE mp_world, ONLY : nproc
    USE cell_base, ONLY : omega,tpiba
    USE constants, ONLY : e2,eps8
    USE io_global, ONLY : stdout
    USE scf, ONLY : scf_type
    USE control_flags, ONLY : gamma_only,use_gpu,lscf,lmd,lbfgs,sic,lxdm
    USE lsda_mod, ONLY : nspin
    USE noncollin_module, ONLY : noncolin,lspinorb,nspin_mag
    USE paw_variables, ONLY : okpaw
    USE ldaU, ONLY : lda_plus_u
    USE input_parameters, ONLY : calculation,restart_mode
    USE xc_lib, ONLY : xclib_dft_is_libxc,xclib_get_dft_short,xclib_dft_is
    USE funct, ONLY : dft_is_nonlocc
    USE dft_setting_params, ONLY : iexch,icorr,igcx,igcc,rho_threshold_lda,rho_threshold_gga,grho_threshold_gga
    TYPE(scf_type), INTENT(INOUT) :: rho
    REAL(dp), INTENT(IN) :: core(d%nnr)
    COMPLEX(dp), INTENT(IN) :: coreg(ngm)
    REAL(dp), INTENT(OUT) :: v(d%nnr,nspin),etxc,vtxc
    REAL(dp) :: neg
    INTEGER(c_int) :: rc
    INTEGER :: n,stat,ir
    CHARACTER :: val
    done=.FALSE.
#if defined(_OPENACC) || defined(__OPENMP_GPU) || defined(__CUDA) || defined(QE_DCU_VXC_PLUGINS) || defined(__LEGACY_PLUGINS) || defined(__ENVIRON) || defined(__OSCDFT)
    RETURN
#endif
    CALL get_environment_variable('QE_DCU_VXC',val,length=n,status=stat)
    IF (stat/=0 .OR. n/=1 .OR. val/='1') RETURN
    IF (nspin/=1 .OR. nspin_mag/=1 .OR. nproc/=1 .OR. noncolin .OR. lspinorb .OR. gamma_only .OR. use_gpu) RETURN
    IF (calculation/='scf' .OR. restart_mode/='from_scratch' .OR. .NOT.lscf .OR. lmd .OR. lbfgs .OR. okpaw) RETURN
    IF (sic .OR. lda_plus_u .OR. lxdm .OR. xclib_dft_is_libxc('ANY') .OR. dft_is_nonlocc()) RETURN
    IF (xclib_get_dft_short()/='PBE' .OR. xclib_dft_is('meta') .OR. xclib_dft_is('hybrid')) RETURN
    IF (ANY([iexch,icorr,igcx,igcc]/=[1,4,3,4])) RETURN
    IF (dp/=c_double .OR. KIND((0.0_dp,0.0_dp))/=c_double_complex .OR. KIND(ngm)/=c_int) RETURN
    IF (d%lpara .OR. d%lgamma .OR. d%has_task_groups .OR. d%nproc/=1 .OR. d%nproc2/=1 .OR. d%nproc3/=1) RETURN
    IF (d%my_i0r2p/=0 .OR. d%my_i0r3p/=0 .OR. d%my_nr2p/=d%nr2 .OR. d%my_nr3p/=d%nr3) RETURN
    IF (d%nr1x/=d%nr1 .OR. d%nr2x/=d%nr2 .OR. d%nr3x/=d%nr3 .OR. MIN(d%nr1,d%nr2,d%nr3,ngm)<=0) RETURN
    IF (d%nr1>d%nnr/d%nr2) RETURN
    IF (d%nr1*d%nr2>d%nnr/d%nr3) RETURN
    IF (d%nr1*d%nr2*d%nr3/=d%nnr .OR. ngm/=d%ngm .OR. .NOT.ALLOCATED(d%nl)) RETURN
    IF (.NOT.ALLOCATED(g)) RETURN
    IF (ANY(SHAPE(g)/=[3,ngm]) .OR. ANY(LBOUND(g)/=1)) RETURN
    IF (SIZE(d%nl)/=ngm .OR. .NOT.ALLOCATED(rho%of_r) .OR. .NOT.ALLOCATED(rho%of_g)) RETURN
    IF (ANY(SHAPE(rho%of_r)/=[d%nnr,1]) .OR. ANY(SHAPE(rho%of_g)/=[ngm,1])) RETURN
    rc=dispatch(d%nr1,d%nr2,d%nr3,ngm,d%nl,g,tpiba,omega,e2,rho_threshold_lda,rho_threshold_gga,grho_threshold_gga, &
                rho%of_r,core,rho%of_g,coreg,v,etxc,vtxc,neg)
    IF (rc==-1_c_int) RETURN
    IF (rc/=0) CALL errore('try_dcu_vxc','HIP PBE calculation failed; no replay',1)
    ! Match the round trip in the stock LDA branch, including the valence
    ! returned to the caller in the presence of a non-linear core correction.
    DO ir=1,d%nnr
       rho%of_r(ir,1)=(rho%of_r(ir,1)+core(ir))-core(ir)
    END DO
    IF (neg>eps8) WRITE(stdout,'(/,5X,"negative rho (up, down): ",2ES10.3)') neg,0.0_dp
    done=.TRUE.
  END FUNCTION
END MODULE
