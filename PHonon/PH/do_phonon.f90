!
! Copyright (C) 2001-2013 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
SUBROUTINE do_phonon(auxdyn)
  !-----------------------------------------------------------------------
  !! This is the main driver of the phonon code. It assumes that the
  !! preparatory stuff has been already done.
  !! When the code calls this routine it has already read input
  !! decided which irreducible representations have to be calculated
  !! and it has set the variables that decide which work this routine
  !! will do. The parallel stuff has been already setup by the calling
  !! codes. This routine makes the two loops over
  !! the q-points and the irreps and does only the calculations
  !! that have been decided by the driver routine.
  !! At a generic q-point, if necessary, it recalculates the band structure
  !! calling pwscf again. Then it can calculate the response to an atomic
  !! displacement, the dynamical matrix at that q-point, and the
  !! electron-phonon interaction at that q. At q=0 it can calculate
  !! the linear response to an electric field perturbation and hence the
  !! dielectric constant, the Born effective charges and the polarizability
  !! at imaginary frequencies.
  !! At q=0, from the second order response to an electric field,
  !! it can calculate also the electro-optic and the raman tensors.
  !

  USE disp,            ONLY : nqs
  USE control_flags,   ONLY : use_gpu
  USE control_lr,      ONLY : rec_code, where_rec, reduce_io
  USE control_ph,      ONLY : epsil, trans, qplot, only_init, only_wfc, lmultipole
  USE el_phon,         ONLY : elph, elph_mat, elph_simple, elph_epa, elph_print
  !
  ! YAMBO >
  USE YAMBO,           ONLY : elph_yambo
  ! YAMBO <
  !
  USE elph_tetra_mod, ONLY : elph_tetra, elph_tetra_lambda, elph_tetra_gamma
  USE elph_scdft_mod, ONLY : elph_scdft
  USE io_global,      ONLY : stdout
  ! FIXME: see below setup_pw
  USE noncollin_module, ONLY : noncolin, domag
  USE ahc,            ONLY : elph_ahc, elph_do_ahc
  USE io_files,       ONLY : iunwfc
  USE buffers,        ONLY : close_buffer
  USE control_flags,  ONLY : use_gpu
  USE environment,   ONLY : print_cuda_info
  
  IMPLICIT NONE
  !
  CHARACTER (LEN=256), INTENT(IN) :: auxdyn
  INTEGER :: iq, qind
  LOGICAL :: do_band, do_iq, setup_pw
  LOGICAL,EXTERNAL :: check_gpu_support
  !
  qind = 0
  !
  DO iq = 1, nqs
     !
     CALL prepare_q(auxdyn, do_band, do_iq, setup_pw, iq)
     !
     !  If this q is not done in this run, cycle
     !
     IF (.NOT.do_iq) CYCLE
     qind = qind + 1
     !
     !  If necessary the bands are recalculated
     !
     if (elph_mat.and.(qind.eq.1)) call wfck2r_ep()
     ! Note (A. Urru): This has still to be cleaned (setup_pw 
     ! should be correctly set by prepare_q: here we force it 
     ! to be .true. in order for the code to work properly in 
     ! the case SO-MAG).
     ! 
     use_gpu = check_gpu_support()
     setup_pw=setup_pw .OR. (noncolin .AND. domag)
     IF (setup_pw) THEN
        IF (reduce_io .AND. (qind == 1)) THEN
           CALL close_buffer( iunwfc, 'DELETE' )
        ENDIF
        CALL run_nscf(do_band, iq)
     ELSE 
        CALL print_cuda_info(check_use_gpu=.true.) 
     ENDIF
     !
     !  If only_wfc=.TRUE. the code computes only the wavefunctions
     !
     IF (only_wfc) THEN
        where_rec='only_wfc'
        rec_code=-1000
        GOTO 100
     ENDIF
     !
     !  Initialize the quantities which do not depend on
     !  the linear response of the system
     !
     CALL initialize_ph()
     !
     !  electric field perturbation
     !
     IF (epsil) CALL phescf()
     !
     !  IF only_init is .true. the code computes only the
     !  initialization parts.
     !
     IF (only_init) THEN
        where_rec='only_init'
        rec_code=-1000
        GOTO 100
     ENDIF
     !
     !  phonon perturbation
     !
     IF ( trans ) THEN
        !
        CALL phqscf()
#if defined(QE_DCU_LR_GRID)
        CALL ph_collect_partials()
#endif
        IF (lmultipole) CALL write_drhoun()
        IF (.NOT. lmultipole) CALL dynmatrix_new(iq)
        !
     END IF
     !
     CALL rotate_dvscf_star(iq)
     !
     !  electron-phonon interaction
     !
     IF ( elph ) THEN
        !
        IF ( .NOT. trans ) THEN
           !
           CALL dvanqq()
           IF ( elph_mat ) THEN
              CALL ep_matrix_element_wannier()
           ELSE
              CALL elphon()
              IF (.NOT. elph_ahc) CALL rediagonalize_dyn () 
           END IF
           !
        END IF
        !
        IF ( elph_mat ) THEN
           CALL elphsum_wannier(iq)
        ELSEIF( elph_simple ) THEN
           CALL elphsum_simple()
        ELSEIF( elph_epa ) THEN
           CALL elphfil_epa(iq)
        ELSEIF( elph_yambo ) THEN
           CALL elph_yambo_eval_and_IO()
        ELSEIF(elph_tetra == 1) THEN
           CALL elph_tetra_lambda()
        ELSEIF(elph_tetra == 2) THEN
           CALL elph_tetra_gamma()
        ELSEIF(elph_tetra == 3) THEN
           CALL elph_scdft()
        ELSEIF( elph_ahc ) THEN
           CALL elph_do_ahc()
        ELSEIF( elph_print ) THEN
           CALL elph_prt()
        ELSE
           CALL elphsum()
        END IF
        !
     END IF
     !
     ! ... cleanup of the variables for the next q point
     !
100  CALL clean_pw_ph(iq)
     !
  END DO

  call wfck2r_clean_files()

END SUBROUTINE do_phonon

#if defined(QE_DCU_LR_GRID)
! Optional in-process finalization for independent, single-process Gamma
! workers sharing a fresh working directory. Read exactly the XML records
! used by phq_recover, in its original order. Leave dynmatrix_new unchanged.
SUBROUTINE ph_collect_partials()
  USE kinds, ONLY : DP
  USE iso_c_binding, ONLY : c_int
  USE mp_world, ONLY : nproc
  USE io_files, ONLY : prefix
  USE disp, ONLY : nqs
  USE control_ph, ONLY : current_iq, tmp_dir_ph, recover, zue, zeu, epsil, &
                         ldisp, start_irr, last_irr, lmultipole
  USE control_lr, ONLY : lgamma, lgamma_gamma
  USE modes, ONLY : nirr
  USE partial, ONLY : done_irr
  USE dynmat, ONLY : dyn, dyn_rec
  USE ph_restart, ONLY : ph_readfile
  USE el_phon, ONLY : elph
  USE io_global, ONLY : stdout
  IMPLICIT NONE
  INTERFACE
     FUNCTION pause_us(usec) BIND(C, NAME='usleep') RESULT(rc)
       IMPORT c_int
       INTEGER(c_int), VALUE :: usec
       INTEGER(c_int) :: rc
     END FUNCTION
  END INTERFACE
  CHARACTER(32) :: value, stem
  CHARACTER(LEN(tmp_dir_ph)) :: original, directory
  CHARACTER(:), ALLOCATABLE :: patterns, other
  INTEGER, PARAMETER :: interval_us=10000, max_wait=12000
  INTEGER :: rank, workers, unit, i, j, first, last, next, ierr, attempt
  LOGICAL :: ready

  CALL get_environment_variable('QE_PH_COLLECT_SIZE',value,status=ierr)
  IF (ierr==1) RETURN
  IF (ierr/=0) CALL errore('ph_collect','invalid size',1)
  IF (value=='0') RETURN
  workers=parse_index(value)
  CALL get_environment_variable('QE_PH_COLLECT_RANK',value,status=ierr)
  IF (ierr/=0) CALL errore('ph_collect','missing rank',1)
  rank=parse_index(value)
  IF (workers<2 .OR. workers>nirr .OR. rank<0 .OR. rank>=workers) &
       CALL errore('ph_collect','invalid worker layout',1)
  IF (nproc/=1 .OR. nqs/=1 .OR. .NOT.lgamma .OR. lgamma_gamma .OR. current_iq/=1 .OR. &
      ldisp .OR. recover .OR. zue .OR. zeu .OR. epsil .OR. elph .OR. lmultipole) &
       CALL errore('ph_collect','requires fresh single-process Gamma phonons',1)
  IF (start_irr<1 .OR. last_irr>nirr .OR. last_irr<start_irr) &
       CALL errore('ph_collect','need explicit contiguous range',1)
  IF (.NOT.ALL(done_irr(start_irr:last_irr))) CALL errore('ph_collect','incomplete worker',1)
  WRITE(stem,'(A,I0)') '.ph-collect-',rank
  OPEN(newunit=unit,file=TRIM(stem)//'.range',status='new',action='write')
  WRITE(unit,*) start_irr,last_irr
  WRITE(unit,'(A)') TRIM(tmp_dir_ph)
  CLOSE(unit)
  ! Publish only after all XML writers and the range descriptor have closed.
  OPEN(newunit=unit,file=TRIM(stem)//'.ready',status='new',action='write')
  CLOSE(unit)
  IF (rank/=0) RETURN

  original=tmp_dir_ph
  CALL read_patterns(original,patterns)
  dyn=CMPLX(0.0_DP,0.0_DP,kind=DP)
  done_irr=.FALSE.
  next=1
  DO i=0,workers-1
     WRITE(stem,'(A,I0)') '.ph-collect-',i
     DO attempt=1,max_wait
        INQUIRE(file=TRIM(stem)//'.ready',exist=ready)
        IF (ready) EXIT
        ierr=pause_us(INT(interval_us,c_int))
     END DO
     IF (.NOT.ready) CALL errore('ph_collect','worker timeout',1)
     OPEN(newunit=unit,file=TRIM(stem)//'.range',status='old',action='read')
     READ(unit,*) first,last
     READ(unit,'(A)') directory
     CLOSE(unit)
     IF (first/=next .OR. last<first .OR. last>nirr) &
          CALL errore('ph_collect','overlap or gap in worker ranges',1)
     IF (i>0) THEN
        CALL read_patterns(directory,other)
        IF (LEN(other)/=LEN(patterns) .OR. other/=patterns) &
             CALL errore('ph_collect','inconsistent displacement patterns',i)
     END IF
     tmp_dir_ph=directory
     IF (i==0) first=0
     DO j=first,last
        CALL ph_readfile('data_dyn',current_iq,j,ierr)
        IF (ierr/=0 .OR. .NOT.done_irr(j)) CALL errore('ph_collect','invalid partial',j+1)
        dyn=dyn+dyn_rec
     END DO
     next=last+1
  END DO
  tmp_dir_ph=original
  IF (next/=nirr+1) CALL errore('ph_collect','missing final range',1)
  WRITE(stdout,'(A,I0)') 'QE_PH_COLLECT assembled irreps=',nirr

CONTAINS

  INTEGER FUNCTION parse_index(text)
    CHARACTER(*), INTENT(IN) :: text
    INTEGER :: ios
    IF (LEN_TRIM(text)==0 .OR. VERIFY(TRIM(text),'0123456789')/=0) &
         CALL errore('ph_collect','expected decimal worker index or count',1)
    READ(text,*,iostat=ios) parse_index
    IF (ios/=0) CALL errore('ph_collect','worker index or count out of range',1)
  END FUNCTION

  SUBROUTINE read_patterns(folder,contents)
    CHARACTER(*), INTENT(IN) :: folder
    CHARACTER(:), ALLOCATABLE, INTENT(OUT) :: contents
    INTEGER :: fd, length, ios
    OPEN(newunit=fd,file=TRIM(folder)//TRIM(prefix)//'.phsave/patterns.1.xml', &
         status='old',action='read',access='stream',form='unformatted',iostat=ios)
    IF (ios/=0) CALL errore('ph_collect','missing patterns file',1)
    INQUIRE(unit=fd,size=length)
    IF (length<=0) CALL errore('ph_collect','invalid patterns size',1)
    ALLOCATE(CHARACTER(length) :: contents)
    READ(fd,iostat=ios) contents
    CLOSE(fd)
    IF (ios/=0) CALL errore('ph_collect','cannot read patterns',1)
  END SUBROUTINE
END SUBROUTINE ph_collect_partials
#endif
