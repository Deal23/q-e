!
! This file is distributed under the terms of the GNU General Public
! License. See the file `License' in the root directory of this distribution.
!
MODULE shared_pulay
  !! Share the static USPP response among independent Gamma collector
  !! workers. The caller supplies identical SCF data and a fresh directory.
  USE kinds, ONLY : DP
  USE iso_c_binding, ONLY : c_int, c_double_complex, c_ptr, c_associated, c_f_pointer
  USE io_global, ONLY : stdout
  USE modes, ONLY : u
  USE fft_base, ONLY : dfftp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: begin_pulay, publish_pulay, load_shared_pulay
  LOGICAL, PUBLIC, PROTECTED, SAVE :: sharing = .FALSE.
  COMPLEX(DP), POINTER, CONTIGUOUS, PUBLIC, SAVE :: shared_density(:,:) => NULL()
  INTEGER, SAVE :: rows, columns
  INTERFACE
     FUNCTION map_fields(writer, n, m, grid, patterns) BIND(C, NAME='qe_ph_pulay_map') RESULT(p)
       IMPORT c_int, c_ptr, c_double_complex
       INTEGER(c_int), VALUE :: writer, n, m
       INTEGER(c_int), INTENT(IN) :: grid(3)
       COMPLEX(c_double_complex), INTENT(IN) :: patterns(*)
       TYPE(c_ptr) :: p
     END FUNCTION
     INTEGER(c_int) FUNCTION publish() BIND(C, NAME='qe_ph_pulay_publish')
       IMPORT c_int
     END FUNCTION
  END INTERFACE
CONTAINS
  SUBROUTINE begin_pulay(reader)
    USE ions_base, ONLY : nat
    USE units_ph, ONLY : lrdrhous
    USE control_lr, ONLY : lgamma, lgamma_gamma, reduce_io, rec_code_read
    USE control_ph, ONLY : current_iq, ldisp, start_irr, last_irr, trans, recover, &
                           zue, zeu, epsil, lmultipole, all_done
    USE el_phon, ONLY : elph
    USE disp, ONLY : nqs
    USE partial, ONLY : comp_irr, nat_todo_input
    USE modes, ONLY : nirr
    USE noncollin_module, ONLY : noncolin, nspin_mag
    USE paw_variables, ONLY : okpaw
    USE uspp, ONLY : okvan
    USE mp_world, ONLY : nproc
    USE two_chem, ONLY : twochem
    USE ldaU, ONLY : lda_plus_u
    USE constrained_dfpt, ONLY : cdfpt
    LOGICAL, INTENT(OUT) :: reader
    CHARACTER(32) :: flag
    INTEGER :: ios, rank, workers
    !
    reader = .FALSE.
    CALL get_environment_variable('QE_PH_SHARE_PRD', flag, STATUS=ios)
    IF (ios == 1) RETURN
    IF (ios == 0 .AND. flag == '0') RETURN
    IF (ios /= 0 .OR. flag /= '1' .OR. sharing) &
       CALL errore('begin_pulay','invalid or repeated sharing request',1)
    workers = worker_index('QE_PH_COLLECT_SIZE')
    rank = worker_index('QE_PH_COLLECT_RANK')
    IF (workers < 2 .OR. workers > nirr .OR. rank >= workers .OR. start_irr < 1 .OR. &
        last_irr > nirr .OR. last_irr < start_irr) CALL errore('begin_pulay','invalid collector layout',1)
    IF (nproc /= 1 .OR. nqs /= 1 .OR. current_iq /= 1 .OR. .NOT. lgamma .OR. lgamma_gamma .OR. &
        ldisp .OR. recover .OR. epsil .OR. zeu .OR. zue .OR. elph .OR. lmultipole .OR. .NOT. trans .OR. &
        all_done .OR. rec_code_read >= -20 .OR. nat_todo_input /= 0 .OR. .NOT. reduce_io) &
       CALL errore('begin_pulay','requires a fresh Gamma collector run with reduce_io',1)
    IF (.NOT. okvan .OR. okpaw .OR. noncolin .OR. nspin_mag /= 1 .OR. twochem .OR. lda_plus_u .OR. cdfpt) &
       CALL errore('begin_pulay','requires scalar USPP response',1)
    reader = rank /= 0
    IF (reader .EQV. (start_irr == 1)) CALL errore('begin_pulay','worker zero must own the first irrep',1)
    IF (reader .AND. comp_irr(0)) CALL errore('begin_pulay','reader needs the irrep-zero matrix',1)
    rows = lrdrhous
    columns = 3 * nat
    IF (rows /= dfftp%nnr .OR. SIZE(u,1) /= columns .OR. SIZE(u,2) /= columns) &
       CALL errore('begin_pulay','incompatible density or pattern shape',1)
    sharing = .TRUE.
    IF (reader) RETURN
    CALL attach(1_c_int)
    WRITE(stdout,'(A,2I10)') 'PRD owner rows/columns ', rows, columns
  END SUBROUTINE

  INTEGER FUNCTION worker_index(name)
    CHARACTER(*), INTENT(IN) :: name
    CHARACTER(9) :: value
    INTEGER :: ios
    CALL get_environment_variable(name, value, STATUS=ios)
    IF (ios /= 0 .OR. LEN_TRIM(value) == 0 .OR. VERIFY(TRIM(value),'0123456789') /= 0) &
       CALL errore('begin_pulay','missing or invalid '//name,1)
    READ(value,*) worker_index
  END FUNCTION

  SUBROUTINE attach(writer)
    INTEGER(c_int), INTENT(IN) :: writer
    TYPE(c_ptr) :: p
    INTEGER(c_int) :: grid(3)
    grid = [dfftp%nr1, dfftp%nr2, dfftp%nr3]
    p = map_fields(writer, INT(rows,c_int), INT(columns,c_int), grid, u)
    IF (.NOT. c_associated(p)) CALL errore('shared_pulay','failed to map or verify shared density',1)
    CALL c_f_pointer(p, shared_density, [rows, columns])
  END SUBROUTINE

  SUBROUTINE publish_pulay(written)
    INTEGER, INTENT(IN) :: written
    IF (written /= columns) CALL errore('publish_pulay','incomplete response',1)
    IF (publish() /= 0) CALL errore('publish_pulay','cannot publish response',1)
    WRITE(stdout,'(A)') 'PRD committed'
  END SUBROUTINE

  SUBROUTINE load_shared_pulay(offset, correction)
    INTEGER, INTENT(IN) :: offset
    COMPLEX(DP), INTENT(OUT) :: correction(:,:,:)
    INTEGER :: first, last, t0, t1, hz
    first = offset + 1
    last = offset + SIZE(correction,3)
    IF (first < 1 .OR. last > columns .OR. SIZE(correction,1) /= rows .OR. SIZE(correction,2) /= 1) &
       CALL errore('load_shared_pulay','incompatible correction',1)
    IF (.NOT. ASSOCIATED(shared_density)) THEN
       CALL system_clock(t0,hz)
       CALL attach(0_c_int)
       CALL system_clock(t1)
       WRITE(stdout,'(A,2I10,A,F10.3)') 'PRD reader rows/columns ', rows, columns, ' wait_s=', REAL(t1-t0,DP)/hz
       WRITE(stdout,'(A,2I5)') 'PRD after initial solve ', first, last
    ENDIF
    correction(:,1,:) = shared_density(:,first:last)
  END SUBROUTINE
END MODULE
