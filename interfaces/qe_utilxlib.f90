!----------------------------------------------------------------------------------------
!
! Copyright (C) 2018-2025 ENVIRON (www.quantum-environ.org)
!
!----------------------------------------------------------------------------------------
!
!     This file is part of Environ version 3.1.1
!
!     Environ 3.1.1 is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 2 of the License, or
!     (at your option) any later version.
!
!----------------------------------------------------------------------------------------
!
! Utility modules and procedures of Environ when it is compiled as part of Quantum
! ESPRESSO.
!
! They have the names of the corresponding entities in the UtilXlib copy bundled with
! Environ, but forward to the UtilXlib of the host QE, which is the owner of the MPI
! buffers, of the clocks and of the error handling. The bundled copy is not compiled.
!
! Only the entities used by Environ are provided.
!
!----------------------------------------------------------------------------------------
MODULE env_util_param
    !------------------------------------------------------------------------------------
    !
    USE util_param, ONLY: DP
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_util_param
!----------------------------------------------------------------------------------------
MODULE env_mp
    !------------------------------------------------------------------------------------
    !
    USE mp, ONLY: env_mp_bcast => mp_bcast, &
                  env_mp_sum => mp_sum, &
                  env_mp_max => mp_max, &
                  env_mp_rank => mp_rank, &
                  env_mp_size => mp_size
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
CONTAINS
    !------------------------------------------------------------------------------------
    !>
    !! Number of processes and index of this process in a communicator.
    !! Unlike mp_start, it does not allocate the communication buffers, which the
    !! host program has already initialized.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE env_mp_start(numtask, taskid, group)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: group
        !
        INTEGER, INTENT(OUT) :: numtask, taskid
        !
        !--------------------------------------------------------------------------------
        !
        numtask = env_mp_size(group)
        taskid = env_mp_rank(group)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE env_mp_start
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE env_mp
!----------------------------------------------------------------------------------------
!>
!! The communication buffers belong to the host program: nothing to release
!!
!----------------------------------------------------------------------------------------
SUBROUTINE env_deallocate_buffers()
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    !------------------------------------------------------------------------------------
END SUBROUTINE env_deallocate_buffers
!----------------------------------------------------------------------------------------
SUBROUTINE env_start_clock(label)
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: label
    !
    !------------------------------------------------------------------------------------
    !
    CALL start_clock(label)
    !
    !------------------------------------------------------------------------------------
END SUBROUTINE env_start_clock
!----------------------------------------------------------------------------------------
SUBROUTINE env_stop_clock(label)
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: label
    !
    !------------------------------------------------------------------------------------
    !
    CALL stop_clock(label)
    !
    !------------------------------------------------------------------------------------
END SUBROUTINE env_stop_clock
!----------------------------------------------------------------------------------------
SUBROUTINE env_print_clock(label)
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: label
    !
    !------------------------------------------------------------------------------------
    !
    CALL print_clock(label)
    !
    !------------------------------------------------------------------------------------
END SUBROUTINE env_print_clock
!----------------------------------------------------------------------------------------
SUBROUTINE env_errore(calling_routine, message, ierr)
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    CHARACTER(LEN=*), INTENT(IN) :: calling_routine, message
    INTEGER, INTENT(IN) :: ierr
    !
    !------------------------------------------------------------------------------------
    !
    CALL errore(calling_routine, message, ierr)
    !
    !------------------------------------------------------------------------------------
END SUBROUTINE env_errore
!----------------------------------------------------------------------------------------
FUNCTION env_find_free_unit()
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    INTEGER :: env_find_free_unit
    !
    INTEGER, EXTERNAL :: find_free_unit
    !
    !------------------------------------------------------------------------------------
    !
    env_find_free_unit = find_free_unit()
    !
    !------------------------------------------------------------------------------------
END FUNCTION env_find_free_unit
!----------------------------------------------------------------------------------------
