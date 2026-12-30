!----------------------------------------------------------------------------------------
!
! Copyright (C) 2018-2022 ENVIRON (www.quantum-environ.org)
!
!----------------------------------------------------------------------------------------
!
!     This file is part of Environ version 3.0
!
!     Environ 3.0 is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 2 of the License, or
!     (at your option) any later version.
!
!     Environ 3.0 is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more detail, either the file
!     `License' in the root directory of the present distribution, or
!     online at <http://www.gnu.org/licenses/>.
!
!----------------------------------------------------------------------------------------
!
! Authors: Francesco Nattino  (THEOS and NCCR-MARVEL, EPFL)
!          Oliviero Andreussi (Department of Physics, UNT)
!          Nicola Marzari     (THEOS and NCCR-MARVEL, EPFL)
!          Edan Bainglass     (Department of Physics, UNT)
!
!----------------------------------------------------------------------------------------
!>
!!
!----------------------------------------------------------------------------------------
MODULE class_solver_gradient
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE environ_param, ONLY: DP, e2, fpi
    !
    USE class_density
    USE class_gradient
    !
    USE class_core_container
    !
    USE class_core_fft
    !
    USE class_solver_direct
    USE class_solver_iterative
    !
    USE class_charges
    USE class_dielectric
    USE class_electrolyte
    USE class_semiconductor
    !
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    PRIVATE
    !
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    TYPE, EXTENDS(solver_iterative), PUBLIC :: solver_gradient
        !--------------------------------------------------------------------------------
        !
        LOGICAL :: lconjugate
        CHARACTER(LEN=80) :: step_type
        REAL(DP) :: step
        CHARACTER(LEN=80) :: preconditioner
        CHARACTER(LEN=80) :: screening_type
        REAL(DP) :: screening
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE, PRIVATE :: create_solver_gradient
        PROCEDURE :: init => init_solver_gradient
        !
        PROCEDURE :: generalized_charges
        PROCEDURE :: generalized_density
        !
        PROCEDURE :: linearized_pb_charges
        PROCEDURE :: linearized_pb_density
        !
        PROCEDURE, PRIVATE :: generalized_none
        PROCEDURE, PRIVATE :: generalized_sqrt
        PROCEDURE, PRIVATE :: generalized_left
        !
        PROCEDURE, PRIVATE :: linearized_pb_sqrt
        !
        !--------------------------------------------------------------------------------
    END TYPE solver_gradient
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
CONTAINS
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                   ADMIN METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE create_solver_gradient(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_solver_gradient'
        !
        !--------------------------------------------------------------------------------
        !
        this%lconjugate = .FALSE.
        this%step_type = ''
        this%step = 0.D0
        this%preconditioner = ''
        this%screening_type = ''
        this%screening = 0.D0
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_solver_gradient
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_solver_gradient(this, lconjugate, step_type, step, preconditioner, &
                                    screening_type, screening, cores, direct, maxiter, &
                                    tol, auxiliary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(core_container), INTENT(IN) :: cores
        TYPE(solver_direct), INTENT(IN) :: direct
        LOGICAL, INTENT(IN) :: lconjugate
        INTEGER, INTENT(IN) :: maxiter
        REAL(DP), INTENT(IN) :: tol, step, screening
        CHARACTER(LEN=*), INTENT(IN) :: step_type, preconditioner, screening_type
        CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: auxiliary
        !
        CLASS(solver_gradient), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create_solver_gradient()
        !
        CALL this%init_iterative(cores, direct, maxiter, tol, auxiliary)
        !
        IF (lconjugate) THEN
            this%solver_type = 'cg'
        ELSE
            this%solver_type = 'sd'
        END IF
        !
        this%lconjugate = lconjugate
        this%step_type = step_type
        this%step = step
        this%preconditioner = preconditioner
        this%screening_type = screening_type
        this%screening = screening
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_solver_gradient
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                   SOLVER METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE generalized_charges(this, charges, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_charges), INTENT(INOUT) :: charges
        !
        CHARACTER(LEN=80) :: routine = 'generalized_charges'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        v%of_r = 0.D0
        !
        !--------------------------------------------------------------------------------
        ! The solvers other than the sqrt-preconditioned one read fields of the
        ! dielectric on the host
        !
        IF (this%preconditioner /= 'sqrt') CALL charges%dielectric%sync_host()
        !
        IF (this%auxiliary == 'none') THEN
            !
            SELECT CASE (this%preconditioner) ! #TODO none and left need work
                !
            CASE ('none')
                !
                CALL this%generalized_none(charges%density, charges%dielectric, v, &
                                           charges%electrolyte, charges%semiconductor)
                !
            CASE ('sqrt')
                !
                CALL this%generalized_sqrt(charges%density, charges%dielectric, v, &
                                           charges%electrolyte, charges%semiconductor)
                !
            CASE ('left')
                !
                CALL this%generalized_left(charges%density, charges%dielectric, v, &
                                           charges%electrolyte, charges%semiconductor)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected 'preconditioner'", 1)
                !
            END SELECT
            !
        ELSE
            !
            CALL io%error(routine, "Option not yet implemented", 1)
            !
            ! CALL generalized_rhoaux(charges, dielectric, v) #TODO future-work
            !
        END IF
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE generalized_charges
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE generalized_density(this, charges, dielectric, v, electrolyte, &
                                   semiconductor)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_electrolyte), OPTIONAL, INTENT(IN) :: electrolyte
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_dielectric), INTENT(INOUT) :: dielectric
        TYPE(environ_semiconductor), OPTIONAL, INTENT(INOUT) :: semiconductor
        !
        CHARACTER(LEN=80) :: routine = 'generalized_density'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        v%of_r = 0.D0
        !
        !--------------------------------------------------------------------------------
        ! The solvers other than the sqrt-preconditioned one read fields of the
        ! dielectric on the host
        !
        IF (this%preconditioner /= 'sqrt') CALL dielectric%sync_host()
        !
        IF (this%auxiliary == 'none') THEN
            !
            SELECT CASE (this%preconditioner) ! #TODO none and left need work
                !
            CASE ('none')
                CALL this%generalized_none(charges, dielectric, v, electrolyte)
                !
            CASE ('sqrt')
                CALL this%generalized_sqrt(charges, dielectric, v, electrolyte)
                !
            CASE ('left')
                CALL this%generalized_left(charges, dielectric, v, electrolyte)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected 'preconditioner'", 1)
                !
            END SELECT
            !
        ELSE
            !
            CALL io%error(routine, "Option not yet implemented", 1)
            !
            ! CALL generalized_rhoaux(charges, dielectric, v) #TODO future-work
            !
        END IF
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE generalized_density
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE linearized_pb_charges(this, charges, v, screening)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), OPTIONAL, INTENT(IN) :: screening
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_charges), INTENT(INOUT) :: charges
        !
        TYPE(environ_density) :: local_screening
        !
        CHARACTER(LEN=80) :: routine = 'linearized_pb_charges'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        CALL local_screening%init(v%cell)
        !
        IF (PRESENT(screening)) THEN
            local_screening%of_r = screening%of_r ! external screening
        ELSE
            !
            !----------------------------------------------------------------------------
            ! Screening as in linearized pb problem
            !
            ASSOCIATE (base => charges%electrolyte%base, &
                       electrolyte => charges%electrolyte)
                !
                IF (base%electrolyte_entropy == 'ions' .AND. base%cionmax > 0.D0) THEN
                    !
                    local_screening%of_r = &
                        base%k2 / e2 / fpi * electrolyte%gamma%of_r / &
                        (1.D0 - SUM(base%ioncctype%cbulk) / base%cionmax * &
                         (1.D0 - electrolyte%gamma%of_r))
                    !
                ELSE
                    local_screening%of_r = base%k2 / e2 / fpi * electrolyte%gamma%of_r
                END IF
                !
            END ASSOCIATE
            !
        END IF
        !
        IF (this%auxiliary == 'none') THEN
            !
            IF (ASSOCIATED(charges%dielectric)) THEN
                !
                SELECT CASE (this%preconditioner)
                    !
                CASE ('sqrt')
                    !
                    CALL this%linearized_pb_sqrt(charges%density, local_screening, v, &
                                                 charges%dielectric)
                    !
                CASE DEFAULT
                    CALL io%error(routine, "Unexpected 'preconditioner'", 1)
                    !
                END SELECT
                !
            ELSE
                !
                CALL this%linearized_pb_sqrt(charges%density, local_screening, v)
                !
            END IF
            !
        ELSE
            CALL io%error(routine, "Option not yet implemented", 1)
        END IF
        !
        CALL local_screening%destroy()
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE linearized_pb_charges
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE linearized_pb_density(this, charges, electrolyte, v, dielectric, &
                                     screening)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_electrolyte), INTENT(IN) :: electrolyte
        TYPE(environ_density), OPTIONAL, INTENT(IN) :: screening
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_dielectric), OPTIONAL, INTENT(INOUT) :: dielectric
        !
        TYPE(environ_density) :: local_screening
        !
        CHARACTER(LEN=80) :: routine = 'linearized_pb_density'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        CALL local_screening%init(v%cell)
        !
        IF (PRESENT(screening)) THEN
            local_screening%of_r = screening%of_r ! external screening
        ELSE
            !
            !----------------------------------------------------------------------------
            ! Screening as in linearized pb problem
            !
            ASSOCIATE (base => electrolyte%base)
                !
                IF (base%electrolyte_entropy == 'ions' .AND. base%cionmax > 0.D0) THEN
                    !
                    local_screening%of_r = &
                        base%k2 / e2 / fpi * electrolyte%gamma%of_r / &
                        (1.D0 - SUM(base%ioncctype%cbulk) / &
                         base%cionmax * (1.D0 - electrolyte%gamma%of_r))
                    !
                ELSE
                    local_screening%of_r = base%k2 / e2 / fpi * electrolyte%gamma%of_r
                END IF
                !
            END ASSOCIATE
            !
        END IF
        !
        IF (this%auxiliary == 'none') THEN
            !
            IF (PRESENT(dielectric)) THEN
                !
                SELECT CASE (this%preconditioner)
                    !
                CASE ('sqrt')
                    !
                    CALL this%linearized_pb_sqrt(charges, local_screening, v, &
                                                 dielectric)
                    !
                CASE DEFAULT
                    CALL io%error(routine, "Unexpected 'preconditioner'", 1)
                    !
                END SELECT
                !
            ELSE
                CALL this%linearized_pb_sqrt(charges, local_screening, v)
            END IF
            !
        ELSE
            CALL io%error(routine, "Option not yet implemented", 1)
        END IF
        !
        CALL local_screening%destroy()
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE linearized_pb_density
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                              PRIVATE SOLVER METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE generalized_none(this, charges, dielectric, v, electrolyte, semiconductor)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_dielectric), INTENT(IN) :: dielectric
        TYPE(environ_electrolyte), OPTIONAL, INTENT(IN) :: electrolyte
        TYPE(environ_semiconductor), OPTIONAL, INTENT(IN) :: semiconductor
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        INTEGER :: i
        REAL(DP) :: rznew, rzold, alpha, beta, pAp, delta_qm, delta_en
        TYPE(environ_density) :: r, z, p, Ap, l
        TYPE(environ_gradient) :: g
        !
        CHARACTER(LEN=80) :: routine = 'generalized_none'
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1000)
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(charges%cell, dielectric%epsilon%cell)) &
            CALL io%error(routine, "Inconsistent cells of input fields", 1)
        !
        IF (.NOT. ASSOCIATED(charges%cell, v%cell)) &
            CALL io%error(routine, "Inconsistent cells for charges and potential", 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => charges%cell, &
                   gradeps => dielectric%gradient, &
                   maxiter => this%maxiter, &
                   tolvelect => this%tol)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities
            !
            CALL r%init(cell)
            !
            CALL z%init(cell)
            !
            CALL p%init(cell)
            !
            CALL Ap%init(cell)
            !
            CALL g%init(cell)
            !
            CALL l%init(cell)
            !
            !----------------------------------------------------------------------------
            ! Starting guess from new input and previous solution(s)
            !
            IF (v%lupdate) THEN
                v%lupdate = .FALSE.
            END IF
            !
            IF (.NOT. v%lupdate) THEN
                v%lupdate = .TRUE.
                v%of_r = 0.D0
                r = charges
                rzold = 0.D0
            END IF
            !
            !----------------------------------------------------------------------------
            ! Write output table column headers
            !
            IF (io%lnode) THEN
                !
                IF (io%verbosity >= 3) THEN
                    WRITE (io%debug_unit, 1001)
                ELSE IF (io%verbosity >= 1) THEN
                    WRITE (io%debug_unit, 1002)
                END IF
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Start gradient descent
            !
            DO i = 1, maxiter
                !
                !------------------------------------------------------------------------
                ! Apply preconditioner to new state
                !
                z%of_r = r%of_r ! no preconditioner
                !
                rznew = r%scalar_product(z)
                !
                IF (ABS(rznew) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                !------------------------------------------------------------------------
                ! Conjugate gradient or steepest descent input
                !
                IF (this%lconjugate .AND. ABS(rzold) > 1.D-30) THEN
                    beta = rznew / rzold
                ELSE
                    beta = 0.D0
                END IF
                !
                rzold = rznew
                p%of_r = z%of_r + beta * p%of_r
                !
                !------------------------------------------------------------------------
                ! Apply operator to conjugate direction
                ! NOTE: the following steps should be extended to account for
                !       different cores
                !
                CALL this%cores%derivatives%gradient(p, g)
                !
                CALL this%cores%derivatives%laplacian(p, l)
                !
                Ap%of_r = dielectric%epsilon%of_r * l%of_r + &
                          gradeps%of_r(1, :) * g%of_r(1, :) + &
                          gradeps%of_r(2, :) * g%of_r(2, :) + &
                          gradeps%of_r(3, :) * g%of_r(3, :)
                !
                Ap%of_r = -Ap%of_r / fpi / e2
                !
                !------------------------------------------------------------------------
                ! Step downhill
                !
                pAp = p%scalar_product(Ap)
                alpha = rzold / pAp
                !
                v%of_r = v%of_r + alpha * p%of_r
                r%of_r = r%of_r - alpha * Ap%of_r
                !
                delta_en = r%euclidean_norm()
                delta_qm = r%quadratic_mean()
                !
                !------------------------------------------------------------------------
                ! Print iteration results
                !
                IF (io%lnode) THEN
                    !
                    IF (io%verbosity >= 3) THEN
                        !
                        WRITE (io%debug_unit, 1003) &
                            i, alpha, beta, rznew, rzold, pAp, delta_qm, delta_en, &
                            tolvelect
                        !
                    ELSE IF (io%verbosity >= 1) THEN
                        !
                        WRITE (io%debug_unit, 1004) &
                            i, alpha, beta, delta_qm, delta_en, tolvelect
                        !
                    END IF
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! If residual is small enough exit
                !
                IF (delta_en < tolvelect .AND. i > 0) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1005)
                    !
                    EXIT
                    !
                ELSE IF (i == maxiter) THEN
                    IF (io%lnode) WRITE (io%unit, 1006)
                END IF
                !
            END DO
            !
            IF (io%lstdout .AND. io%verbosity >= 1) WRITE (io%unit, 1007) delta_en, i
            !
            !----------------------------------------------------------------------------
            ! Clean up local densities
            !
            CALL l%destroy()
            !
            CALL g%destroy()
            !
            CALL r%destroy()
            !
            CALL z%destroy()
            !
            CALL p%destroy()
            !
            CALL Ap%destroy()
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(/, 4('%'), " COMPUTE ELECTROSTATIC POTENTIAL ", 43('%'),/)
        !
1001    FORMAT("   i | " &
               "     alpha     |      beta      |      rznew     |      rzold     | " &
               "      pAp      |    delta_qm    |    delta_en    |       tol", /, &
               1X, 139('-'))
        !
1002    FORMAT("   i | " &
               "     alpha     |      beta      |       pAp      |    delta_qm    | " &
               "   delta_en    |       tol", /, 1X, 105('-'))
        !
1003    FORMAT(1X, I3, 8(" | ", E14.6))
        !
1004    FORMAT(1X, I3, 6(" | ", E14.6))
        !
1005    FORMAT(/, " Charges are converged, EXIT")
        !
1006    FORMAT(" Warning: Polarization charge not converged",/)
        !
1007    FORMAT("     Polarization accuracy =", 1PE8.1, ", # of iterations = ", i3)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE generalized_none
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE generalized_sqrt(this, charges, dielectric, v, electrolyte, semiconductor)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_dielectric), INTENT(IN) :: dielectric
        TYPE(environ_electrolyte), OPTIONAL, INTENT(IN) :: electrolyte
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_semiconductor), OPTIONAL, INTENT(INOUT) :: semiconductor
        !
        INTEGER :: i, nnr, ir_end
        REAL(DP) :: rznew, rzold, alpha, beta, pAp, delta_qm, delta_en, shift
        TYPE(environ_density) :: r, z, p, Ap, invsqrt
        !
        CHARACTER(LEN=80) :: routine = 'generalized_sqrt'
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1100)
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(charges%cell, dielectric%epsilon%cell)) &
            CALL io%error(routine, "Inconsistent cells of input fields", 1)
        !
        IF (.NOT. ASSOCIATED(charges%cell, v%cell)) &
            CALL io%error(routine, "Inconsistent cells for charges and potential", 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => charges%cell, &
                   b => charges, &
                   factsqrt => dielectric%factsqrt, &
                   maxiter => this%maxiter, &
                   tolvelect => this%tol)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities: all of them are written in full by the
            ! kernels below before they are read
            !
            CALL invsqrt%init(cell, zero=.FALSE.)
            !
            CALL r%init(cell, zero=.FALSE.)
            !
            CALL z%init(cell, zero=.FALSE.)
            !
            CALL p%init(cell, zero=.FALSE.)
            !
            CALL Ap%init(cell, zero=.FALSE.)
            !
            !----------------------------------------------------------------------------
            ! The solver works on the device when compiled with OpenACC: the potential,
            ! the charges and the fields of the dielectric are placed there (the latter
            ! are found there if the dielectric keeps them on the device), the work
            ! fields are created there, and the Poisson solver, its corrections and
            ! the kernels below find them all there. A copy of the potential that an
            ! earlier solve left on the device is removed first: a nested solver calls
            ! this one several times, and the host values are the current ones.
            !
            nnr = cell%nnr
            ir_end = cell%ir_end
            !
            CALL v%device_release()
            !
            CALL v%device_enter(.TRUE.)
            !
            CALL b%device_enter(.TRUE.)
            !
            CALL factsqrt%device_enter(.TRUE.)
            !
            CALL dielectric%epsilon%device_enter(.TRUE.)
            !
            CALL r%device_enter(.FALSE.)
            !
            CALL z%device_enter(.FALSE.)
            !
            CALL p%device_enter(.FALSE.)
            !
            CALL Ap%device_enter(.FALSE.)
            !
            CALL invsqrt%device_enter(.FALSE.)
            !
            CALL pcg_invsqrt(nnr, dielectric%epsilon%of_r, invsqrt%of_r)
            !
            CALL dielectric%epsilon%device_delete()
            !
            CALL pcg_zero(nnr, p%of_r)
            !
            CALL pcg_zero(nnr, Ap%of_r)
            !
            !----------------------------------------------------------------------------
            ! Starting guess from new input and previous solution(s)
            !
            IF (v%lupdate) THEN
                !
                CALL pcg_residual(nnr, b%of_r, factsqrt%of_r, v%of_r, r%of_r)
                !
                !------------------------------------------------------------------------
                ! Preconditioning step
                !
                CALL pcg_multiply(nnr, r%of_r, invsqrt%of_r, z%of_r)
                !
                CALL this%direct%poisson(z, z, electrolyte, semiconductor)
                !
                CALL pcg_scale(nnr, invsqrt%of_r, z%of_r)
                !
                rzold = pcg_dot(ir_end, r%of_r, z%of_r)
                !
                CALL env_mp_sum(rzold, cell%dfft%comm)
                !
                rzold = rzold * cell%domega
                !
                IF (ABS(rzold) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                CALL pcg_guess_residual(nnr, factsqrt%of_r, v%of_r, z%of_r, r%of_r)
                !
                delta_en = pcg_dot(ir_end, r%of_r, r%of_r)
                !
                CALL env_mp_sum(delta_en, cell%dfft%comm)
                !
                delta_qm = SQRT(delta_en / cell%nnt)
                !
                IF (delta_en < 1.D-02) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) &
                        WRITE (io%debug_unit, 1101) delta_en
                    !
                    CALL pcg_copy(nnr, z%of_r, v%of_r)
                    !
                ELSE
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) &
                        WRITE (io%debug_unit, 1102) delta_en
                    !
                    v%lupdate = .FALSE.
                END IF
                !
            END IF
            !
            IF (.NOT. v%lupdate) THEN
                v%lupdate = .TRUE.
                !
                CALL pcg_zero(nnr, v%of_r)
                !
                CALL pcg_copy(nnr, b%of_r, r%of_r)
                !
                rzold = 0.D0
            END IF
            !
            CALL b%device_delete()
            !
            !----------------------------------------------------------------------------
            ! Write output table column headers
            !
            IF (io%lnode) THEN
                !
                IF (io%verbosity >= 3) THEN
                    WRITE (io%debug_unit, 1103)
                ELSE IF (io%verbosity >= 1) THEN
                    WRITE (io%debug_unit, 1104)
                END IF
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Start gradient descent
            !
            DO i = 1, maxiter
                !
                !------------------------------------------------------------------------
                ! Apply preconditioner to new state
                !
                CALL pcg_multiply(nnr, r%of_r, invsqrt%of_r, z%of_r)
                !
                CALL this%direct%poisson(z, z, electrolyte, semiconductor)
                !
                CALL pcg_scale(nnr, invsqrt%of_r, z%of_r)
                !
                rznew = pcg_dot(ir_end, r%of_r, z%of_r)
                !
                CALL env_mp_sum(rznew, cell%dfft%comm)
                !
                rznew = rznew * cell%domega
                !
                IF (ABS(rznew) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                !------------------------------------------------------------------------
                ! Conjugate gradient or steepest descent input
                !
                IF (this%lconjugate .AND. ABS(rzold) > 1.D-30) THEN
                    beta = rznew / rzold
                ELSE
                    beta = 0.D0
                END IF
                !
                rzold = rznew
                !
                !------------------------------------------------------------------------
                ! New conjugate direction p and operator applied to it, Ap
                !
                CALL pcg_directions(nnr, beta, z%of_r, r%of_r, factsqrt%of_r, p%of_r, &
                                    Ap%of_r)
                !
                !------------------------------------------------------------------------
                ! Step downhill
                !
                pAp = pcg_dot(ir_end, p%of_r, Ap%of_r)
                !
                CALL env_mp_sum(pAp, cell%dfft%comm)
                !
                pAp = pAp * cell%domega
                alpha = rzold / pAp
                !
                CALL pcg_step(nnr, alpha, p%of_r, Ap%of_r, v%of_r, r%of_r)
                !
                delta_en = pcg_dot(ir_end, r%of_r, r%of_r)
                !
                CALL env_mp_sum(delta_en, cell%dfft%comm)
                !
                delta_qm = SQRT(delta_en / cell%nnt)
                !
                !------------------------------------------------------------------------
                ! Print iteration results
                !
                IF (io%lnode) THEN
                    !
                    IF (io%verbosity >= 3) THEN
                        !
                        WRITE (io%debug_unit, 1105) &
                            i, alpha, beta, rznew, rzold, pAp, delta_qm, delta_en, &
                            tolvelect
                        !
                    ELSE IF (io%verbosity >= 1) THEN
                        !
                        WRITE (io%debug_unit, 1106) &
                            i, alpha, pAp, rzold, delta_qm, delta_en, tolvelect
                        !
                    END IF
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! If residual is small enough exit
                !
                IF (delta_en < tolvelect .AND. i > 0) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1107)
                    !
                    EXIT
                    !
                ELSE IF (i == maxiter) THEN
                    IF (io%lnode) WRITE (io%unit, 1108)
                END IF
                !
            END DO
            !
            !----------------------------------------------------------------------------
            ! In PBC the potential need to have zero average
            !
            IF (.NOT. (this%cores%internal_correction .OR. &
                       this%cores%has_corrections)) THEN
                !
                shift = pcg_sum(cell%ir_end, v%of_r)
                !
                CALL env_mp_sum(shift, cell%dfft%comm)
                !
                shift = -shift * cell%domega / cell%omega
                !
                CALL pcg_shift(nnr, shift, v%of_r)
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Bring the solution back to the host and release the device copies. The
            ! potential stays on the device as well if the caller asked for it.
            !
            IF (v%device_keep) THEN
                CALL v%device_leave()
            ELSE
                CALL v%device_copyout()
            END IF
            !
            CALL r%device_delete()
            !
            CALL z%device_delete()
            !
            CALL p%device_delete()
            !
            CALL Ap%device_delete()
            !
            CALL invsqrt%device_delete()
            !
            CALL factsqrt%device_delete()
            !
            IF (io%lstdout .AND. io%verbosity >= 1) WRITE (io%unit, 1109) delta_en, i
            !
            !----------------------------------------------------------------------------
            ! Clean up local densities
            !
            CALL r%destroy()
            !
            CALL z%destroy()
            !
            CALL p%destroy()
            !
            CALL Ap%destroy()
            !
            CALL invsqrt%destroy()
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        !
1100    FORMAT(/, 4('%'), " COMPUTE ELECTROSTATIC POTENTIAL ", 43('%'),/)
        !
1101    FORMAT(" Sqrt-preconditioned input guess with residual norm = ", E14.6,/)
        !
1102    FORMAT(" Warning: Bad guess with residual norm = ", E14.6, &
               ", reset to no guess",/)
        !
1103    FORMAT("   i | " &
               "     alpha     |      beta      |      rznew     |      rzold     | " &
               "      pAp      |    delta_qm    |    delta_en    |       tol", /, &
               1X, 139('-'))
        !
1104    FORMAT("   i | " &
               "     alpha     |       pAp      |      rzold     |    delta_qm    | " &
               "   delta_en    |       tol", /, 1X, 105('-'))
        !
1105    FORMAT(1X, I3, 8(" | ", E14.6))
        !
1106    FORMAT(1X, I3, 6(" | ", E14.6))
        !
1107    FORMAT(/, " Charges are converged, EXIT")
        !
1108    FORMAT(" Warning: Polarization charge not converged",/)
        !
1109    FORMAT("     Polarization accuracy =", 1PE8.1, ", # of iterations = ", i3)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE generalized_sqrt
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE generalized_left(this, charges, dielectric, v, electrolyte, semiconductor)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_dielectric), INTENT(IN) :: dielectric
        TYPE(environ_electrolyte), OPTIONAL, INTENT(IN) :: electrolyte
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_semiconductor), OPTIONAL, INTENT(INOUT) :: semiconductor
        !
        INTEGER :: i
        REAL(DP) :: rznew, rzold, alpha, beta, pAp, delta_en, delta_qm
        TYPE(environ_density) :: r, z, p, Ap
        TYPE(environ_gradient) :: g
        !
        CHARACTER(LEN=80) :: routine = 'generalized_left'
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1200)
        !
        !--------------------------------------------------------------------------------
        ! Check that fields have the same defintion domain
        !
        IF (.NOT. ASSOCIATED(charges%cell, dielectric%epsilon%cell)) &
            CALL io%error(routine, "Inconsistent cells of input fields", 1)
        !
        IF (.NOT. ASSOCIATED(charges%cell, v%cell)) &
            CALL io%error(routine, "Inconsistent cells for charges and potential", 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => charges%cell, &
                   gradeps => dielectric%gradient, &
                   maxiter => this%maxiter, &
                   tolvelect => this%tol)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities
            !
            CALL r%init(cell)
            !
            CALL z%init(cell)
            !
            CALL p%init(cell)
            !
            CALL Ap%init(cell)
            !
            CALL g%init(cell)
            !
            !----------------------------------------------------------------------------
            ! Starting guess from new input and previous solution(s)
            !
            v%of_r = 0.D0
            r%of_r = charges%of_r
            rzold = 0.D0
            !
            !----------------------------------------------------------------------------
            ! Write output table column headers
            !
            IF (io%lnode) THEN
                !
                IF (io%verbosity >= 3) THEN
                    WRITE (io%debug_unit, 1201)
                ELSE IF (io%verbosity >= 1) THEN
                    WRITE (io%debug_unit, 1202)
                END IF
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Start gradient descent
            !
            DO i = 1, maxiter
                !
                !------------------------------------------------------------------------
                ! Apply preconditioner to new state
                !
                z%of_r = r%of_r / dielectric%epsilon%of_r
                !
                CALL this%direct%poisson(z, z, electrolyte, semiconductor)
                !
                rznew = r%scalar_product(z)
                !
                IF (ABS(rznew) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                !------------------------------------------------------------------------
                ! Conjugate gradient or steepest descent input
                !
                IF (this%lconjugate .AND. ABS(rzold) > 1.D-30) THEN
                    beta = rznew / rzold
                ELSE
                    beta = 0.D0
                END IF
                !
                rzold = rznew
                p%of_r = z%of_r + beta * p%of_r
                !
                !------------------------------------------------------------------------
                ! Apply operator to conjugate direction
                ! NOTE: the following steps should be extended to account for
                !       different cores
                !
                CALL this%cores%derivatives%gradient(z, g)
                !
                g%of_r = g%of_r / fpi / e2
                !
                Ap%of_r = beta * Ap%of_r - r%of_r + &
                          gradeps%of_r(1, :) * g%of_r(1, :) + &
                          gradeps%of_r(2, :) * g%of_r(2, :) + &
                          gradeps%of_r(3, :) * g%of_r(3, :)
                !
                !------------------------------------------------------------------------
                ! Step downhill
                !
                pAp = p%scalar_product(Ap)
                alpha = rzold / pAp
                !
                v%of_r = v%of_r + alpha * p%of_r
                r%of_r = r%of_r - alpha * Ap%of_r
                !
                delta_en = r%euclidean_norm()
                delta_qm = r%quadratic_mean()
                !
                !------------------------------------------------------------------------
                ! Print iteration results
                !
                IF (io%lnode) THEN
                    !
                    IF (io%verbosity >= 3) THEN
                        !
                        WRITE (io%debug_unit, 1203) &
                            i, alpha, beta, rznew, rzold, pAp, delta_qm, delta_en, &
                            tolvelect
                        !
                    ELSE IF (io%verbosity >= 1) THEN
                        !
                        WRITE (io%debug_unit, 1204) &
                            i, alpha, pAp, rzold, delta_qm, delta_en, tolvelect
                        !
                    END IF
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! If residual is small enough exit
                !
                IF (delta_en < tolvelect .AND. i > 0) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1205)
                    !
                    EXIT
                    !
                ELSE IF (i == maxiter) THEN
                    IF (io%lnode) WRITE (io%unit, 1206)
                END IF
                !
            END DO
            !
            IF (io%lstdout .AND. io%verbosity >= 1) WRITE (io%unit, 1207) delta_en, i
            !
            !----------------------------------------------------------------------------
            ! Clean up local densities
            !
            CALL g%destroy()
            !
            CALL r%destroy()
            !
            CALL z%destroy()
            !
            CALL p%destroy()
            !
            CALL Ap%destroy()
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        !
1200    FORMAT(/, 4('%'), " COMPUTE ELECTROSTATIC POTENTIAL ", 43('%'),/)
        !
1201    FORMAT("   i | " &
               "     alpha     |      beta      |      rznew     |      rzold     | " &
               "      pAp      |    delta_qm    |    delta_en    |       tol", /, &
               1X, 139('-'))
        !
1202    FORMAT("   i | " &
               "     alpha     |       pAp      |      rzold     |    delta_qm    | " &
               "   delta_en    |       tol", /, 1X, 105('-'))
        !
1203    FORMAT(1X, I3, 8(" | ", E14.6))
        !
1204    FORMAT(1X, I3, 6(" | ", E14.6))
        !
1205    FORMAT(/, " Charges are converged, EXIT")
        !
1206    FORMAT(" Warning: Polarization charge not converged",/)
        !
1207    FORMAT("     Polarization accuracy =", 1PE8.1, ", # of iterations = ", i3)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE generalized_left
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE linearized_pb_sqrt(this, charges, screening, v, dielectric)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_gradient), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_density), INTENT(IN) :: screening
        TYPE(environ_dielectric), OPTIONAL, TARGET, INTENT(IN) :: dielectric
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        TYPE(environ_density), POINTER :: eps, factsqrt
        !
        INTEGER :: i, nnr, ir_end
        LOGICAL :: ldielectric
        REAL(DP) :: rznew, rzold, alpha, beta, pAp, delta_qm, delta_en, shift
        TYPE(environ_density) :: r, z, p, Ap, invsqrt
        !
        CHARACTER(LEN=80) :: routine = 'linearized_pb_sqrt'
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1300)
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(charges%cell, screening%cell)) &
            CALL io%error(routine, "Inconsistent cells of input fields", 1)
        !
        IF (.NOT. ASSOCIATED(charges%cell, v%cell)) &
            CALL io%error(routine, "Inconsistent cells for charges and potential", 1)
        !
        IF (PRESENT(dielectric)) THEN
            !
            IF (.NOT. ASSOCIATED(charges%cell, dielectric%epsilon%cell)) &
                CALL io%error(routine, "Inconsistent cells of input fields", 1)
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => charges%cell, &
                   b => charges, &
                   scr => screening, &
                   maxiter => this%maxiter, &
                   tolvelect => this%tol)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities: all of them are written in full by the
            ! kernels below before they are read
            !
            ldielectric = PRESENT(dielectric)
            !
            IF (ldielectric) THEN
                eps => dielectric%epsilon
                factsqrt => dielectric%factsqrt
                !
                CALL invsqrt%init(cell, zero=.FALSE.)
                !
            END IF
            !
            CALL r%init(cell, zero=.FALSE.)
            !
            CALL z%init(cell, zero=.FALSE.)
            !
            CALL p%init(cell, zero=.FALSE.)
            !
            CALL Ap%init(cell, zero=.FALSE.)
            !
            !----------------------------------------------------------------------------
            ! The solver works on the device when compiled with OpenACC, as in
            ! generalized_sqrt: the potential, the charges, the screening and the fields
            ! of the dielectric are placed there, the work fields are created there,
            ! and the Poisson solver, its corrections and the kernels below find them
            ! all there. A copy of the potential that an earlier solve left on the device
            ! is removed first: a nested solver calls this one several times, and the
            ! host values are the current ones.
            !
            nnr = cell%nnr
            ir_end = cell%ir_end
            !
            CALL v%device_release()
            !
            CALL v%device_enter(.TRUE.)
            !
            CALL b%device_enter(.TRUE.)
            !
            CALL scr%device_enter(.TRUE.)
            !
            CALL r%device_enter(.FALSE.)
            !
            CALL z%device_enter(.FALSE.)
            !
            CALL p%device_enter(.FALSE.)
            !
            CALL Ap%device_enter(.FALSE.)
            !
            IF (ldielectric) THEN
                !
                CALL factsqrt%device_enter(.TRUE.)
                !
                CALL eps%device_enter(.TRUE.)
                !
                CALL invsqrt%device_enter(.FALSE.)
                !
                CALL pcg_invsqrt(nnr, eps%of_r, invsqrt%of_r)
                !
                CALL eps%device_delete()
                !
            END IF
            !
            CALL pcg_zero(nnr, p%of_r)
            !
            CALL pcg_zero(nnr, Ap%of_r)
            !
            !----------------------------------------------------------------------------
            ! Starting guess from new input and previous solution(s)
            !
            IF (v%lupdate) THEN
                !
                IF (ldielectric) THEN
                    !
                    CALL pcg_residual_screened(nnr, b%of_r, factsqrt%of_r, scr%of_r, &
                                               v%of_r, r%of_r)
                    !
                ELSE
                    CALL pcg_residual(nnr, b%of_r, scr%of_r, v%of_r, r%of_r)
                END IF
                !
                !------------------------------------------------------------------------
                ! Preconditioning step
                !
                IF (ldielectric) THEN
                    CALL pcg_multiply(nnr, r%of_r, invsqrt%of_r, z%of_r)
                ELSE
                    CALL pcg_copy(nnr, r%of_r, z%of_r)
                END IF
                !
                CALL this%direct%poisson(z, z)
                !
                IF (ldielectric) CALL pcg_scale(nnr, invsqrt%of_r, z%of_r)
                !
                rzold = pcg_dot(ir_end, r%of_r, z%of_r)
                !
                CALL env_mp_sum(rzold, cell%dfft%comm)
                !
                rzold = rzold * cell%domega
                !
                IF (ABS(rzold) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                IF (ldielectric) THEN
                    !
                    CALL pcg_guess_residual_screened(nnr, factsqrt%of_r, scr%of_r, &
                                                     v%of_r, z%of_r, r%of_r)
                    !
                ELSE
                    CALL pcg_guess_residual(nnr, scr%of_r, v%of_r, z%of_r, r%of_r)
                END IF
                !
                delta_en = pcg_dot(ir_end, r%of_r, r%of_r)
                !
                CALL env_mp_sum(delta_en, cell%dfft%comm)
                !
                delta_qm = SQRT(delta_en / cell%nnt)
                !
                IF (delta_en < 1.D-02) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) &
                        WRITE (io%debug_unit, 1301) delta_en
                    !
                    CALL pcg_copy(nnr, z%of_r, v%of_r)
                    !
                ELSE
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) &
                        WRITE (io%debug_unit, 1302) delta_en
                    !
                    v%lupdate = .FALSE.
                END IF
                !
            END IF
            !
            IF (.NOT. v%lupdate) THEN
                v%lupdate = .TRUE.
                !
                CALL pcg_zero(nnr, v%of_r)
                !
                CALL pcg_copy(nnr, b%of_r, r%of_r)
                !
                rzold = 0.D0
            END IF
            !
            CALL b%device_delete()
            !
            !----------------------------------------------------------------------------
            ! Write output table column headers
            !
            IF (io%lnode) THEN
                !
                IF (io%verbosity >= 3) THEN
                    WRITE (io%debug_unit, 1303)
                ELSE IF (io%verbosity >= 1) THEN
                    WRITE (io%debug_unit, 1304)
                END IF
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Start gradient descent
            !
            DO i = 1, maxiter
                !
                !------------------------------------------------------------------------
                ! Apply preconditioner to new state
                !
                IF (ldielectric) THEN
                    CALL pcg_multiply(nnr, r%of_r, invsqrt%of_r, z%of_r)
                ELSE
                    CALL pcg_copy(nnr, r%of_r, z%of_r)
                END IF
                !
                CALL this%direct%poisson(z, z)
                !
                IF (ldielectric) CALL pcg_scale(nnr, invsqrt%of_r, z%of_r)
                !
                rznew = pcg_dot(ir_end, r%of_r, z%of_r)
                !
                CALL env_mp_sum(rznew, cell%dfft%comm)
                !
                rznew = rznew * cell%domega
                !
                IF (ABS(rznew) < 1.D-30) &
                    CALL io%error(routine, "Null step in gradient descent iteration", 1)
                !
                !------------------------------------------------------------------------
                ! Conjugate gradient or steepest descent input
                !
                IF (this%lconjugate .AND. ABS(rzold) > 1.D-30) THEN
                    beta = rznew / rzold
                ELSE
                    beta = 0.D0
                END IF
                !
                rzold = rznew
                !
                !------------------------------------------------------------------------
                ! New conjugate direction p and operator applied to it, Ap
                !
                IF (ldielectric) THEN
                    !
                    CALL pcg_directions_screened(nnr, beta, z%of_r, r%of_r, &
                                                 factsqrt%of_r, scr%of_r, p%of_r, &
                                                 Ap%of_r)
                    !
                ELSE
                    CALL pcg_directions(nnr, beta, z%of_r, r%of_r, scr%of_r, p%of_r, &
                                        Ap%of_r)
                END IF
                !
                !------------------------------------------------------------------------
                ! Step downhill
                !
                pAp = pcg_dot(ir_end, p%of_r, Ap%of_r)
                !
                CALL env_mp_sum(pAp, cell%dfft%comm)
                !
                pAp = pAp * cell%domega
                alpha = rzold / pAp
                !
                CALL pcg_step(nnr, alpha, p%of_r, Ap%of_r, v%of_r, r%of_r)
                !
                delta_en = pcg_dot(ir_end, r%of_r, r%of_r)
                !
                CALL env_mp_sum(delta_en, cell%dfft%comm)
                !
                delta_qm = SQRT(delta_en / cell%nnt)
                !
                !------------------------------------------------------------------------
                ! Print iteration results
                !
                IF (io%lnode) THEN
                    !
                    IF (io%verbosity >= 3) THEN
                        !
                        WRITE (io%debug_unit, 1305) &
                            i, alpha, beta, rznew, rzold, pAp, delta_qm, delta_en, &
                            tolvelect
                        !
                    ELSE IF (io%verbosity >= 1) THEN
                        !
                        WRITE (io%debug_unit, 1306) &
                            i, alpha, pAp, rzold, delta_qm, delta_en, tolvelect
                        !
                    END IF
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! If residual is small enough exit
                !
                IF (delta_en < tolvelect .AND. i > 0) THEN
                    !
                    IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1307)
                    !
                    EXIT
                    !
                ELSE IF (i == maxiter) THEN
                    IF (io%lnode) WRITE (io%unit, 1308)
                END IF
                !
            END DO
            !
            !----------------------------------------------------------------------------
            ! In PBC the potential need to have zero average
            !
            IF (.NOT. (this%cores%internal_correction .OR. &
                       this%cores%has_corrections)) THEN
                !
                shift = pcg_sum(cell%ir_end, v%of_r)
                !
                CALL env_mp_sum(shift, cell%dfft%comm)
                !
                shift = -shift * cell%domega / cell%omega
                !
                CALL pcg_shift(nnr, shift, v%of_r)
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Bring the solution back to the host and release the device copies. The
            ! potential stays on the device as well if the caller asked for it.
            !
            IF (v%device_keep) THEN
                CALL v%device_leave()
            ELSE
                CALL v%device_copyout()
            END IF
            CALL r%device_delete()
            CALL z%device_delete()
            CALL p%device_delete()
            CALL Ap%device_delete()
            CALL scr%device_delete()
            !
            IF (ldielectric) THEN
                CALL invsqrt%device_delete()
                CALL factsqrt%device_delete()
            END IF
            !
            IF (io%lstdout .AND. io%verbosity >= 1) WRITE (io%unit, 1309) delta_en, i
            !
            !----------------------------------------------------------------------------
            ! Clean up local densities
            !
            CALL r%destroy()
            !
            CALL z%destroy()
            !
            CALL p%destroy()
            !
            CALL Ap%destroy()
            !
            IF (PRESENT(dielectric)) CALL invsqrt%destroy()
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        !
1300    FORMAT(/, 4('%'), " COMPUTE ELECTROSTATIC POTENTIAL ", 43('%'),/)
        !
1301    FORMAT(" Sqrt-preconditioned input guess with residual norm = ", E14.6,/)
        !
1302    FORMAT(" Warning: Bad guess with residual norm = ", E14.6, &
               ", reset to no guess",/)
        !
1303    FORMAT("   i | " &
               "     alpha     |      beta      |      rznew     |      rzold     | " &
               "      pAp      |    delta_qm    |    delta_en    |       tol", /, &
               1X, 139('-'))
        !
1304    FORMAT("   i | " &
               "     alpha     |       pAp      |      rzold     |    delta_qm    | " &
               "   delta_en    |       tol", /, 1X, 105('-'))
        !
1305    FORMAT(1X, I3, 8(" | ", E14.6))
        !
1306    FORMAT(1X, I3, 6(" | ", E14.6))
        !
1307    FORMAT(/, " Charges are converged, EXIT")
        !
1308    FORMAT(" Warning: Polarization charge not converged",/)
        !
1309    FORMAT("     Polarization accuracy =", 1PE8.1, ", # of iterations = ", i3)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE linearized_pb_sqrt
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                       KERNELS OF THE CONJUGATE GRADIENT ITERATION
    !
    ! Plain-array kernels, offloaded with OpenACC. The arrays are expected to be on
    ! the device already (see generalized_sqrt); if they are not, each kernel copies
    ! what it needs. Without OpenACC they are ordinary loops.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! c = a * b
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_multiply(n, a, b, c)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: a(n), b(n)
        !
        REAL(DP), INTENT(OUT) :: c(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(a, b) copyout(c)
        DO i = 1, n
            c(i) = a(i) * b(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_multiply
    !------------------------------------------------------------------------------------
    !>
    !! c = a
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_copy(n, a, c)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: a(n)
        !
        REAL(DP), INTENT(OUT) :: c(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(a) copyout(c)
        DO i = 1, n
            c(i) = a(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_copy
    !------------------------------------------------------------------------------------
    !>
    !! a = 0
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_zero(n, a)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(OUT) :: a(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyout(a)
        DO i = 1, n
            a(i) = 0.D0
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_zero
    !------------------------------------------------------------------------------------
    !>
    !! Sum of the elements of a (of this process)
    !!
    !------------------------------------------------------------------------------------
    FUNCTION pcg_sum(n, a) RESULT(total)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: a(n)
        !
        REAL(DP) :: total
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        total = 0.D0
        !
        !$acc parallel loop present(a) reduction(+:total)
        DO i = 1, n
            total = total + a(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END FUNCTION pcg_sum
    !------------------------------------------------------------------------------------
    !>
    !! a = a + shift, for a potential that was left on the device
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_shift(n, shift, a)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: shift
        REAL(DP), INTENT(INOUT) :: a(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop present(a)
        DO i = 1, n
            a(i) = a(i) + shift
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_shift
    !------------------------------------------------------------------------------------
    !>
    !! a = 1 / sqrt(eps)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_invsqrt(n, eps, a)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: eps(n)
        !
        REAL(DP), INTENT(OUT) :: a(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(eps) copyout(a)
        DO i = 1, n
            a(i) = 1.D0 / SQRT(eps(i))
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_invsqrt
    !------------------------------------------------------------------------------------
    !>
    !! r = b - f * v
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_residual(n, b, f, v, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: b(n), f(n), v(n)
        !
        REAL(DP), INTENT(OUT) :: r(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(b, f, v) copyout(r)
        DO i = 1, n
            r(i) = b(i) - f(i) * v(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_residual
    !------------------------------------------------------------------------------------
    !>
    !! r = b - (f1 + f2) * v
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_residual_screened(n, b, f1, f2, v, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: b(n), f1(n), f2(n), v(n)
        !
        REAL(DP), INTENT(OUT) :: r(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(b, f1, f2, v) copyout(r)
        DO i = 1, n
            r(i) = b(i) - (f1(i) + f2(i)) * v(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_residual_screened
    !------------------------------------------------------------------------------------
    !>
    !! r = f * (v - z)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_guess_residual(n, f, v, z, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: f(n), v(n), z(n)
        !
        REAL(DP), INTENT(OUT) :: r(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(f, v, z) copyout(r)
        DO i = 1, n
            r(i) = f(i) * (v(i) - z(i))
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_guess_residual
    !------------------------------------------------------------------------------------
    !>
    !! r = (f1 + f2) * (v - z)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_guess_residual_screened(n, f1, f2, v, z, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: f1(n), f2(n), v(n), z(n)
        !
        REAL(DP), INTENT(OUT) :: r(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(f1, f2, v, z) copyout(r)
        DO i = 1, n
            r(i) = (f1(i) + f2(i)) * (v(i) - z(i))
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_guess_residual_screened
    !------------------------------------------------------------------------------------
    !>
    !! a = a * b
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_scale(n, b, a)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: b(n)
        !
        REAL(DP), INTENT(INOUT) :: a(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(b) copy(a)
        DO i = 1, n
            a(i) = a(i) * b(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_scale
    !------------------------------------------------------------------------------------
    !>
    !! Sum of a * b over the first n points (the points owned by this process)
    !!
    !------------------------------------------------------------------------------------
    FUNCTION pcg_dot(n, a, b) RESULT(dot)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: a(n), b(n)
        !
        REAL(DP) :: dot
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        dot = 0.D0
        !
        !$acc parallel loop copyin(a, b) reduction(+:dot)
        DO i = 1, n
            dot = dot + a(i) * b(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END FUNCTION pcg_dot
    !------------------------------------------------------------------------------------
    !>
    !! p = z + beta * p and Ap = factsqrt * z + r + beta * Ap
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_directions(n, beta, z, r, factsqrt, p, Ap)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: beta
        REAL(DP), INTENT(IN) :: z(n), r(n), factsqrt(n)
        !
        REAL(DP), INTENT(INOUT) :: p(n), Ap(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(z, r, factsqrt) copy(p, Ap)
        DO i = 1, n
            p(i) = z(i) + beta * p(i)
            Ap(i) = factsqrt(i) * z(i) + r(i) + beta * Ap(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_directions
    !------------------------------------------------------------------------------------
    !>
    !! p = z + beta * p and Ap = (factsqrt + scr) * z + r + beta * Ap
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_directions_screened(n, beta, z, r, factsqrt, scr, p, Ap)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: beta
        REAL(DP), INTENT(IN) :: z(n), r(n), factsqrt(n), scr(n)
        !
        REAL(DP), INTENT(INOUT) :: p(n), Ap(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(z, r, factsqrt, scr) copy(p, Ap)
        DO i = 1, n
            p(i) = z(i) + beta * p(i)
            Ap(i) = (factsqrt(i) + scr(i)) * z(i) + r(i) + beta * Ap(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_directions_screened
    !------------------------------------------------------------------------------------
    !>
    !! v = v + alpha * p and r = r - alpha * Ap
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pcg_step(n, alpha, p, Ap, v, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: alpha
        REAL(DP), INTENT(IN) :: p(n), Ap(n)
        !
        REAL(DP), INTENT(INOUT) :: v(n), r(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(p, Ap) copy(v, r)
        DO i = 1, n
            v(i) = v(i) + alpha * p(i)
            r(i) = r(i) - alpha * Ap(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pcg_step
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_solver_gradient
!----------------------------------------------------------------------------------------
