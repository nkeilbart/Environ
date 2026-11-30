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
MODULE class_solver_newton
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE environ_param, ONLY: DP, e2, K_BOLTZMANN_RY, fpi
    !
    USE class_density
    !
    USE class_core_container
    !
    USE class_solver
    USE class_solver_direct
    USE class_solver_gradient
    USE class_solver_iterative
    !
    USE class_charges
    USE class_dielectric
    USE class_electrolyte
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
    TYPE, EXTENDS(solver_iterative), PUBLIC :: solver_newton
        !--------------------------------------------------------------------------------
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE, PRIVATE :: create_solver_newton
        PROCEDURE :: init => init_solver_newton
        !
        PROCEDURE :: pb_nested_charges
        PROCEDURE :: pb_nested_density
        !
        PROCEDURE, PRIVATE :: pb_newton
        !
        !--------------------------------------------------------------------------------
    END TYPE solver_newton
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
    SUBROUTINE create_solver_newton(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_newton), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_solver_newton'
        !
        !--------------------------------------------------------------------------------
        !
        this%solver_type = 'newton'
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_solver_newton
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_solver_newton(this, cores, direct, maxiter, tol, auxiliary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(core_container), INTENT(IN) :: cores
        TYPE(solver_direct), INTENT(IN) :: direct
        INTEGER, INTENT(IN) :: maxiter
        REAL(DP), INTENT(IN) :: tol
        CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: auxiliary
        !
        CLASS(solver_newton), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create_solver_newton()
        !
        CALL this%init_iterative(cores, direct, maxiter, tol, auxiliary)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_solver_newton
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
    SUBROUTINE pb_nested_charges(this, charges, v, inner)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_newton), INTENT(IN) :: this
        CLASS(electrostatic_solver), OPTIONAL, INTENT(IN) :: inner
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_charges), INTENT(INOUT) :: charges
        !
        CHARACTER(LEN=80) :: routine = 'pb_nested_charges'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (ASSOCIATED(charges%dielectric)) CALL charges%dielectric%sync_host()
        ! the solvers read fields of the dielectric on the host
        !
        IF (ASSOCIATED(charges%dielectric)) THEN
            !
            CALL this%pb_newton(v, charges%density, charges%electrolyte, &
                                charges%dielectric, inner=inner)
            !
        ELSE
            CALL this%pb_newton(v, charges%density, charges%electrolyte, inner=inner)
        END IF
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pb_nested_charges
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pb_nested_density(this, charges, v, electrolyte, dielectric, inner)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_newton), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_electrolyte), INTENT(IN) :: electrolyte
        CLASS(electrostatic_solver), OPTIONAL, INTENT(IN) :: inner
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_dielectric), OPTIONAL, INTENT(INOUT) :: dielectric
        !
        CHARACTER(LEN=80) :: routine = 'pb_nested_density'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (PRESENT(dielectric)) CALL dielectric%sync_host()
        ! the solvers read fields of the dielectric on the host
        !
        CALL this%pb_newton(v, charges, electrolyte, dielectric, inner=inner)
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pb_nested_density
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
    SUBROUTINE pb_newton(this, v, charges, electrolyte, dielectric, inner)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(solver_newton), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        TYPE(environ_electrolyte), INTENT(IN) :: electrolyte
        CLASS(electrostatic_solver), OPTIONAL, INTENT(IN) :: inner
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_dielectric), OPTIONAL, INTENT(INOUT) :: dielectric
        !
        INTEGER :: i, j, nnr, ntyp, ientropy
        REAL(DP) :: totaux, delta_qm, delta_en, kT
        REAL(DP), ALLOCATABLE :: zion(:), cbulk(:)
        !
        TYPE(environ_density) :: vold, rhotot, rhoaux, screening
        !
        REAL(DP), PARAMETER :: exp_arg_limit = 40.D0
        !
        CHARACTER(LEN=80) :: routine = 'pb_newton'
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%verbosity >= 1 .AND. io%lnode) WRITE (io%debug_unit, 1000)
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(charges%cell, electrolyte%gamma%cell)) &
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
                   maxiter => this%maxiter, &
                   tol => this%tol, &
                   base => electrolyte%base, &
                   cionmax => electrolyte%base%cionmax, &
                   gam => electrolyte%gamma)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities
            !
            CALL rhoaux%init(cell)
            !
            CALL rhotot%init(cell, zero=.FALSE.)
            !
            CALL vold%init(cell, zero=.FALSE.)
            !
            CALL screening%init(cell)
            !
            kT = K_BOLTZMANN_RY * base%temperature
            !
            v%of_r = 0.D0
            screening%of_r = base%k2 / e2 / fpi * gam%of_r
            !
            !----------------------------------------------------------------------------
            ! Charges and bulk concentrations of the ions, and the form of the entropy,
            ! as plain data for the kernel of the Newton step
            !
            nnr = cell%nnr
            ntyp = base%ntyp
            !
            ALLOCATE (zion(ntyp), cbulk(ntyp))
            !
            DO j = 1, ntyp
                zion(j) = base%ioncctype(j)%z
                cbulk(j) = base%ioncctype(j)%cbulk
            END DO
            !
            ientropy = 0
            !
            IF (cionmax > 0.D0) THEN
                !
                SELECT CASE (base%electrolyte_entropy)
                    !
                CASE ('full')
                    ientropy = 1
                    !
                CASE ('ions')
                    ientropy = 2
                    !
                CASE DEFAULT
                    CALL io%error(routine, "Unexpected electrolyte entropy", 1)
                    !
                END SELECT
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! With OpenACC the charges, the interface function of the electrolyte and
            ! the fields that only the kernels below use are placed on the device for
            ! the whole iteration. The total charge and the screening are read on the
            ! host by the inner solver and are copied there by the kernels; the
            ! potential is where the inner solver left it.
            !
            CALL charges%device_enter(.TRUE.)
            !
            CALL gam%device_enter(.TRUE.)
            !
            CALL rhoaux%device_enter(.TRUE.)
            !
            CALL vold%device_enter(.FALSE.)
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
            ! Start Newton's algorithm
            !
            DO i = 1, maxiter
                !
                CALL newton_total_kernel(nnr, charges%of_r, rhoaux%of_r, screening%of_r, &
                                         v%of_r, rhotot%of_r, vold%of_r)
                !
                CALL inner%linearized_pb(rhotot, electrolyte, v, dielectric, screening)
                !
                !------------------------------------------------------------------------
                ! General solution for symmetric & asymmetric electrolyte
                !
                CALL newton_update_kernel(nnr, cell%ir_end, ntyp, zion, cbulk, cionmax, &
                                          ientropy, kT, exp_arg_limit, gam%of_r, v%of_r, &
                                          vold%of_r, rhoaux%of_r, screening%of_r, &
                                          delta_en, totaux)
                !
                CALL env_mp_sum(delta_en, cell%dfft%comm)
                !
                CALL env_mp_sum(totaux, cell%dfft%comm)
                !
                delta_qm = SQRT(delta_en / cell%nnt)
                totaux = totaux * cell%domega
                !
                !------------------------------------------------------------------------
                ! Print iteration results
                !
                IF (io%lnode) THEN
                    !
                    IF (io%verbosity >= 3) THEN
                        WRITE (io%debug_unit, 1003) i, delta_qm, delta_en, tol, totaux
                    ELSE IF (io%verbosity >= 1) THEN
                        WRITE (io%debug_unit, 1004) i, delta_qm, delta_en, tol
                    END IF
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! If residual is small enough exit
                !
                IF (delta_en < tol .AND. i > 0) THEN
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
            CALL charges%device_delete()
            !
            CALL gam%device_delete()
            !
            CALL rhoaux%device_delete()
            !
            CALL vold%device_delete()
            !
            CALL rhoaux%destroy()
            !
            CALL rhotot%destroy()
            !
            CALL vold%destroy()
            !
            CALL screening%destroy()
            !
            DEALLOCATE (zion, cbulk)
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(/, 4('%'), " COMPUTE ELECTROSTATIC POTENTIAL ", 43('%'),/)
        !
1001    FORMAT("   i | outer delta_qm |    delta_en    |       tol      | " &
               "total iterative electrolyte charge", /, 1X, 91('-'))
        !
1002    FORMAT("   i | outer delta_qm |    delta_en    |       tol", /, 1X, 54('-'))
        !
1003    FORMAT(1X, I3, 4(" | ", E14.6))
        !
1004    FORMAT(1X, I3, 3(" | ", E14.6))
        !
1005    FORMAT(/, " Newton steps are converged, EXIT")
        !
1006    FORMAT("  Warning: Electrolyte charge not converged",/)
        !
1007    FORMAT("     Electrolyte accuracy =", 1PE8.1, ", # of iterations = ", i3)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pb_newton
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                            KERNELS OF THE NEWTON ITERATION
    !
    ! Plain-array kernels, offloaded with OpenACC. The arrays are expected to be on
    ! the device already (see pb_newton); if they are not, each kernel copies what it
    ! needs. Without OpenACC they are ordinary loops.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Charge of the linearized problem of one Newton step, and a copy of the
    !! potential the step starts from:
    !!
    !!     rhotot = charges + rhoaux + screening * v
    !!     vold = v
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE newton_total_kernel(n, charges, rhoaux, screening, v, rhotot, vold)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: charges(n), rhoaux(n), screening(n), v(n)
        !
        REAL(DP), INTENT(OUT) :: rhotot(n), vold(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(charges, rhoaux, screening, v) copyout(rhotot, vold)
        DO i = 1, n
            rhotot(i) = charges(i) + rhoaux(i) + screening(i) * v(i)
            vold(i) = v(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE newton_total_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Electrolyte charge and screening of the next Newton step from the potential v,
    !! for symmetric and asymmetric electrolytes, in one pass over the grid. The
    !! operations on each point are those of the whole-array statements this replaces,
    !! in the same order:
    !!
    !!     cfactor_j = exp(-z_j * v / kT), limited to exp(+-arglimit), on the first n
    !!                 points (the points owned by this process), 1 on the others
    !!     rhoaux = gam * sum_j z_j * cbulk_j * cfactor_j / denominator
    !!     screening = gam * sum_j cbulk_j * z_j**2 / kT * cfactor_j * numerator_j &
    !!                 / denominator**2
    !!
    !! with denominator and numerator_j different from 1 only for a maximum
    !! concentration (ientropy = 1: entropy 'full', 2: 'ions', 0: no maximum).
    !!
    !! delta is the sum of the squares of v - vold and total the sum of rhoaux, both
    !! over the first n points.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE newton_update_kernel(nnr, n, ntyp, z, cbulk, cionmax, ientropy, kT, &
                                    arglimit, gam, v, vold, rhoaux, screening, delta, &
                                    total)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, n, ntyp, ientropy
        REAL(DP), INTENT(IN) :: z(ntyp), cbulk(ntyp), cionmax, kT, arglimit
        REAL(DP), INTENT(IN) :: gam(nnr), v(nnr), vold(nnr)
        !
        REAL(DP), INTENT(OUT) :: rhoaux(nnr), screening(nnr)
        REAL(DP), INTENT(OUT) :: delta, total
        !
        INTEGER :: i, j, l
        REAL(DP) :: aux, scr, den, num, cf, arg, res
        !
        !--------------------------------------------------------------------------------
        !
        delta = 0.D0
        total = 0.D0
        !
        !$acc parallel loop copyin(z, cbulk, gam, v, vold) copyout(rhoaux, screening) &
        !$acc & private(aux, scr, den, num, cf, arg, res, j, l) &
        !$acc & reduction(+:delta, total)
        DO i = 1, nnr
            aux = 0.D0
            scr = 0.D0
            den = 1.D0
            !
            !$acc loop seq
            DO j = 1, ntyp
                cf = 1.D0
                !
                IF (i <= n) THEN
                    arg = -z(j) * v(i) / kT
                    !
                    IF (arg > arglimit) THEN
                        cf = EXP(arglimit)
                    ELSE IF (arg < -arglimit) THEN
                        cf = EXP(-arglimit)
                    ELSE
                        cf = EXP(arg)
                    END IF
                    !
                END IF
                !
                aux = aux + z(j) * cbulk(j) * cf
                num = 1.D0
                !
                IF (ientropy == 1) THEN
                    den = den - cbulk(j) / cionmax * (1.D0 - cf)
                    !
                    !$acc loop seq
                    DO l = 1, ntyp
                        !
                        IF (l == j) THEN
                            num = num - cbulk(l) / cionmax
                        ELSE
                            !
                            num = num - cbulk(l) / cionmax * &
                                  (1.D0 - (1.D0 - z(l) / z(j)) * cf**(z(l) / z(j)))
                            !
                        END IF
                        !
                    END DO
                    !
                ELSE IF (ientropy == 2) THEN
                    den = den - cbulk(j) / cionmax * (1.D0 - gam(i) * cf)
                    !
                    !$acc loop seq
                    DO l = 1, ntyp
                        !
                        IF (l == j) THEN
                            num = num - cbulk(l) / cionmax
                        ELSE
                            !
                            num = num - cbulk(l) / cionmax * &
                                  (1.D0 - (1.D0 - z(l) / z(j)) * gam(i) * &
                                   cf**(z(l) / z(j)))
                            !
                        END IF
                        !
                    END DO
                    !
                END IF
                !
                scr = scr + cbulk(j) * z(j)**2 / kT * cf * num
            END DO
            !
            rhoaux(i) = gam(i) * aux / den
            screening(i) = scr * gam(i) / den**2
            !
            IF (i <= n) THEN
                res = v(i) - vold(i)
                delta = delta + res * res
                total = total + rhoaux(i)
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE newton_update_kernel
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_solver_newton
!----------------------------------------------------------------------------------------
