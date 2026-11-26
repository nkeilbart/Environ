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
! Authors: Oliviero Andreussi (Department of Physics, UNT)
!          Edan Bainglass     (Department of Physics, UNT)
!
!----------------------------------------------------------------------------------------
!>
!!
!----------------------------------------------------------------------------------------
MODULE class_function_erfc
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE environ_param, ONLY: DP, sqrtpi, pi, fpi
    !
    USE class_cell
    USE class_density
    USE class_function
    USE class_gradient
    USE class_hessian
    !
    USE tools_math, ONLY: environ_erfc, environ_erf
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
    PUBLIC :: erfc_gradient_times_others
    !
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    TYPE, EXTENDS(environ_function), PUBLIC :: environ_function_erfc
        !--------------------------------------------------------------------------------
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: density => density_of_function
        PROCEDURE :: gradient => gradient_of_function
        PROCEDURE :: laplacian => laplacian_of_function
        PROCEDURE :: hessian => hessian_of_function
        PROCEDURE :: derivative => derivative_of_function
        !
        PROCEDURE, PRIVATE :: get_charge
        PROCEDURE, PRIVATE :: erfcvolume
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_function_erfc
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
CONTAINS
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                  GENERAL METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE density_of_function(this, density, zero, ir, vals, r_vals, dist_vals)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_density), INTENT(INOUT) :: density
        !
        INTEGER, OPTIONAL, INTENT(OUT) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(OUT) :: vals(:), r_vals(:, :), dist_vals(:)
        !
        INTEGER :: i, count
        LOGICAL :: physical, storing
        REAL(DP) :: r(3), r2, scale, dist, arg, chargeanalytic, integral, local_charge
        REAL(DP), ALLOCATABLE :: local(:)
        !
        LOGICAL :: lzero
        REAL(DP) :: vzero
        !
        CHARACTER(LEN=80) :: routine = 'density_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! Without stored distances the function is generated on the grid by a kernel,
        ! offloaded with OpenACC
        !
        IF (.NOT. PRESENT(ir)) THEN
            !
            lzero = this%f_type == 4
            vzero = 0.D0
            !
            IF (lzero) vzero = this%volume
            !
            IF (PRESENT(zero)) lzero = lzero .OR. zero
            !
            CALL erfc_density_on_grid(this, density%cell, lzero, vzero, density%of_r)
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        !
        IF (this%f_type == 4) THEN
            density%of_r = this%volume
        ELSE IF (PRESENT(zero)) THEN
            IF (zero) density%of_r = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(ir)) THEN
            !
            IF (.NOT. PRESENT(vals) .OR. &
                .NOT. PRESENT(r_vals) .OR. &
                .NOT. PRESENT(dist_vals)) &
                CALL io%error(routine, "Missing value arrays", 1)
            !
            storing = .TRUE.
        ELSE
            storing = .FALSE.
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => density%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            local_charge = this%get_charge(cell)
            chargeanalytic = this%erfcvolume(cell)
            !
            scale = local_charge / chargeanalytic * 0.5D0
            ! scaling factor, take into account rescaling of generated density
            ! to obtain the correct integrated total charge
            !
            !----------------------------------------------------------------------------
            !
            ALLOCATE (local(cell%nnr))
            local = 0.D0
            !
            count = 1
            !
            DO i = 1, cell%ir_end
                !
                CALL cell%get_min_distance(i, dim, axis, pos, r, r2, physical)
                ! compute minimum distance using minimum image convention
                !
                IF (.NOT. physical) CYCLE
                !
                dist = SQRT(r2)
                !
                IF (dist > 5.D0 * spread + width) CYCLE
                !
                arg = (dist - width) / spread
                !
                local(i) = environ_erfc(arg) ! compute error function
                !
                IF (storing) THEN
                    ir(count) = i
                    vals(count) = density%of_r(i) + scale * local(i)
                    r_vals(count, :) = r
                    dist_vals(count) = dist
                    count = count + 1
                END IF
                !
            END DO
            !
            !----------------------------------------------------------------------------
            ! Check integral of function is consistent with analytic one
            !
            integral = SUM(local) * cell%omega / DBLE(cell%nnt) * 0.5D0
            !
            CALL env_mp_sum(integral, cell%dfft%comm)
            !
            IF (ABS(integral - chargeanalytic) / chargeanalytic > 1.D-4) &
                CALL io%warning("wrong integral of erfc function", 1005)
            !
            !----------------------------------------------------------------------------
            !
            density%of_r = density%of_r + scale * local
            ! rescale generated function to obtain the requested integral
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE density_of_function
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gradient_of_function(this, gradient, zero, ir, vals, r_vals, dist_vals)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        INTEGER, OPTIONAL, INTENT(IN) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(IN) :: r_vals(:, :), dist_vals(:)
        !
        TYPE(environ_gradient), INTENT(INOUT) :: gradient
        REAL(DP), OPTIONAL, INTENT(OUT) :: vals(:, :)
        !
        INTEGER :: i, imax, irs
        LOGICAL :: physical, stored
        REAL(DP) :: r(3), r2, scale, dist, arg, chargeanalytic, local_charge
        REAL(DP), ALLOCATABLE :: gradlocal(:, :)
        !
        LOGICAL :: lzero
        !
        CHARACTER(LEN=80) :: routine = 'gradient_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! Without stored distances the function is generated on the grid by a kernel,
        ! offloaded with OpenACC
        !
        IF (.NOT. PRESENT(ir)) THEN
            !
            lzero = .FALSE.
            !
            IF (PRESENT(zero)) lzero = zero
            !
            CALL erfc_gradient_on_grid(this, gradient%cell, lzero, gradient%of_r)
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        !
        IF (PRESENT(zero)) THEN
            IF (zero) gradient%of_r = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(ir)) THEN
            !
            IF (.NOT. PRESENT(vals) .OR. &
                .NOT. PRESENT(r_vals) .OR. &
                .NOT. PRESENT(dist_vals)) &
                CALL io%error(routine, "Missing value arrays", 1)
            !
            imax = SIZE(ir)
            stored = .TRUE.
        ELSE
            imax = gradient%cell%nnr
            stored = .FALSE.
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => gradient%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            local_charge = this%get_charge(cell)
            chargeanalytic = this%erfcvolume(cell)
            !
            scale = local_charge / chargeanalytic / sqrtpi / spread
            ! scaling factor, take into account rescaling of generated density
            ! to obtain the correct integrated total charge
            !
            !----------------------------------------------------------------------------
            !
            ALLOCATE (gradlocal(3, cell%nnr))
            gradlocal = 0.D0
            !
            DO i = 1, imax
                !
                IF (stored) THEN
                    !
                    IF (ir(i) == -1) CYCLE
                    !
                    irs = ir(i)
                ELSE
                    irs = i
                END IF
                !
                IF (stored) THEN
                    r = r_vals(i, :)
                    dist = dist_vals(i)
                ELSE
                    !
                    CALL cell%get_min_distance(irs, dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                END IF
                !
                IF (dist > 5.D0 * spread + width) CYCLE
                !
                arg = (dist - width) / spread
                !
                IF (dist > func_tol) gradlocal(:, irs) = -EXP(-arg**2) * r / dist
                ! compute gradient of error function
                !
                IF (stored) vals(i, :) = gradient%of_r(:, irs) + gradlocal(:, irs) * scale
                !
            END DO
            !
            gradient%of_r = gradient%of_r + gradlocal * scale
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gradient_of_function
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE laplacian_of_function(this, laplacian, zero, ir, r_vals, dist_vals)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        !
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        INTEGER, OPTIONAL, INTENT(IN) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(IN) :: r_vals(:, :), dist_vals(:)
        !
        TYPE(environ_density), INTENT(INOUT) :: laplacian
        !
        INTEGER :: i, imax, irs
        LOGICAL :: physical, stored
        REAL(DP) :: r(3), r2, scale, dist, arg, chargeanalytic, local_charge
        REAL(DP), ALLOCATABLE :: lapllocal(:)
        !
        LOGICAL :: lzero
        !
        CHARACTER(LEN=80) :: routine = 'laplacian_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! Without stored distances the function is generated on the grid by a kernel,
        ! offloaded with OpenACC
        !
        IF (.NOT. PRESENT(ir)) THEN
            !
            lzero = .FALSE.
            !
            IF (PRESENT(zero)) lzero = zero
            !
            CALL erfc_laplacian_on_grid(this, laplacian%cell, lzero, laplacian%of_r)
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        !
        IF (PRESENT(zero)) THEN
            IF (zero) laplacian%of_r = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(ir)) THEN
            !
            IF (.NOT. PRESENT(r_vals) .OR. &
                .NOT. PRESENT(dist_vals)) &
                CALL io%error(routine, "Missing value arrays", 1)
            !
            imax = SIZE(ir)
            stored = .TRUE.
        ELSE
            imax = laplacian%cell%nnr
            stored = .FALSE.
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => laplacian%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            local_charge = this%get_charge(cell)
            chargeanalytic = this%erfcvolume(cell)
            !
            scale = local_charge / chargeanalytic / sqrtpi / spread
            ! scaling factor, take into account rescaling of generated density
            ! to obtain the correct integrated total charge
            !
            !----------------------------------------------------------------------------
            !
            ALLOCATE (lapllocal(cell%nnr))
            lapllocal = 0.D0
            !
            DO i = 1, imax
                !
                IF (stored) THEN
                    !
                    IF (ir(i) == -1) CYCLE
                    !
                    irs = ir(i)
                ELSE
                    irs = i
                END IF
                !
                IF (stored) THEN
                    r = r_vals(i, :)
                    dist = dist_vals(i)
                ELSE
                    !
                    CALL cell%get_min_distance(irs, dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                END IF
                !
                IF (dist > 5.D0 * spread + width) CYCLE
                !
                arg = (dist - width) / spread
                !
                !------------------------------------------------------------------------
                ! Compute laplacian of error function
                !
                SELECT CASE (dim)
                    !
                CASE (0)
                    !
                    IF (dist > func_tol) &
                        lapllocal(irs) = -EXP(-arg**2) * &
                                         (1.D0 / dist - arg / spread) * 2.D0
                    !
                CASE (1)
                    !
                    IF (dist > func_tol) &
                        lapllocal(irs) = -EXP(-arg**2) * &
                                         (1.D0 / dist - 2.D0 * arg / spread)
                    !
                CASE (2)
                    lapllocal(irs) = EXP(-arg**2) * arg / spread * 2.D0
                    !
                CASE DEFAULT
                    CALL io%error(routine, "Unexpected system dimensions", 1)
                    !
                END SELECT
                !
            END DO
            !
            laplacian%of_r = laplacian%of_r + lapllocal * scale
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE laplacian_of_function
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE hessian_of_function(this, hessian, zero, ir, r_vals, dist_vals)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        !
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        INTEGER, OPTIONAL, INTENT(IN) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(IN) :: r_vals(:, :), dist_vals(:)
        !
        TYPE(environ_hessian), INTENT(INOUT) :: hessian
        !
        INTEGER :: i, j, k, imax, irs
        LOGICAL :: physical, stored
        REAL(DP) :: r(3), r2, scale, dist, arg, tmp, chargeanalytic, local_charge
        REAL(DP), ALLOCATABLE :: hesslocal(:, :, :)
        !
        LOGICAL :: lzero
        !
        CHARACTER(LEN=80) :: routine = 'hessian_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! Without stored distances the function is generated on the grid by a kernel,
        ! offloaded with OpenACC
        !
        IF (.NOT. PRESENT(ir)) THEN
            !
            lzero = .FALSE.
            !
            IF (PRESENT(zero)) lzero = zero
            !
            CALL erfc_hessian_on_grid(this, hessian%cell, lzero, hessian%of_r)
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        !
        IF (PRESENT(zero)) THEN
            IF (zero) hessian%of_r = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(ir)) THEN
            !
            IF (.NOT. PRESENT(r_vals) .OR. &
                .NOT. PRESENT(dist_vals)) &
                CALL io%error(routine, "Missing value arrays", 1)
            !
            imax = SIZE(ir)
            stored = .TRUE.
        ELSE
            imax = hessian%cell%nnr
            stored = .FALSE.
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => hessian%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            local_charge = this%get_charge(cell)
            chargeanalytic = this%erfcvolume(cell)
            !
            scale = local_charge / chargeanalytic / sqrtpi / spread
            ! scaling factor, take into account rescaling of generated density
            ! to obtain the correct integrated total charge
            !
            !----------------------------------------------------------------------------
            !
            ALLOCATE (hesslocal(3, 3, cell%nnr))
            hesslocal = 0.D0
            !
            DO i = 1, imax
                !
                IF (stored) THEN
                    !
                    IF (ir(i) == -1) CYCLE
                    !
                    irs = ir(i)
                ELSE
                    irs = i
                END IF
                !
                IF (stored) THEN
                    r = r_vals(i, :)
                    dist = dist_vals(i)
                ELSE
                    !
                    CALL cell%get_min_distance(irs, dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                END IF
                !
                IF (dist > 5.D0 * spread + width) CYCLE
                !
                arg = (dist - width) / spread
                !
                !------------------------------------------------------------------------
                ! Compute hessian of error function
                !
                IF (dist > func_tol) THEN
                    !
                    DO j = 1, 3
                        !
                        DO k = 1, 3
                            tmp = -r(j) * r(k) * (1.D0 / dist + 2.D0 * arg / spread)
                            !
                            IF (j == k) tmp = tmp + dist
                            !
                            hesslocal(j, k, irs) = -EXP(-arg**2) * tmp / dist**2
                        END DO
                        !
                    END DO
                    !
                END IF
                !
            END DO
            !
            hessian%of_r = hessian%of_r + hesslocal * scale
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE hessian_of_function
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE derivative_of_function(this, derivative, zero, ir, r_vals, dist_vals)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        !
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        INTEGER, OPTIONAL, INTENT(IN) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(IN) :: r_vals(:, :), dist_vals(:)
        !
        TYPE(environ_density), INTENT(INOUT) :: derivative
        !
        INTEGER :: i, imax, irs
        LOGICAL :: physical, stored
        REAL(DP) :: r(3), r2, scale, dist, arg, chargeanalytic, integral, local_charge
        REAL(DP), ALLOCATABLE :: derivlocal(:)
        !
        CHARACTER(LEN=80) :: routine = 'derivative_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        !
        IF (PRESENT(zero)) THEN
            IF (zero) derivative%of_r = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(ir)) THEN
            !
            IF (.NOT. PRESENT(r_vals) .OR. &
                .NOT. PRESENT(dist_vals)) &
                CALL io%error(routine, "Missing value arrays", 1)
            !
            imax = SIZE(ir)
            stored = .TRUE.
        ELSE
            imax = derivative%cell%nnr
            stored = .FALSE.
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => derivative%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            !
            local_charge = this%get_charge(cell)
            chargeanalytic = this%erfcvolume(cell)
            !
            scale = local_charge / chargeanalytic / sqrtpi / spread
            ! scaling factor, take into account rescaling of generated density
            ! to obtain the correct integrated total charge
            !
            !----------------------------------------------------------------------------
            !
            ALLOCATE (derivlocal(cell%nnr))
            derivlocal = 0.D0
            !
            integral = 0.D0
            !
            DO i = 1, imax
                !
                IF (stored) THEN
                    !
                    IF (ir(i) == -1) CYCLE
                    !
                    irs = ir(i)
                ELSE
                    irs = i
                END IF
                !
                IF (stored) THEN
                    r = r_vals(i, :)
                    dist = dist_vals(i)
                ELSE
                    !
                    CALL cell%get_min_distance(irs, dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                END IF
                !
                IF (dist > 5.D0 * spread + width) CYCLE
                !
                arg = (dist - width) / spread
                !
                IF (dist > func_tol) derivlocal(irs) = -EXP(-arg**2)
                !
                integral = integral + environ_erfc(arg)
            END DO
            !
            !----------------------------------------------------------------------------
            ! Check integral of function is consistent with analytic one
            !
            CALL env_mp_sum(integral, cell%dfft%comm)
            !
            integral = integral * cell%omega / DBLE(cell%nnt) * 0.5D0
            !
            IF (ABS(integral - chargeanalytic) / chargeanalytic > 1.D-4) &
                CALL io%warning('wrong integral of erfc function', 1005)
            !
            !----------------------------------------------------------------------------
            !
            derivative%of_r = derivative%of_r + scale * derivlocal
            ! rescale generated function to obtain the requested integral
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE derivative_of_function
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                               GENERATION ON THE GRID
    !
    ! Used when the function is generated directly on the real-space grid, without
    ! the distances stored by a previous call. Each *_on_grid routine sets the
    ! parameters of the function and calls a plain-array kernel, offloaded with
    ! OpenACC.
    !
    ! The function is exactly constant beyond its cutoff (erfc_cutoff), so the
    ! kernels only visit a box of grid points around the function (cell%grid_box)
    ! instead of the whole grid, and apply the same test on the distance as before
    ! to the points they visit. The position of each point is computed from its
    ! index (cell_grid_distance), so that only the result is exchanged with the
    ! device: it is created there when it starts from a constant, copied in when the
    ! function is added to its current values, and copied out at the end.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Distance from the center beyond which the function is not evaluated: the only
    !! place where this is defined for the generation on the grid
    !!
    !------------------------------------------------------------------------------------
    REAL(DP) FUNCTION erfc_cutoff(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        !
        !--------------------------------------------------------------------------------
        !
        erfc_cutoff = 5.D0 * this%spread + this%width
        !
        !--------------------------------------------------------------------------------
    END FUNCTION erfc_cutoff
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_density_on_grid(this, cell, lzero, vzero, dens)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        LOGICAL, INTENT(IN) :: lzero ! start from vzero instead of the current values
        REAL(DP), INTENT(IN) :: vzero
        !
        REAL(DP), INTENT(INOUT) :: dens(cell%nnr)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        REAL(DP) :: step(3), cutoff, scale, chargeanalytic, local_charge, integral
        !
        !--------------------------------------------------------------------------------
        !
        local_charge = this%get_charge(cell)
        chargeanalytic = this%erfcvolume(cell)
        !
        scale = local_charge / chargeanalytic * 0.5D0
        ! scaling factor, take into account rescaling of generated density
        ! to obtain the correct integrated total charge
        !
        CALL cell%grid_parameters(ngrid, step)
        !
        cutoff = erfc_cutoff(this)
        !
        CALL cell%grid_box(this%pos, cutoff, this%dim, lo, cnt)
        !
        CALL erfc_density_kernel(lzero, vzero, cell%ir_end, cell%nnr, ngrid, lo, cnt, &
                                 step, cell%at, cell%bg, cell%origin, cell%corners, &
                                 this%dim, this%axis, this%pos, this%spread, &
                                 this%width, cutoff, scale, integral, dens)
        !
        !--------------------------------------------------------------------------------
        ! Check integral of function is consistent with analytic one
        !
        integral = integral * cell%omega / DBLE(cell%nnt) * 0.5D0
        !
        CALL env_mp_sum(integral, cell%dfft%comm)
        !
        IF (ABS(integral - chargeanalytic) / chargeanalytic > 1.D-4) &
            CALL io%warning("wrong integral of erfc function", 1005)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_density_on_grid
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_gradient_on_grid(this, cell, lzero, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        LOGICAL, INTENT(IN) :: lzero ! start from zero instead of the current values
        !
        REAL(DP), INTENT(INOUT) :: grad(3, cell%nnr)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        REAL(DP) :: step(3), cutoff, scale
        !
        !--------------------------------------------------------------------------------
        !
        scale = this%get_charge(cell) / this%erfcvolume(cell) / sqrtpi / this%spread
        ! scaling factor, take into account rescaling of generated density
        ! to obtain the correct integrated total charge
        !
        CALL cell%grid_parameters(ngrid, step)
        !
        cutoff = erfc_cutoff(this)
        !
        CALL cell%grid_box(this%pos, cutoff, this%dim, lo, cnt)
        !
        CALL erfc_gradient_kernel(lzero, cell%nnr, ngrid, lo, cnt, step, cell%at, &
                                 cell%bg, cell%origin, cell%corners, this%dim, this%axis, &
                                 this%pos, this%spread, this%width, cutoff, scale, &
                                 grad)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_gradient_on_grid
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_laplacian_on_grid(this, cell, lzero, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        LOGICAL, INTENT(IN) :: lzero ! start from zero instead of the current values
        !
        REAL(DP), INTENT(INOUT) :: lapl(cell%nnr)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        REAL(DP) :: step(3), cutoff, scale
        !
        CHARACTER(LEN=80) :: routine = 'erfc_laplacian_on_grid'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%dim < 0 .OR. this%dim > 2) &
            CALL io%error(routine, "Unexpected system dimensions", 1)
        !
        scale = this%get_charge(cell) / this%erfcvolume(cell) / sqrtpi / this%spread
        ! scaling factor, take into account rescaling of generated density
        ! to obtain the correct integrated total charge
        !
        CALL cell%grid_parameters(ngrid, step)
        !
        cutoff = erfc_cutoff(this)
        !
        CALL cell%grid_box(this%pos, cutoff, this%dim, lo, cnt)
        !
        CALL erfc_laplacian_kernel(lzero, cell%nnr, ngrid, lo, cnt, step, cell%at, &
                                 cell%bg, cell%origin, cell%corners, this%dim, this%axis, &
                                 this%pos, this%spread, this%width, cutoff, scale, &
                                 lapl)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_laplacian_on_grid
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_hessian_on_grid(this, cell, lzero, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        LOGICAL, INTENT(IN) :: lzero ! start from zero instead of the current values
        !
        REAL(DP), INTENT(INOUT) :: hess(3, 3, cell%nnr)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        REAL(DP) :: step(3), cutoff, scale
        !
        !--------------------------------------------------------------------------------
        !
        scale = this%get_charge(cell) / this%erfcvolume(cell) / sqrtpi / this%spread
        ! scaling factor, take into account rescaling of generated density
        ! to obtain the correct integrated total charge
        !
        CALL cell%grid_parameters(ngrid, step)
        !
        cutoff = erfc_cutoff(this)
        !
        CALL cell%grid_box(this%pos, cutoff, this%dim, lo, cnt)
        !
        CALL erfc_hessian_kernel(lzero, cell%nnr, ngrid, lo, cnt, step, cell%at, &
                                 cell%bg, cell%origin, cell%corners, this%dim, this%axis, &
                                 this%pos, this%spread, this%width, cutoff, scale, &
                                 hess)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_hessian_on_grid
    !------------------------------------------------------------------------------------
    !>
    !! dens = dens + scale * erfc((dist - width) / spread) on the first n points, and
    !! total = sum of the erfc values
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_density_kernel(lzero, vzero, n, nnr, ngrid, lo, cnt, step, at, bg, &
                                   origin, corners, dim, axis, pos, spread, width, cutoff, &
                                   scale, total, dens)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero
        INTEGER, INTENT(IN) :: n, nnr
        REAL(DP), INTENT(IN) :: vzero
        INTEGER, INTENT(IN) :: ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3)
        REAL(DP), INTENT(IN) :: corners(3, 8), pos(3), spread, width, cutoff, scale
        !
        REAL(DP), INTENT(OUT) :: total
        REAL(DP), INTENT(INOUT) :: dens(nnr)
        !
        INTEGER :: i, m1, m2, m3
        LOGICAL :: physical
        REAL(DP) :: r(3), r2, dist, arg, val
        !
        !--------------------------------------------------------------------------------
        !
        IF (lzero) THEN
            !
            !$acc enter data create(dens)
            !
            !$acc parallel loop present(dens)
            DO i = 1, nnr
                dens(i) = vzero
            END DO
            !
        ELSE
            !$acc enter data copyin(dens)
        END IF
        !
        total = 0.D0
        !
        !$acc parallel loop collapse(3) present(dens) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical, dist, arg, val) reduction(+:total)
        DO m3 = 0, cnt(3) - 1
            !
            DO m2 = 0, cnt(2) - 1
                !
                DO m1 = 0, cnt(1) - 1
                    i = cell_box_index(m1, m2, m3, lo, ngrid)
                    !
                    IF (i < 1 .OR. i > n) CYCLE
                    !
                    CALL cell_grid_distance(i, ngrid, step, at, bg, origin, corners, &
                                            dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                    !
                    IF (dist > cutoff) CYCLE
                    !
                    arg = (dist - width) / spread
                    val = environ_erfc(arg) ! compute error function
                    total = total + val
                    dens(i) = dens(i) + scale * val
                    ! rescale generated function to obtain the requested integral
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc exit data copyout(dens)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_density_kernel
    !------------------------------------------------------------------------------------
    !>
    !! grad = grad + scale * gradient of the error function
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_gradient_kernel(lzero, nnr, ngrid, lo, cnt, step, at, bg, origin, &
                                   corners, dim, axis, pos, spread, width, cutoff, &
                                   scale, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero
        INTEGER, INTENT(IN) :: nnr
        INTEGER, INTENT(IN) :: ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3)
        REAL(DP), INTENT(IN) :: corners(3, 8), pos(3), spread, width, cutoff, scale
        !
        REAL(DP), INTENT(INOUT) :: grad(3, nnr)
        !
        INTEGER :: i, m1, m2, m3
        LOGICAL :: physical
        REAL(DP) :: r(3), r2, dist, arg, fact
        !
        !--------------------------------------------------------------------------------
        !
        IF (lzero) THEN
            !
            !$acc enter data create(grad)
            !
            !$acc parallel loop present(grad)
            DO i = 1, nnr
                grad(1, i) = 0.D0
                grad(2, i) = 0.D0
                grad(3, i) = 0.D0
            END DO
            !
        ELSE
            !$acc enter data copyin(grad)
        END IF
        !
        !$acc parallel loop collapse(3) present(grad) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical, dist, arg, fact)
        DO m3 = 0, cnt(3) - 1
            !
            DO m2 = 0, cnt(2) - 1
                !
                DO m1 = 0, cnt(1) - 1
                    i = cell_box_index(m1, m2, m3, lo, ngrid)
                    !
                    IF (i < 1 .OR. i > nnr) CYCLE
                    !
                    CALL cell_grid_distance(i, ngrid, step, at, bg, origin, corners, &
                                            dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                    !
                    IF (dist > cutoff .OR. dist <= func_tol) CYCLE
                    !
                    arg = (dist - width) / spread
                    fact = -EXP(-arg**2)
                    grad(1, i) = grad(1, i) + fact * r(1) / dist * scale
                    grad(2, i) = grad(2, i) + fact * r(2) / dist * scale
                    grad(3, i) = grad(3, i) + fact * r(3) / dist * scale
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc exit data copyout(grad)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_gradient_kernel
    !------------------------------------------------------------------------------------
    !>
    !! lapl = lapl + scale * laplacian of the error function
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_laplacian_kernel(lzero, nnr, ngrid, lo, cnt, step, at, bg, origin, &
                                   corners, dim, axis, pos, spread, width, cutoff, &
                                   scale, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero
        INTEGER, INTENT(IN) :: nnr
        INTEGER, INTENT(IN) :: ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3)
        REAL(DP), INTENT(IN) :: corners(3, 8), pos(3), spread, width, cutoff, scale
        !
        REAL(DP), INTENT(INOUT) :: lapl(nnr)
        !
        INTEGER :: i, m1, m2, m3
        LOGICAL :: physical
        REAL(DP) :: r(3), r2, dist, arg, val
        !
        !--------------------------------------------------------------------------------
        !
        IF (lzero) THEN
            !
            !$acc enter data create(lapl)
            !
            !$acc parallel loop present(lapl)
            DO i = 1, nnr
                lapl(i) = 0.D0
            END DO
            !
        ELSE
            !$acc enter data copyin(lapl)
        END IF
        !
        !$acc parallel loop collapse(3) present(lapl) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical, dist, arg, val)
        DO m3 = 0, cnt(3) - 1
            !
            DO m2 = 0, cnt(2) - 1
                !
                DO m1 = 0, cnt(1) - 1
                    i = cell_box_index(m1, m2, m3, lo, ngrid)
                    !
                    IF (i < 1 .OR. i > nnr) CYCLE
                    !
                    CALL cell_grid_distance(i, ngrid, step, at, bg, origin, corners, &
                                            dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                    !
                    IF (dist > cutoff) CYCLE
                    !
                    arg = (dist - width) / spread
                    val = 0.D0
                    !
                    IF (dim == 0) THEN
                        !
                        IF (dist > func_tol) &
                            val = -EXP(-arg**2) * (1.D0 / dist - arg / spread) * 2.D0
                        !
                    ELSE IF (dim == 1) THEN
                        !
                        IF (dist > func_tol) &
                            val = -EXP(-arg**2) * (1.D0 / dist - 2.D0 * arg / spread)
                        !
                    ELSE
                        val = EXP(-arg**2) * arg / spread * 2.D0
                    END IF
                    !
                    lapl(i) = lapl(i) + val * scale
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc exit data copyout(lapl)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_laplacian_kernel
    !------------------------------------------------------------------------------------
    !>
    !! hess = hess + scale * hessian of the error function
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_hessian_kernel(lzero, nnr, ngrid, lo, cnt, step, at, bg, origin, &
                                   corners, dim, axis, pos, spread, width, cutoff, &
                                   scale, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero
        INTEGER, INTENT(IN) :: nnr
        INTEGER, INTENT(IN) :: ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3)
        REAL(DP), INTENT(IN) :: corners(3, 8), pos(3), spread, width, cutoff, scale
        !
        REAL(DP), INTENT(INOUT) :: hess(3, 3, nnr)
        !
        INTEGER :: i, j, k, m1, m2, m3
        LOGICAL :: physical
        REAL(DP) :: r(3), r2, dist, arg, tmp, fact
        !
        !--------------------------------------------------------------------------------
        !
        IF (lzero) THEN
            !
            !$acc enter data create(hess)
            !
            !$acc parallel loop collapse(3) present(hess)
            DO i = 1, nnr
                !
                DO k = 1, 3
                    !
                    DO j = 1, 3
                        hess(j, k, i) = 0.D0
                    END DO
                    !
                END DO
                !
            END DO
            !
        ELSE
            !$acc enter data copyin(hess)
        END IF
        !
        !$acc parallel loop collapse(3) present(hess) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical, dist, arg, tmp, fact, j, k)
        DO m3 = 0, cnt(3) - 1
            !
            DO m2 = 0, cnt(2) - 1
                !
                DO m1 = 0, cnt(1) - 1
                    i = cell_box_index(m1, m2, m3, lo, ngrid)
                    !
                    IF (i < 1 .OR. i > nnr) CYCLE
                    !
                    CALL cell_grid_distance(i, ngrid, step, at, bg, origin, corners, &
                                            dim, axis, pos, r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                    !
                    IF (dist > cutoff .OR. dist <= func_tol) CYCLE
                    !
                    arg = (dist - width) / spread
                    fact = -EXP(-arg**2)
                    !
                    !$acc loop seq
                    DO j = 1, 3
                        !
                        !$acc loop seq
                        DO k = 1, 3
                            tmp = -r(j) * r(k) * (1.D0 / dist + 2.D0 * arg / spread)
                            !
                            IF (j == k) tmp = tmp + dist
                            !
                            hess(j, k, i) = hess(j, k, i) + fact * tmp / dist**2 * scale
                        END DO
                        !
                    END DO
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc exit data copyout(hess)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_hessian_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the gradient of function number index multiplied by the values of
    !! all the other functions of the array,
    !!
    !!     partial = \grad f_index * \prod_{k /= index} f_k
    !!
    !! which is what the derivative of a product of functions (the soft-sphere
    !! boundary) with respect to the position of one of them requires. All the
    !! functions must be centered on a point (dim = 0).
    !!
    !! It gives the same values as generating the gradient of f_index and
    !! multiplying it by each of the other functions generated over the whole grid,
    !! one after the other, but the work is limited to the box of grid points where
    !! the gradient does not vanish, and to the functions that can differ from
    !! their constant value in that box: those whose own box overlaps it. A function
    !! is only left out if that constant value is exactly one.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_gradient_times_others(funcs, index, cell, partial)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_function_erfc), INTENT(IN) :: funcs(:)
        INTEGER, INTENT(IN) :: index
        TYPE(environ_cell), INTENT(IN) :: cell
        !
        REAL(DP), INTENT(INOUT) :: partial(3, cell%nnr)
        !
        INTEGER :: k, n, nnb, ngrid(8)
        REAL(DP) :: step(3), gscale
        !
        INTEGER, ALLOCATABLE :: lo(:, :), cnt(:, :), nb(:)
        REAL(DP), ALLOCATABLE :: pos(:, :), width(:), spread(:), cutoff(:)
        REAL(DP), ALLOCATABLE :: vzero(:), dscale(:)
        !
        CHARACTER(LEN=80) :: routine = 'erfc_gradient_times_others'
        !
        !--------------------------------------------------------------------------------
        !
        n = SIZE(funcs)
        !
        IF (index < 1 .OR. index > n) CALL io%error(routine, "Index out of bound", 1)
        !
        ALLOCATE (lo(3, n), cnt(3, n), nb(n))
        ALLOCATE (pos(3, n), width(n), spread(n), cutoff(n), vzero(n), dscale(n))
        !
        !--------------------------------------------------------------------------------
        ! Parameters of the functions, as set by density_of_function
        !
        DO k = 1, n
            !
            IF (funcs(k)%dim /= 0) &
                CALL io%error(routine, "Only for functions centered on a point", 1)
            !
            IF (funcs(k)%axis < 1 .OR. funcs(k)%axis > 3) &
                CALL io%error(routine, "Wrong value of axis", 1)
            !
            pos(:, k) = funcs(k)%pos
            width(k) = funcs(k)%width
            spread(k) = funcs(k)%spread
            cutoff(k) = erfc_cutoff(funcs(k))
            !
            vzero(k) = 0.D0
            !
            IF (funcs(k)%f_type == 4) vzero(k) = funcs(k)%volume
            !
            dscale(k) = funcs(k)%get_charge(cell) / funcs(k)%erfcvolume(cell) * 0.5D0
            !
            CALL cell%grid_box(pos(:, k), cutoff(k), funcs(k)%dim, lo(:, k), cnt(:, k))
            !
        END DO
        !
        gscale = funcs(index)%get_charge(cell) / funcs(index)%erfcvolume(cell) / &
                 sqrtpi / funcs(index)%spread
        ! scaling factor of the gradient, as set by gradient_of_function
        !
        !--------------------------------------------------------------------------------
        ! Functions that have to be evaluated in the box of function index, in the
        ! order in which they are multiplied
        !
        nnb = 0
        !
        DO k = 1, n
            !
            IF (k == index) CYCLE
            !
            IF (vzero(k) == 1.D0) THEN
                !
                IF (.NOT. cell%grid_boxes_overlap(lo(:, index), cnt(:, index), &
                                                  lo(:, k), cnt(:, k))) CYCLE
                !
            END IF
            !
            nnb = nnb + 1
            nb(nnb) = k
        END DO
        !
        CALL cell%grid_parameters(ngrid, step)
        !
        CALL erfc_gradient_times_others_kernel(cell%nnr, cell%ir_end, ngrid, step, &
                                               cell%at, cell%bg, cell%origin, &
                                               cell%corners, lo(:, index), &
                                               cnt(:, index), index, gscale, n, nnb, &
                                               nb, pos, width, spread, cutoff, vzero, &
                                               dscale, partial)
        !
        DEALLOCATE (lo, cnt, nb, pos, width, spread, cutoff, vzero, dscale)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_gradient_times_others
    !------------------------------------------------------------------------------------
    !>
    !! partial = gradient of function number indx, times the values of the functions
    !! nb(1:nnb), on the box (lo, cnt) of the former; zero elsewhere
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE erfc_gradient_times_others_kernel(nnr, ir_end, ngrid, step, at, bg, &
                                                 origin, corners, lo, cnt, indx, &
                                                 gscale, n, nnb, nb, pos, width, &
                                                 spread, cutoff, vzero, dscale, partial)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, ir_end, ngrid(8), lo(3), cnt(3), indx, n, nnb, nb(n)
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3), corners(3, 8)
        REAL(DP), INTENT(IN) :: gscale
        REAL(DP), INTENT(IN) :: pos(3, n), width(n), spread(n), cutoff(n)
        REAL(DP), INTENT(IN) :: vzero(n), dscale(n)
        !
        REAL(DP), INTENT(INOUT) :: partial(3, nnr)
        !
        INTEGER :: i, k, m, m1, m2, m3
        LOGICAL :: physical
        REAL(DP) :: r(3), rk(3), r2, dist, arg, fact, val, sk, p1, p2, p3
        !
        !--------------------------------------------------------------------------------
        !
        !$acc enter data create(partial)
        !
        !$acc parallel loop present(partial)
        DO i = 1, nnr
            partial(1, i) = 0.D0
            partial(2, i) = 0.D0
            partial(3, i) = 0.D0
        END DO
        !
        !$acc parallel loop collapse(3) present(partial) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners) &
        !$acc & copyin(nb, pos, width, spread, cutoff, vzero, dscale) &
        !$acc & private(i, k, m, r, rk, r2, physical, dist, arg, fact, val, sk) &
        !$acc & private(p1, p2, p3)
        DO m3 = 0, cnt(3) - 1
            !
            DO m2 = 0, cnt(2) - 1
                !
                DO m1 = 0, cnt(1) - 1
                    i = cell_box_index(m1, m2, m3, lo, ngrid)
                    !
                    IF (i < 1 .OR. i > nnr) CYCLE
                    !
                    CALL cell_grid_distance(i, ngrid, step, at, bg, origin, corners, 0, &
                                            1, pos(:, indx), r, r2, physical)
                    ! compute minimum distance using minimum image convention
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    dist = SQRT(r2)
                    !
                    IF (dist > cutoff(indx) .OR. dist <= func_tol) CYCLE
                    !
                    !--------------------------------------------------------------------
                    ! Gradient of the error function
                    !
                    arg = (dist - width(indx)) / spread(indx)
                    fact = -EXP(-arg**2)
                    p1 = fact * r(1) / dist * gscale
                    p2 = fact * r(2) / dist * gscale
                    p3 = fact * r(3) / dist * gscale
                    !
                    !--------------------------------------------------------------------
                    ! Times the other functions; they keep their constant value beyond
                    ! their cutoff and on the points that are not generated (i > ir_end)
                    !
                    !$acc loop seq
                    DO m = 1, nnb
                        k = nb(m)
                        sk = vzero(k)
                        !
                        IF (i <= ir_end) THEN
                            !
                            CALL cell_grid_distance(i, ngrid, step, at, bg, origin, &
                                                    corners, 0, 1, pos(:, k), rk, r2, &
                                                    physical)
                            !
                            dist = SQRT(r2)
                            !
                            IF (dist <= cutoff(k)) THEN
                                arg = (dist - width(k)) / spread(k)
                                val = environ_erfc(arg)
                                sk = sk + dscale(k) * val
                            END IF
                            !
                        END IF
                        !
                        p1 = p1 * sk
                        p2 = p2 * sk
                        p3 = p3 * sk
                    END DO
                    !
                    partial(1, i) = p1
                    partial(2, i) = p2
                    partial(3, i) = p3
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc exit data copyout(partial)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE erfc_gradient_times_others_kernel
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                               PRIVATE HELPER METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    REAL(DP) FUNCTION erfcvolume(this, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        !
        REAL(DP) :: f1 = 0.0_DP, f2 = 0.0_DP
        REAL(DP) :: t, invt
        !
        CHARACTER(LEN=80) :: routine = 'erfcvolume'
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (spread => this%spread, &
                   width => this%width, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            IF (spread < func_tol .OR. width < func_tol) &
                CALL io%error(routine, 'Wrong parameters of erfc function', 1)
            !
            t = spread / width
            invt = width / spread
            f1 = (1.D0 + environ_erf(invt)) / 2.D0 ! f1 is close to one  for t-->0
            f2 = EXP(-(invt)**2) / 2.D0 / sqrtpi ! f2 is close to zero for t-->0
            !
            SELECT CASE (dim)
                !
            CASE (0)
                !
                !------------------------------------------------------------------------
                ! Zero-dimensional erfc, volume is approx the one of the
                ! sphere of radius=width
                !
                erfcvolume = fpi / 3.D0 * width**3 * &
                             ((1.D0 + 1.5D0 * t**2) * f1 + (1.D0 + t**2) * t * f2)
                !
            CASE (1)
                !
                !------------------------------------------------------------------------
                ! One-dimensional erfc, volume is approx the one of the
                ! cylinder of radius=width and length=alat*at(axis,axis)
                !
                erfcvolume = pi * width**2 * cell%at(axis, axis) * &
                             ((1.D0 + 0.5D0 * t**2) * f1 + t * f2)
                !
            CASE (2)
                !
                !------------------------------------------------------------------------
                ! Two-dimensional erfc, volume is exactly the one of the
                ! box, does not depend on spread
                !
                erfcvolume = 2.D0 * width * cell%omega / cell%at(axis, axis)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected system dimensions", 1)
                !
            END SELECT
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END FUNCTION erfcvolume
    !------------------------------------------------------------------------------------
    !>
    !! type 2 - CHARGE * NORMALIZED_ERFC_HALF(X) ! integrates to charge
    !!
    !! type 3 - HARGE * NORMALIZED_ERFC_HALF(X) * VOLUME_NORMALIZED_ERFC_HALF
    !!          goes from charge to 0
    !!
    !! type 4 - CHARGE * (1 - NORMALIZED_ERFC_HALF(x) * VOLUME_NORMALIZED_ERFC_HALF)
    !!          goes from 0 to charge
    !!
    !------------------------------------------------------------------------------------
    REAL(DP) FUNCTION get_charge(this, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_function_erfc), INTENT(IN) :: this
        TYPE(environ_cell), INTENT(IN) :: cell
        !
        CHARACTER(LEN=80) :: routine = 'get_charge'
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (f_type => this%f_type, &
                   charge => this%volume)
            !
            SELECT CASE (f_type)
                !
            CASE (2)
                get_charge = charge
                !
            CASE (3)
                get_charge = this%erfcvolume(cell) * charge
                !
            CASE (4)
                get_charge = -this%erfcvolume(cell) * charge
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected function type", 1)
                !
            END SELECT
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END FUNCTION get_charge
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_function_erfc
!----------------------------------------------------------------------------------------
