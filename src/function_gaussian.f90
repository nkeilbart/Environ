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
MODULE class_function_gaussian
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    !
    USE environ_param, ONLY: DP, sqrtpi
    !
    USE class_cell
    USE class_density
    USE class_function
    USE class_gradient
    USE class_hessian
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
    TYPE, EXTENDS(environ_function), PUBLIC :: environ_function_gaussian
        !--------------------------------------------------------------------------------
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: density => density_of_function
        PROCEDURE :: gradient => gradient_of_function
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_function_gaussian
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
        CLASS(environ_function_gaussian), INTENT(IN) :: this
        TYPE(environ_density), INTENT(INOUT) :: density
        !
        INTEGER, OPTIONAL, INTENT(OUT) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(OUT) :: vals(:), r_vals(:, :), dist_vals(:)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        LOGICAL :: lzero
        REAL(DP) :: step(3), scale, length
        !
        CHARACTER(LEN=80) :: routine = 'density_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ABS(this%volume) < func_tol) RETURN
        !
        IF (ABS(this%spread) < func_tol) &
            CALL io%error(routine, "Wrong spread for Gaussian function", 1)
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        ! (done by the kernel, where the function is generated)
        !
        lzero = .FALSE.
        !
        IF (PRESENT(zero)) lzero = zero
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => density%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   charge => this%volume, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            SELECT CASE (dim)
                !
            CASE (0)
                scale = charge / (sqrtpi * spread)**3
                !
            CASE (1)
                length = ABS(cell%at(axis, axis))
                scale = charge / length / (sqrtpi * spread)**2
                !
            CASE (2)
                length = ABS(cell%at(axis, axis))
                scale = charge * length / cell%omega / (sqrtpi * spread)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected system dimensions", 1)
                !
            END SELECT
            !
            !----------------------------------------------------------------------------
            !
            ! The function vanishes where (distance / spread)**2 > exp_tol, so it is
            ! only generated on a box of grid points around its center (the whole
            ! grid if it is not centered on a point), by a kernel that applies that
            ! test to the points it visits
            !
            CALL cell%grid_parameters(ngrid, step)
            !
            CALL cell%grid_box(pos, spread * SQRT(exp_tol), dim, lo, cnt)
            !
            CALL gaussian_density_kernel(lzero, cell%ir_end, cell%nnr, ngrid, lo, cnt, &
                                         step, cell%at, cell%bg, cell%origin, &
                                         cell%corners, dim, axis, pos, spread, scale, &
                                         density%of_r)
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
        CLASS(environ_function_gaussian), INTENT(IN) :: this
        !
        LOGICAL, OPTIONAL, INTENT(IN) :: zero
        INTEGER, OPTIONAL, INTENT(IN) :: ir(:)
        REAL(DP), OPTIONAL, INTENT(IN) :: r_vals(:, :), dist_vals(:)
        !
        TYPE(environ_gradient), INTENT(INOUT) :: gradient
        REAL(DP), OPTIONAL, INTENT(OUT) :: vals(:, :)
        !
        INTEGER :: ngrid(8), lo(3), cnt(3)
        LOGICAL :: lzero
        REAL(DP) :: step(3), scale, length
        !
        CHARACTER(LEN=80) :: routine = 'gradient_of_function'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ABS(this%volume) < func_tol) RETURN
        !
        IF (ABS(this%spread) < func_tol) &
            CALL io%error(routine, "Wrong spread for Gaussian function", 1)
        !
        IF (this%axis < 1 .OR. this%axis > 3) &
            CALL io%error(routine, "Wrong value of axis", 1)
        !
        !--------------------------------------------------------------------------------
        ! If called directly and not through a functions object, initialize the register
        ! (done by the kernel, where the function is generated)
        !
        lzero = .FALSE.
        !
        IF (PRESENT(zero)) lzero = zero
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => gradient%cell, &
                   pos => this%pos, &
                   spread => this%spread, &
                   charge => this%volume, &
                   dim => this%dim, &
                   axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Set local parameters
            !
            SELECT CASE (dim)
                !
            CASE (0)
                scale = charge / (sqrtpi * spread)**3
                !
            CASE (1)
                length = ABS(cell%at(axis, axis))
                scale = charge / length / (sqrtpi * spread)**2
                !
            CASE (2)
                length = ABS(cell%at(axis, axis))
                scale = charge * length / cell%omega / (sqrtpi * spread)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected system dimensions", 1)
                !
            END SELECT
            !
            scale = scale * 2.D0 / spread**2
            !
            !----------------------------------------------------------------------------
            !
            ! See density_of_function
            !
            CALL cell%grid_parameters(ngrid, step)
            !
            CALL cell%grid_box(pos, spread * SQRT(exp_tol), dim, lo, cnt)
            !
            CALL gaussian_gradient_kernel(lzero, cell%ir_end, cell%nnr, ngrid, lo, cnt, &
                                          step, cell%at, cell%bg, cell%origin, &
                                          cell%corners, dim, axis, pos, spread, scale, &
                                          gradient%of_r)
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gradient_of_function
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                      KERNELS
    !
    ! Plain-array kernels, offloaded with OpenACC, that generate the function on the
    ! box of grid points returned by cell%grid_box. The position of each point is
    ! computed from its index (cell_grid_distance), so that only the result is
    ! exchanged with the device: it is created there when it starts from zero,
    ! copied in when the function is added to its current values, and copied out at
    ! the end, unless the caller already holds it on the device.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! dens = dens + scale * exp(-(dist / spread)**2) on the first n points
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gaussian_density_kernel(lzero, n, nnr, ngrid, lo, cnt, step, at, bg, &
                                       origin, corners, dim, axis, pos, spread, scale, &
                                       dens)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero ! start from zero instead of the current values
        INTEGER, INTENT(IN) :: n, nnr, ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3), corners(3, 8)
        REAL(DP), INTENT(IN) :: pos(3), spread, scale
        !
        REAL(DP), INTENT(INOUT) :: dens(nnr)
        !
        INTEGER :: i, m1, m2, m3
        INTEGER :: first(3), last(3)
        LOGICAL :: physical
        REAL(DP) :: r(3), r2
        !
        !--------------------------------------------------------------------------------
        !
        IF (lzero) THEN
            !
            !$acc enter data create(dens)
            !
            !$acc parallel loop present(dens)
            DO i = 1, nnr
                dens(i) = 0.D0
            END DO
            !
        ELSE
            !$acc enter data copyin(dens)
        END IF
        !
        CALL cell_box_owned(lo, cnt, ngrid, first, last)
        !
        !$acc parallel loop collapse(3) present(dens) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical)
        DO m3 = first(3), last(3)
            !
            DO m2 = first(2), last(2)
                !
                DO m1 = first(1), last(1)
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
                    r2 = r2 / spread**2
                    !
                    IF (r2 > exp_tol) CYCLE
                    !
                    dens(i) = dens(i) + scale * EXP(-r2) ! compute Gaussian function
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
    END SUBROUTINE gaussian_density_kernel
    !------------------------------------------------------------------------------------
    !>
    !! grad = grad - scale * exp(-(dist / spread)**2) * r on the first n points
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gaussian_gradient_kernel(lzero, n, nnr, ngrid, lo, cnt, step, at, bg, &
                                       origin, corners, dim, axis, pos, spread, scale, &
                                       grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: lzero ! start from zero instead of the current values
        INTEGER, INTENT(IN) :: n, nnr, ngrid(8), lo(3), cnt(3), dim, axis
        REAL(DP), INTENT(IN) :: step(3), at(3, 3), bg(3, 3), origin(3), corners(3, 8)
        REAL(DP), INTENT(IN) :: pos(3), spread, scale
        !
        REAL(DP), INTENT(INOUT) :: grad(3, nnr)
        !
        INTEGER :: i, m1, m2, m3
        INTEGER :: first(3), last(3)
        LOGICAL :: physical
        REAL(DP) :: r(3), r2, fact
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
        CALL cell_box_owned(lo, cnt, ngrid, first, last)
        !
        !$acc parallel loop collapse(3) present(grad) &
        !$acc & copyin(ngrid, lo, step, at, bg, origin, corners, pos) &
        !$acc & private(i, r, r2, physical, fact)
        DO m3 = first(3), last(3)
            !
            DO m2 = first(2), last(2)
                !
                DO m1 = first(1), last(1)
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
                    r2 = r2 / spread**2
                    !
                    IF (r2 > exp_tol) CYCLE
                    !
                    fact = -EXP(-r2)
                    grad(1, i) = grad(1, i) + scale * (fact * r(1))
                    grad(2, i) = grad(2, i) + scale * (fact * r(2))
                    grad(3, i) = grad(3, i) + scale * (fact * r(3))
                    ! compute gradient of Gaussian function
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
    END SUBROUTINE gaussian_gradient_kernel
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_function_gaussian
!----------------------------------------------------------------------------------------
