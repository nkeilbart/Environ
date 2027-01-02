!----------------------------------------------------------------------------------------
!
! Copyright (C) 2021 ENVIRON (www.quantum-environ.org)
!
!----------------------------------------------------------------------------------------
!
!     This file is part of Environ version 3.1
!
!     Environ 3.1 is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 2 of the License, or
!     (at your option) any later version.
!
!     Environ 3.1 is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more detail, either the file
!     `License' in the root directory of the present distribution, or
!     online at <http://www.gnu.org/licenses/>.
!
!----------------------------------------------------------------------------------------
!>
!! Screening of the change of the density in the self-consistent cycle of the calling
!! program (preconditioner of the density mixing), for a system in a dielectric
!!
!----------------------------------------------------------------------------------------
MODULE environ_mixing
    !------------------------------------------------------------------------------------
    !
    USE env_mp, ONLY: env_mp_sum
    !
    USE environ_param, ONLY: DP, e2, pi, fpi, tpi2
    !
    USE class_cell
    !
    USE class_core_fft, ONLY: calc_poisson_fft, calc_laplacian_fft
    !
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    PRIVATE
    !
    PUBLIC :: screen_density_change
    !
    INTEGER, PARAMETER :: maxiter = 100
    REAL(DP), PARAMETER :: tolerance = 1.D-4 ! norm of the residual / norm of drho
    REAL(DP), PARAMETER :: smearing = 0.5D0 ! of sqrt(eps), in bohr
    REAL(DP), PARAMETER :: acceptable = 1.D-1 ! above this the solution is not used
    ! only the speed of the self-consistent cycle depends on these, not its result
    !
    !------------------------------------------------------------------------------------
CONTAINS
    !------------------------------------------------------------------------------------
    !>
    !! Local Thomas-Fermi screening of drho in the presence of a dielectric. Solves
    !!
    !!     ( - div eps grad + k^2 ) v = 4 pi e2 drho ,   k^2 = 4 ( 3 rho / pi )^(1/3)
    !!
    !! and returns drho - k^2 v / (4 pi e2). With eps = 1 this is the 'local-TF'
    !! preconditioner of Quantum ESPRESSO.
    !!
    !! Conjugate gradient, with the factorization of the 'sqrt' preconditioner,
    !!
    !!     - div eps grad v = - sqrt(eps) lapl( sqrt(eps) v ) + sqrt(eps) lapl( sqrt(eps) ) v
    !!
    !! The Laplacian is inverted together with the average of k^2 / eps, so that the
    !! average of the potential, which is determined by the screening, is part of the
    !! solution. Where there is little density the operator is almost singular for a
    !! constant v, and stays positive on the grid only if the two terms above cancel.
    !! For this sqrt(eps) is smeared with a Gaussian, so that the grid can represent it,
    !! and both terms use the same Laplacian. (The factor computed with the dielectric
    !! is analytic and belongs to the permittivity without smearing.)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE screen_density_change(cell, rho, eps, drho, niter, error, applied)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_cell), INTENT(IN) :: cell
        REAL(DP), INTENT(IN) :: rho(cell%nnr) ! density of the electrons
        REAL(DP), INTENT(IN) :: eps(cell%nnr) ! permittivity
        !
        REAL(DP), INTENT(INOUT) :: drho(cell%nnr)
        INTEGER, INTENT(OUT) :: niter
        REAL(DP), INTENT(OUT) :: error ! relative residual
        LOGICAL, INTENT(OUT) :: applied ! if false, drho is unchanged
        !
        INTEGER :: i, ir, nnr, ir_end
        REAL(DP) :: fact, shift, norm, rz, rzold, pAp, alpha, beta, rr
        !
        REAL(DP), ALLOCATABLE :: scr(:), pot(:), invsqrt(:), gg(:), zero(:)
        REAL(DP), ALLOCATABLE :: v(:), r(:), z(:), p(:), Ap(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = cell%nnr
        ir_end = cell%ir_end
        niter = 0
        error = 1.D0
        applied = .FALSE.
        fact = 1.D0 / (e2 * fpi)
        !
        ALLOCATE (scr(nnr), pot(nnr), invsqrt(nnr), v(nnr), r(nnr), z(nnr), p(nnr), &
                  Ap(nnr), gg(cell%dfft%ngm), zero(cell%dfft%ngm))
        !
        !$acc data copyin(rho, eps) copy(drho) &
        !$acc      create(scr, pot, invsqrt, v, r, z, p, Ap, gg, zero)
        !
        !--------------------------------------------------------------------------------
        ! Smeared sqrt(eps). The Poisson kernel multiplies by e2 / (pi gg): with this gg
        ! it multiplies by the Gaussian
        !
        gg = e2 / pi * EXP(MIN(0.5D0 * smearing**2 * tpi2 * cell%gg, 5.D2))
        zero = 0.D0
        !
        !$acc update device(gg, zero)
        !
        !$acc parallel loop
        DO ir = 1, nnr
            z(ir) = SQRT(eps(ir))
        END DO
        !
        CALL calc_poisson_fft(cell%dfft, gg, zero, 1, z, z)
        ! in place, as in the solvers: the kernel reads z in full before it writes it
        !
        !--------------------------------------------------------------------------------
        ! Screening, and its average weighted with 1 / eps
        !
        shift = 0.D0
        norm = 0.D0
        !
        !$acc parallel loop reduction(+:shift, norm)
        DO ir = 1, nnr
            z(ir) = MAX(z(ir), 1.D-1) ! only acts on points that are not part of the grid
            scr(ir) = 4.D0 * (3.D0 * MAX(rho(ir), 0.D0) / pi)**(1.D0 / 3.D0) * fact
            invsqrt(ir) = 1.D0 / z(ir)
            !
            IF (ir <= ir_end) THEN
                shift = shift + scr(ir) * invsqrt(ir)**2
                norm = norm + drho(ir)**2
            END IF
            !
        END DO
        !
        CALL env_mp_sum(shift, cell%dfft%comm)
        CALL env_mp_sum(norm, cell%dfft%comm)
        shift = shift / cell%nnt
        norm = SQRT(norm)
        !
        IF (norm > 0.D0 .AND. shift > 0.D0) THEN
            !
            !----------------------------------------------------------------------------
            ! pot is what the operator has in addition to the part that is inverted by
            ! the preconditioner
            !
            CALL calc_laplacian_fft(cell%dfft, cell%gg, z, pot)
            !
            !$acc parallel loop
            DO ir = 1, nnr
                pot(ir) = z(ir) * pot(ir) * fact + scr(ir) - shift * z(ir)**2
                r(ir) = drho(ir) / norm
                v(ir) = 0.D0
                p(ir) = 0.D0
                Ap(ir) = 0.D0
            END DO
            !
            gg = cell%gg + shift / fact / tpi2
            !
            !$acc update device(gg)
            !
            rzold = 0.D0
            !
            DO i = 1, maxiter
                !
                !------------------------------------------------------------------------
                ! Preconditioner
                !
                !$acc parallel loop
                DO ir = 1, nnr
                    z(ir) = r(ir) * invsqrt(ir)
                END DO
                !
                CALL calc_poisson_fft(cell%dfft, gg, zero, 1, z, z)
                !
                rz = 0.D0
                !
                !$acc parallel loop reduction(+:rz)
                DO ir = 1, nnr
                    z(ir) = z(ir) * invsqrt(ir)
                    IF (ir <= ir_end) rz = rz + r(ir) * z(ir)
                END DO
                !
                CALL env_mp_sum(rz, cell%dfft%comm)
                !
                !------------------------------------------------------------------------
                ! New direction and operator applied to it
                !
                beta = 0.D0
                IF (i > 1) beta = rz / rzold
                rzold = rz
                pAp = 0.D0
                !
                !$acc parallel loop reduction(+:pAp)
                DO ir = 1, nnr
                    p(ir) = z(ir) + beta * p(ir)
                    Ap(ir) = pot(ir) * z(ir) + r(ir) + beta * Ap(ir)
                    IF (ir <= ir_end) pAp = pAp + p(ir) * Ap(ir)
                END DO
                !
                CALL env_mp_sum(pAp, cell%dfft%comm)
                !
                IF (.NOT. (rz > 0.D0 .AND. pAp > 0.D0)) EXIT
                ! also if they are not numbers; the last solution is used if acceptable
                !
                alpha = rz / pAp
                rr = 0.D0
                !
                !$acc parallel loop reduction(+:rr)
                DO ir = 1, nnr
                    v(ir) = v(ir) + alpha * p(ir)
                    r(ir) = r(ir) - alpha * Ap(ir)
                    IF (ir <= ir_end) rr = rr + r(ir)**2
                END DO
                !
                CALL env_mp_sum(rr, cell%dfft%comm)
                !
                niter = i
                error = SQRT(rr)
                !
                IF (error < tolerance) EXIT
                !
            END DO
            !
            IF (error < acceptable) THEN
                applied = .TRUE.
                !
                !$acc parallel loop
                DO ir = 1, nnr
                    drho(ir) = drho(ir) - norm * scr(ir) * v(ir)
                END DO
                !
            END IF
            !
        END IF
        !
        !$acc end data
        !
        DEALLOCATE (scr, pot, invsqrt, v, r, z, p, Ap, gg, zero)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE screen_density_change
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE environ_mixing
!----------------------------------------------------------------------------------------
