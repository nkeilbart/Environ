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
!          Francesco Nattino  (THEOS and NCCR-MARVEL, EPFL)
!          Nicola Marzari     (THEOS and NCCR-MARVEL, EPFL)
!          Edan Bainglass     (Department of Physics, UNT)
!
!----------------------------------------------------------------------------------------
!>
!!
!----------------------------------------------------------------------------------------
MODULE class_core_fft
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE env_fft_types, ONLY: env_fft_type_descriptor
    USE env_fft_interfaces, ONLY: env_fwfft, env_invfft
    !
    USE environ_param, ONLY: DP, pi, tpi, tpi2, fpi, e2
    !
    USE class_cell
    USE class_density
    USE class_gradient
    USE class_hessian
    USE class_functions
    !
    USE class_core
    !
    USE tools_math, ONLY: environ_erf, environ_erfc
    !
    !------------------------------------------------------------------------------------
    !
    IMPLICIT NONE
    !
    PRIVATE
    !
    PUBLIC :: calc_gradient_fft, calc_laplacian_fft, calc_hessian_fft, calc_dsurface_fft, &
              calc_force_ions_fft, calc_poisson_fft
    ! kernels, also used by core_fft_lowpass and environ_mixing
    !
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    TYPE, EXTENDS(environ_core), PUBLIC :: core_fft
        !--------------------------------------------------------------------------------
        !
        LOGICAL :: use_internal_pbc_corr = .FALSE.
        !
        REAL(DP) :: alpha = 0.D0
        REAL(DP) :: beta = 0.D0
        !
        REAL(DP), ALLOCATABLE :: correction(:)
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: create => create_core_fft
        PROCEDURE :: init => init_core_fft
        PROCEDURE :: update_cell => update_core_fft_cell
        PROCEDURE :: destroy => destroy_core_fft
        !
        PROCEDURE :: gradient => gradient_fft
        PROCEDURE :: divergence => divergence_fft
        PROCEDURE :: laplacian => laplacian_fft
        PROCEDURE :: hessian => hessian_fft
        PROCEDURE :: dsurface => dsurface_fft
        !
        PROCEDURE :: calc_convolution_density
        PROCEDURE :: calc_convolution_gradient
        PROCEDURE :: calc_convolution_hessian
        !
        PROCEDURE :: poisson => poisson_fft
        PROCEDURE :: grad_poisson => grad_poisson_fft
        PROCEDURE :: force => force_fft
        !
        PROCEDURE :: grad_v_h_of_rho_r
        PROCEDURE :: hess_v_h_of_rho_r
        PROCEDURE :: field_of_grad_rho
        !
        PROCEDURE, PRIVATE :: update_mt_correction
        !
        !--------------------------------------------------------------------------------
    END TYPE core_fft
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
    SUBROUTINE create_core_fft(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_core_fft'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ASSOCIATED(this%cell)) CALL io%create_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        this%core_type = 'fft'
        this%alpha = 0.D0
        this%beta = 0.D0
        !
        NULLIFY (this%cell)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_core_fft
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_core_fft(this, cell, use_internal_pbc_corr)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_cell), TARGET, INTENT(IN) :: cell
        LOGICAL, OPTIONAL, INTENT(IN) :: use_internal_pbc_corr
        !
        CLASS(core_fft), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create()
        !
        this%cell => cell
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(use_internal_pbc_corr)) &
            this%use_internal_pbc_corr = use_internal_pbc_corr
        !
        ALLOCATE (this%correction(cell%dfft%ngm))
        !
        IF (this%use_internal_pbc_corr) THEN
            CALL this%update_mt_correction()
        ELSE
            this%correction = 0.D0
        END IF
        !
        !--------------------------------------------------------------------------------
        ! The correction to the kernel only changes with the cell: keep a copy on the
        ! device for the Poisson kernels (nothing is done without OpenACC)
        !
        CALL cell_device_keep(SIZE(this%correction), this%correction)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_core_fft
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_core_fft_cell(this, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_cell), TARGET, INTENT(IN) :: cell
        !
        CLASS(core_fft), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        this%cell => cell
        !
        IF (this%use_internal_pbc_corr) THEN
            !
            CALL this%update_mt_correction()
            !
            CALL cell_device_refresh(SIZE(this%correction), this%correction)
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_core_fft_cell
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE destroy_core_fft(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'destroy_core_fft'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(this%cell)) RETURN
        !
        IF (.NOT. ALLOCATED(this%correction)) CALL io%destroy_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        CALL cell_device_release(SIZE(this%correction), this%correction)
        !
        DEALLOCATE (this%correction)
        !
        NULLIFY (this%cell)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE destroy_core_fft
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                 DERIVATIVE METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Calculates grad = \grad a
    !! input : f(:)      a real function on the real-space FFT grid
    !! output: grad(3,:) \grad a, real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gradient_fft(this, f, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_gradient_fft(this%cell%dfft, this%cell%g, f%of_r, grad%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gradient_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates div = \sum_i \grad_i a_i in R-space
    !! input : grad(3,:) a real function on the real-space FFT grid
    !! output: div(:)    \sum_i \grad_i a_i, real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE divergence_fft(this, grad, div)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_gradient), INTENT(IN) :: grad
        !
        TYPE(environ_density), INTENT(INOUT) :: div
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_divergence_fft(this%cell%dfft, this%cell%g, grad%of_r, div%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE divergence_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates lapla = laplacian(a)
    !! input : f(:)       A real function on the real-space FFT grid
    !! output: lapla(:)   \nabla^2 a, real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE laplacian_fft(this, f, lapla)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_density), INTENT(INOUT) :: lapla
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_laplacian_fft(this%cell%dfft, this%cell%gg, f%of_r, lapla%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE laplacian_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates grad = \grad a and hess = hessian(a)
    !! input : f(:)        a real function on the real-space FFT grid
    !! output: grad(3,:)   \grad a, real, on the real-space FFT grid
    !!         hess(3,3,:) hessian(a), real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE hessian_fft(this, f, grad, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_hessian), INTENT(INOUT) :: hess
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_hessian_fft(this%cell%dfft, this%cell%g, f%of_r, grad%of_r, &
                              hess%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE hessian_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates grad = \grad a, the surface derivative dsurf of a (without
    !! prefactor) and, if requested, lapla = laplacian(a), without returning the
    !! hessian of a
    !! input : f(:)      a real function on the real-space FFT grid
    !! output: grad(3,:) \grad a, real, on the real-space FFT grid
    !!         dsurf(:)  \sum_{j/=k} (g_j g_k h_jk - g_j g_j h_kk) / |g|^3
    !!         lapl(:)   \nabla^2 a
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dsurface_fft(this, f, grad, dsurf, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_density), INTENT(INOUT) :: dsurf
        TYPE(environ_density), OPTIONAL, INTENT(INOUT) :: lapl
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(lapl)) THEN
            !
            CALL calc_dsurface_fft(this%cell%dfft, this%cell%g, this%cell%ir_end, &
                                   f%of_r, grad%of_r, dsurf%of_r, lapl%of_r)
            !
        ELSE
            !
            CALL calc_dsurface_fft(this%cell%dfft, this%cell%g, this%cell%ir_end, &
                                   f%of_r, grad%of_r, dsurf%of_r)
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dsurface_fft
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                DERIVATIVE KERNELS
    !
    ! The kernels work on plain arrays, so that they can be offloaded with OpenACC
    ! without mapping the Environ derived types to the device. The FFT descriptor and
    ! its index arrays (nl, nlm) are placed on the device by the FFT library when they
    ! are set. Inside host_data regions the generic FFT interfaces resolve to the
    ! device drivers of the library; without OpenACC the directives are comments and
    ! everything runs on the host.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Multiplies the Fourier components aux(G) of a function by filter(G). Only the
    !! components at +G are changed: the derivative kernels read no others.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_filter_gvectors(dfft, filter, aux)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: filter(dfft%ngm)
        !
        COMPLEX(DP), INTENT(INOUT) :: aux(dfft%nnr)
        !
        INTEGER :: n, ngm
        !
        !--------------------------------------------------------------------------------
        !
        ngm = dfft%ngm
        !
        !$acc parallel loop present(dfft, dfft%nl, aux) copyin(filter)
        DO n = 1, ngm
            aux(dfft%nl(n)) = aux(dfft%nl(n)) * filter(n)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_filter_gvectors
    !------------------------------------------------------------------------------------
    !>
    !! Calculates ga = \grad a
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_gradient_fft(dfft, g, a, ga, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: a(dfft%nnr)
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(dfft%ngm) ! factors applied to a(G)
        !
        REAL(DP), INTENT(OUT) :: ga(3, dfft%nnr)
        !
        INTEGER :: i, n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: aux(:), gaux(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (aux(nnr), gaux(nnr))
        !
        !$acc data copyin(a, g) copyout(ga) create(aux, gaux)
        !
        !$acc parallel loop
        DO n = 1, nnr
            aux(n) = CMPLX(a(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(aux)
        CALL env_fwfft('Rho', aux, dfft) ! bring a(r) to G-space, a(G)
        !$acc end host_data
        !
        IF (PRESENT(filter)) CALL calc_filter_gvectors(dfft, filter, aux)
        !
        !--------------------------------------------------------------------------------
        ! Multiply by (iG) to get (\grad_ipol a)(G)
        !
        DO i = 1, 3
            !
            CALL calc_ig_times(dfft, g, i, aux, gaux)
            !
            !$acc host_data use_device(gaux)
            CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space, (\grad_ipol a)(r)
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                ga(i, n) = tpi * REAL(gaux(n), kind=DP)
                ! add the factor 2\pi/a missing in the definition of G
            END DO
            !
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (aux, gaux)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_gradient_fft
    !------------------------------------------------------------------------------------
    !>
    !! Fills gaux(G) = i G_ipol aux(G) on the FFT grid, with gaux(-G) = gaux*(G) when
    !! the Gamma trick is in use. aux and gaux must be present on the device.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_ig_times(dfft, g, ipol, aux, gaux)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm)
        INTEGER, INTENT(IN) :: ipol
        COMPLEX(DP), INTENT(IN) :: aux(dfft%nnr)
        !
        COMPLEX(DP), INTENT(OUT) :: gaux(dfft%nnr)
        !
        INTEGER :: n, nnr, ngm
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        !$acc data present(g, aux, gaux)
        !
        !$acc parallel loop
        DO n = 1, nnr
            gaux(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        IF (dfft%lgamma) THEN
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
            DO n = 1, ngm
                !
                gaux(dfft%nl(n)) = g(ipol, n) * &
                                   CMPLX(-AIMAG(aux(dfft%nl(n))), &
                                         REAL(aux(dfft%nl(n)), kind=DP), kind=DP)
                !
                gaux(dfft%nlm(n)) = CONJG(gaux(dfft%nl(n)))
            END DO
            !
        ELSE
            !
            !$acc parallel loop present(dfft, dfft%nl)
            DO n = 1, ngm
                !
                gaux(dfft%nl(n)) = g(ipol, n) * &
                                   CMPLX(-AIMAG(aux(dfft%nl(n))), &
                                         REAL(aux(dfft%nl(n)), kind=DP), kind=DP)
                !
            END DO
            !
        END IF
        !
        !$acc end data
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_ig_times
    !------------------------------------------------------------------------------------
    !>
    !! Calculates da = \sum_i \grad_i a_i in R-space
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_divergence_fft(dfft, g, a, da)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: a(3, dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: da(dfft%nnr)
        !
        INTEGER :: i, n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: aux(:), gaux(:)
        COMPLEX(DP) :: fp, fm, aux1, aux2
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (aux(nnr), gaux(nnr))
        !
        !$acc data copyin(a, g) copyout(da) create(aux, gaux)
        !
        !$acc parallel loop
        DO n = 1, nnr
            gaux(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        IF (dfft%lgamma) THEN
            !
            !----------------------------------------------------------------------------
            ! Gamma tricks: perform 2 FFT's in a single shot
            !
            ! x and y
            !
            !$acc parallel loop
            DO n = 1, nnr
                aux(n) = CMPLX(a(1, n), a(2, n), kind=DP)
            END DO
            !
            !$acc host_data use_device(aux)
            CALL env_fwfft('Rho', aux, dfft) ! bring a(i,r) to G-space, a(G)
            !$acc end host_data
            !
            !----------------------------------------------------------------------------
            ! Multiply by iG to get the gradient in G-space
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm) &
            !$acc & private(fp, fm, aux1, aux2)
            DO n = 1, ngm
                fp = (aux(dfft%nl(n)) + aux(dfft%nlm(n))) * 0.5_DP
                fm = (aux(dfft%nl(n)) - aux(dfft%nlm(n))) * 0.5_DP
                aux1 = CMPLX(REAL(fp, kind=DP), AIMAG(fm), kind=DP)
                aux2 = CMPLX(AIMAG(fp), -REAL(fm, kind=DP), kind=DP)
                !
                gaux(dfft%nl(n)) = CMPLX(0.0_DP, g(1, n), kind=DP) * aux1 + &
                                   CMPLX(0.0_DP, g(2, n), kind=DP) * aux2
                !
            END DO
            !
            !----------------------------------------------------------------------------
            ! z
            !
            !$acc parallel loop
            DO n = 1, nnr
                aux(n) = CMPLX(a(3, n), 0.0_DP, kind=DP)
            END DO
            !
            !$acc host_data use_device(aux)
            CALL env_fwfft('Rho', aux, dfft) ! bring a(i, r) to G-space, a(G)
            !$acc end host_data
            !
            !----------------------------------------------------------------------------
            ! Multiply by iG to get the gradient in G-space
            ! Fill both gaux(G) and gaux(-G) = gaux*(G)
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
            DO n = 1, ngm
                !
                gaux(dfft%nl(n)) = gaux(dfft%nl(n)) + &
                                   g(3, n) * &
                                   CMPLX(-AIMAG(aux(dfft%nl(n))), &
                                         REAL(aux(dfft%nl(n)), kind=DP), kind=DP)
                !
                gaux(dfft%nlm(n)) = CONJG(gaux(dfft%nl(n)))
            END DO
            !
        ELSE
            !
            DO i = 1, 3
                !
                !$acc parallel loop
                DO n = 1, nnr
                    aux(n) = CMPLX(a(i, n), 0.0_DP, kind=DP)
                END DO
                !
                !$acc host_data use_device(aux)
                CALL env_fwfft('Rho', aux, dfft) ! bring a(i,r) to G-space, a(G)
                !$acc end host_data
                !
                !------------------------------------------------------------------------
                ! Multiply by iG to get the gradient in G-space
                !
                !$acc parallel loop present(dfft, dfft%nl)
                DO n = 1, ngm
                    !
                    gaux(dfft%nl(n)) = &
                        gaux(dfft%nl(n)) + &
                        g(i, n) * &
                        CMPLX(-AIMAG(aux(dfft%nl(n))), &
                              REAL(aux(dfft%nl(n)), kind=DP), kind=DP)
                    !
                END DO
                !
            END DO
            !
        END IF
        !
        !$acc host_data use_device(gaux)
        CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space, (\grad_ipol a)(r)
        !$acc end host_data
        !
        !$acc parallel loop
        DO n = 1, nnr
            da(n) = tpi * REAL(gaux(n), kind=DP)
            ! Add the factor 2\pi/a missing in the definition of G and sum
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (aux, gaux)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_divergence_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates lapla = laplacian(a)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_laplacian_fft(dfft, gg, a, lapla, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: a(dfft%nnr)
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(dfft%ngm) ! factors applied to a(G)
        !
        REAL(DP), INTENT(OUT) :: lapla(dfft%nnr)
        !
        INTEGER :: n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: aux(:), laux(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (aux(nnr), laux(nnr))
        !
        !$acc data copyin(a, gg) copyout(lapla) create(aux, laux)
        !
        !$acc parallel loop
        DO n = 1, nnr
            aux(n) = CMPLX(a(n), 0.0_DP, kind=DP)
            laux(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        !$acc host_data use_device(aux)
        CALL env_fwfft('Rho', aux, dfft) ! bring a(r) to G-space, a(G)
        !$acc end host_data
        !
        IF (PRESENT(filter)) CALL calc_filter_gvectors(dfft, filter, aux)
        !
        !--------------------------------------------------------------------------------
        ! Compute the laplacian
        !
        IF (dfft%lgamma) THEN
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
            DO n = 1, ngm
                laux(dfft%nl(n)) = -gg(n) * aux(dfft%nl(n))
                laux(dfft%nlm(n)) = CONJG(laux(dfft%nl(n)))
            END DO
            !
        ELSE
            !
            !$acc parallel loop present(dfft, dfft%nl)
            DO n = 1, ngm
                laux(dfft%nl(n)) = -gg(n) * aux(dfft%nl(n))
            END DO
            !
        END IF
        !
        !$acc host_data use_device(laux)
        CALL env_invfft('Rho', laux, dfft) ! bring back to R-space, (\lapl a)(r)
        !$acc end host_data
        !
        !$acc parallel loop
        DO n = 1, nnr
            lapla(n) = tpi2 * REAL(laux(n), kind=DP)
            ! add the missing factor (2\pi)^2 in G
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (aux, laux)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_laplacian_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates ga = \grad a and ha = hessian(a)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_hessian_fft(dfft, g, a, ga, ha, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: a(dfft%nnr)
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(dfft%ngm) ! factors applied to a(G)
        !
        REAL(DP), INTENT(OUT) :: ga(3, dfft%nnr)
        REAL(DP), INTENT(OUT) :: ha(3, 3, dfft%nnr)
        !
        INTEGER :: i, j, n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: aux(:), gaux(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (aux(nnr), gaux(nnr))
        !
        !$acc data copyin(a, g) copyout(ga, ha) create(aux, gaux)
        !
        !$acc parallel loop
        DO n = 1, nnr
            aux(n) = CMPLX(a(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(aux)
        CALL env_fwfft('Rho', aux, dfft) ! bring a(r) to G-space, a(G)
        !$acc end host_data
        !
        IF (PRESENT(filter)) CALL calc_filter_gvectors(dfft, filter, aux)
        !
        !--------------------------------------------------------------------------------
        ! Multiply by (iG) to get (\grad_ipol a)(G)
        !
        DO i = 1, 3
            !
            CALL calc_ig_times(dfft, g, i, aux, gaux)
            !
            !$acc host_data use_device(gaux)
            CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space, (\grad_ipol a)(r)
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                ga(i, n) = tpi * REAL(gaux(n), kind=DP)
                ! add the factor 2\pi/a missing in the definition of G
            END DO
            !
            !----------------------------------------------------------------------------
            ! Compute the second derivatives
            !
            DO j = 1, i
                !
                !$acc parallel loop
                DO n = 1, nnr
                    gaux(n) = (0.0_DP, 0.0_DP)
                END DO
                !
                IF (dfft%lgamma) THEN
                    !
                    !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
                    DO n = 1, ngm
                        gaux(dfft%nl(n)) = -g(i, n) * g(j, n) * aux(dfft%nl(n))
                        gaux(dfft%nlm(n)) = CONJG(gaux(dfft%nl(n)))
                    END DO
                    !
                ELSE
                    !
                    !$acc parallel loop present(dfft, dfft%nl)
                    DO n = 1, ngm
                        gaux(dfft%nl(n)) = -g(i, n) * g(j, n) * aux(dfft%nl(n))
                    END DO
                    !
                END IF
                !
                !$acc host_data use_device(gaux)
                CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space
                !$acc end host_data
                !
                !$acc parallel loop
                DO n = 1, nnr
                    ha(i, j, n) = tpi2 * REAL(gaux(n), kind=DP)
                    ! add the factor (2\pi)**2 missing in the definition of G
                    !
                    ha(j, i, n) = ha(i, j, n)
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (aux, gaux)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_hessian_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates ga = \grad a, the surface derivative of a (without prefactor) on
    !! the first ir_end points and, if present, lapla = laplacian(a).
    !!
    !! The six independent components of the hessian are kept in a work array (on
    !! the device with OpenACC) instead of being returned, so that the caller does
    !! not need a hessian on the host.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dsurface_fft(dfft, g, ir_end, a, ga, dsurf, lapla, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        INTEGER, INTENT(IN) :: ir_end
        REAL(DP), INTENT(IN) :: a(dfft%nnr)
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(dfft%ngm) ! factors applied to a(G)
        !
        REAL(DP), INTENT(OUT) :: ga(3, dfft%nnr)
        REAL(DP), INTENT(INOUT) :: dsurf(dfft%nnr)
        REAL(DP), OPTIONAL, INTENT(OUT) :: lapla(dfft%nnr)
        !
        REAL(DP), PARAMETER :: toldsurface = 1.D-50
        !
        INTEGER :: i, j, k, n, nnr, ngm
        REAL(DP) :: g1, g2, g3, gmod, d
        COMPLEX(DP), ALLOCATABLE :: aux(:), gaux(:)
        REAL(DP), ALLOCATABLE :: hd(:, :), ho(:, :)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (aux(nnr), gaux(nnr))
        ALLOCATE (hd(3, nnr)) ! (1,1), (2,2), (3,3)
        ALLOCATE (ho(3, nnr)) ! (2,1), (3,1), (3,2)
        !
        ! (two arrays of the size of a gradient and not one of six components: freeing
        ! a block larger than any other raises the size up to which the C library
        ! keeps freed memory on its heap, and the peak memory of the process with it)
        !
        !$acc data copyin(a, g) copyout(ga) copy(dsurf) create(aux, gaux, hd, ho)
        !
        !$acc parallel loop
        DO n = 1, nnr
            aux(n) = CMPLX(a(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(aux)
        CALL env_fwfft('Rho', aux, dfft) ! bring a(r) to G-space, a(G)
        !$acc end host_data
        !
        IF (PRESENT(filter)) CALL calc_filter_gvectors(dfft, filter, aux)
        !
        !--------------------------------------------------------------------------------
        ! Gradient and second derivatives, as in calc_hessian_fft
        !
        DO i = 1, 3
            !
            CALL calc_ig_times(dfft, g, i, aux, gaux)
            !
            !$acc host_data use_device(gaux)
            CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space, (\grad_ipol a)(r)
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                ga(i, n) = tpi * REAL(gaux(n), kind=DP)
                ! add the factor 2\pi/a missing in the definition of G
            END DO
            !
            DO j = 1, i
                !
                !$acc parallel loop
                DO n = 1, nnr
                    gaux(n) = (0.0_DP, 0.0_DP)
                END DO
                !
                IF (dfft%lgamma) THEN
                    !
                    !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
                    DO n = 1, ngm
                        gaux(dfft%nl(n)) = -g(i, n) * g(j, n) * aux(dfft%nl(n))
                        gaux(dfft%nlm(n)) = CONJG(gaux(dfft%nl(n)))
                    END DO
                    !
                ELSE
                    !
                    !$acc parallel loop present(dfft, dfft%nl)
                    DO n = 1, ngm
                        gaux(dfft%nl(n)) = -g(i, n) * g(j, n) * aux(dfft%nl(n))
                    END DO
                    !
                END IF
                !
                !$acc host_data use_device(gaux)
                CALL env_invfft('Rho', gaux, dfft) ! bring back to R-space
                !$acc end host_data
                !
                ! add the factor (2\pi)**2 missing in the definition of G
                !
                IF (i == j) THEN
                    !
                    !$acc parallel loop
                    DO n = 1, nnr
                        hd(i, n) = tpi2 * REAL(gaux(n), kind=DP)
                    END DO
                    !
                ELSE
                    k = i + j - 2
                    !
                    !$acc parallel loop
                    DO n = 1, nnr
                        ho(k, n) = tpi2 * REAL(gaux(n), kind=DP)
                    END DO
                    !
                END IF
                !
            END DO
            !
        END DO
        !
        !--------------------------------------------------------------------------------
        ! Laplacian as the trace of the hessian
        !
        IF (PRESENT(lapla)) THEN
            !
            !$acc parallel loop copyout(lapla)
            DO n = 1, nnr
                lapla(n) = hd(1, n) + hd(2, n) + hd(3, n)
            END DO
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Surface derivative, summed in the order of calc_dsurface_no_pre
        !
        !$acc parallel loop private(g1, g2, g3, gmod, d)
        DO n = 1, ir_end
            g1 = ga(1, n)
            g2 = ga(2, n)
            g3 = ga(3, n)
            gmod = g1**2 + g2**2 + g3**2
            !
            IF (gmod < toldsurface) THEN
                dsurf(n) = 0.D0
            ELSE
                d = 0.D0
                d = d + g1 * g2 * ho(1, n) - g1 * g1 * hd(2, n)
                d = d + g1 * g3 * ho(2, n) - g1 * g1 * hd(3, n)
                d = d + g2 * g1 * ho(1, n) - g2 * g2 * hd(1, n)
                d = d + g2 * g3 * ho(3, n) - g2 * g2 * hd(3, n)
                d = d + g3 * g1 * ho(2, n) - g3 * g3 * hd(1, n)
                d = d + g3 * g2 * ho(3, n) - g3 * g3 * hd(2, n)
                dsurf(n) = d / gmod / SQRT(gmod)
            END IF
            !
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (aux, gaux, hd, ho)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dsurface_fft
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_convolution_density(this, f1, f2, f_out)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f1, f2
        !
        TYPE(environ_density), INTENT(INOUT) :: f_out
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_convolution_fft(this%cell%dfft, this%cell%omega, f1%of_r, f2%of_r, &
                                  f_out%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_convolution_density
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_convolution_gradient(this, f, grad, grad_out)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        TYPE(environ_gradient), INTENT(IN) :: grad
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_out
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_convolutions_fft(this%cell%dfft, this%cell%omega, 3, f%of_r, grad%of_r, &
                                   grad_out%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_convolution_gradient
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_convolution_hessian(this, f, hess, hess_out)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        TYPE(environ_hessian), INTENT(IN) :: hess
        !
        TYPE(environ_hessian), INTENT(INOUT) :: hess_out
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_convolutions_fft(this%cell%dfft, this%cell%omega, 9, f%of_r, hess%of_r, &
                                   hess_out%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_convolution_hessian
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                               ELECTROSTATIC METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Solves the Poisson equation \nabla^2 v(r) = - 4 \pi \rho(r)
    !! Input and output functions are defined in real space
    !!
    !! @ param rho : input density
    !! @ param v   : output potential => v(r)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE poisson_fft(this, rho, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: rho
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_poisson_fft(this%cell%dfft, this%cell%gg, this%correction, &
                              this%cell%gstart, rho%of_r, v%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE poisson_fft
    !------------------------------------------------------------------------------------
    !>
    !! Solves the Poisson equation \nabla^2 v(r) = - 4 \pi \rho(r)
    !! Input and output functions are defined in real space
    !!
    !! @ param rho    : input density
    !! @ param grad_v : output gradient of the potential => \nabla v(r)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE grad_poisson_fft(this, rho, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: rho
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_v
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_grad_poisson_fft(this%cell%dfft, this%cell%g, this%cell%gg, &
                                   this%correction, this%cell%gstart, rho%of_r, &
                                   grad_v%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE grad_poisson_fft
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                        CONVOLUTION AND ELECTROSTATIC KERNELS
    !
    ! Plain-array kernels, offloaded with OpenACC like the derivative kernels above.
    ! The callers may pass the same array as input and output (e.g. a convolution or a
    ! Poisson solution in place), so the input is mapped to the device only while it
    ! is loaded into the work array and the output only while it is stored.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the convolution of two real functions, fout = omega * (f1 * f2)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_convolution_fft(dfft, omega, f1, f2, fout)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: omega
        REAL(DP), INTENT(IN) :: f1(dfft%nnr), f2(dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: fout(dfft%nnr)
        !
        INTEGER :: n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(nnr))
        !
        !$acc data create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring f1 and f2 to reciprocal space
        !
        !$acc parallel loop copyin(f1, f2)
        DO n = 1, nnr
            auxg(n) = CMPLX(f1(n), 0.0_DP, kind=DP)
            auxr(n) = CMPLX(f2(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxg, auxr)
        CALL env_fwfft('Rho', auxg, dfft)
        !
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !--------------------------------------------------------------------------------
        ! Multiply f1(g)*f2(g) on the G-vectors, leaving the rest of the grid at zero.
        ! auxg holds f1(G) on entry and the product in auxr on exit.
        !
        IF (dfft%lgamma) THEN
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
            DO n = 1, ngm
                auxr(dfft%nl(n)) = auxg(dfft%nl(n)) * auxr(dfft%nl(n))
                auxr(dfft%nlm(n)) = CONJG(auxr(dfft%nl(n)))
            END DO
            !
        ELSE
            !
            !$acc parallel loop present(dfft, dfft%nl)
            DO n = 1, ngm
                auxr(dfft%nl(n)) = auxg(dfft%nl(n)) * auxr(dfft%nl(n))
            END DO
            !
        END IF
        !
        CALL calc_keep_gvectors(dfft, auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Brings convolution back to real space
        !
        !$acc host_data use_device(auxg)
        CALL env_invfft('Rho', auxg, dfft)
        !$acc end host_data
        !
        !$acc parallel loop copyout(fout)
        DO n = 1, nnr
            fout(n) = REAL(auxg(n), kind=DP) * omega
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_convolution_fft
    !------------------------------------------------------------------------------------
    !>
    !! Convolution of f1 with each of the nc components of f2 (the three components of
    !! a gradient, the nine of a hessian): the same operations as nc calls of
    !! calc_convolution_fft, with f1 brought to reciprocal space once and the
    !! components exchanged with the device together. A hessian is symmetric, so only six
    !! of its components are transformed and the other three are copied.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_convolutions_fft(dfft, omega, nc, f1, f2, fout)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: omega
        INTEGER, INTENT(IN) :: nc
        REAL(DP), INTENT(IN) :: f1(dfft%nnr), f2(nc, dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: fout(nc, dfft%nnr)
        !
        INTEGER, PARAMETER :: mirror(9) = (/0, 4, 7, 2, 0, 8, 3, 6, 0/)
        ! position of component (j, i) of a 3x3 tensor for each component (i, j)
        !
        INTEGER :: ic, im, n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:), aux1(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(nnr), aux1(ngm))
        !
        !$acc data create(auxr, auxg, aux1) copyin(f2) copyout(fout)
        !
        !--------------------------------------------------------------------------------
        ! Bring f1 to reciprocal space and keep it on the G-vectors
        !
        !$acc parallel loop copyin(f1)
        DO n = 1, nnr
            auxg(n) = CMPLX(f1(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxg)
        CALL env_fwfft('Rho', auxg, dfft)
        !$acc end host_data
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            aux1(n) = auxg(dfft%nl(n))
        END DO
        !
        DO ic = 1, nc
            im = 0
            IF (nc == 9) im = mirror(ic)
            !
            IF (im > 0 .AND. im < ic) CYCLE ! copied from its symmetric component
            !
            !----------------------------------------------------------------------------
            ! Bring the component of f2 to reciprocal space
            !
            !$acc parallel loop
            DO n = 1, nnr
                auxr(n) = CMPLX(f2(ic, n), 0.0_DP, kind=DP)
            END DO
            !
            !$acc host_data use_device(auxr)
            CALL env_fwfft('Rho', auxr, dfft)
            !$acc end host_data
            !
            !----------------------------------------------------------------------------
            ! Multiply f1(g)*f2(g) on the G-vectors, leaving the rest of the grid at zero
            !
            IF (dfft%lgamma) THEN
                !
                !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
                DO n = 1, ngm
                    auxr(dfft%nl(n)) = aux1(n) * auxr(dfft%nl(n))
                    auxr(dfft%nlm(n)) = CONJG(auxr(dfft%nl(n)))
                END DO
                !
            ELSE
                !
                !$acc parallel loop present(dfft, dfft%nl)
                DO n = 1, ngm
                    auxr(dfft%nl(n)) = aux1(n) * auxr(dfft%nl(n))
                END DO
                !
            END IF
            !
            CALL calc_keep_gvectors(dfft, auxr, auxg)
            !
            !----------------------------------------------------------------------------
            ! Brings convolution back to real space
            !
            !$acc host_data use_device(auxg)
            CALL env_invfft('Rho', auxg, dfft)
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                fout(ic, n) = REAL(auxg(n), kind=DP) * omega
            END DO
            !
            IF (im > 0) THEN
                !
                !$acc parallel loop
                DO n = 1, nnr
                    fout(im, n) = fout(ic, n)
                END DO
                !
            END IF
            !
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxg, aux1)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_convolutions_fft
    !------------------------------------------------------------------------------------
    !>
    !! Copies the G-vector components of a (and, with the Gamma trick, of -G) into b
    !! and sets the rest of the FFT grid of b to zero. a and b must be on the device.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_keep_gvectors(dfft, a, b)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        COMPLEX(DP), INTENT(IN) :: a(dfft%nnr)
        !
        COMPLEX(DP), INTENT(OUT) :: b(dfft%nnr)
        !
        INTEGER :: n, nnr, ngm
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        !$acc data present(a, b)
        !
        !$acc parallel loop
        DO n = 1, nnr
            b(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        IF (dfft%lgamma) THEN
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
            DO n = 1, ngm
                b(dfft%nl(n)) = a(dfft%nl(n))
                b(dfft%nlm(n)) = a(dfft%nlm(n))
            END DO
            !
        ELSE
            !
            !$acc parallel loop present(dfft, dfft%nl)
            DO n = 1, ngm
                b(dfft%nl(n)) = a(dfft%nl(n))
            END DO
            !
        END IF
        !
        !$acc end data
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_keep_gvectors
    !------------------------------------------------------------------------------------
    !>
    !! Solves the Poisson equation \nabla^2 v(r) = - 4 \pi \rho(r) in reciprocal space,
    !! with an optional correction to the kernel (e.g. Martyna-Tuckerman)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_poisson_fft(dfft, gg, correction, gstart, rho, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: rho(dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: v(dfft%nnr)
        !
        INTEGER :: n, nnr, ngm
        REAL(DP) :: fac
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(ngm))
        !
        !$acc data copyin(gg, correction) create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring rho to G space
        !
        !$acc parallel loop copyin(rho)
        DO n = 1, nnr
            auxr(n) = CMPLX(rho(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            auxg(n) = auxr(dfft%nl(n))
        END DO
        !
        !$acc parallel loop
        DO n = 1, nnr
            auxr(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        !--------------------------------------------------------------------------------
        ! Multiply by the Coulomb kernel; the G = 0 term only has the correction
        !
        IF (dfft%lgamma) THEN
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm) private(fac)
            DO n = 1, ngm
                !
                IF (n >= gstart) THEN
                    fac = 1.D0 / gg(n) + correction(n) * pi
                ELSE
                    fac = correction(n) * pi
                END IF
                !
                auxr(dfft%nl(n)) = auxg(n) * fac * e2 / pi
                auxr(dfft%nlm(n)) = CONJG(auxr(dfft%nl(n)))
            END DO
            !
        ELSE
            !
            !$acc parallel loop present(dfft, dfft%nl) private(fac)
            DO n = 1, ngm
                !
                IF (n >= gstart) THEN
                    fac = 1.D0 / gg(n) + correction(n) * pi
                ELSE
                    fac = correction(n) * pi
                END IF
                !
                auxr(dfft%nl(n)) = auxg(n) * fac * e2 / pi
            END DO
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Transform hartree potential to real space
        !
        !$acc host_data use_device(auxr)
        CALL env_invfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop copyout(v)
        DO n = 1, nnr
            v(n) = REAL(auxr(n), kind=DP)
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_poisson_fft
    !------------------------------------------------------------------------------------
    !>
    !! Sums, for every Gaussian-smeared ion, the reciprocal-space terms of the force
    !! that the density rho exerts on it. The result lacks the common prefactor
    !! (2 pi e2 and the symmetry factor) and the sum over the processes.
    !!
    !! The transform of rho and the sum over the G-vectors of each ion run on the
    !! device; the terms of one ion are added in the order of the G-vectors when the
    !! loop runs on the host, as before.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_force_fft(dfft, g, gg, correction, gstart, rho, nat, z, d, r, force, &
                              filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: rho(dfft%nnr)
        INTEGER, INTENT(IN) :: nat
        REAL(DP), INTENT(IN) :: z(nat) ! ionic charges
        REAL(DP), INTENT(IN) :: d(nat) ! gaussian spreads of the smeared ions
        REAL(DP), INTENT(IN) :: r(3, nat) ! positions of the ions
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(dfft%ngm) ! factors applied to rho(G)
        !
        REAL(DP), INTENT(OUT) :: force(3, nat)
        !
        INTEGER :: i, j, n, nnr, ngm
        !
        REAL(DP) :: fpibg2 ! 4pi / G^2
        REAL(DP) :: t_arg ! G . R
        REAL(DP) :: e_arg ! -D^2 * G^2 / 4
        REAL(DP) :: euler_term ! sin(G . R) * Re(rho(G)) + cos(G . R) * Im(rho(G))
        REAL(DP) :: gauss_term ! 4pi / G^2 * exp(-D^2 * G^2 / 4)
        REAL(DP) :: main_term ! gauss_term + any active PBC correction
        REAL(DP) :: r1, r2, r3, d2, f1, f2, f3
        !
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(ngm))
        !
        !$acc data copyin(g, gg, correction) create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring rho to G space
        !
        !$acc parallel loop copyin(rho)
        DO n = 1, nnr
            auxr(n) = CMPLX(rho(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        IF (PRESENT(filter)) CALL calc_filter_gvectors(dfft, filter, auxr)
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            auxg(n) = auxr(dfft%nl(n))
        END DO
        !
        !--------------------------------------------------------------------------------
        ! Compute force
        !
        DO i = 1, nat
            r1 = r(1, i)
            r2 = r(2, i)
            r3 = r(3, i)
            d2 = d(i)**2
            f1 = 0.D0
            f2 = 0.D0
            f3 = 0.D0
            !
            !$acc parallel loop reduction(+:f1, f2, f3) &
            !$acc private(fpibg2, t_arg, euler_term, e_arg, gauss_term, main_term)
            DO j = gstart, ngm
                fpibg2 = fpi / (gg(j) * tpi2)
                !
                t_arg = tpi * (g(1, j) * r1 + g(2, j) * r2 + g(3, j) * r3)
                !
                euler_term = SIN(t_arg) * DBLE(auxg(j)) + &
                             COS(t_arg) * AIMAG(auxg(j))
                !
                e_arg = -0.25D0 * d2 * gg(j) * tpi2
                gauss_term = fpibg2 * EXP(e_arg)
                !
                main_term = gauss_term + correction(j)
                !
                f1 = f1 + g(1, j) * euler_term * main_term
                f2 = f2 + g(2, j) * euler_term * main_term
                f3 = f3 + g(3, j) * euler_term * main_term
            END DO
            !
            force(1, i) = f1 * z(i)
            force(2, i) = f2 * z(i)
            force(3, i) = f3 * z(i)
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_force_fft
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the gradient of the solution of the Poisson equation
    !! \nabla^2 v(r) = - 4 \pi \rho(r) in reciprocal space
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_grad_poisson_fft(dfft, g, gg, correction, gstart, rho, gv)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: rho(dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: gv(3, dfft%nnr)
        !
        INTEGER :: i, n, nnr, ngm
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(ngm))
        !
        !$acc data copyin(g, gg, correction) create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring rho to G space
        !
        !$acc parallel loop copyin(rho)
        DO n = 1, nnr
            auxr(n) = CMPLX(rho(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            auxg(n) = auxr(dfft%nl(n))
        END DO
        !
        !$acc data copyout(gv)
        !
        !--------------------------------------------------------------------------------
        ! Compute gradient of potential in G space one direction at a time.
        ! The factor 2*e2 comes from the missing prefactor of V = e2 * 4pi divided by
        ! the 2pi factor missing in G
        !
        DO i = 1, 3
            !
            !$acc parallel loop
            DO n = 1, nnr
                auxr(n) = (0.0_DP, 0.0_DP)
            END DO
            !
            IF (dfft%lgamma) THEN
                !
                !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
                DO n = gstart, ngm
                    !
                    auxr(dfft%nl(n)) = &
                        g(i, n) * (1.D0 / gg(n) + correction(n) * pi) * &
                        CMPLX(-AIMAG(auxg(n)), REAL(auxg(n), kind=DP), kind=DP) * 2.D0 * e2
                    !
                    auxr(dfft%nlm(n)) = CONJG(auxr(dfft%nl(n)))
                END DO
                !
            ELSE
                !
                !$acc parallel loop present(dfft, dfft%nl)
                DO n = gstart, ngm
                    !
                    auxr(dfft%nl(n)) = &
                        g(i, n) * (1.D0 / gg(n) + correction(n) * pi) * &
                        CMPLX(-AIMAG(auxg(n)), REAL(auxg(n), kind=DP), kind=DP) * 2.D0 * e2
                    !
                END DO
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Bring back to R-space, (\grad_ipol a)(r)
            !
            !$acc host_data use_device(auxr)
            CALL env_invfft('Rho', auxr, dfft)
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                gv(i, n) = REAL(auxr(n), kind=DP)
            END DO
            !
        END DO
        !
        !$acc end data
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_grad_poisson_fft
    !------------------------------------------------------------------------------------
    !>
    !! Gradient of the Hartree potential of rho, as grad_v_h_of_rho_r computes it: the
    !! same as calc_grad_poisson_fft but for the factor of the correction to the
    !! kernel (tpi2 instead of pi). The -G components are always set from the +G ones
    !! (gamma-point grids only).
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_grad_v_h_fft(dfft, g, gg, correction, gstart, rho, gv)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: rho(dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: gv(3, dfft%nnr)
        !
        INTEGER :: i, n, nnr, ngm
        COMPLEX(DP) :: z
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(ngm))
        !
        !$acc data copyin(g, gg, correction) create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring rho to G space
        !
        !$acc parallel loop copyin(rho)
        DO n = 1, nnr
            auxr(n) = CMPLX(rho(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            auxg(n) = auxr(dfft%nl(n))
        END DO
        !
        !$acc data copyout(gv)
        !
        !--------------------------------------------------------------------------------
        ! Compute gradient of potential in G space one direction at a time.
        ! The factor e2*fpi/2\pi comes from the missing prefactor of V = e2 * fpi
        ! divided by the 2\pi factor missing in G
        !
        DO i = 1, 3
            !
            !$acc parallel loop
            DO n = 1, nnr
                auxr(n) = (0.0_DP, 0.0_DP)
            END DO
            !
            !$acc parallel loop present(dfft, dfft%nl, dfft%nlm) private(z)
            DO n = gstart, ngm
                !
                z = g(i, n) * (1.D0 / gg(n) + correction(n) * tpi2) * &
                    CMPLX(-AIMAG(auxg(n)), REAL(auxg(n), kind=DP), kind=DP)
                !
                z = z * e2 * fpi / tpi
                auxr(dfft%nl(n)) = z
                auxr(dfft%nlm(n)) = CONJG(z)
            END DO
            !
            !$acc host_data use_device(auxr)
            CALL env_invfft('Rho', auxr, dfft) ! bring back to R-space
            !$acc end host_data
            !
            !$acc parallel loop
            DO n = 1, nnr
                gv(i, n) = REAL(auxr(n), kind=DP)
            END DO
            !
        END DO
        !
        !$acc end data
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_grad_v_h_fft
    !------------------------------------------------------------------------------------
    !>
    !! Hessian of the Hartree potential of rho, as hess_v_h_of_rho_r computes it. The
    !! six independent components are transformed and the other three copied from
    !! them: g(i) * g(j) is the same number as g(j) * g(i).
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_hess_v_h_fft(dfft, g, gg, correction, gstart, rho, hv)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: rho(dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: hv(3, 3, dfft%nnr)
        !
        INTEGER :: i, j, n, nnr, ngm
        COMPLEX(DP) :: z
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxg(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxg(ngm))
        !
        !$acc data copyin(g, gg, correction) create(auxr, auxg)
        !
        !--------------------------------------------------------------------------------
        ! Bring rho to G space
        !
        !$acc parallel loop copyin(rho)
        DO n = 1, nnr
            auxr(n) = CMPLX(rho(n), 0.0_DP, kind=DP)
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_fwfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop present(dfft, dfft%nl)
        DO n = 1, ngm
            auxg(n) = auxr(dfft%nl(n))
        END DO
        !
        !$acc data copyout(hv)
        !
        !--------------------------------------------------------------------------------
        ! Compute the hessian of the potential in G space one component at a time.
        ! The factor e2*fpi comes from the missing prefactor of V = e2 * fpi
        !
        DO i = 1, 3
            !
            DO j = i, 3
                !
                !$acc parallel loop
                DO n = 1, nnr
                    auxr(n) = (0.0_DP, 0.0_DP)
                END DO
                !
                !$acc parallel loop present(dfft, dfft%nl, dfft%nlm) private(z)
                DO n = gstart, ngm
                    !
                    z = g(i, n) * g(j, n) * &
                        (1.D0 / gg(n) + correction(n) * tpi2) * auxg(n)
                    !
                    z = z * e2 * fpi
                    auxr(dfft%nl(n)) = z
                    auxr(dfft%nlm(n)) = CONJG(z)
                END DO
                !
                !$acc host_data use_device(auxr)
                CALL env_invfft('Rho', auxr, dfft) ! bring back to R-space
                !$acc end host_data
                !
                !$acc parallel loop
                DO n = 1, nnr
                    hv(i, j, n) = REAL(auxr(n), kind=DP)
                    hv(j, i, n) = hv(i, j, n)
                END DO
                !
            END DO
            !
        END DO
        !
        !$acc end data
        !$acc end data
        !
        DEALLOCATE (auxr, auxg)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_hess_v_h_fft
    !------------------------------------------------------------------------------------
    !>
    !! Field of the gradient of a density, as field_of_grad_rho computes it: the sum
    !! over the three directions of the derivative of the Hartree potential of that
    !! component of the gradient
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_field_of_grad_rho_fft(dfft, g, gg, correction, gstart, grad_rho, &
                                          field)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(env_fft_type_descriptor), INTENT(IN) :: dfft
        REAL(DP), INTENT(IN) :: g(3, dfft%ngm) ! G-vectors, in 2\pi/a units
        REAL(DP), INTENT(IN) :: gg(dfft%ngm) ! G^2, in (2\pi/a)^2 units
        REAL(DP), INTENT(IN) :: correction(dfft%ngm)
        INTEGER, INTENT(IN) :: gstart ! index of the first G-vector with G /= 0
        REAL(DP), INTENT(IN) :: grad_rho(3, dfft%nnr)
        !
        REAL(DP), INTENT(OUT) :: field(dfft%nnr)
        !
        INTEGER :: i, n, nnr, ngm
        COMPLEX(DP) :: z
        COMPLEX(DP), ALLOCATABLE :: auxr(:), auxe(:)
        !
        !--------------------------------------------------------------------------------
        !
        nnr = dfft%nnr
        ngm = dfft%ngm
        !
        ALLOCATE (auxr(nnr), auxe(ngm))
        !
        !$acc data copyin(g, gg, correction, grad_rho) create(auxr, auxe) copyout(field)
        !
        !$acc parallel loop
        DO n = 1, ngm
            auxe(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        !--------------------------------------------------------------------------------
        ! Bring each component of the gradient to G space and add its term. The
        ! factor 2*e2 comes from the missing prefactor of V = e2 * 4pi divided by the
        ! 2pi factor missing in G
        !
        DO i = 1, 3
            !
            !$acc parallel loop
            DO n = 1, nnr
                auxr(n) = CMPLX(grad_rho(i, n), 0.0_DP, kind=DP)
            END DO
            !
            !$acc host_data use_device(auxr)
            CALL env_fwfft('Rho', auxr, dfft)
            !$acc end host_data
            !
            !$acc parallel loop present(dfft, dfft%nl) private(z)
            DO n = gstart, ngm
                !
                z = auxr(dfft%nl(n))
                !
                z = g(i, n) * (1.D0 / gg(n) + correction(n) * pi) * &
                    CMPLX(-AIMAG(z), REAL(z, kind=DP), kind=DP)
                !
                z = z * 2.D0 * e2
                auxe(n) = auxe(n) + z
            END DO
            !
        END DO
        !
        !--------------------------------------------------------------------------------
        ! Bring back to R-space
        !
        !$acc parallel loop
        DO n = 1, nnr
            auxr(n) = (0.0_DP, 0.0_DP)
        END DO
        !
        !$acc parallel loop present(dfft, dfft%nl, dfft%nlm)
        DO n = gstart, ngm
            auxr(dfft%nl(n)) = auxe(n)
            auxr(dfft%nlm(n)) = CONJG(auxe(n))
        END DO
        !
        !$acc host_data use_device(auxr)
        CALL env_invfft('Rho', auxr, dfft)
        !$acc end host_data
        !
        !$acc parallel loop
        DO n = 1, nnr
            field(n) = REAL(auxr(n), kind=DP)
        END DO
        !
        !$acc end data
        !
        DEALLOCATE (auxr, auxe)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_field_of_grad_rho_fft
    !------------------------------------------------------------------------------------
    !>
    !! Compute the force in G-space using a Gaussian-smeared ion description
    !!
    !! @ param nat   : number of ions
    !! @ param rho   : input density
    !! @ param ions  : object containing the charge, spread, and position of the ions
    !! @ param force : output force
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE force_fft(this, nat, rho, ions, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nat
        TYPE(environ_density), INTENT(IN) :: rho
        TYPE(environ_functions), INTENT(IN) :: ions
        !
        REAL(DP), INTENT(INOUT) :: force(3, nat)
        !
        !--------------------------------------------------------------------------------
        !
        CALL calc_force_ions_fft(this, nat, rho, ions, force)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE force_fft
    !------------------------------------------------------------------------------------
    !>
    !! Force of force_fft, optionally with the density filtered in reciprocal space
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_force_ions_fft(this, nat, rho, ions, force, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nat
        TYPE(environ_density), INTENT(IN) :: rho
        TYPE(environ_functions), INTENT(IN) :: ions
        REAL(DP), OPTIONAL, INTENT(IN) :: filter(:) ! factors applied to rho(G)
        !
        REAL(DP), INTENT(INOUT) :: force(3, nat)
        !
        INTEGER :: i
        !
        REAL(DP) :: fact ! symmetry factor
        !
        REAL(DP), ALLOCATABLE :: z(:) ! ionic charges
        REAL(DP), ALLOCATABLE :: d(:) ! gaussian spreads of the smeared ions
        REAL(DP), ALLOCATABLE :: r(:, :) ! positions of the ions
        !
        CHARACTER(LEN=80) :: routine = 'force_fft'
        !
        !--------------------------------------------------------------------------------
        !
        IF (nat /= ions%number) &
            CALL io%error(routine, &
                          'Mismatch in numbers of atoms passed in input and stored', 1)
        !
        ALLOCATE (z(nat), d(nat), r(3, nat))
        !
        DO i = 1, nat
            z(i) = ions%array(i)%volume
            d(i) = ions%array(i)%spread
            r(:, i) = ions%array(i)%pos - this%cell%origin
        END DO
        !
        CALL calc_force_fft(this%cell%dfft, this%cell%g, this%cell%gg, this%correction, &
                            this%cell%gstart, rho%of_r, nat, z, d, r, force, &
                            filter)
        !
        DEALLOCATE (z, d, r)
        !
        !--------------------------------------------------------------------------------
        ! Set symmetry factor
        !
        IF (this%cell%dfft%lgamma) THEN
            fact = 2.D0
        ELSE
            fact = 1.D0
        END IF
        !
        force = force * tpi * e2 * fact
        !
        CALL env_mp_sum(force, rho%cell%dfft%comm)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_force_ions_fft
    !------------------------------------------------------------------------------------
    !>
    !!  Gradient of Hartree potential in R space from a total
    !!  (spinless) density in R space n(r)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE grad_v_h_of_rho_r(this, nnr, rho, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nnr
        REAL(DP), INTENT(IN) :: rho(nnr)
        !
        REAL(DP), INTENT(OUT) :: grad_v(3, nnr)
        !
        CHARACTER(LEN=80) :: routine = 'grad_v_h_of_rho_r'
        !
        !--------------------------------------------------------------------------------
        !
        IF (nnr /= this%cell%nnr) CALL io%error(routine, "Mismatch in FFT domain", 1)
        !
        CALL calc_grad_v_h_fft(this%cell%dfft, this%cell%g, this%cell%gg, &
                               this%correction, this%cell%gstart, rho, grad_v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE grad_v_h_of_rho_r
    !------------------------------------------------------------------------------------
    !>
    !! Gradient of Hartree potential in R space from a total
    !! (spinless) density in R space n(r)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE hess_v_h_of_rho_r(this, nnr, rho, hess_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nnr
        REAL(DP), INTENT(IN) :: rho(nnr)
        !
        REAL(DP), INTENT(OUT) :: hess_v(3, 3, nnr)
        !
        CHARACTER(LEN=80) :: routine = 'hess_v_h_of_rho_r'
        !
        !--------------------------------------------------------------------------------
        !
        IF (nnr /= this%cell%nnr) CALL io%error(routine, "Mismatch in FFT domain", 1)
        !
        CALL calc_hess_v_h_fft(this%cell%dfft, this%cell%g, this%cell%gg, &
                               this%correction, this%cell%gstart, rho, hess_v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE hess_v_h_of_rho_r
    !------------------------------------------------------------------------------------
    !>
    !! Gradient of Hartree potential in R space from a total
    !! (spinless) density in R space n(r)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE field_of_grad_rho(this, nnr, grad_rho, field)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nnr
        REAL(DP), INTENT(IN) :: grad_rho(3, nnr)
        !
        REAL(DP), INTENT(OUT) :: field(nnr)
        !
        CHARACTER(LEN=80) :: routine = 'field_of_grad_rho'
        !
        !--------------------------------------------------------------------------------
        !
        IF (nnr /= this%cell%nnr) CALL io%error(routine, "Mismatch in FFT domain", 1)
        !
        CALL calc_field_of_grad_rho_fft(this%cell%dfft, this%cell%g, this%cell%gg, &
                                        this%correction, this%cell%gstart, grad_rho, &
                                        field)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE field_of_grad_rho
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
    SUBROUTINE update_mt_correction(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft), INTENT(INOUT) :: this
        !
        INTEGER :: i
        LOGICAL :: physical
        REAL(DP) :: r(3), rws, upperbound, ecutrho
        COMPLEX(DP), ALLOCATABLE :: aux(:)
        !
        CHARACTER(LEN=80) :: routine = 'update_mt_correction'
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (alpha => this%alpha, &
                   beta => this%beta, &
                   mt_corr => this%correction, &
                   cell => this%cell, &
                   dfft => this%cell%dfft)
            !
            !----------------------------------------------------------------------------
            !
            ecutrho = cell%gcutm * tpi2
            !
            !----------------------------------------------------------------------------
            ! choose alpha in order to have convergence in the sum over G
            ! upperbound is a safe upper bound for the error in the sum over G
            !
            alpha = 2.9D0
            upperbound = 1._DP
            !
            DO WHILE (upperbound > 1.E-7_DP)
                alpha = alpha - 0.1_DP
                !
                IF (alpha <= 0._DP) CALL io%error(routine, "Optimal alpha not found", 1)
                !
                upperbound = e2 * SQRT(2.D0 * alpha / tpi) * &
                             environ_erfc(SQRT(ecutrho / 4.D0 / alpha))
                !
            END DO
            !
            beta = 0.5_DP / alpha ! 1._dp/alpha
            !
            ALLOCATE (aux(dfft%nnr))
            aux = (0._DP, 0._DP)
            !
            DO i = 1, cell%ir_end
                !
                CALL cell%get_min_distance(i, 0, 0, cell%origin, r, rws, physical)
                ! compute minimum distance using minimum image convention
                !
                IF (.NOT. physical) CYCLE
                !
                aux(i) = smooth_coulomb_r(alpha, SQRT(rws))
                !
            END DO
            !
            CALL env_fwfft('Rho', aux, dfft)
            !
!$omp parallel do
            DO i = 1, cell%dfft%ngm
                !
                mt_corr(i) = cell%omega * REAL(aux(dfft%nl(i))) - &
                             smooth_coulomb_g(alpha, beta, tpi2 * cell%gg(i))
                !
            END DO
!$omp end parallel do
            !
            mt_corr = mt_corr * EXP(-tpi2 * cell%gg * beta / 4._DP)**2
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_mt_correction
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    REAL(DP) FUNCTION smooth_coulomb_r(alpha, r)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: alpha, r
        !
        !--------------------------------------------------------------------------------
        !
        IF (r > 1.E-6_DP) THEN
            smooth_coulomb_r = environ_erf(SQRT(alpha) * r) / r
        ELSE
            smooth_coulomb_r = 2._DP / SQRT(pi) * SQRT(alpha)
        END IF
        !
        !--------------------------------------------------------------------------------
    END FUNCTION smooth_coulomb_r
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    REAL(DP) FUNCTION smooth_coulomb_g(alpha, beta, q2)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: alpha, beta, q2
        !
        !--------------------------------------------------------------------------------
        !
        IF (q2 > 1.E-6_DP) THEN
            smooth_coulomb_g = fpi * EXP(-q2 / 4._DP / alpha) / q2
        ELSE
            !
            smooth_coulomb_g = -1._DP * fpi * &
                               (1._DP / 4._DP / alpha + 2._DP * beta / 4._DP)
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END FUNCTION smooth_coulomb_g
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_core_fft
!----------------------------------------------------------------------------------------
