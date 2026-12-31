MODULE class_core_fft_lowpass
    !------------------------------------------------------------------------------------
    !
    USE class_core_fft
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE env_fft_interfaces, ONLY: env_fwfft, env_invfft
    !
    USE environ_param, ONLY: DP, pi, tpi, tpi2, fpi, e2
    !
    USE class_density
    USE class_gradient
    USE class_hessian
    USE class_functions
    !
    USE tools_math, ONLY: environ_erfc
    !
    USE env_base_input, only: deriv_lowpass_p1, deriv_lowpass_p2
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
    TYPE, EXTENDS(core_fft), PUBLIC :: core_fft_lowpass
        !--------------------------------------------------------------------------------
        !
        REAL(DP) :: filter_shift, filter_fac
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: gradient => gradient_fft_lowpass
        PROCEDURE :: laplacian => laplacian_fft_lowpass
        PROCEDURE :: hessian => hessian_fft_lowpass
        PROCEDURE :: dsurface => dsurface_fft_lowpass
        !
        PROCEDURE :: force => force_fft_lowpass
        !
        PROCEDURE, PRIVATE :: set_filter
        PROCEDURE, PRIVATE :: filter_lowpass
        !
        !--------------------------------------------------------------------------------
    END TYPE core_fft_lowpass
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
CONTAINS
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
    SUBROUTINE gradient_fft_lowpass(this, f, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        !
        REAL(DP), ALLOCATABLE :: filter(:)
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%set_filter(filter)
        !
        CALL calc_gradient_fft(this%cell%dfft, this%cell%g, f%of_r, grad%of_r, filter)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gradient_fft_lowpass
    !------------------------------------------------------------------------------------
    !>
    !! Calculates lapla = laplacian(a)
    !! input : f(:)       A real function on the real-space FFT grid
    !! output: lapla(:)   \nabla^2 a, real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE laplacian_fft_lowpass(this, f, lapla)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_density), INTENT(INOUT) :: lapla
        !
        REAL(DP), ALLOCATABLE :: filter(:)
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%set_filter(filter)
        !
        CALL calc_laplacian_fft(this%cell%dfft, this%cell%gg, f%of_r, lapla%of_r, filter)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE laplacian_fft_lowpass
    !------------------------------------------------------------------------------------
    !>
    !! Calculates grad = \grad a and hess = hessian(a)
    !! input : f(:)        a real function on the real-space FFT grid
    !! output: grad(3,:)   \grad a, real, on the real-space FFT grid
    !!         hess(3,3,:) hessian(a), real, on the real-space FFT grid
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE hessian_fft_lowpass(this, f, grad, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_hessian), INTENT(INOUT) :: hess
        !
        REAL(DP), ALLOCATABLE :: filter(:)
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%set_filter(filter)
        !
        CALL calc_hessian_fft(this%cell%dfft, this%cell%g, f%of_r, grad%of_r, hess%of_r, &
                              filter)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE hessian_fft_lowpass
    !------------------------------------------------------------------------------------
    !>
    !! Gradient, surface derivative and, optionally, laplacian of a filtered function
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dsurface_fft_lowpass(this, f, grad, dsurf, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: f
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_density), INTENT(INOUT) :: dsurf
        TYPE(environ_density), OPTIONAL, INTENT(INOUT) :: lapl
        !
        REAL(DP), ALLOCATABLE :: filter(:)
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%set_filter(filter)
        !
        IF (PRESENT(lapl)) THEN
            !
            CALL calc_dsurface_fft(this%cell%dfft, this%cell%g, this%cell%ir_end, &
                                   f%of_r, grad%of_r, dsurf%of_r, lapl%of_r, filter)
            !
        ELSE
            !
            CALL calc_dsurface_fft(this%cell%dfft, this%cell%g, this%cell%ir_end, &
                                   f%of_r, grad%of_r, dsurf%of_r, filter=filter)
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dsurface_fft_lowpass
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
    SUBROUTINE force_fft_lowpass(this, nat, rho, ions, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nat
        TYPE(environ_density), INTENT(IN) :: rho
        TYPE(environ_functions), INTENT(IN) :: ions
        !
        REAL(DP), INTENT(INOUT) :: force(3, nat)
        !
        INTEGER :: i, j
        !
        REAL(DP) :: fact ! symmetry factor
        REAL(DP) :: fpibg2 ! 4pi / G^2
        REAL(DP) :: t_arg ! G . R
        REAL(DP) :: e_arg ! -D^2 * G^2 / 4
        REAL(DP) :: euler_term ! sin(G . R) * Re(rho(G)) + cos(G . R) * Im(rho(G))
        REAL(DP) :: gauss_term ! Z * 4pi / G^2 * exp(-D^2 * G^2 / 4)
        REAL(DP) :: main_term ! gauss_term + any active PBC correction
        !
        REAL(DP) :: R(3) ! position vector
        !
        COMPLEX(DP), DIMENSION(:), ALLOCATABLE :: auxr, auxg
        !
        CHARACTER(LEN=80) :: routine = 'force_fft'
        !
        !--------------------------------------------------------------------------------
        !
        IF (nat /= ions%number) &
            CALL io%error(routine, &
                          'Mismatch in numbers of atoms passed in input and stored', 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (dfft => this%cell%dfft, &
                   ngm => this%cell%dfft%ngm, &
                   G => this%cell%g, &
                   G2 => this%cell%gg)
            !
            !----------------------------------------------------------------------------
            ! Bring rho to G space
            !
            ALLOCATE (auxr(dfft%nnr))
            !
            auxr = CMPLX(rho%of_r, KIND=DP)
            !
            CALL env_fwfft('Rho', auxr, dfft)
            !
            ALLOCATE (auxg(ngm))
            auxg = auxr(dfft%nl) ! aux now contains n(G)
            DEALLOCATE (auxr)
            !
            !----------------------------------------------------------------------------
            ! Apply low-pass filter
            !
            DO j = 1, ngm
                auxg(j) = auxg(j) * this%filter_lowpass(G2(j))
            ENDDO
            !
            !----------------------------------------------------------------------------
            ! Set symmetry factor
            !
            IF (dfft%lgamma) THEN
                fact = 2.D0
            ELSE
                fact = 1.D0
            END IF
            !
            !----------------------------------------------------------------------------
            ! Compute force
            !
            force = 0.D0
            !
            DO i = 1, nat
                !
                ASSOCIATE (Z => ions%array(i)%volume, & ! ionic charge
                           D => ions%array(i)%spread, & ! gaussian spread of smeared ion
                           R => ions%array(i)%pos - this%cell%origin) ! ion position
                    !
                    DO j = this%cell%gstart, ngm
                        fpibg2 = fpi / (G2(j) * tpi2)
                        !
                        t_arg = tpi * SUM(G(:, j) * R)
                        !
                        euler_term = SIN(t_arg) * DBLE(auxg(j)) + &
                                     COS(t_arg) * AIMAG(auxg(j))
                        !
                        e_arg = -0.25D0 * D**2 * G2(j) * tpi2
                        gauss_term = fpibg2 * EXP(e_arg)
                        !
                        main_term = gauss_term + this%correction(j)
                        !
                        force(:, i) = force(:, i) + G(:, j) * euler_term * main_term
                    END DO
                    !
                    force(:, i) = force(:, i) * Z
                    !
                END ASSOCIATE
                !
            END DO
            !
            force = force * tpi * e2 * fact
            !
            CALL env_mp_sum(force, rho%cell%dfft%comm)
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE force_fft_lowpass
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                               PRIVATE HELPER METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Values of the low-pass filter on the G-vectors of this process
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE set_filter(this, filter)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        !
        REAL(DP), ALLOCATABLE, INTENT(OUT) :: filter(:)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        ALLOCATE (filter(this%cell%dfft%ngm))
        !
        DO i = 1, this%cell%dfft%ngm
            filter(i) = this%filter_lowpass(this%cell%gg(i))
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE set_filter
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    FUNCTION filter_lowpass(this, gg)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_fft_lowpass), INTENT(IN) :: this
        !
        REAL(DP) :: filter_lowpass
        REAL(DP), INTENT(IN) :: gg
        !
        !--------------------------------------------------------------------------------
        !
        filter_lowpass = 0.5D0 * environ_erfc( &
            deriv_lowpass_p1 * gg / this%cell%gcutm - deriv_lowpass_p2 )
        !
        !--------------------------------------------------------------------------------
    END FUNCTION filter_lowpass
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_core_fft_lowpass
!----------------------------------------------------------------------------------------