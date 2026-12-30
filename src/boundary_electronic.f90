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
!! Environ_boundary contains all the specifications and the details of
!! the smooth interface between the QM and the continuum regions of the
!! simulation cell. The main interface function is stored in the %scaled
!! component, the type also stores boundary real-space derivatives (gradient,
!! laplacian, dsurface, hessian) and other quantities needed by Environ
!! modules.
!!
!----------------------------------------------------------------------------------------
MODULE class_boundary_electronic
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum
    !
    USE environ_param, ONLY: DP
    !
    USE class_density
    USE class_function, ONLY: func_tol
    USE class_function_gaussian
    USE class_gradient
    USE class_hessian
    !
    USE class_boundary
    USE class_electrons
    USE class_ions
    !
    USE boundary_tools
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
    TYPE, EXTENDS(environ_boundary), PUBLIC :: environ_boundary_electronic
        !--------------------------------------------------------------------------------
        !
        TYPE(environ_electrons), POINTER :: electrons => NULL()
        !
        TYPE(environ_ions), POINTER :: ions => NULL() ! if including core correction
        !
        REAL(DP) :: rhomax
        REAL(DP) :: rhomin
        REAL(DP) :: fact
        !
        TYPE(environ_density) :: density
        !
        TYPE(environ_density) :: dscaled
        TYPE(environ_density) :: d2scaled
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: create => create_environ_boundary
        PROCEDURE :: init => init_environ_boundary
        PROCEDURE :: update => update_environ_boundary
        PROCEDURE :: destroy => destroy_environ_boundary
        PROCEDURE :: sync_host_extra => sync_host_boundary_electronic
        PROCEDURE :: build => boundary_of_density
        !
        PROCEDURE :: dboundary_dions => calc_dboundary_dions
        PROCEDURE :: force_of_dboundary_dions => calc_force_of_dboundary_dions
        !
        PROCEDURE :: printout => print_environ_boundary
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_boundary_electronic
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
    SUBROUTINE create_environ_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ASSOCIATED(this%electrons)) CALL io%create_error(routine)
        !
        IF (ASSOCIATED(this%ions)) CALL io%create_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        this%rhomax = 0.D0
        this%rhomin = 0.D0
        this%fact = 0.D0
        !
        NULLIFY (this%electrons)
        NULLIFY (this%ions)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_environ_boundary(this, rhomax, rhomin, electrons, ions)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        !
        TYPE(environ_electrons), TARGET, INTENT(IN) :: electrons
        TYPE(environ_ions), OPTIONAL, TARGET, INTENT(IN) :: ions
        !
        REAL(DP), INTENT(IN) :: rhomax
        REAL(DP), INTENT(IN) :: rhomin
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'init_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create()
        !
        this%rhomax = rhomax
        this%rhomin = rhomin
        this%fact = LOG(rhomax / rhomin)
        !
        this%electrons => electrons
        !
        IF (this%mode == 'full') THEN
            !
            IF (.NOT. PRESENT(ions)) CALL io%error(routine, "Missing ions", 1)

            this%ions => ions
        END IF
        !
        CALL this%density%init(this%cell, 'boundary_density_'//this%label)
        !
        CALL this%dscaled%init(this%cell, 'dboundary_'//this%label)
        !
        CALL this%d2scaled%init(this%cell, 'd2boundary_'//this%label)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_environ_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        !
        LOGICAL :: update_anything
        !
        CHARACTER(LEN=80) :: routine = 'update_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        update_anything = .FALSE.
        !
        IF (ASSOCIATED(this%ions)) update_anything = this%ions%lupdate
        !
        update_anything = update_anything .OR. this%electrons%lupdate
        !
        IF (.NOT. update_anything) THEN
            !
            IF (this%update_status == 2) this%update_status = 0
            ! nothing is under update, change update_status and exit
            !
            RETURN
            !
        END IF
        !
        SELECT CASE (this%mode)
            !
        CASE ('full')
            !
            IF (this%ions%lupdate) THEN
                !
                !------------------------------------------------------------------------
                ! Compute the ionic part
                !
                CALL this%ions%core_electrons%density(this%ions%core, .TRUE.)
                !
                this%update_status = 1 ! waiting to finish update
            END IF
            !
            IF (this%electrons%lupdate) THEN
                !
                !------------------------------------------------------------------------
                ! Check if the ionic part has been updated
                !
                IF (this%update_status == 0) &
                    CALL io%error(routine, &
                                  "Wrong update status, possibly missing ionic update", 1)
                !
                this%density%of_r = this%electrons%density%of_r + this%ions%core%of_r
                !
                CALL this%build()
                !
                this%update_status = 2 ! boundary has changed and is ready
            END IF
            !
        CASE ('electronic')
            !
            IF (this%electrons%lupdate) THEN
                this%density%of_r = this%electrons%density%of_r
                !
                CALL this%build()
                !
                this%update_status = 2 ! boundary has changes and is ready
                !
                ! CALL test_energy_derivatives(1, this) ! DEBUGGING
                !
            ELSE
                !
                IF (this%update_status == 2) this%update_status = 0
                ! boundary has not changed
                !
                RETURN
                !
            END IF
            !
        CASE DEFAULT
            CALL io%error(routine, "Unrecognized boundary mode", 1)
            !
        END SELECT
        !
        CALL this%update_solvent_aware() ! update solvent aware if applicable
        !
        !--------------------------------------------------------------------------------
        ! Output current state
        !
        IF (this%update_status == 2) CALL this%printout()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE destroy_environ_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'destroy_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        !--------------------------------------------------------------------------------
        ! Remove the fields that boundary_of_density keeps on the device
        !
        IF (this%fields_on_device) THEN
            !
            CALL this%scaled%device_delete()
            !
            CALL this%dscaled%device_delete()
            !
            IF (this%need_gradient) THEN
                !
                CALL device_delete_array(SIZE(this%gradient%of_r), this%gradient%of_r)
                !
                CALL this%gradient%modulus%device_delete()
                !
            END IF
            !
            IF (this%need_laplacian) CALL this%laplacian%device_delete()
            !
            IF (this%need_hessian) CALL this%dsurface%device_delete()
            !
            this%fields_on_device = .FALSE.
        END IF
        !
        CALL this%pre_destroy()
        !
        CALL this%density%destroy()
        !
        CALL this%dscaled%destroy()
        !
        CALL this%d2scaled%destroy()
        !
        IF (ASSOCIATED(this%ions)) NULLIFY (this%ions)
        !
        NULLIFY (this%electrons)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE destroy_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !! Fields of the electronic boundary for sync_host
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sync_host_boundary_electronic(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%dscaled%device_sync_host()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sync_host_boundary_electronic
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the dielectric constant as a function of the charge
    !! density, and the derivatives of the the dielectric constant
    !! with respect to the charge density. Additionally calculates the
    !! volume and surface components.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE boundary_of_density(this, density)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_density), OPTIONAL, TARGET, INTENT(IN) :: density
        !
        CLASS(environ_boundary_electronic), TARGET, INTENT(INOUT) :: this
        !
        REAL(DP), POINTER :: rhomax, rhomin, fact
        !
        TYPE(environ_density), POINTER :: denloc
        TYPE(environ_hessian), POINTER :: hessloc
        !
        LOGICAL :: ldevice, lcopy, lsurface, lhessian, lkeep, lhand, lprint, &
                   lderiv
        !
        CHARACTER(LEN=80) :: routine = 'boundary_of_density'
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(density)) THEN
            denloc => density
        ELSE
            denloc => this%density
        END IF
        !
        IF (.NOT. ASSOCIATED(denloc%cell, this%scaled%cell)) &
            CALL io%error(routine, "Inconsistent domains", 1)
        !
        rhomax => this%rhomax
        rhomin => this%rhomin
        fact => this%fact
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => denloc%cell, &
                   derivatives => this%cores%derivatives, &
                   rho => denloc%of_r, &
                   scal => this%scaled, &
                   dscal => this%dscaled, &
                   d2scal => this%d2scaled, &
                   grad => this%gradient, &
                   lapl => this%laplacian, &
                   dsurf => this%dsurface)
            !
            !----------------------------------------------------------------------------
            !
            ! With OpenACC the boundary is built on the device: the density and the
            ! fields of the boundary are placed there for the duration of this
            ! routine, so that the kernels below and the FFT derivatives do not copy
            ! them at every step. Fields that are only written up to ir_end keep
            ! their values beyond it.
            !
            ! When the hessian is only needed for the surface derivative, the latter
            ! is computed by the core without building the hessian on the host. A
            ! solvent-aware boundary needs the hessian itself (lhessian): it is built
            ! on the device as well and copied to the host at the end.
            !
            ldevice = .TRUE.
            lsurface = this%need_hessian .AND. .NOT. this%solvent_aware
            lhessian = this%need_hessian .AND. this%solvent_aware
            lcopy = cell%ir_end < cell%nnr
            !
            !----------------------------------------------------------------------------
            ! The fields built on the device stay there from one call to the next
            ! (lkeep): they are placed on it at the first call, and at the end they
            ! are not copied back but marked as out of date on the host, to be copied
            ! when and if host code asks for them. When whole fields are printed the
            ! host copies are kept current as before, and so they are for a
            ! solvent-aware boundary, whose correction starts from the host fields.
            !
            ! Only the owner of the solvent boundary reads its fields on the device
            ! (keep_fields). The boundary of an electrolyte is read on the host, and
            ! only scaled and dscaled are: they are copied back and nothing is kept.
            ! The second derivative of the switching function is only used here.
            !
            lprint = io%verbosity >= 3
            lkeep = ldevice .AND. this%keep_fields .AND. .NOT. lprint .AND. &
                    .NOT. this%solvent_aware
            !
            ! With FFT derivatives those of a solvent-aware boundary are computed by
            ! solvent_aware_boundary, from the corrected interface function.
            !
            lderiv = .NOT. (this%solvent_aware .AND. .NOT. PRESENT(density) .AND. &
                            this%derivatives_method == 'fft')
            !
            IF (ldevice) THEN
                !
                CALL device_enter_array(cell%nnr, denloc%of_r, .TRUE.)
                !
                CALL device_enter_array(cell%nnr, d2scal%of_r, lcopy)
                !
                IF (.NOT. this%fields_on_device) THEN
                    !
                    CALL device_enter_array(cell%nnr, scal%of_r, lcopy)
                    !
                    CALL device_enter_array(cell%nnr, dscal%of_r, lcopy)
                    !
                    IF (this%need_gradient .AND. lderiv) THEN
                        !
                        CALL device_enter_array(3 * cell%nnr, grad%of_r, .FALSE.)
                        !
                        CALL device_enter_array(cell%nnr, grad%modulus%of_r, lcopy)
                        !
                    END IF
                    !
                    IF (this%need_laplacian .AND. lderiv) &
                        CALL device_enter_array(cell%nnr, lapl%of_r, .FALSE.)
                    !
                    IF ((lsurface .OR. lhessian) .AND. lderiv) &
                        CALL device_enter_array(cell%nnr, dsurf%of_r, lcopy)
                    !
                    IF (lhessian .AND. lderiv) &
                        CALL device_enter_array(9 * cell%nnr, this%hessian%of_r, .FALSE.)
                    !
                END IF
                !
            END IF
            !
            CALL sccs_switching(ldevice, cell%ir_end, rhomax, rhomin, fact, denloc%of_r, &
                                scal%of_r, dscal%of_r, d2scal%of_r)
            !
            !----------------------------------------------------------------------------
            ! Compute boundary derivatives, if needed
            !
            IF (this%need_hessian .AND. this%solvent_aware) hessloc => this%hessian
            !
            SELECT CASE (this%derivatives_method)
                !
            CASE ('fft')
                !
                IF (.NOT. lderiv) THEN
                    CONTINUE
                ELSE IF (lsurface) THEN
                    !
                    IF (this%need_laplacian) THEN
                        CALL derivatives%dsurface(scal, grad, dsurf, lapl)
                    ELSE
                        CALL derivatives%dsurface(scal, grad, dsurf)
                    END IF
                    !
                ELSE
                    CALL this%compute_boundary_derivatives_fft(scal, hessloc, ldevice)
                END IF
                !
            CASE ('chain')
                !
                IF (lsurface) THEN
                    !
                    IF (this%need_laplacian) THEN
                        CALL derivatives%dsurface(denloc, grad, dsurf, lapl)
                    ELSE
                        CALL derivatives%dsurface(denloc, grad, dsurf)
                    END IF
                    !
                ELSE
                    CALL this%compute_boundary_derivatives_fft(denloc, hessloc, ldevice)
                END IF
                !
                !------------------------------------------------------------------------
                ! Apply chain rule
                !
                IF (lhessian) &
                    CALL sccs_chain_hessian(ldevice, cell%nnr, dscal%of_r, d2scal%of_r, &
                                            grad%of_r, hessloc%of_r)
                !
                IF (this%need_laplacian) &
                    CALL sccs_chain_laplacian(ldevice, cell%nnr, dscal%of_r, &
                                              d2scal%of_r, grad%of_r, lapl%of_r)
                !
                IF (this%need_gradient) &
                    CALL sccs_chain_gradient(ldevice, cell%nnr, dscal%of_r, grad%of_r)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected derivatives method", 1)
                !
            END SELECT
            !
            !----------------------------------------------------------------------------
            ! Final updates
            !
            this%volume = sccs_sum(ldevice, cell%ir_end, scal%of_r)
            !
            CALL env_mp_sum(this%volume, cell%dfft%comm)
            !
            this%volume = this%volume * cell%domega
            !
            IF (this%need_gradient .AND. lderiv) THEN
                !
                CALL sccs_modulus(ldevice, cell%ir_end, grad%of_r, grad%modulus%of_r)
                !
                this%surface = sccs_sum(ldevice, cell%ir_end, grad%modulus%of_r)
                !
                CALL env_mp_sum(this%surface, cell%dfft%comm)
                !
                this%surface = this%surface * cell%domega
            END IF
            !
            !----------------------------------------------------------------------------
            ! Bring the boundary back to the host and release the device copies
            !
            IF (ldevice) THEN
                !
                CALL device_delete_array(cell%nnr, denloc%of_r)
                !
                CALL release(cell%nnr, d2scal%of_r)
                !
                IF (lkeep) THEN
                    this%fields_on_device = .TRUE.
                    !
                    CALL scal%device_mark_stale()
                    !
                    CALL dscal%device_mark_stale()
                    !
                    IF (this%need_gradient) CALL grad%device_mark_stale()
                    !
                    IF (this%need_laplacian) CALL lapl%device_mark_stale()
                    !
                    IF (lsurface) CALL dsurf%device_mark_stale()
                    !
                ELSE
                    !
                    !--------------------------------------------------------------------
                    ! A solvent-aware boundary is corrected by solvent_aware_boundary
                    ! right after this routine (see update): the interface function
                    ! and its derivatives are handed over to it on the device instead
                    ! of being copied to the host here and back to the device there.
                    !
                    lhand = this%solvent_aware .AND. .NOT. PRESENT(density)
                    !
                    this%sa_handover = lhand
                    !
                    IF (.NOT. lhand) CALL device_copyout_array(cell%nnr, scal%of_r)
                    !
                    CALL device_copyout_array(cell%nnr, dscal%of_r)
                    !
                    IF (this%need_gradient .AND. lderiv) THEN
                        !
                        IF (.NOT. lhand) &
                            CALL release(3 * cell%nnr, grad%of_r, this%solvent_aware)
                        !
                        CALL release(cell%nnr, grad%modulus%of_r)
                        !
                    END IF
                    !
                    IF (this%need_laplacian .AND. .NOT. lhand) &
                        CALL release(cell%nnr, lapl%of_r, this%solvent_aware)
                    !
                    IF ((lsurface .OR. lhessian) .AND. .NOT. lhand) &
                        CALL device_copyout_array(cell%nnr, dsurf%of_r)
                    !
                    IF (lhessian .AND. .NOT. lhand) &
                        CALL device_copyout_array(9 * cell%nnr, this%hessian%of_r)
                    !
                END IF
                !
            END IF
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !>
        !! Removes a field from the device, copying it back if it is printed or if
        !! the caller asks for it
        !!
        !--------------------------------------------------------------------------------
        SUBROUTINE release(n, a, lhost)
            !----------------------------------------------------------------------------
            !
            IMPLICIT NONE
            !
            INTEGER, INTENT(IN) :: n
            LOGICAL, OPTIONAL, INTENT(IN) :: lhost
            REAL(DP), INTENT(INOUT) :: a(n)
            !
            LOGICAL :: lcopyout
            !
            !----------------------------------------------------------------------------
            !
            lcopyout = lprint
            !
            IF (PRESENT(lhost)) lcopyout = lcopyout .OR. lhost
            !
            IF (lcopyout) THEN
                CALL device_copyout_array(n, a)
            ELSE
                CALL device_delete_array(n, a)
            END IF
            !
            !----------------------------------------------------------------------------
        END SUBROUTINE release
        !--------------------------------------------------------------------------------
    END SUBROUTINE boundary_of_density
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                          KERNELS OF THE ELECTRONIC BOUNDARY
    !
    ! Plain-array kernels, offloaded with OpenACC when on_device is true (the arrays
    ! are then expected to be on the device already) and run on the host otherwise.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Switching function of the density and its first and second derivatives
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_switching(on_device, n, rhomax, rhomin, fact, rho, scal, dscal, &
                              d2scal)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: rhomax, rhomin, fact
        REAL(DP), INTENT(IN) :: rho(n)
        !
        REAL(DP), INTENT(INOUT) :: scal(n), dscal(n), d2scal(n)
        !
        INTEGER :: i
        REAL(DP) :: x, xmax, xmin, f
        !
        !--------------------------------------------------------------------------------
        !
        xmax = rhomax
        xmin = rhomin
        f = fact
        !
        !$acc parallel loop if(on_device) copyin(rho) copy(scal, dscal, d2scal) &
        !$acc & private(x)
        DO i = 1, n
            x = rho(i)
            scal(i) = 1.D0 - sfunct1(x, xmax, xmin, f)
            dscal(i) = -dsfunct1(x, xmax, xmin, f)
            d2scal(i) = -d2sfunct1(x, xmax, xmin, f)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_switching
    !------------------------------------------------------------------------------------
    !>
    !! Chain rule for the laplacian: on entry grad and lapl are the derivatives of
    !! the density, on exit lapl is the laplacian of the switching function
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_chain_laplacian(on_device, n, dscal, d2scal, grad, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: dscal(n), d2scal(n), grad(3, n)
        !
        REAL(DP), INTENT(INOUT) :: lapl(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(on_device) copyin(dscal, d2scal, grad) copy(lapl)
        DO i = 1, n
            !
            lapl(i) = lapl(i) * dscal(i) + &
                      (grad(1, i)**2 + grad(2, i)**2 + grad(3, i)**2) * d2scal(i)
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_chain_laplacian
    !------------------------------------------------------------------------------------
    !>
    !! Chain rule for the hessian: on entry grad and hess are the derivatives of the
    !! density, on exit hess is the hessian of the switching function,
    !! hess(i,j) = hess(i,j) * dscal + grad(i) * grad(j) * d2scal
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_chain_hessian(on_device, n, dscal, d2scal, grad, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: dscal(n), d2scal(n), grad(3, n)
        !
        REAL(DP), INTENT(INOUT) :: hess(3, 3, n)
        !
        INTEGER :: i, j, k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop collapse(3) if(on_device) copyin(dscal, d2scal, grad) &
        !$acc & copy(hess)
        DO k = 1, n
            !
            DO j = 1, 3
                !
                DO i = 1, 3
                    !
                    hess(i, j, k) = hess(i, j, k) * dscal(k) + &
                                    grad(i, k) * grad(j, k) * d2scal(k)
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_chain_hessian
    !------------------------------------------------------------------------------------
    !>
    !! Chain rule for the gradient: grad = grad * dscal
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_chain_gradient(on_device, n, dscal, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: dscal(n)
        !
        REAL(DP), INTENT(INOUT) :: grad(3, n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(on_device) copyin(dscal) copy(grad)
        DO i = 1, n
            grad(1, i) = grad(1, i) * dscal(i)
            grad(2, i) = grad(2, i) * dscal(i)
            grad(3, i) = grad(3, i) * dscal(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_chain_gradient
    !------------------------------------------------------------------------------------
    !>
    !! Modulus of the gradient on the first n points
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_modulus(on_device, n, grad, modulus)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: grad(3, n)
        !
        REAL(DP), INTENT(INOUT) :: modulus(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(on_device) copyin(grad) copy(modulus)
        DO i = 1, n
            modulus(i) = SQRT(grad(1, i)**2 + grad(2, i)**2 + grad(3, i)**2)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_modulus
    !------------------------------------------------------------------------------------
    !>
    !! Sum of the first n points of a field (the points owned by this process)
    !!
    !------------------------------------------------------------------------------------
    FUNCTION sccs_sum(on_device, n, a) RESULT(total)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: on_device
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
        !$acc parallel loop if(on_device) copyin(a) reduction(+:total)
        DO i = 1, n
            total = total + a(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END FUNCTION sccs_sum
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
    SUBROUTINE calc_dboundary_dions(this, index, partial)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), TARGET, INTENT(IN) :: this
        INTEGER, INTENT(IN) :: index
        !
        TYPE(environ_gradient), INTENT(INOUT) :: partial
        !
        INTEGER :: i
        REAL(DP) :: spurious_force
        !
        CHARACTER(LEN=80) :: routine = 'calc_dboundary_dions'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%mode == 'electronic') RETURN
        ! exit if boundary is only defined on electronic density
        !
        IF (index > this%ions%number) &
            CALL io%error(routine, "Index greater than number of ions", 1)
        !
        IF (index <= 0) CALL io%error(routine, "Index of ion is zero or lower", 1)
        !
        IF (this%ions%core_electrons%number == 0) &
            CALL io%error(routine, "Missing details of core electrons", 1)
        !
        IF (.NOT. ASSOCIATED(this%dscaled%cell, partial%cell)) &
            CALL io%error(routine, "Mismatch or unassociated boundary derivative", 1)
        !
        CALL this%ions%core_electrons%array(index)%gradient(partial, .TRUE.)
        !
        DO i = 1, 3
            partial%of_r(i, :) = -partial%of_r(i, :) * this%dscaled%of_r
        END DO
        !
        CALL partial%update_modulus()
        !
        spurious_force = partial%modulus%integrate()
        !
        IF (io%lnode .AND. spurious_force > 1.D-5) &
            WRITE (io%unit, 1000) index, spurious_force
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(" WARNING: Unphysical forces due to core electrons are non-negligible ", /, &
               " atom type ", I3, " is subject to a spurious force of ", F12.6)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dboundary_dions
    !------------------------------------------------------------------------------------
    !>
    !! Contribution to the force on ion index of an energy term with functional
    !! derivative de_dboundary with respect to the boundary (see the general
    !! procedure in class_boundary).
    !!
    !! For a boundary that depends on the core electrons of the ions ('full' mode),
    !! with Gaussian cores, the derivative of the boundary with respect to the
    !! position of the ion is not stored: the gradient of the core is generated on
    !! the device and one kernel multiplies it by the derivative of the switching
    !! function, as calc_dboundary_dions does, and accumulates the integral with
    !! de_dboundary and the spurious force. partial is only work space, and its host
    !! values are not updated. Every other case uses the general procedure.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_force_of_dboundary_dions(this, index, de_dboundary, partial, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(INOUT) :: this
        INTEGER, INTENT(IN) :: index
        TYPE(environ_density), INTENT(IN) :: de_dboundary
        !
        TYPE(environ_gradient), INTENT(INOUT) :: partial
        REAL(DP), INTENT(OUT) :: force(3)
        !
        INTEGER :: nnr
        LOGICAL :: lkernel
        REAL(DP) :: spurious_force
        !
        !--------------------------------------------------------------------------------
        !
        lkernel = .FALSE.
        !
        IF (this%mode /= 'electronic' .AND. .NOT. this%field_aware) THEN
            !
            IF (index >= 1 .AND. index <= this%ions%number .AND. &
                this%ions%core_electrons%number > 0 .AND. &
                ASSOCIATED(this%dscaled%cell, partial%cell) .AND. &
                ASSOCIATED(de_dboundary%cell, partial%cell)) THEN
                !
                SELECT TYPE (cores => this%ions%core_electrons%array)
                    !
                TYPE IS (environ_function_gaussian)
                    lkernel = ABS(cores(index)%volume) >= func_tol
                    !
                END SELECT
                !
            END IF
            !
        END IF
        !
        IF (.NOT. lkernel) THEN
            !
            CALL this%dboundary_dions(index, partial)
            !
            IF (this%field_aware) CALL this%fa_dboundary_dions(index, partial)
            !
            force = partial%scalar_product_density(de_dboundary)
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        nnr = partial%cell%nnr
        !
        CALL device_enter_array(3 * nnr, partial%of_r, .FALSE.)
        !
        CALL this%ions%core_electrons%array(index)%gradient(partial, .TRUE.)
        !
        CALL sccs_core_force(nnr, partial%cell%ir_end, this%dscaled%of_r, &
                             de_dboundary%of_r, partial%of_r, spurious_force, force)
        !
        CALL device_delete_array(3 * nnr, partial%of_r)
        !
        CALL env_mp_sum(spurious_force, partial%cell%dfft%comm)
        !
        CALL env_mp_sum(force, partial%cell%dfft%comm)
        !
        spurious_force = spurious_force * partial%cell%domega
        force = force * partial%cell%domega
        !
        IF (io%lnode .AND. spurious_force > 1.D-5) &
            WRITE (io%unit, 1000) index, spurious_force
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(" WARNING: Unphysical forces due to core electrons are non-negligible ", /, &
               " atom type ", I3, " is subject to a spurious force of ", F12.6)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_force_of_dboundary_dions
    !------------------------------------------------------------------------------------
    !>
    !! With p = -grad * dscal (the derivative of the boundary with respect to the
    !! position of an ion, from the gradient of its core): force(i) is the sum of
    !! p(i) * de and spurious the sum of |p|, both over the first n points (the
    !! points owned by this process). grad is not changed.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sccs_core_force(nnr, n, dscal, de, grad, spurious, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, n
        REAL(DP), INTENT(IN) :: dscal(nnr), de(nnr), grad(3, nnr)
        !
        REAL(DP), INTENT(OUT) :: spurious, force(3)
        !
        INTEGER :: i
        REAL(DP) :: p1, p2, p3, f1, f2, f3
        !
        !--------------------------------------------------------------------------------
        !
        spurious = 0.D0
        f1 = 0.D0
        f2 = 0.D0
        f3 = 0.D0
        !
        !$acc parallel loop copyin(dscal, de, grad) private(p1, p2, p3) &
        !$acc & reduction(+:spurious, f1, f2, f3)
        DO i = 1, n
            p1 = -grad(1, i) * dscal(i)
            p2 = -grad(2, i) * dscal(i)
            p3 = -grad(3, i) * dscal(i)
            spurious = spurious + SQRT(p1**2 + p2**2 + p3**2)
            f1 = f1 + p1 * de(i)
            f2 = f2 + p2 * de(i)
            f3 = f3 + p3 * de(i)
        END DO
        !
        force(1) = f1
        force(2) = f2
        force(3) = f3
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sccs_core_force
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                   OUTPUT METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Prints the details of the boundary
    !!
    !! Nested objects receive a decremented passed verbose to trigger block printing
    !!
    !! @param verbose       : (INTEGER) adds verbosity to global verbose
    !! @param debug_verbose : (INTEGER) replaces global verbose for debugging
    !! @param unit          : (INTEGER) output target (default = io%debug_unit)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE print_environ_boundary(this, verbose, debug_verbose, unit)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary_electronic), INTENT(IN) :: this
        INTEGER, OPTIONAL, INTENT(IN) :: verbose, debug_verbose, unit
        !
        INTEGER :: base_verbose, local_verbose, passed_verbose, local_unit
        !
        CHARACTER(LEN=80) :: routine = 'print_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. PRESENT(debug_verbose) .AND. io%verbosity <= 0) RETURN
        !
        CALL this%pre_printout(verbose, debug_verbose, unit)
        !
        CALL this%print_setup(base_verbose, local_verbose, passed_verbose, local_unit, &
                              verbose, debug_verbose, unit)
        !
        !--------------------------------------------------------------------------------
        !
        IF (io%lnode) THEN
            WRITE (local_unit, 1100) this%rhomax, this%rhomin
            !
            IF (local_verbose >= 3) WRITE (local_unit, 1101) this%fact
            !
        END IF
        !
        IF (local_verbose >= 4) THEN
            !
            CALL this%density%printout(passed_verbose, debug_verbose, local_unit)
            !
            IF (io%lnode .AND. ASSOCIATED(this%ions)) WRITE (local_unit, 1102)
            !
        END IF
        !
        IF (local_verbose >= 5) THEN
            !
            CALL this%dscaled%printout(passed_verbose, debug_verbose, local_unit)
            !
            CALL this%d2scaled%printout(passed_verbose, debug_verbose, local_unit)
            !
        END IF
        !
        FLUSH (local_unit)
        !
        !--------------------------------------------------------------------------------
        !
1100    FORMAT(/, " using the optimal SCCS function:", /, &
                " rhomax                     = ", F14.7, /, &
                " rhomin                     = ", F14.7)
        !
1101    FORMAT(" log(rhomax/rhomin)         = ", F14.7)
        !
1102    FORMAT(/, " adding fictitious core-electrons")
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE print_environ_boundary
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_boundary_electronic
!----------------------------------------------------------------------------------------
