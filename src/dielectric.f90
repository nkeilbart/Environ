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
!          Ismaila Dabo       (DMSE, Penn State)
!          Nicola Marzari     (THEOS and NCCR-MARVEL, EPFL)
!          Edan Bainglass     (Department of Physics, UNT)
!
!----------------------------------------------------------------------------------------
!>
!! Module containing the main routines to handle environ_dielectric
!! derived data types.
!!
!! Environ_dielectric is the type to store the details of the dielectric
!! embedding. It contains the specifics of externally-defined dielectric
!! regions and it links the boundary details. Starting from these quantities,
!! It builds the dielectric function in space (stored in %epsilon component)
!! and the factors derived from it that are required by the generalized
!! Poisson solver (gradient of the logarithm, sqrt factor needed by
!! preconditioned conjugate gradient, etc.).
!!
!----------------------------------------------------------------------------------------
MODULE class_dielectric
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    !
    USE environ_param, ONLY: DP, e2, fpi
    !
    USE class_cell
    USE class_density
    USE class_function
    USE class_function_erfc
    USE class_functions
    USE class_gradient
    !
    USE class_boundary
    USE class_boundary_electronic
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
    TYPE, PUBLIC :: environ_dielectric
        !--------------------------------------------------------------------------------
        !
        LOGICAL :: initialized = .FALSE.
        !
        !--------------------------------------------------------------------------------
        !
        LOGICAL :: lupdate = .FALSE.
        !
        LOGICAL :: fields_on_device = .FALSE.
        LOGICAL :: background_on_device = .FALSE.
        ! the fields built by of_boundary are kept on the device; when they are also
        ! built there, they are copied to the host only when asked for
        !
        !--------------------------------------------------------------------------------
        ! Basic properties of the dielectric space from input
        !
        INTEGER :: nregions = 0
        TYPE(environ_functions) :: regions
        !
        REAL(DP) :: constant = 1.0_DP
        TYPE(environ_density) :: background
        TYPE(environ_gradient) :: gradbackground
        TYPE(environ_density) :: laplbackground
        !
        !--------------------------------------------------------------------------------
        !
        CLASS(environ_boundary), POINTER :: boundary => NULL()
        ! boundary is the pointer to the object controlling the interface
        ! between the QM and the continuum region
        !
        !--------------------------------------------------------------------------------
        ! The dielectric function over space is built from the boundary of the
        ! continuum environment and the basic dielectric properties of space
        !
        TYPE(environ_density) :: epsilon
        !
        TYPE(environ_density) :: depsilon
        ! this is needed in the extra term of kohn-sham/forces
        !
        !--------------------------------------------------------------------------------
        ! Quantities related to the dielectric permittivity and
        ! they may be needed by the different solvers
        !
        LOGICAL :: need_gradient = .FALSE.
        TYPE(environ_gradient) :: gradient
        !
        LOGICAL :: need_factsqrt = .FALSE.
        TYPE(environ_density) :: factsqrt
        !
        LOGICAL :: need_gradlog = .FALSE.
        TYPE(environ_gradient) :: gradlog
        !
        !--------------------------------------------------------------------------------
        ! Dielectric polarization charges and individual components
        !
        TYPE(environ_density) :: density
        !
        LOGICAL :: need_auxiliary = .FALSE.
        TYPE(environ_density) :: iterative
        !
        REAL(DP) :: charge = 0.D0
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE, PRIVATE :: create => create_environ_dielectric
        PROCEDURE :: init => init_environ_dielectric
        PROCEDURE :: set_regions => set_dielectric_regions
        PROCEDURE :: update => update_environ_dielectric
        PROCEDURE :: destroy => destroy_environ_dielectric
        !
        PROCEDURE :: of_boundary => dielectric_of_boundary
        PROCEDURE :: of_potential => dielectric_of_potential
        PROCEDURE :: de_dboundary => calc_dedielectric_dboundary
        PROCEDURE :: dv_dboundary => calc_dvdielectric_dboundary
        !
        PROCEDURE, PRIVATE :: update_background => update_dielectric_background
        !
        PROCEDURE :: printout => print_environ_dielectric
        !
        PROCEDURE :: sync_host => sync_host_dielectric
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_dielectric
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
    SUBROUTINE create_environ_dielectric(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_environ_dielectric'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ASSOCIATED(this%boundary)) CALL io%create_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        this%lupdate = .FALSE.
        this%nregions = 0
        this%constant = 1.0_DP
        this%need_gradient = .FALSE.
        this%need_factsqrt = .FALSE.
        this%need_gradlog = .FALSE.
        this%need_auxiliary = .FALSE.
        this%charge = 0.D0
        !
        NULLIFY (this%boundary)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_environ_dielectric
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_environ_dielectric(this, constant, boundary, need_gradient, &
                                       need_factsqrt, need_auxiliary, nregions, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: need_gradient, need_factsqrt, need_auxiliary
        CLASS(environ_boundary), TARGET, INTENT(IN) :: boundary
        INTEGER, INTENT(IN) :: nregions
        TYPE(environ_cell), INTENT(IN) :: cell
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        REAL(DP) :: constant
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create()
        !
        this%constant = constant
        !
        this%boundary => boundary
        !
        this%need_gradient = need_gradient
        this%need_factsqrt = need_factsqrt
        !
        this%need_auxiliary = need_auxiliary
        !
        this%nregions = nregions
        !
        !--------------------------------------------------------------------------------
        ! Densities
        !
        CALL this%background%init(cell, 'background')
        !
        this%background%of_r = this%constant
        !
        IF (nregions > 0) THEN
            !
            CALL this%gradbackground%init(cell, 'gradbackground')
            !
            IF (this%need_factsqrt) CALL this%laplbackground%init(cell, 'laplbackground')
            !
        END IF
        !
        CALL this%epsilon%init(cell, 'epsilon')
        !
        CALL this%depsilon%init(cell, 'depsilon')
        !
        CALL this%gradlog%init(cell, 'epsilon_gradlog')
        !
        IF (this%need_gradient) CALL this%gradient%init(cell, 'epsilon_gradient')
        !
        IF (this%need_factsqrt) CALL this%factsqrt%init(cell, 'epsilon_factsqrt')
        !
        CALL this%density%init(cell, 'polarization_density')
        !
        IF (this%need_auxiliary) CALL this%iterative%init(cell, 'iterative')
        !
        this%initialized = .TRUE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_environ_dielectric
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE set_dielectric_regions(this, n, dims, axes, pos, widths, &
                                      spreads, eps)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        INTEGER, DIMENSION(n), INTENT(IN) :: dims, axes
        REAL(DP), DIMENSION(n), INTENT(IN) :: widths, spreads, eps
        REAL(DP), INTENT(IN) :: pos(3, n)
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        IF (n > 0) CALL this%regions%init(n, 3, axes, dims, widths, spreads, eps, pos)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE set_dielectric_regions
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_environ_dielectric(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'update_environ_dielectric'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (this%epsilon%cell%lupdate) THEN
            !
            !----------------------------------------------------------------------------
            ! Cells has changed, may need to update the background
            !
            IF (this%nregions > 0) THEN
                !
                CALL this%update_background()
                ! recompute background dielectric and its derivative
                !
                this%lupdate = .TRUE.
                ! background has changed, need to update the dielectric when ready
                !
            END IF
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Check if the boundary is under update (status = 1) or has been
        ! fully updated (status = 2)
        !
        IF (this%boundary%update_status > 0) this%lupdate = .TRUE.
        !
        IF (this%lupdate) THEN
            !
            !----------------------------------------------------------------------------
            ! Update the dielectric in space and its derivatives if
            ! the boundary is ready
            !
            IF (this%boundary%update_status == 2) THEN
                !
                CALL this%of_boundary()
                !
                this%lupdate = .FALSE.
            END IF
            !
        END IF
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_environ_dielectric
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE destroy_environ_dielectric(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'destroy_environ_dielectric'
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%nregions > 0) THEN
            CALL this%regions%destroy()
        ELSE
            !
            IF (this%regions%number /= 0) &
                CALL io%error(routine, "Found unexpected allocated object", 1)
            !
        END IF
        !
        IF (.NOT. ASSOCIATED(this%boundary)) CALL io%destroy_error(routine)
        !
        NULLIFY (this%boundary)
        !
        IF (this%fields_on_device) THEN
            !
            IF (this%background_on_device) CALL this%background%device_delete()
            !
            this%background_on_device = .FALSE.
            !
            CALL this%epsilon%device_delete()
            !
            CALL this%depsilon%device_delete()
            !
            CALL device_delete_array(SIZE(this%gradlog%of_r), this%gradlog%of_r)
            !
            IF (this%need_gradient) THEN
                !
                CALL device_delete_array(SIZE(this%gradient%of_r), this%gradient%of_r)
                !
                CALL this%gradient%modulus%device_delete()
                !
            END IF
            !
            IF (this%need_factsqrt) CALL this%factsqrt%device_delete()
            !
            this%fields_on_device = .FALSE.
        END IF
        !
        CALL this%background%destroy()
        !
        IF (this%nregions > 0) THEN
            !
            CALL this%gradbackground%destroy()
            !
            IF (this%need_factsqrt) CALL this%laplbackground%destroy()
            !
        END IF
        !
        CALL this%epsilon%destroy()
        !
        CALL this%depsilon%destroy()
        !
        CALL this%gradlog%destroy()
        !
        IF (this%need_gradient) CALL this%gradient%destroy()
        !
        IF (this%need_factsqrt) CALL this%factsqrt%destroy()
        !
        CALL this%density%destroy()
        !
        IF (this%need_auxiliary) CALL this%iterative%destroy()
        !
        this%initialized = .FALSE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE destroy_environ_dielectric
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
    SUBROUTINE dielectric_of_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        LOGICAL :: lelectronic, ldev, lfirst
        !
        CHARACTER(LEN=80) :: routine = 'dielectric_of_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ALLOCATED(this%boundary%gradient%of_r)) &
            CALL io%error(routine, "Missing required gradient of boundary", 1)
        !
        IF (this%need_factsqrt) THEN
            !
            IF (.NOT. ALLOCATED(this%boundary%laplacian%of_r)) &
                CALL io%error(routine, "Missing required laplacian of boundary", 1)
            !
        END IF
        !
        SELECT TYPE (boundary => this%boundary)
            !
        TYPE IS (environ_boundary_electronic)
            lelectronic = .TRUE.
            !
        CLASS DEFAULT
            lelectronic = .FALSE.
            !
        END SELECT
        !
        !--------------------------------------------------------------------------------
        ! The fields of the dielectric are kept on the device, for the solvers and for
        ! of_potential. When the boundary keeps its own fields there (ldev) the
        ! dielectric is built on the device: its fields are placed there at the first
        ! call (the moduli with their values, as they are only written on the points
        ! owned by the process) and the host copies become out of date. Otherwise it
        ! is built on the host and copied to the device afterwards.
        !
        ldev = this%boundary%fields_on_device
        lfirst = .NOT. this%fields_on_device
        !
        IF (ldev .AND. lfirst) THEN
            !
            CALL this%background%device_enter(.TRUE.)
            !
            this%background_on_device = .TRUE.
            !
            CALL this%epsilon%device_enter(.FALSE.)
            !
            CALL this%depsilon%device_enter(.FALSE.)
            !
            CALL device_enter_array(SIZE(this%gradlog%of_r), this%gradlog%of_r, .FALSE.)
            !
            IF (this%need_gradient) THEN
                !
                CALL device_enter_array(SIZE(this%gradient%of_r), this%gradient%of_r, &
                                        .FALSE.)
                !
                CALL this%gradient%modulus%device_enter(.TRUE.)
                !
            END IF
            !
            IF (this%need_factsqrt) CALL this%factsqrt%device_enter(.FALSE.)
            !
        END IF
        !
        IF (ldev) CALL this%gradlog%modulus%device_enter( &
            this%epsilon%cell%ir_end < this%epsilon%cell%nnr)
        ! not read on the device: only there while it is written
        !
        ASSOCIATE (nnr => this%epsilon%cell%nnr, &
                   ir_end => this%epsilon%cell%ir_end, &
                   eps => this%epsilon%of_r, &
                   deps => this%depsilon%of_r, &
                   const => this%background%of_r, &
                   scal => this%boundary%scaled%of_r, &
                   gradscal => this%boundary%gradient%of_r, &
                   gradscalmod => this%boundary%gradient%modulus%of_r)
            !
            !----------------------------------------------------------------------------
            ! Compute epsilon(r) and its derivative wrt boundary
            !
            CALL dielectric_epsilon_kernel(nnr, lelectronic, const, scal, eps, deps, ldev)
            !
            !----------------------------------------------------------------------------
            ! If needed, compute derived quantites. Each kernel works out the
            ! derivatives of epsilon that it needs point by point, from the same
            ! expressions, so that no work array is used.
            !
            IF (this%nregions <= 0) THEN
                !
                CALL dielectric_gradient_kernel(nnr, ir_end, lelectronic, .TRUE., const, &
                                                eps, deps, gradscal, this%gradlog%of_r, &
                                                this%gradlog%modulus%of_r, ldev)
                !
                IF (this%need_gradient) &
                    CALL dielectric_gradient_kernel(nnr, ir_end, lelectronic, .FALSE., &
                                                    const, eps, deps, gradscal, &
                                                    this%gradient%of_r, &
                                                    this%gradient%modulus%of_r, ldev)
                !
                IF (this%need_factsqrt) &
                    CALL dielectric_factsqrt_kernel(nnr, lelectronic, const, eps, deps, &
                                                    gradscalmod, &
                                                    this%boundary%laplacian%of_r, &
                                                    this%factsqrt%of_r, ldev)
                !
            ELSE
                !
                ASSOCIATE (gradback => this%gradbackground%of_r, &
                           gradbackmod => this%gradbackground%modulus%of_r)
                    !
                    CALL dielectric_gradient_regions_kernel(nnr, ir_end, lelectronic, &
                                                            .TRUE., const, scal, eps, &
                                                            deps, gradscal, gradback, &
                                                            this%gradlog%of_r, &
                                                            this%gradlog%modulus%of_r, ldev)
                    !
                    IF (this%need_gradient) &
                        CALL dielectric_gradient_regions_kernel(nnr, ir_end, lelectronic, &
                                                                .FALSE., const, scal, eps, &
                                                                deps, gradscal, gradback, &
                                                                this%gradient%of_r, &
                                                                this%gradient%modulus%of_r, &
                                                                ldev)
                    !
                    IF (this%need_factsqrt) THEN
                        !
                        ASSOCIATE (laplscal => this%boundary%laplacian%of_r, &
                                   laplback => this%laplbackground%of_r)
                            !
                            CALL dielectric_factsqrt_regions_kernel(nnr, ir_end, &
                                                                    lelectronic, &
                                                                    this%need_gradient, &
                                                                    const, scal, eps, deps, &
                                                                    gradscal, gradscalmod, &
                                                                    laplscal, gradback, &
                                                                    gradbackmod, laplback, &
                                                                    this%factsqrt%of_r, &
                                                                    ldev)
                            !
                        END ASSOCIATE
                        !
                    END IF
                    !
                END ASSOCIATE
                !
            END IF
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
        ! Built on the device: the host copies of the fields are now out of date
        !
        IF (ldev) THEN
            !
            CALL this%gradlog%modulus%device_delete()
            !
            CALL this%epsilon%device_mark_stale()
            !
            CALL this%depsilon%device_mark_stale()
            !
            CALL this%gradlog%device_mark_stale()
            !
            IF (this%need_gradient) CALL this%gradient%device_mark_stale()
            !
            IF (this%need_factsqrt) CALL this%factsqrt%device_mark_stale()
            !
        ELSE IF (lfirst) THEN
            !
            !----------------------------------------------------------------------------
            ! Built on the host: place the fields on the device with their values. The
            ! background and the modulus of gradlog are not read there.
            !
            CALL this%epsilon%device_enter(.TRUE.)
            !
            CALL this%depsilon%device_enter(.TRUE.)
            !
            CALL device_enter_array(SIZE(this%gradlog%of_r), this%gradlog%of_r, .TRUE.)
            !
            IF (this%need_gradient) THEN
                !
                CALL device_enter_array(SIZE(this%gradient%of_r), this%gradient%of_r, &
                                        .TRUE.)
                !
                CALL this%gradient%modulus%device_enter(.TRUE.)
                !
            END IF
            !
            IF (this%need_factsqrt) CALL this%factsqrt%device_enter(.TRUE.)
            !
        ELSE
            !
            !----------------------------------------------------------------------------
            ! Built on the host again: refresh the copies on the device
            !
            CALL this%epsilon%device_update_device()
            !
            CALL this%depsilon%device_update_device()
            !
            CALL device_update_device_array(SIZE(this%gradlog%of_r), this%gradlog%of_r)
            !
            IF (this%need_gradient) THEN
                !
                CALL device_update_device_array(SIZE(this%gradient%of_r), &
                                                this%gradient%of_r)
                !
                CALL this%gradient%modulus%device_update_device()
                !
            END IF
            !
            IF (this%need_factsqrt) CALL this%factsqrt%device_update_device()
            !
        END IF
        !
        this%fields_on_device = .TRUE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_of_boundary
    !------------------------------------------------------------------------------------
    !>
    !! Polarization charge of the dielectric in the given potential. If dedielectric
    !! is present it also receives the contribution of the dielectric to the
    !! derivative of the energy with respect to the boundary, with the sign and the
    !! values that calc_dedielectric_dboundary subtracts: both need the gradient of
    !! the same potential, which is then only computed once.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_of_potential(this, charges, potential, dedielectric)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_density), INTENT(IN) :: charges, potential
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        TYPE(environ_density), OPTIONAL, INTENT(INOUT) :: dedielectric
        !
        TYPE(environ_gradient) :: gradient
        LOGICAL :: ldev
        !
        CHARACTER(LEN=80) :: routine = 'dielectric_of_potential'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(potential%cell, charges%cell)) &
            CALL io%error(routine, &
                          "Mismatch in domains of potential and charges", 1)
        !
        IF (.NOT. ASSOCIATED(potential%cell, this%density%cell)) &
            CALL io%error(routine, &
                          "Mismatch in domains of potential and dielectric", 1)
        !
        !--------------------------------------------------------------------------------
        !
        CALL gradient%init(charges%cell, zero=.FALSE.) ! written in full below
        !
        !--------------------------------------------------------------------------------
        ! When the fields of the dielectric are on the device the gradient of the
        ! potential is computed and used there, and only the results come back
        !
        ldev = this%fields_on_device
        !
        IF (ldev) CALL device_enter_array(SIZE(gradient%of_r), gradient%of_r, .FALSE.)
        !
        CALL this%boundary%cores%derivatives%gradient(potential, gradient)
        !
        ASSOCIATE (nnr => charges%cell%nnr, &
                   ir_end => charges%cell%ir_end)
            !
            CALL dielectric_polarization_kernel(nnr, ir_end, this%gradlog%of_r, &
                                                gradient%of_r, charges%of_r, &
                                                this%epsilon%of_r, this%density%of_r, ldev)
            !
            IF (PRESENT(dedielectric)) &
                CALL dielectric_deboundary_kernel(nnr, ir_end, gradient%of_r, &
                                                  this%depsilon%of_r, dedielectric%of_r, &
                                                  ldev)
            !
        END ASSOCIATE
        !
        IF (ldev) CALL device_delete_array(SIZE(gradient%of_r), gradient%of_r)
        !
        CALL gradient%destroy()
        !
        this%charge = this%density%integrate()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_of_potential
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dedielectric_dboundary(this, velectrostatic, de_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: velectrostatic
        !
        TYPE(environ_density), INTENT(INOUT) :: de_dboundary
        !
        TYPE(environ_gradient) :: gradient
        !
        !--------------------------------------------------------------------------------
        !
        CALL gradient%init(de_dboundary%cell)
        !
        CALL this%boundary%cores%derivatives%gradient(velectrostatic, gradient)
        !
        CALL gradient%update_modulus()
        !
        de_dboundary%of_r = de_dboundary%of_r - &
                            gradient%modulus%of_r**2 * this%depsilon%of_r * &
                            0.5D0 / fpi / e2
        !
        CALL gradient%destroy()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dedielectric_dboundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dvdielectric_dboundary(this, velectrostatic, dvelectrostatic, &
                                           dv_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: velectrostatic
        TYPE(environ_density), INTENT(IN) :: dvelectrostatic
        !
        TYPE(environ_density), INTENT(INOUT) :: dv_dboundary
        !
        TYPE(environ_cell), POINTER :: cell
        TYPE(environ_density) :: aux
        TYPE(environ_gradient) :: gradient, dgradient
        !
        !--------------------------------------------------------------------------------
        !
        cell => dv_dboundary%cell
        !
        CALL gradient%init(cell)
        !
        CALL this%boundary%cores%derivatives%gradient(velectrostatic, gradient)
        !
        CALL dgradient%init(cell)
        !
        CALL this%boundary%cores%derivatives%gradient(dvelectrostatic, dgradient)
        !
        CALL aux%init(cell)
        !
        CALL gradient%scalar_product(dgradient, aux)
        !
        CALL gradient%destroy()
        !
        CALL dgradient%destroy()
        !
        dv_dboundary%of_r = dv_dboundary%of_r - aux%of_r * this%depsilon%of_r / fpi / e2
        !
        CALL aux%destroy()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dvdielectric_dboundary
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
    SUBROUTINE update_dielectric_background(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), TARGET, INTENT(INOUT) :: this
        !
        INTEGER :: i, j
        TYPE(environ_density) :: local
        TYPE(environ_gradient) :: gradlocal
        TYPE(environ_density) :: lapllocal
        TYPE(environ_cell), POINTER :: cell
        !
        !--------------------------------------------------------------------------------
        !
        cell => this%background%cell
        !
        this%background%of_r = this%constant
        !
        IF (this%nregions <= 0) THEN
            !
            CALL this%background%device_update_device()
            !
            RETURN
            !
        END IF
        !
        this%gradbackground%of_r = 0.D0
        !
        IF (this%need_factsqrt) this%laplbackground%of_r = 0.D0
        !
        CALL local%init(cell)
        !
        CALL gradlocal%init(cell)
        !
        IF (this%need_factsqrt) CALL lapllocal%init(cell)
        !
        DO i = 1, this%nregions
            !
            ASSOCIATE (region => this%regions%array(i), &
                       volume => this%regions%array(i)%volume)
                !
                CALL region%density(local, .TRUE.)
                !
                CALL region%gradient(gradlocal, .TRUE.)
                !
                !------------------------------------------------------------------------
                ! Update background and derivatives in reverse order
                !
                IF (this%need_factsqrt) THEN
                    !
                    CALL this%gradbackground%scalar_product(gradlocal, lapllocal)
                    !
                    this%laplbackground%of_r = &
                        this%laplbackground%of_r * (1.D0 - local%of_r / volume) - &
                        2.D0 * lapllocal%of_r / volume
                    !
                    CALL region%laplacian(lapllocal, .TRUE.)
                    !
                    this%laplbackground%of_r = &
                        this%laplbackground%of_r + &
                        lapllocal%of_r * (1.D0 - this%background%of_r / volume)
                    !
                END IF
                !
                DO j = 1, 3
                    !
                    this%gradbackground%of_r(j, :) = &
                        this%gradbackground%of_r(j, :) * (1.D0 - local%of_r / volume) + &
                        gradlocal%of_r(j, :) * (1.D0 - this%background%of_r / volume)
                    !
                END DO
                !
                this%background%of_r = &
                    this%background%of_r + &
                    local%of_r * (1.D0 - this%background%of_r / volume)
                !
            END ASSOCIATE
            !
        END DO
        !
        CALL local%destroy()
        !
        CALL gradlocal%destroy()
        !
        IF (this%need_factsqrt) CALL lapllocal%destroy()
        !
        !--------------------------------------------------------------------------------
        ! Output current state
        !
        CALL this%background%device_update_device()
        !
        IF (.NOT. this%lupdate) CALL this%printout()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_dielectric_background
    !------------------------------------------------------------------------------------
    !>
    !! Makes the host values of the fields built by of_boundary current, when they
    !! are kept on the device (fields_on_device). Code that reads a single field on
    !! the host can call device_sync_host on that field instead.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sync_host_dielectric(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%epsilon%device_sync_host()
        !
        CALL this%depsilon%device_sync_host()
        !
        CALL this%gradlog%device_sync_host()
        !
        IF (this%need_gradient) CALL this%gradient%device_sync_host()
        !
        IF (this%need_factsqrt) CALL this%factsqrt%device_sync_host()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sync_host_dielectric
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                   OUTPUT METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Prints the details of the dielectric
    !!
    !! Nested objects receive a decremented passed verbose to trigger block printing
    !!
    !! @param verbose       : (INTEGER) adds verbosity to global verbose
    !! @param debug_verbose : (INTEGER) replaces global verbose for debugging
    !! @param unit          : (INTEGER) output target (default = io%debug_unit)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE print_environ_dielectric(this, verbose, debug_verbose, unit)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_dielectric), INTENT(IN) :: this
        INTEGER, OPTIONAL, INTENT(IN) :: verbose, debug_verbose, unit
        !
        INTEGER :: base_verbose, local_verbose, passed_verbose, local_unit
        !
        CHARACTER(LEN=80) :: routine = 'print_environ_dielectric'
        !
        !--------------------------------------------------------------------------------
        !
        IF (PRESENT(debug_verbose)) THEN
            base_verbose = debug_verbose
            !
            IF (PRESENT(verbose)) THEN
                local_verbose = verbose
            ELSE
                local_verbose = debug_verbose
            END IF
            !
            passed_verbose = verbose - 1
            !
        ELSE IF (io%verbosity > 0) THEN
            base_verbose = io%verbosity
            !
            IF (PRESENT(verbose)) THEN
                local_verbose = base_verbose + verbose
            ELSE
                local_verbose = base_verbose
            END IF
            !
            passed_verbose = local_verbose - base_verbose - 1
            !
        ELSE
            RETURN
        END IF
        !
        IF (PRESENT(unit)) THEN
            local_unit = unit
        ELSE
            local_unit = io%debug_unit
        END IF
        !
        IF (local_verbose >= 1) THEN
            !
            IF (io%lnode) WRITE (local_unit, 1000)
            !
            IF (this%nregions == 0) THEN
                IF (io%lnode) WRITE (local_unit, 1001) this%constant
            ELSE
                !
                IF (io%lnode) WRITE (local_unit, 1002) this%constant, this%nregions
                !
                CALL this%regions%printout(passed_verbose, debug_verbose, local_unit)
                !
                IF (local_verbose >= 4) &
                    CALL this%background%printout(passed_verbose, debug_verbose, &
                                                  local_unit)
                !
            END IF
            !
            IF (local_verbose >= 3) THEN
                !
                CALL this%density%printout(passed_verbose, debug_verbose, local_unit)
                !
                CALL this%epsilon%printout(passed_verbose, debug_verbose, local_unit)
                !
            END IF
            !
            IF (local_verbose >= 5) &
                CALL this%depsilon%printout(passed_verbose, debug_verbose, local_unit)
            !
            IF (io%lnode) THEN
                WRITE (local_unit, 1003) this%need_gradient, this%need_factsqrt
                WRITE (local_unit, 1004) this%charge
            END IF
            !
            IF (local_verbose >= 5) THEN
                !
                CALL this%gradlog%printout(passed_verbose, debug_verbose, local_unit)
                !
                IF (this%need_gradient) &
                    CALL this%gradient%printout(passed_verbose, debug_verbose, &
                                                local_unit)
                !
                IF (this%need_factsqrt) &
                    CALL this%factsqrt%printout(passed_verbose, debug_verbose, &
                                                local_unit)
                !
            END IF
            !
        END IF
        !
        FLUSH (local_unit)
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(/, 4('%'), " DIELECTRIC ", 65('%'))
        !
1001    FORMAT(/, " dielectric build on homogeneous background:", /, &
                " environment bulk permitt.  = ", F14.7)
        !
1002    FORMAT(/, " dielectric build in the presence of dielectric regions:", /, &
                " environment bulk permitt.  = ", F14.7, /, &
                " number of dielec. regions  = ", I14)
        !
1003    FORMAT(/, " dielectric flags:", /, &
                " need gradient              = ", L14, /, &
                " need factor depend. sqrt   = ", L14)
        !
1004    FORMAT(/, " total dielectric charge    = ", F14.7)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE print_environ_dielectric
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                      KERNELS OF THE DIELECTRIC OF THE BOUNDARY
    !
    ! Plain-array kernels. The permittivity is exp(log(const) * (1 - scal)) for an
    ! electronic boundary and 1 + (const - 1) * (1 - scal) otherwise; its derivatives
    ! with respect to the boundary and to the background follow from it and are
    ! computed where they are used.
    !
    ! With OpenACC the kernels of of_boundary run on the device when the boundary
    ! keeps its fields there (ldev), so that nothing is copied. For a boundary that
    ! is built on the host they are ordinary loops, and the results are copied to
    ! the device afterwards: copying the fields of the boundary to the device at
    ! every call would take longer than the loops themselves (96 water molecules,
    ! 108x108x160 grid: 19 ms per call offloaded, 9 ms on the host). The kernels of
    ! of_potential run on the device whenever the fields of the dielectric are there.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! eps = permittivity, deps = its derivative with respect to the boundary
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_epsilon_kernel(n, lelectronic, const, scal, eps, deps, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        LOGICAL, INTENT(IN) :: ldev
        LOGICAL, INTENT(IN) :: lelectronic
        REAL(DP), INTENT(IN) :: const(n), scal(n)
        !
        REAL(DP), INTENT(OUT) :: eps(n), deps(n)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        IF (lelectronic) THEN
            !
            !$acc parallel loop if(ldev) copyin(const, scal) copyout(eps, deps)
            DO i = 1, n
                eps(i) = EXP(LOG(const(i)) * (1.D0 - scal(i)))
                deps(i) = -eps(i) * LOG(const(i))
            END DO
            !
        ELSE
            !
            !$acc parallel loop if(ldev) copyin(const, scal) copyout(eps, deps)
            DO i = 1, n
                eps(i) = 1.D0 + (const(i) - 1.D0) * (1.D0 - scal(i))
                deps(i) = (1.D0 - const(i))
            END DO
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_epsilon_kernel
    !------------------------------------------------------------------------------------
    !>
    !! grad = gradient of the logarithm of the permittivity (llog) or of the
    !! permittivity, for a uniform background: the corresponding derivative with
    !! respect to the boundary times the gradient of the boundary. Its modulus is
    !! updated on the first ir_end points, as update_modulus does.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_gradient_kernel(n, ir_end, lelectronic, llog, const, eps, &
                                          deps, gradscal, grad, modulus, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        LOGICAL, INTENT(IN) :: ldev
        LOGICAL, INTENT(IN) :: lelectronic, llog
        REAL(DP), INTENT(IN) :: const(n), eps(n), deps(n), gradscal(3, n)
        !
        REAL(DP), INTENT(OUT) :: grad(3, n)
        REAL(DP), INTENT(INOUT) :: modulus(n)
        !
        INTEGER :: i
        REAL(DP) :: c
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(const, eps, deps, gradscal) copyout(grad) &
        !$acc & copy(modulus) &
        !$acc & private(c)
        DO i = 1, n
            !
            IF (.NOT. llog) THEN
                c = deps(i)
            ELSE IF (lelectronic) THEN
                c = -LOG(const(i))
            ELSE
                c = deps(i) / eps(i)
            END IF
            !
            grad(1, i) = c * gradscal(1, i)
            grad(2, i) = c * gradscal(2, i)
            grad(3, i) = c * gradscal(3, i)
            !
            IF (i <= ir_end) &
                modulus(i) = SQRT(grad(1, i)**2 + grad(2, i)**2 + grad(3, i)**2)
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_gradient_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Same as dielectric_gradient_kernel with a background that depends on the
    !! position (dielectric regions): plus the derivative with respect to the
    !! background times the gradient of the background
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_gradient_regions_kernel(n, ir_end, lelectronic, llog, const, &
                                                  scal, eps, deps, gradscal, gradback, &
                                                  grad, modulus, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        LOGICAL, INTENT(IN) :: ldev
        LOGICAL, INTENT(IN) :: lelectronic, llog
        REAL(DP), INTENT(IN) :: const(n), scal(n), eps(n), deps(n)
        REAL(DP), INTENT(IN) :: gradscal(3, n), gradback(3, n)
        !
        REAL(DP), INTENT(OUT) :: grad(3, n)
        REAL(DP), INTENT(INOUT) :: modulus(n)
        !
        INTEGER :: i
        REAL(DP) :: c, cb
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(const, scal, eps, deps, gradscal, gradback) &
        !$acc & copyout(grad) copy(modulus) &
        !$acc & private(c, cb)
        DO i = 1, n
            !
            IF (lelectronic) THEN
                cb = eps(i) * (1.D0 - scal(i)) / const(i)
            ELSE
                cb = 1.D0 - scal(i)
            END IF
            ! derivative of the permittivity with respect to the background
            !
            IF (.NOT. llog) THEN
                c = deps(i)
            ELSE IF (lelectronic) THEN
                c = -LOG(const(i))
                cb = (1.D0 - scal(i)) / const(i)
            ELSE
                c = deps(i) / eps(i)
                cb = cb / eps(i)
            END IF
            !
            grad(1, i) = c * gradscal(1, i)
            grad(1, i) = grad(1, i) + cb * gradback(1, i)
            grad(2, i) = c * gradscal(2, i)
            grad(2, i) = grad(2, i) + cb * gradback(2, i)
            grad(3, i) = c * gradscal(3, i)
            grad(3, i) = grad(3, i) + cb * gradback(3, i)
            !
            IF (i <= ir_end) &
                modulus(i) = SQRT(grad(1, i)**2 + grad(2, i)**2 + grad(3, i)**2)
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_gradient_regions_kernel
    !------------------------------------------------------------------------------------
    !>
    !! factsqrt = (d2eps - deps**2 / (2 eps)) * |grad scal|**2 + deps * lapl scal,
    !! scaled by 1 / (2 e2 fpi), for a uniform background; d2eps is the second
    !! derivative of the permittivity with respect to the boundary
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_factsqrt_kernel(n, lelectronic, const, eps, deps, gradscalmod, &
                                          laplscal, factsqrt, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        LOGICAL, INTENT(IN) :: ldev
        LOGICAL, INTENT(IN) :: lelectronic
        REAL(DP), INTENT(IN) :: const(n), eps(n), deps(n), gradscalmod(n), laplscal(n)
        !
        REAL(DP), INTENT(OUT) :: factsqrt(n)
        !
        INTEGER :: i
        REAL(DP) :: d2eps, f
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(const, eps, deps, gradscalmod, laplscal) &
        !$acc & copyout(factsqrt) &
        !$acc & private(d2eps, f)
        DO i = 1, n
            !
            IF (lelectronic) THEN
                d2eps = eps(i) * LOG(const(i))**2
            ELSE
                d2eps = 0.D0
            END IF
            !
            f = (d2eps - 0.5D0 * deps(i)**2 / eps(i)) * gradscalmod(i)**2 + &
                deps(i) * laplscal(i)
            !
            factsqrt(i) = f * 0.5D0 / e2 / fpi
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_factsqrt_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Same as dielectric_factsqrt_kernel with a background that depends on the
    !! position (dielectric regions). The scalar product of the gradients of the
    !! boundary and of the background, and the modulus of the gradient of the
    !! permittivity when that gradient is stored (lgradient), are only defined on the
    !! first ir_end points and are zero on the others.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_factsqrt_regions_kernel(n, ir_end, lelectronic, lgradient, &
                                                  const, scal, eps, deps, gradscal, &
                                                  gradscalmod, laplscal, gradback, &
                                                  gradbackmod, laplback, factsqrt, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        LOGICAL, INTENT(IN) :: ldev
        LOGICAL, INTENT(IN) :: lelectronic, lgradient
        REAL(DP), INTENT(IN) :: const(n), scal(n), eps(n), deps(n)
        REAL(DP), INTENT(IN) :: gradscal(3, n), gradscalmod(n), laplscal(n)
        REAL(DP), INTENT(IN) :: gradback(3, n), gradbackmod(n), laplback(n)
        !
        REAL(DP), INTENT(OUT) :: factsqrt(n)
        !
        INTEGER :: i
        REAL(DP) :: d2eps, deps_dback, d2eps_dback2, d2eps_dbackdbound
        REAL(DP) :: dot, g1, g2, g3, gradepsmod2, f
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(const, scal, eps, deps, gradscal, gradscalmod) &
        !$acc & copyin(laplscal, gradback, gradbackmod, laplback) copyout(factsqrt) &
        !$acc & private(d2eps, deps_dback, d2eps_dback2, d2eps_dbackdbound, dot) &
        !$acc & private(g1, g2, g3, gradepsmod2, f)
        DO i = 1, n
            !
            IF (lelectronic) THEN
                d2eps = eps(i) * LOG(const(i))**2
                deps_dback = eps(i) * (1.D0 - scal(i)) / const(i)
                d2eps_dback2 = -deps_dback * scal(i) / const(i)
                !
                d2eps_dbackdbound = eps(i) / const(i) * &
                                    (1.D0 - (1.D0 - scal(i)) * LOG(const(i)))
                !
            ELSE
                d2eps = 0.D0
                deps_dback = 1.D0 - scal(i)
                d2eps_dback2 = 0.D0
                d2eps_dbackdbound = -1.D0
            END IF
            !
            IF (i <= ir_end) THEN
                !
                dot = gradscal(1, i) * gradback(1, i) + gradscal(2, i) * gradback(2, i) + &
                      gradscal(3, i) * gradback(3, i)
                !
            ELSE
                dot = 0.D0
            END IF
            !
            g1 = deps(i) * gradscal(1, i)
            g1 = g1 + deps_dback * gradback(1, i)
            g2 = deps(i) * gradscal(2, i)
            g2 = g2 + deps_dback * gradback(2, i)
            g3 = deps(i) * gradscal(3, i)
            g3 = g3 + deps_dback * gradback(3, i)
            !
            IF (.NOT. lgradient) THEN
                gradepsmod2 = 0.D0
                gradepsmod2 = gradepsmod2 + g1**2
                gradepsmod2 = gradepsmod2 + g2**2
                gradepsmod2 = gradepsmod2 + g3**2
            ELSE IF (i <= ir_end) THEN
                gradepsmod2 = SQRT(g1**2 + g2**2 + g3**2)**2
            ELSE
                gradepsmod2 = 0.D0
            END IF
            !
            f = 2.D0 * d2eps_dbackdbound * dot + &
                d2eps_dback2 * gradbackmod(i)**2 + deps_dback * laplback(i) + &
                d2eps * gradscalmod(i)**2 + deps(i) * laplscal(i) - &
                0.5D0 * gradepsmod2 / eps(i)
            !
            factsqrt(i) = f * 0.5D0 / e2 / fpi
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_factsqrt_regions_kernel
    !------------------------------------------------------------------------------------
    !>
    !! density = gradlog . gradv / (fpi e2) + charges * (1 - eps) / eps; the scalar
    !! product is only defined on the first ir_end points (the points owned by this
    !! process) and is zero on the others
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_polarization_kernel(n, ir_end, gradlog, gradv, charges, eps, &
                                              density, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        LOGICAL, INTENT(IN) :: ldev
        REAL(DP), INTENT(IN) :: gradlog(3, n), gradv(3, n), charges(n), eps(n)
        !
        REAL(DP), INTENT(OUT) :: density(n)
        !
        INTEGER :: i
        REAL(DP) :: dot
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(gradlog, gradv, charges, eps) copyout(density) &
        !$acc & private(dot)
        DO i = 1, n
            !
            IF (i <= ir_end) THEN
                !
                dot = gradlog(1, i) * gradv(1, i) + gradlog(2, i) * gradv(2, i) + &
                      gradlog(3, i) * gradv(3, i)
                !
            ELSE
                dot = 0.D0
            END IF
            !
            density(i) = dot / fpi / e2 + charges(i) * (1.D0 - eps(i)) / eps(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_polarization_kernel
    !------------------------------------------------------------------------------------
    !>
    !! de = |gradv|**2 * deps / (2 fpi e2) on the first ir_end points, zero on the
    !! others: what calc_dedielectric_dboundary subtracts from the derivative of the
    !! energy with respect to the boundary
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE dielectric_deboundary_kernel(n, ir_end, gradv, deps, de, ldev)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        LOGICAL, INTENT(IN) :: ldev
        REAL(DP), INTENT(IN) :: gradv(3, n), deps(n)
        !
        REAL(DP), INTENT(OUT) :: de(n)
        !
        INTEGER :: i
        REAL(DP) :: modulus
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop if(ldev) copyin(gradv, deps) copyout(de) &
        !$acc & private(modulus)
        DO i = 1, n
            !
            IF (i <= ir_end) THEN
                modulus = SQRT(gradv(1, i)**2 + gradv(2, i)**2 + gradv(3, i)**2)
            ELSE
                modulus = 0.D0
            END IF
            !
            de(i) = modulus**2 * deps(i) * 0.5D0 / fpi / e2
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE dielectric_deboundary_kernel
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_dielectric
!----------------------------------------------------------------------------------------
