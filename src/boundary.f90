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
MODULE class_boundary
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    !
    USE environ_param, ONLY: DP, e2
    !
    USE class_cell
    USE class_density
    USE class_function_erfc
    USE class_gradient
    USE class_hessian
    !
    USE class_core_container
    !
    USE class_electrons
    USE class_ions
    USE class_system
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
    TYPE, ABSTRACT, PUBLIC :: environ_boundary
        !--------------------------------------------------------------------------------
        !
        LOGICAL :: initialized = .FALSE.
        !
        !--------------------------------------------------------------------------------
        !
        CHARACTER(LEN=80) :: label ! boundary label
        CHARACTER(LEN=80) :: mode ! choice of the interface
        INTEGER :: update_status = 0
        !
        LOGICAL :: fields_on_device = .FALSE.
        ! the fields of the boundary are kept on the device, where they are built,
        ! and are copied to the host only when asked for (sync_host)
        !
        LOGICAL :: keep_fields = .FALSE.
        ! set by the owner of the boundary if it reads the fields on the device: only
        ! then are they kept there
        !
        !--------------------------------------------------------------------------------
        !
        TYPE(environ_cell), POINTER :: cell => NULL()
        !
        !--------------------------------------------------------------------------------
        !
        TYPE(environ_density) :: scaled ! scaled switching function of interface
        ! varying from 1 (QM region) to 0 (environment region)
        !
        LOGICAL :: need_gradient = .FALSE.
        TYPE(environ_gradient) :: gradient
        !
        LOGICAL :: need_laplacian = .FALSE.
        TYPE(environ_density) :: laplacian
        !
        LOGICAL :: need_hessian = .FALSE.
        TYPE(environ_hessian) :: hessian
        !
        TYPE(environ_density) :: dsurface
        !
        !--------------------------------------------------------------------------------
        !
        TYPE(core_container), POINTER :: cores => NULL()
        !
        CHARACTER(LEN=80) :: derivatives_method
        !
        !--------------------------------------------------------------------------------
        ! Global properties of the boundary
        !
        REAL(DP) :: volume = 0.D0
        REAL(DP) :: surface = 0.D0
        !
        !--------------------------------------------------------------------------------
        ! Components needed for solvent-aware boundary
        !
        LOGICAL :: solvent_aware = .FALSE.
        !
        LOGICAL :: sa_handover = .FALSE.
        ! the build left the interface function and its derivatives on the device,
        ! with host copies that are out of date, for solvent_aware_boundary (which
        ! copies them to the host and removes them from the device)
        !
        TYPE(environ_function_erfc) :: solvent_probe
        REAL(DP) :: filling_threshold, filling_spread
        REAL(DP) :: probe_at(3, 3) = 0.D0, probe_origin(3) = 0.D0
        ! cell for which the probe was computed
        !
        TYPE(environ_density) :: local
        TYPE(environ_density) :: probe
        TYPE(environ_density) :: filling
        TYPE(environ_density) :: dfilling
        !
        !--------------------------------------------------------------------------------
        ! Components needed for field-aware boundary
        !
        LOGICAL :: field_aware = .FALSE.
        !
        REAL(DP) :: field_factor
        REAL(DP) :: field_asymmetry
        REAL(DP) :: field_max
        REAL(DP) :: field_min
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        ! Admin
        !
        PROCEDURE, PRIVATE :: pre_create => pre_create_environ_boundary
        PROCEDURE :: pre_init => pre_init_environ_boundary
        PROCEDURE :: init_solvent_aware
        PROCEDURE :: init_field_aware
        PROCEDURE :: update_solvent_aware
        PROCEDURE :: pre_destroy => pre_destroy_environ_boundary
        !
        PROCEDURE(create_boundary), DEFERRED :: create
        PROCEDURE(update_boundary), DEFERRED :: update
        PROCEDURE(destroy_boundary), DEFERRED :: destroy
        PROCEDURE(build_boundary), DEFERRED :: build
        !
        !--------------------------------------------------------------------------------
        ! Calculators
        !
        PROCEDURE :: vconfine => calc_vconfine
        PROCEDURE :: evolume => calc_evolume
        PROCEDURE :: esurface => calc_esurface
        !
        PROCEDURE, NOPASS :: deconfine_dboundary => calc_deconfine_dboundary
        PROCEDURE, NOPASS :: devolume_dboundary => calc_devolume_dboundary
        PROCEDURE :: desurface_dboundary => calc_desurface_dboundary
        PROCEDURE :: sa_de_dboundary => calc_solvent_aware_de_dboundary
        PROCEDURE :: dboundary_dions => calc_dboundary_dions
        PROCEDURE :: fa_dboundary_dions => calc_field_aware_dboundary_dions
        PROCEDURE :: force_of_dboundary_dions => calc_force_of_dboundary_dions
        PROCEDURE :: ion_field_partial => calc_ion_field_partial
        !
        !--------------------------------------------------------------------------------
        ! Solvent aware
        !
        PROCEDURE :: solvent_aware_boundary
        !
        !--------------------------------------------------------------------------------
        ! Shared helper methods
        !
        PROCEDURE :: compute_boundary_derivatives_fft
        !
        !--------------------------------------------------------------------------------
        ! Private helpers
        !
        PROCEDURE :: convolution => compute_convolution_deriv
        PROCEDURE :: calc_dsurface ! #TODO do we need this?
        PROCEDURE :: invert => invert_boundary
        !
        PROCEDURE :: sync_host => sync_host_boundary
        PROCEDURE :: sync_host_force => sync_host_boundary_force
        PROCEDURE :: sync_host_extra => sync_host_boundary_extra
        !
        !--------------------------------------------------------------------------------
        ! Output
        !
        PROCEDURE :: pre_printout => pre_print_environ_boundary
        PROCEDURE, NOPASS :: print_setup
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_boundary
    !------------------------------------------------------------------------------------
    !
    ABSTRACT INTERFACE
        SUBROUTINE create_boundary(this)
            IMPORT environ_boundary
            CLASS(environ_boundary), INTENT(INOUT) :: this
        END SUBROUTINE
        SUBROUTINE update_boundary(this)
            IMPORT environ_boundary
            CLASS(environ_boundary), INTENT(INOUT) :: this
        END SUBROUTINE
        SUBROUTINE destroy_boundary(this)
            IMPORT environ_boundary
            CLASS(environ_boundary), INTENT(INOUT) :: this
        END SUBROUTINE
        SUBROUTINE build_boundary(this, density)
            IMPORT environ_boundary, environ_density
            TYPE(environ_density), OPTIONAL, TARGET, INTENT(IN) :: density
            CLASS(environ_boundary), TARGET, INTENT(INOUT) :: this
        END SUBROUTINE
    END INTERFACE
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
    SUBROUTINE pre_create_environ_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'pre_create_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ASSOCIATED(this%cell)) CALL io%create_error(routine)
        !
        IF (ASSOCIATED(this%cores)) CALL io%create_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        this%label = ''
        this%mode = ''
        this%update_status = 0
        !
        this%derivatives_method = ''
        !
        this%need_gradient = .FALSE.
        this%need_laplacian = .FALSE.
        this%need_hessian = .FALSE.
        !
        this%volume = 0.D0
        this%surface = 0.D0
        !
        this%solvent_aware = .FALSE.
        this%filling_threshold = 0.D0
        this%filling_spread = 0.D0
        !
        this%field_aware = .FALSE.
        this%field_factor = 0.D0
        this%field_asymmetry = 0.D0
        this%field_max = 0.D0
        this%field_min = 0.D0
        !
        NULLIFY (this%cell)
        !
        NULLIFY (this%cores)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pre_create_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pre_init_environ_boundary(this, mode, need_gradient, need_laplacian, &
                                         need_hessian, cores, deriv_method, cell, label)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CHARACTER(LEN=*), INTENT(IN) :: mode
        !
        LOGICAL, INTENT(IN) :: need_gradient
        LOGICAL, INTENT(IN) :: need_laplacian
        LOGICAL, INTENT(IN) :: need_hessian
        !
        CHARACTER(LEN=*), INTENT(IN) :: deriv_method
        !
        TYPE(core_container), TARGET, INTENT(IN) :: cores
        TYPE(environ_cell), TARGET, INTENT(IN) :: cell
        CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: label
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'pre_init_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%pre_create()
        !
        this%mode = mode
        !
        IF (PRESENT(label)) this%label = label
        !
        this%need_hessian = need_hessian
        this%need_laplacian = need_laplacian
        this%need_gradient = need_gradient .OR. need_laplacian .OR. need_hessian
        !
        this%cores => cores
        this%derivatives_method = deriv_method
        !
        this%cell => cell
        !
        CALL this%scaled%init(cell, 'boundary_'//this%label)
        !
        IF (this%need_gradient) &
            CALL this%gradient%init(cell, 'gradboundary_'//this%label)
        !
        IF (this%need_laplacian) &
            CALL this%laplacian%init(cell, 'laplboundary_'//this%label)
        !
        IF (this%need_hessian) &
            CALL this%dsurface%init(cell, 'dsurface_'//this%label)
        !
        this%initialized = .TRUE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pre_init_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_solvent_aware(this, solvent_radius, radial_scale, radial_spread, &
                                  filling_threshold, filling_spread)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: solvent_radius
        REAL(DP), INTENT(IN) :: radial_scale
        REAL(DP), INTENT(IN) :: radial_spread
        REAL(DP), INTENT(IN) :: filling_threshold
        REAL(DP), INTENT(IN) :: filling_spread
        !
        CLASS(environ_boundary), TARGET, INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'init_solvent_aware'
        !
        !--------------------------------------------------------------------------------
        !
        this%solvent_aware = .TRUE.
        this%filling_threshold = filling_threshold
        this%filling_spread = filling_spread
        !
        CALL this%solvent_probe%init(2, 1, 0, solvent_radius * radial_scale, &
                                     radial_spread, 1.D0)
        !
        CALL this%local%init(this%cell, 'local_'//this%label)
        !
        CALL this%probe%init(this%cell, 'probe_'//this%label)
        !
        this%probe_at = 0.D0
        !
        CALL this%filling%init(this%cell, 'filling_'//this%label)
        !
        CALL this%dfilling%init(this%cell, 'dfilling_'//this%label)
        !
        IF (this%need_hessian) &
            CALL this%hessian%init(this%cell, 'hessboundary_'//this%label)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_solvent_aware
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_field_aware(this, field_factor, field_asymmetry, field_max, &
                                field_min)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: field_factor
        REAL(DP), INTENT(IN) :: field_asymmetry
        REAL(DP), INTENT(IN) :: field_max
        REAL(DP), INTENT(IN) :: field_min
        !
        CLASS(environ_boundary), TARGET, INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'init_field_aware'
        !
        !--------------------------------------------------------------------------------
        !
        this%field_aware = .TRUE.
        this%field_factor = field_factor
        this%field_asymmetry = field_asymmetry
        this%field_max = field_max
        this%field_min = field_min
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_field_aware
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_solvent_aware(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'update_solvent_aware'
        !
        !--------------------------------------------------------------------------------
        ! Solvent-aware interface
        !
        IF (this%update_status == 2 .AND. this%solvent_aware) &
            CALL this%solvent_aware_boundary()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_solvent_aware
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE pre_destroy_environ_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'pre_destroy_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%scaled%destroy()
        !
        IF (this%need_gradient) CALL this%gradient%destroy()
        !
        IF (this%need_laplacian) CALL this%laplacian%destroy()
        !
        IF (this%need_hessian) CALL this%dsurface%destroy()
        !
        IF (this%solvent_aware) THEN
            !
            CALL this%local%destroy()
            !
            CALL this%probe%destroy()
            !
            CALL this%filling%destroy()
            !
            CALL this%dfilling%destroy()
            !
            IF (this%need_hessian) CALL this%hessian%destroy()
            !
            DEALLOCATE (this%solvent_probe%pos)
        END IF
        !
        NULLIFY (this%cores)
        !
        this%initialized = .FALSE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pre_destroy_environ_boundary
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                 EMBEDDING METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the confine contribution to the potential
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_vconfine(this, confine, vconfine)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        REAL(DP), INTENT(IN) :: confine
        !
        TYPE(environ_density), INTENT(INOUT) :: vconfine
        !
        !--------------------------------------------------------------------------------
        ! The confine potetial is defined as confine * ( 1 - s(r) )
        !
        vconfine%of_r = confine * (1.D0 - this%scaled%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_vconfine
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the confine contribution to the interface potential
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_deconfine_dboundary(confine, rhoelec, de_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: confine
        CLASS(environ_density), INTENT(IN) :: rhoelec
        !
        CLASS(environ_density), INTENT(INOUT) :: de_dboundary
        !
        !--------------------------------------------------------------------------------
        !
        de_dboundary%of_r = de_dboundary%of_r - confine * rhoelec%of_r * e2 / 2.D0
        ! the functional derivative of the confine term is - confine * rho^elec(r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_deconfine_dboundary
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the PV contribution to the energy
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_evolume(this, pressure, evolume)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        REAL(DP), INTENT(IN) :: pressure
        !
        REAL(DP), INTENT(OUT) :: evolume
        !
        !--------------------------------------------------------------------------------
        !
        evolume = pressure * this%volume * e2 / 2.D0 ! computes the PV energy
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_evolume
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the PV contribution to the potential
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_devolume_dboundary(pressure, de_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: pressure
        !
        TYPE(environ_density), INTENT(INOUT) :: de_dboundary
        !
        !--------------------------------------------------------------------------------
        !
        de_dboundary%of_r = de_dboundary%of_r + pressure * e2 / 2.D0
        ! the functional derivative of the volume term is just unity
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_devolume_dboundary
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the cavitation contribution to the energy
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_esurface(this, surface_tension, esurface)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        REAL(DP), INTENT(IN) :: surface_tension
        !
        REAL(DP), INTENT(OUT) :: esurface
        !
        !--------------------------------------------------------------------------------
        !
        esurface = surface_tension * this%surface * e2 / 2.D0
        ! computes the cavitation energy
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_esurface
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the cavitation contribution to the potential
    !
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_desurface_dboundary(this, surface_tension, de_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        REAL(DP), INTENT(IN) :: surface_tension
        !
        TYPE(environ_density), INTENT(INOUT) :: de_dboundary
        !
        !--------------------------------------------------------------------------------
        !
        de_dboundary%of_r = de_dboundary%of_r + &
                            surface_tension * this%dsurface%of_r * e2 / 2.D0
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_desurface_dboundary
    !------------------------------------------------------------------------------------
    !>
    !! @brief Compute the functional derivative of the energy w.r.t the boundary
    !!
    !! @param[out]  de_dboundary  the computed derivative
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_solvent_aware_de_dboundary(this, de_dboundary)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        !
        TYPE(environ_density), INTENT(INOUT) :: de_dboundary
        !
        TYPE(environ_density) :: local
        !
        CHARACTER(LEN=80) :: routine = 'calc_solvent_aware_de_dboundary'
        !
        !--------------------------------------------------------------------------------
        !
        CALL local%init(this%scaled%cell)
        !
        !--------------------------------------------------------------------------------
        ! Step 1: compute (1-s)*de_dboudary*dfilling
        !
        local%of_r = (1.D0 - this%local%of_r) * de_dboundary%of_r * this%dfilling%of_r
        !
        !--------------------------------------------------------------------------------
        ! Step 2: compute convolution with the probe function
        !
        CALL this%cores%derivatives%convolution(this%probe, local, local)
        !
        !--------------------------------------------------------------------------------
        ! Step 3: update the functional derivative of the energy w.r.t boundary
        !
        de_dboundary%of_r = de_dboundary%of_r * (1.D0 - this%filling%of_r) + local%of_r
        !
        CALL local%destroy()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_solvent_aware_de_dboundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dboundary_dions(this, index, partial)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), TARGET, INTENT(IN) :: this
        INTEGER, INTENT(IN) :: index
        !
        TYPE(environ_gradient), INTENT(INOUT) :: partial
        !
        CHARACTER(LEN=80) :: routine = 'calc_dboundary_dions'
        !
        !--------------------------------------------------------------------------------
        !
        CALL io%error(routine, "Not implemented", 1)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dboundary_dions
    !------------------------------------------------------------------------------------
    !>
    !! Computes the functional derivative of the boundary w.r.t the ionic positions
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_field_aware_dboundary_dions(this, index, partial)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: index
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        TYPE(environ_gradient), INTENT(INOUT) :: partial
        !
        CHARACTER(LEN=80) :: routine = 'calc_field_aware_dboundary_dions'
        !
        !--------------------------------------------------------------------------------
        !
        CALL io%error(routine, "Not implemented", 1)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_field_aware_dboundary_dions
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the contribution to the force on ion index of an energy term with
    !! functional derivative de_dboundary with respect to the boundary: the integral
    !! of de_dboundary times the derivative of the boundary with respect to the
    !! position of the ion. partial is work space.
    !!
    !! This is the general procedure; a boundary may override it when it can compute
    !! the integral without building the derivative on the grid.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_force_of_dboundary_dions(this, index, de_dboundary, partial, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        INTEGER, INTENT(IN) :: index
        TYPE(environ_density), INTENT(IN) :: de_dboundary
        !
        TYPE(environ_gradient), INTENT(INOUT) :: partial
        REAL(DP), INTENT(OUT) :: force(3)
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%dboundary_dions(index, partial)
        !
        IF (this%field_aware) CALL this%fa_dboundary_dions(index, partial)
        !
        force = partial%scalar_product_density(de_dboundary)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_force_of_dboundary_dions
    !------------------------------------------------------------------------------------
    !>
    !! Computes the derivative of the flux due to the ions w.r.t ionic position
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_ion_field_partial(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'calc_ion_field_partial'
        !
        !--------------------------------------------------------------------------------
        !
        CALL io%error(routine, "Not implemented", 1)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_ion_field_partial
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                  GENERAL METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Fill voids of the continuum interface that are too small
    !! to fit a solvent molecule
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE solvent_aware_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        LOGICAL :: ld2, lhand
        TYPE(environ_density) :: fillfrac
        TYPE(environ_density) :: d2fill
        !
        TYPE(environ_gradient) :: gradloc
        TYPE(environ_density) :: laplloc
        TYPE(environ_hessian) :: hessloc
        !
        CHARACTER(LEN=80) :: routine = 'solvent_aware_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (cell => this%scaled%cell, &
                   derivatives => this%cores%derivatives, &
                   deriv_method => this%derivatives_method, &
                   ng => this%need_gradient, &
                   nl => this%need_laplacian, &
                   nh => this%need_hessian, &
                   thr => this%filling_threshold, &
                   spr => this%filling_spread, &
                   fill => this%filling, &
                   dfill => this%dfilling, &
                   probe => this%probe, &
                   loc => this%local, &
                   scal => this%scaled, &
                   grad => this%gradient, &
                   lapl => this%laplacian, &
                   hess => this%hessian, &
                   dsurf => this%dsurface)
            !
            !----------------------------------------------------------------------------
            !
            ld2 = (nl .OR. nh) .AND. deriv_method /= 'fft'
            !
            CALL fillfrac%init(cell, zero=.FALSE.)
            !
            IF (ld2) CALL d2fill%init(cell, zero=.FALSE.)
            ! both are written in full by the kernels below before they are read
            !
            !----------------------------------------------------------------------------
            ! Step 0: save local interface function for later use
            !
            ! (if the build handed its fields over on the device, the copy is made
            ! there and brought to the host, where the host copy of scal is not valid)
            !
            lhand = this%sa_handover
            this%sa_handover = .FALSE.
            !
            IF (lhand) THEN
                !
                CALL loc%device_enter(.FALSE.)
                !
                CALL sa_copy_kernel(cell%nnr, scal%of_r, loc%of_r)
                !
                CALL loc%device_update_host()
                !
            ELSE
                loc%of_r = scal%of_r
                !
                CALL loc%device_enter(.TRUE.)
                !
            END IF
            !
            !----------------------------------------------------------------------------
            ! Step 1: compute the convolution function,
            !         this may be made moved out of here
            !
            ! (the probe only depends on the cell and its origin, which follows the
            ! center of the system when the cells of Environ and QE differ)
            !
            IF (ANY(this%probe_at /= cell%at) .OR. &
                ANY(this%probe_origin /= cell%origin)) THEN
                !
                CALL this%solvent_probe%density(probe, .TRUE.)
                !
                probe%of_r = probe%of_r / probe%integrate()
                !
                this%probe_at = cell%at
                this%probe_origin = cell%origin
            END IF
            !
            !----------------------------------------------------------------------------
            ! With OpenACC the local interface, the probe, the filling function and
            ! (below) the derivatives are placed on the device for the rest of this
            ! routine: the convolutions and the kernels find them there. The fields
            ! of the boundary are on the host on entry, unless the build handed them
            ! over on the device (lhand), and are copied back at the end.
            !
            CALL probe%device_enter(.TRUE.)
            !
            CALL fillfrac%device_enter(.FALSE.)
            !
            CALL fill%device_enter(.FALSE.)
            !
            CALL dfill%device_enter(.FALSE.)
            !
            IF (ld2) CALL d2fill%device_enter(.FALSE.)
            !
            !----------------------------------------------------------------------------
            ! Step 2: compute filled fraction,
            !         i.e. convolution of local boundary with probe
            !
            CALL derivatives%convolution(loc, probe, fillfrac)
            !
            !----------------------------------------------------------------------------
            ! Step 3: compute the filling function and its derivative
            !
            CALL sa_fill_kernel(cell%nnr, cell%ir_end, thr, spr, fillfrac%of_r, &
                                fill%of_r, dfill%of_r)
            !
            IF (ld2) &
                CALL sa_d2fill_kernel(cell%nnr, cell%ir_end, thr, spr, fillfrac%of_r, &
                                      d2fill%of_r)
            !
            CALL fillfrac%device_delete()
            !
            !----------------------------------------------------------------------------
            ! Step 4: compute solvent-aware interface
            !
            CALL sa_interface_kernel(cell%nnr, loc%of_r, fill%of_r, scal%of_r)
            !
            IF (lhand) CALL scal%device_copyout()
            !
            !----------------------------------------------------------------------------
            ! Step 5: compute boundary derivatives, if needed
            !
            SELECT CASE (deriv_method)
                !
            CASE ('fft')
                !
                CALL fill%device_copyout()
                !
                CALL dfill%device_copyout()
                !
                CALL loc%device_delete()
                !
                CALL probe%device_delete()
                !
                ! (the build handed over no derivatives: see boundary_of_density)
                !
                IF (ng .AND. .NOT. nh) CALL derivatives%gradient(scal, grad)
                !
                IF (nl .AND. .NOT. nh) CALL derivatives%laplacian(scal, lapl)

                IF (nh) CALL this%calc_dsurface(scal, grad, lapl, hess, dsurf)
                !
            CASE ('chain', 'highmem', 'lowmem')
                !
                !------------------------------------------------------------------------
                ! Allocate local fields for derivatives of convolution
                !
                ! (those that the convolutions write in full are not set to zero)
                !
                IF (ng) CALL gradloc%init(cell, zero=.FALSE.)
                !
                IF (nl) CALL laplloc%init(cell, zero=.FALSE.)
                !
                IF (nh) CALL hessloc%init(cell, zero=.FALSE.)
                !
                IF (ng) THEN
                    !
                    IF (.NOT. lhand) &
                        CALL device_enter_array(SIZE(grad%of_r), grad%of_r, .TRUE.)
                    !
                    CALL device_enter_array(SIZE(gradloc%of_r), gradloc%of_r, .FALSE.)
                    !
                    CALL gradloc%modulus%device_enter(.FALSE.)
                    !
                END IF
                !
                IF (nl) THEN
                    !
                    IF (.NOT. lhand) CALL lapl%device_enter(.TRUE.)
                    !
                    CALL laplloc%device_enter(.FALSE.)
                    !
                END IF
                !
                IF (nh) THEN
                    !
                    IF (.NOT. lhand) &
                        CALL device_enter_array(SIZE(hess%of_r), hess%of_r, .TRUE.)
                    !
                    CALL device_enter_array(SIZE(hessloc%of_r), hessloc%of_r, .FALSE.)
                    !
                    IF (.NOT. lhand) CALL dsurf%device_enter(.TRUE.)
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! Compute derivative of convolution with probe
                !
                IF (ng) CALL this%convolution(gradloc, laplloc, hessloc)
                !
                !------------------------------------------------------------------------
                ! Update derivatives of interface function in reverse order
                !
                IF (nh) THEN
                    !
                    CALL sa_hessian_kernel(cell%nnr, fill%of_r, dfill%of_r, d2fill%of_r, &
                                           loc%of_r, grad%of_r, gradloc%of_r, &
                                           hessloc%of_r, hess%of_r)
                    !
                    CALL device_delete_array(SIZE(hessloc%of_r), hessloc%of_r)
                    !
                    CALL hessloc%destroy()
                    !
                END IF
                !
                IF (nl) THEN
                    !
                    CALL sa_laplacian_kernel(cell%nnr, cell%ir_end, fill%of_r, dfill%of_r, &
                                             d2fill%of_r, loc%of_r, grad%of_r, &
                                             gradloc%of_r, gradloc%modulus%of_r, &
                                             laplloc%of_r, lapl%of_r)
                    !
                    CALL laplloc%device_delete()
                    !
                    CALL laplloc%destroy()
                    !
                    CALL lapl%device_copyout()
                    !
                END IF
                !
                IF (ld2) CALL d2fill%device_delete()
                !
                IF (ld2) CALL d2fill%destroy()
                !
                IF (ng) THEN
                    !
                    CALL sa_gradient_kernel(cell%nnr, fill%of_r, dfill%of_r, loc%of_r, &
                                            gradloc%of_r, grad%of_r)
                    !
                    CALL device_delete_array(SIZE(gradloc%of_r), gradloc%of_r)
                    !
                    CALL gradloc%modulus%device_delete()
                    !
                    CALL gradloc%destroy()
                    !
                END IF
                !
                !------------------------------------------------------------------------
                ! Recompute dsurface, if needed
                !
                IF (nh) THEN
                    !
                    CALL sa_dsurface_kernel(cell%nnr, cell%ir_end, grad%of_r, hess%of_r, &
                                            dsurf%of_r)
                    !
                    CALL device_delete_array(SIZE(hess%of_r), hess%of_r)
                    ! only read here, to compute dsurf
                    !
                    CALL dsurf%device_copyout()
                    !
                END IF
                !
                IF (ng) CALL device_copyout_array(SIZE(grad%of_r), grad%of_r)
                !
                CALL fill%device_copyout()
                !
                CALL dfill%device_copyout()
                !
                CALL loc%device_delete()
                !
                CALL probe%device_delete()
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected derivatives method", 1)
                !
            END SELECT
            !
            !----------------------------------------------------------------------------
            ! Final updates
            !
            this%volume = scal%integrate()
            !
            IF (ng) THEN
                !
                CALL grad%update_modulus()
                !
                this%surface = grad%modulus%integrate()
            END IF
            !
            CALL fillfrac%destroy()
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE solvent_aware_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE compute_boundary_derivatives_fft(this, density, hessian, on_device)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_density), INTENT(IN) :: density
        LOGICAL, OPTIONAL, INTENT(IN) :: on_device
        ! the density, the fields of the boundary and the hessian are on the device
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        TYPE(environ_hessian), INTENT(INOUT) :: hessian
        !
        CHARACTER(LEN=80) :: routine = 'compute_boundary_derivatives_fft'
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (derivatives => this%cores%derivatives, &
                   grad => this%gradient, &
                   lapl => this%laplacian, &
                   dsurf => this%dsurface)
            !
            !----------------------------------------------------------------------------
            ! Note:
            ! - `hessian_fft` also computes the gradient
            ! - `calc_dsurface` computes the laplacian (if needed) from the hessian
            !
            IF (this%need_hessian) THEN
                !
                CALL this%calc_dsurface(density, grad, lapl, hessian, dsurf, on_device)
                !
                RETURN
                !
            END IF
            !
            IF (this%need_laplacian) CALL derivatives%laplacian(density, lapl)
            !
            IF (this%need_gradient) CALL derivatives%gradient(density, grad)
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE compute_boundary_derivatives_fft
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
    SUBROUTINE compute_convolution_deriv(this, grad, lapl, hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_density), INTENT(INOUT) :: lapl
        TYPE(environ_hessian), INTENT(INOUT) :: hess
        !
        CHARACTER(LEN=80) :: routine = 'compute_convolution_deriv'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. this%need_gradient) RETURN
        !
        ASSOCIATE (derivatives => this%cores%derivatives, &
                   probe => this%probe)
            !
            IF (this%need_gradient) THEN
                !
                CALL derivatives%convolution(probe, this%gradient, grad)
                !
                CALL sa_modulus_kernel(grad%cell%nnr, grad%cell%ir_end, grad%of_r, &
                                       grad%modulus%of_r)
                !
            END IF
            !
            IF (this%need_laplacian) &
                CALL derivatives%convolution(probe, this%laplacian, lapl)
            !
            IF (this%need_hessian) &
                CALL derivatives%convolution(probe, this%hessian, hess)
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE compute_convolution_deriv
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dsurface(this, dens, grad, lapl, hess, dsurf, on_device)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: dens
        LOGICAL, OPTIONAL, INTENT(IN) :: on_device
        ! all the fields are on the device: the trace and the surface derivative are
        ! computed there by kernels, and nothing is read or written on the host
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad
        TYPE(environ_density), INTENT(INOUT) :: lapl
        TYPE(environ_hessian), INTENT(INOUT) :: hess
        TYPE(environ_density), INTENT(INOUT) :: dsurf
        !
        LOGICAL :: ldevice
        !
        CHARACTER(LEN=80) :: routine = 'calc_dsurface'
        !
        !--------------------------------------------------------------------------------
        !
        ldevice = .FALSE.
        !
        IF (PRESENT(on_device)) ldevice = on_device
        !
        CALL this%cores%derivatives%hessian(dens, grad, hess)
        !
        IF (ldevice) THEN
            !
            IF (this%need_laplacian) &
                CALL sa_trace_kernel(dens%cell%nnr, hess%of_r, lapl%of_r)
            !
            CALL sa_dsurface_kernel(dens%cell%nnr, dens%cell%ir_end, grad%of_r, &
                                    hess%of_r, dsurf%of_r)
            !
            RETURN
            !
        END IF
        !
        IF (this%need_laplacian) lapl%of_r = hess%trace()
        !
        CALL calc_dsurface_no_pre(dens%cell, grad%of_r, hess%of_r, dsurf%of_r)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dsurface
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE invert_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%sync_host()
        !
        this%scaled%of_r = 1.D0 - this%scaled%of_r
        !
        this%volume = this%scaled%integrate()
        !
        IF (this%need_gradient) this%gradient%of_r = -this%gradient%of_r
        !
        IF (this%need_laplacian) this%laplacian%of_r = -this%laplacian%of_r
        !
        IF (this%need_hessian) THEN
            this%dsurface%of_r = -this%dsurface%of_r
            !
            IF (this%solvent_aware) this%hessian%of_r = -this%hessian%of_r
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! The fields were changed on the host: refresh their device copies, if any
        !
        CALL this%scaled%device_update_device()
        !
        IF (this%need_gradient) &
            CALL device_update_device_array(SIZE(this%gradient%of_r), this%gradient%of_r)
        !
        IF (this%need_laplacian) CALL this%laplacian%device_update_device()
        !
        IF (this%need_hessian) CALL this%dsurface%device_update_device()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE invert_boundary
    !------------------------------------------------------------------------------------
    !>
    !! Makes the host values of the fields of the boundary current. A boundary that
    !! is built on the device keeps its fields there (fields_on_device) and marks
    !! their host copies as out of date; this copies back the ones that are. Code
    !! that reads a single field on the host can call device_sync_host on that field
    !! instead. Nothing is done for a boundary that is built on the host.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sync_host_boundary(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%scaled%device_sync_host()
        !
        IF (this%need_gradient) CALL this%gradient%device_sync_host()
        !
        IF (this%need_laplacian) CALL this%laplacian%device_sync_host()
        !
        IF (this%need_hessian) CALL this%dsurface%device_sync_host()
        !
        CALL this%sync_host_extra()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sync_host_boundary
    !------------------------------------------------------------------------------------
    !>
    !! Updates the fields that the routines of the forces read on the host: the
    !! surface derivative and the fields of the extended types
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sync_host_boundary_force(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%need_hessian) CALL this%dsurface%device_sync_host()
        !
        CALL this%sync_host_extra()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sync_host_boundary_force
    !------------------------------------------------------------------------------------
    !>
    !! Fields of the extended types, for sync_host: none by default
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sync_host_boundary_extra(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sync_host_boundary_extra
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
    SUBROUTINE pre_print_environ_boundary(this, verbose, debug_verbose, unit)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_boundary), INTENT(IN) :: this
        INTEGER, OPTIONAL, INTENT(IN) :: verbose, debug_verbose, unit
        !
        INTEGER :: base_verbose, local_verbose, passed_verbose, local_unit, i
        !
        CHARACTER(LEN=80) :: routine = 'pre_print_environ_boundary'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. PRESENT(debug_verbose) .AND. io%verbosity <= 0) RETURN
        !
        CALL this%print_setup(base_verbose, local_verbose, passed_verbose, local_unit, &
                              verbose, debug_verbose, unit)
        !
        !--------------------------------------------------------------------------------
        !
        IF (local_verbose >= 1) THEN
            !
            IF (io%lnode) THEN
                WRITE (local_unit, 1100)
                WRITE (local_unit, 1101) this%label, this%mode
            END IF
            !
            IF (io%lnode) THEN
                WRITE (local_unit, 1102) this%volume
                !
                IF (this%need_gradient) WRITE (local_unit, 1103) this%surface
                !
            END IF
            !
            IF (local_verbose >= 4) &
                CALL this%scaled%printout(passed_verbose, debug_verbose, local_unit)
            !
            IF (this%solvent_aware) THEN
                !
                IF (io%lnode) &
                    WRITE (local_unit, 1104) &
                    this%filling_threshold, this%filling_spread, &
                    this%solvent_probe%width, this%solvent_probe%spread
                !
                IF (local_verbose >= 4) THEN
                    !
                    CALL this%local%printout(passed_verbose, debug_verbose, local_unit)
                    !
                    CALL this%filling%printout(passed_verbose, debug_verbose, local_unit)
                    !
                END IF
                !
                IF (local_verbose >= 5) THEN
                    !
                    CALL this%dfilling%printout(passed_verbose, debug_verbose, &
                                                local_unit)
                    !
                    CALL this%probe%printout(passed_verbose, debug_verbose, local_unit)
                    !
                END IF
                !
            END IF
            !
            IF (local_verbose >= 5) THEN
                !
                IF (this%need_gradient) &
                    CALL this%gradient%printout(passed_verbose, debug_verbose, &
                                                local_unit)
                !
                IF (this%need_laplacian) &
                    CALL this%laplacian%printout(passed_verbose, debug_verbose, &
                                                 local_unit)
                !
                IF (this%need_hessian) &
                    CALL this%dsurface%printout(passed_verbose, debug_verbose, &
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
1100    FORMAT(/, 4('%'), " BOUNDARY ", 66('%'))
        !
1101    FORMAT(/, " boundary label             = ", A20, /, &
                " boundary mode              = ", A20)
        !
1102    FORMAT(/, " volume of the QM region    = ", F14.7)
        !
1103    FORMAT(/, " surface of the QM region   = ", F14.7)
        !
1104    FORMAT(/, " using solvent-aware boundary:", /, &
                " filling threshold          = ", F14.7, /, &
                " filling spread             = ", F14.7, /, &
                " solvent radius x rad scale = ", F14.7, /, &
                " spread of solvent probe    = ", F14.7)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE pre_print_environ_boundary
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE print_setup(base_verbose, local_verbose, passed_verbose, local_unit, &
                           verbose, debug_verbose, unit)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, OPTIONAL, INTENT(IN) :: verbose, debug_verbose, unit
        !
        INTEGER, INTENT(OUT) :: base_verbose, local_verbose, passed_verbose, local_unit
        !
        CHARACTER(LEN=80) :: routine = 'print_setup'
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
        END IF
        !
        IF (PRESENT(unit)) THEN
            local_unit = unit
        ELSE
            local_unit = io%debug_unit
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE print_setup
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                        KERNELS OF THE SOLVENT-AWARE BOUNDARY
    !
    ! Plain-array kernels for the derivatives of the solvent-aware interface
    ! s = loc + (1 - loc) * fill, with fill a function of the convolution of loc with
    ! the probe: each derivative of the local interface is updated in one pass with
    ! the derivatives of that convolution (gradloc, laplloc, hessloc). They are
    ! offloaded with OpenACC: solvent_aware_boundary places the fields on the device
    ! for its duration; if they are not there, each kernel copies what it needs.
    ! Without OpenACC they are ordinary loops.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Filling function and its derivative from the filled fraction, on the first
    !! ir_end points (the points owned by this process); zero on the others
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_fill_kernel(n, ir_end, thr, spr, fillfrac, fill, dfill)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        REAL(DP), INTENT(IN) :: thr, spr
        REAL(DP), INTENT(IN) :: fillfrac(n)
        !
        REAL(DP), INTENT(OUT) :: fill(n), dfill(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(fillfrac) copyout(fill, dfill)
        DO k = 1, n
            !
            IF (k <= ir_end) THEN
                fill(k) = 1.D0 - sfunct2(fillfrac(k), thr, spr)
                dfill(k) = -dsfunct2(fillfrac(k), thr, spr)
            ELSE
                fill(k) = 0.D0
                dfill(k) = 0.D0
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_fill_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Second derivative of the filling function, as sa_fill_kernel
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_d2fill_kernel(n, ir_end, thr, spr, fillfrac, d2fill)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        REAL(DP), INTENT(IN) :: thr, spr
        REAL(DP), INTENT(IN) :: fillfrac(n)
        !
        REAL(DP), INTENT(OUT) :: d2fill(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(fillfrac) copyout(d2fill)
        DO k = 1, n
            !
            IF (k <= ir_end) THEN
                d2fill(k) = -d2sfunct2(fillfrac(k), thr, spr)
            ELSE
                d2fill(k) = 0.D0
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_d2fill_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Solvent-aware interface, scal = loc + (1 - loc) * fill
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_interface_kernel(n, loc, fill, scal)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: loc(n), fill(n)
        !
        REAL(DP), INTENT(OUT) :: scal(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(loc, fill) copyout(scal)
        DO k = 1, n
            scal(k) = loc(k) + (1.D0 - loc(k)) * fill(k)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_interface_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Modulus of a gradient on the first ir_end points, as update_modulus of
    !! environ_gradient; zero on the others
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_modulus_kernel(n, ir_end, grad, modulus)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        REAL(DP), INTENT(IN) :: grad(3, n)
        !
        REAL(DP), INTENT(OUT) :: modulus(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(grad) copyout(modulus)
        DO k = 1, n
            !
            IF (k <= ir_end) THEN
                modulus(k) = SQRT(grad(1, k)**2 + grad(2, k)**2 + grad(3, k)**2)
            ELSE
                modulus(k) = 0.D0
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_modulus_kernel
    !------------------------------------------------------------------------------------
    !>
    !! c = a
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_copy_kernel(n, a, c)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: a(n)
        !
        REAL(DP), INTENT(OUT) :: c(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(a) copyout(c)
        DO k = 1, n
            c(k) = a(k)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_copy_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Laplacian as the trace of the hessian, as environ_hessian%trace
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_trace_kernel(n, hess, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: hess(3, 3, n)
        !
        REAL(DP), INTENT(OUT) :: lapl(n)
        !
        INTEGER :: k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(hess) copyout(lapl)
        DO k = 1, n
            lapl(k) = hess(1, 1, k) + hess(2, 2, k) + hess(3, 3, k)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_trace_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Derivative of the surface from the gradient and the hessian of the interface,
    !! on the first ir_end points: the operations of calc_dsurface_no_pre in the same
    !! order. The other points of dsurf are left as they are.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_dsurface_kernel(n, ir_end, grad, hess, dsurf)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        REAL(DP), INTENT(IN) :: grad(3, n), hess(3, 3, n)
        !
        REAL(DP), INTENT(INOUT) :: dsurf(n)
        !
        REAL(DP), PARAMETER :: toldsurface = 1.D-50
        !
        INTEGER :: i, j, k
        REAL(DP) :: gmod, d
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copyin(grad, hess) copy(dsurf) private(gmod, d, j, k)
        DO i = 1, ir_end
            d = 0.D0
            gmod = grad(1, i)**2 + grad(2, i)**2 + grad(3, i)**2
            !
            IF (gmod >= toldsurface) THEN
                !
                !$acc loop seq
                DO j = 1, 3
                    !
                    !$acc loop seq
                    DO k = 1, 3
                        !
                        IF (j /= k) &
                            d = d + grad(j, i) * grad(k, i) * hess(j, k, i) - &
                                grad(j, i) * grad(j, i) * hess(k, k, i)
                        !
                    END DO
                    !
                END DO
                !
                d = d / gmod / SQRT(gmod)
            END IF
            !
            dsurf(i) = d
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_dsurface_kernel
    !------------------------------------------------------------------------------------
    !>
    !! hess(i,j) = hess(i,j) * (1 - fill) - dfill * (grad(i) gradloc(j) + grad(j)
    !! gradloc(i)) + (1 - loc) * (d2fill gradloc(i) gradloc(j) + dfill hessloc(i,j)),
    !! with grad the gradient of the local interface
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_hessian_kernel(n, fill, dfill, d2fill, loc, grad, gradloc, hessloc, &
                                 hess)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: fill(n), dfill(n), d2fill(n), loc(n)
        REAL(DP), INTENT(IN) :: grad(3, n), gradloc(3, n), hessloc(3, 3, n)
        !
        REAL(DP), INTENT(INOUT) :: hess(3, 3, n)
        !
        INTEGER :: i, j, k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop collapse(3) &
        !$acc & copyin(fill, dfill, d2fill, loc, grad, gradloc, hessloc) copy(hess)
        DO k = 1, n
            !
            DO i = 1, 3
                !
                DO j = 1, 3
                    !
                    hess(i, j, k) = &
                        hess(i, j, k) * (1.D0 - fill(k)) - &
                        dfill(k) * &
                        (grad(i, k) * gradloc(j, k) + &
                         grad(j, k) * gradloc(i, k)) + &
                        (1.D0 - loc(k)) * &
                        (d2fill(k) * gradloc(i, k) * gradloc(j, k) + &
                         dfill(k) * hessloc(i, j, k))
                    !
                END DO
                !
            END DO
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_hessian_kernel
    !------------------------------------------------------------------------------------
    !>
    !! lapl = lapl * (1 - fill) - 2 (grad . gradloc) dfill + (1 - loc) * (d2fill
    !! |gradloc|**2 + dfill laplloc); the scalar product is only defined on the first
    !! ir_end points (the points owned by this process) and is zero on the others
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_laplacian_kernel(n, ir_end, fill, dfill, d2fill, loc, grad, gradloc, &
                                   gradlocmod, laplloc, lapl)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n, ir_end
        REAL(DP), INTENT(IN) :: fill(n), dfill(n), d2fill(n), loc(n)
        REAL(DP), INTENT(IN) :: grad(3, n), gradloc(3, n), gradlocmod(n), laplloc(n)
        !
        REAL(DP), INTENT(INOUT) :: lapl(n)
        !
        INTEGER :: k
        REAL(DP) :: dot
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop private(dot) &
        !$acc & copyin(fill, dfill, d2fill, loc, grad, gradloc, gradlocmod, laplloc) &
        !$acc & copy(lapl)
        DO k = 1, n
            !
            IF (k <= ir_end) THEN
                !
                dot = grad(1, k) * gradloc(1, k) + grad(2, k) * gradloc(2, k) + &
                      grad(3, k) * gradloc(3, k)
                !
            ELSE
                dot = 0.D0
            END IF
            !
            lapl(k) = &
                lapl(k) * (1.D0 - fill(k)) - &
                2.D0 * dot * dfill(k) + &
                (1.D0 - loc(k)) * (d2fill(k) * gradlocmod(k)**2 + &
                                   dfill(k) * laplloc(k))
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_laplacian_kernel
    !------------------------------------------------------------------------------------
    !>
    !! grad = grad * (1 - fill) + gradloc * (1 - loc) * dfill
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE sa_gradient_kernel(n, fill, dfill, loc, gradloc, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        REAL(DP), INTENT(IN) :: fill(n), dfill(n), loc(n), gradloc(3, n)
        !
        REAL(DP), INTENT(INOUT) :: grad(3, n)
        !
        INTEGER :: i, k
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop collapse(2) copyin(fill, dfill, loc, gradloc) copy(grad)
        DO k = 1, n
            !
            DO i = 1, 3
                !
                grad(i, k) = &
                    grad(i, k) * (1.D0 - fill(k)) + &
                    gradloc(i, k) * (1.D0 - loc(k)) * dfill(k)
                !
            END DO
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE sa_gradient_kernel
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_boundary
!----------------------------------------------------------------------------------------
