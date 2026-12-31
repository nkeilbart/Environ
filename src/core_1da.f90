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
!          Quinn Campbell     (Sandia National Laboratories)
!          Ismaila Dabo       (DMSE, Penn State)
!          Edan Bainglass     (Department of Physics, UNT)
!
!----------------------------------------------------------------------------------------
!>
!!
!----------------------------------------------------------------------------------------
MODULE class_core_1da
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    USE env_mp, ONLY: env_mp_sum, env_mp_max
    !
    USE environ_param, ONLY: DP, e2, K_BOLTZMANN_RY, pi, tpi, fpi, madelung
    !
    USE class_cell
    USE class_density
    USE class_gradient
    USE class_functions
    !
    USE class_core
    !
    USE class_electrolyte_base
    USE class_semiconductor_base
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
    TYPE, EXTENDS(environ_core), PUBLIC :: core_1da
        !--------------------------------------------------------------------------------
        !
        INTEGER :: nnr = 0
        INTEGER :: dim = 0
        INTEGER :: pdim = 0
        INTEGER :: axis = 0
        !
        REAL(DP) :: size = 0.D0
        REAL(DP) :: origin(3) = 0.D0 ! set later to system center of mass
        !
        REAL(DP), ALLOCATABLE :: x(:, :)
        LOGICAL :: x_on_device = .FALSE. ! x has a copy on the accelerator
        !
        !--------------------------------------------------------------------------------
        ! Reduced arrays for optimization
        !
        INTEGER, ALLOCATABLE :: ir(:) ! indices of points of interest
        REAL(DP), ALLOCATABLE :: r(:, :) ! displacements w.r.t. origin
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: create => create_core_1da
        PROCEDURE :: init => init_core_1da
        PROCEDURE :: update_cell => update_core_1da_cell
        PROCEDURE :: update_origin => update_core_1da_origin
        PROCEDURE :: destroy => destroy_core_1da
        !
        PROCEDURE :: calc_vperiodic => calc_1da_vperiodic
        PROCEDURE :: calc_vperiodic_moments => calc_1da_vperiodic_moments
        PROCEDURE :: calc_vperiodic_add => calc_1da_vperiodic_add
        PROCEDURE :: calc_grad_vperiodic => calc_1da_grad_vperiodic
        PROCEDURE :: calc_fperiodic => calc_1da_fperiodic
        !
        PROCEDURE :: calc_vgcs => calc_1da_vgcs
        PROCEDURE :: calc_vgcs_add => calc_1da_vgcs_add
        PROCEDURE :: calc_grad_vgcs => calc_1da_grad_vgcs
        !
        PROCEDURE :: calc_vms => calc_1da_vms
        PROCEDURE :: calc_vms_add => calc_1da_vms_add
        PROCEDURE :: calc_grad_vms => calc_1da_grad_vms
        !
        PROCEDURE :: calc_vms_gcs => calc_1da_vms_gcs
        PROCEDURE :: calc_vms_gcs_add => calc_1da_vms_gcs_add
        PROCEDURE :: calc_grad_vms_gcs => calc_1da_grad_vms_gcs

        !--------------------------------------------------------------------------------
    END TYPE core_1da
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
    SUBROUTINE create_core_1da(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'create_core_1da'
        !
        !--------------------------------------------------------------------------------
        !
        IF (ASSOCIATED(this%cell)) CALL io%create_error(routine)
        !
        IF (ALLOCATED(this%x)) CALL io%create_error(routine)
        !
        IF (ALLOCATED(this%ir)) CALL io%create_error(routine)
        !
        IF (ALLOCATED(this%r)) CALL io%create_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        this%core_type = '1d-analytic'
        this%nnr = 0
        this%dim = 0
        this%pdim = 0
        this%axis = 0
        this%size = 0.D0
        this%origin = 0.D0
        !
        NULLIFY (this%cell)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE create_core_1da
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE init_core_1da(this, dim, axis, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: dim, axis
        TYPE(environ_cell), TARGET, INTENT(IN) :: cell
        !
        CLASS(core_1da), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'init_core_1da'
        !
        !--------------------------------------------------------------------------------
        !
        CALL this%create()
        !
        IF (dim == 3 .OR. dim < 0) &
            CALL io%error(routine, &
                          "Wrong dimensions for analytic one dimensional core", 1)
        !
        this%dim = dim
        this%pdim = 3 - dim
        !
        IF ((dim == 1 .OR. dim == 2) .AND. (axis > 3 .OR. axis < 1)) &
            CALL io%error(routine, &
                          "Wrong choice of axis for analytic one dimensional core", 1)
        !
        this%axis = axis
        this%nnr = cell%nnr
        this%cell => cell
        ALLOCATE (this%x(this%pdim, this%nnr))
        !
        this%x = 0.D0
        ! the points that are not physical, or not owned by the process, are never
        ! set: zero, so that sums over all the points can skip the test
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE init_core_1da
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_core_1da_cell(this, cell)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        TYPE(environ_cell), TARGET, INTENT(IN) :: cell
        !
        CLASS(core_1da), INTENT(INOUT) :: this
        !
        !--------------------------------------------------------------------------------
        !
        this%cell => cell
        !
        IF (this%dim == 0) THEN
            this%size = cell%omega
        ELSE IF (this%dim == 1) THEN
            this%size = cell%omega / cell%at(this%axis, this%axis)
        ELSE IF (this%dim == 2) THEN
            this%size = cell%at(this%axis, this%axis)
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_core_1da_cell
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE update_core_1da_origin(this, origin)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        REAL(DP), INTENT(IN) :: origin(3)
        !
        CLASS(core_1da), INTENT(INOUT) :: this
        !
        LOGICAL :: physical
        INTEGER :: i, count
        REAL(DP) :: r(3), r2
        !
        INTEGER, ALLOCATABLE :: ir(:)
        REAL(DP), ALLOCATABLE :: disps(:, :)
        !
        CHARACTER(LEN=80) :: routine = 'update_core_1da_origin'
        !
        !--------------------------------------------------------------------------------
        !
        this%origin = origin
        !
        ALLOCATE (ir(this%cell%ir_end))
        ALLOCATE (disps(3, this%cell%ir_end))
        ir = 0
        disps = 0.D0
        count = 0
        !
        ASSOCIATE (cell => this%cell, &
                   dim => this%dim)
            !
            IF (dim == 0) THEN
                !
                DO i = 1, cell%ir_end
                    !
                    CALL cell%get_min_distance(i, 0, 0, origin, r, r2, physical)
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    count = count + 1
                    ir(count) = i
                    disps(:, count) = r
                    !
                    this%x(:, i) = r
                END DO
                !
            ELSE IF (dim == 1) THEN
                CALL io%error(routine, "Option not yet implemented", 1)
            ELSE IF (dim == 2) THEN
                !
                DO i = 1, cell%ir_end
                    !
                    CALL cell%get_min_distance(i, 0, 0, origin, r, r2, physical)
                    !
                    IF (.NOT. physical) CYCLE
                    !
                    count = count + 1
                    ir(count) = i
                    disps(:, count) = r
                    !
                    this%x(1, i) = r(this%axis)
                END DO
                !
            END IF
            !
        END ASSOCIATE
        !
        IF (.NOT. ALLOCATED(this%ir)) ALLOCATE (this%ir(count - 2))
        !
        IF (.NOT. ALLOCATED(this%r)) ALLOCATE (this%r(3, count - 2))
        !
        this%ir = ir(:count)
        this%r = disps(:, :count)
        !
        !--------------------------------------------------------------------------------
        ! Keep a copy of the displacements on the device for the kernels of the
        ! corrections (nothing is done without OpenACC)
        !
        IF (this%x_on_device) CALL device_delete_array(SIZE(this%x), this%x)
        !
        CALL device_enter_array(SIZE(this%x), this%x, .TRUE.)
        !
        this%x_on_device = .TRUE.
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE update_core_1da_origin
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE destroy_core_1da(this)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(INOUT) :: this
        !
        CHARACTER(LEN=80) :: routine = 'destroy_core_1da'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(this%cell)) RETURN
        !
        IF (.NOT. ALLOCATED(this%x)) CALL io%destroy_error(routine)
        !
        !--------------------------------------------------------------------------------
        !
        IF (this%x_on_device) CALL device_delete_array(SIZE(this%x), this%x)
        !
        this%x_on_device = .FALSE.
        !
        DEALLOCATE (this%x)
        !
        IF (ALLOCATED(this%ir)) DEALLOCATE (this%ir)
        !
        IF (ALLOCATED(this%r)) DEALLOCATE (this%r)
        !
        NULLIFY (this%cell)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE destroy_core_1da
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                                 CORRECTION METHODS
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! Adds the parabolic correction of the potential of the charges to v
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vperiodic(this, charges, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vperiodic'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
        !
        CALL this%calc_vperiodic_add(charge, dipole, quadrupole, v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vperiodic
    !------------------------------------------------------------------------------------
    !>
    !! Multipoles of the charges with respect to the origin of the correction: the
    !! only quantities that the parabolic correction needs from the charges. They
    !! are returned separately from the correction itself (calc_vperiodic_add) so
    !! that a potential can be computed in place of its charges and corrected
    !! afterwards.
    !!
    !! With OpenACC the sums run on the device, on the charges that are found there
    !! and on the displacements stored in x. For a slab (dim = 2) x only holds the
    !! component along the axis, so only that component of the dipole and of the
    !! quadrupole is computed, the only one that the correction uses; the others are
    !! returned as zero.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vperiodic_moments(this, charges, charge, dipole, quadrupole)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        !
        REAL(DP), INTENT(OUT) :: charge, dipole(3), quadrupole(3)
        !
#if defined(_OPENACC)
        REAL(DP) :: sums(7)
#endif
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vperiodic_moments'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(charges%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of charges and solver", 1)
        !
#if defined(_OPENACC)
        ASSOCIATE (cell => this%cell)
            !
            CALL parabolic_moments_kernel(cell%nnr, cell%ir_end, this%pdim, this%dim, &
                                          this%axis, this%x, charges%of_r, sums)
            !
            CALL env_mp_sum(sums, cell%dfft%comm)
            !
            charge = sums(1) * cell%domega
            dipole = sums(2:4) * cell%domega
            quadrupole = sums(5:7) * cell%domega
            !
        END ASSOCIATE
#else
        CALL charges%multipoles(this%origin, charge, dipole, quadrupole, this%ir, this%r)
#endif
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vperiodic_moments
    !------------------------------------------------------------------------------------
    !>
    !! Adds to v the parabolic correction of the potential of charges with the given
    !! multipoles (calc_vperiodic_moments)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vperiodic_add(this, charge, dipole, quadrupole, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        REAL(DP), INTENT(IN) :: charge, dipole(3), quadrupole(3)
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        REAL(DP) :: fact, const, coef
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vperiodic'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (this%dim == 0 .AND. .NOT. v%cell%cubic) &
            CALL io%error(routine, &
                          "Parabolic correction in 0D is only for cubic cells", 1)
        !
        ASSOCIATE (cell => v%cell, &
                   omega => v%cell%omega, &
                   slab_axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Compute quadratic PBC correction
            !
            fact = e2 * tpi / omega
            !
            SELECT CASE (this%dim)
                !
            CASE (0)
                !
                const = madelung(1) * charge * e2 / omega**(1 / 3.D0) - &
                        fact * SUM(quadrupole) / 3.D0
                !
                coef = fact / 3.D0
                !
            CASE (1)
                CALL io%error(routine, "Option not yet implemented", 1)
                !
            CASE (2)
                !
                const = -pi / 3.D0 * charge / this%size * e2 - &
                        fact * quadrupole(slab_axis)
                !
                coef = fact
                !
            CASE (3)
                const = 0.D0
                coef = 0.D0
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected system dimensions", 1)
                !
            END SELECT
            !
            IF (this%dim == 0 .OR. this%dim == 2) &
                CALL parabolic_potential_kernel(cell%nnr, this%pdim, this%dim, this%x, &
                                                coef, const, charge, dipole(1), &
                                                dipole(2), dipole(3), &
                                                dipole(slab_axis), v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vperiodic_add
    !------------------------------------------------------------------------------------
    !>
    !! Note that in this subroutine the ionic density is implicit (and thus
    !! spread gaussians). Since the gradient of the corrective potential does
    !! not depend on the quadrupole moment of rhotot, it should be independent
    !! on the shape of the ionic density
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_grad_vperiodic(this, charges, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_v
        !
        REAL(DP) :: fact
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_grad_vperiodic'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of gradient and charges", 1)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of gradient and solver", 1)
        !
        ASSOCIATE (cell => grad_v%cell, &
                   slab_axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Compute multipoles of the system with respect to the chosen origin
            !
            CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
            !
            !----------------------------------------------------------------------------
            ! Add the gradient of the periodic images correction to the total
            ! gradient of the potential
            !
            fact = e2 * fpi / cell%omega
            !
            SELECT CASE (this%dim)
                !
            CASE (0, 2)
                !
                CALL parabolic_gradient_kernel(cell%nnr, this%pdim, this%dim, &
                                               slab_axis, this%x, fact, charge, &
                                               dipole(1), dipole(2), dipole(3), &
                                               dipole(slab_axis), grad_v%of_r)
                !
            CASE (1)
                CALL io%error(routine, "Option not yet implemented", 1)
                !
            CASE (3)
                !
            CASE DEFAULT
                CALL io%error(routine, "Unexpected system dimensions", 1)
                !
            END SELECT
            !
        END ASSOCIATE
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_grad_vperiodic
    !------------------------------------------------------------------------------------
    !>
    !! Computes the contribution to the atomic forces
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_fperiodic(this, nat, ions, auxiliary, force)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        INTEGER, INTENT(IN) :: nat
        TYPE(environ_functions), INTENT(IN) :: ions
        TYPE(environ_density), INTENT(IN) :: auxiliary
        !
        REAL(DP), INTENT(INOUT) :: force(3, nat)
        !
        INTEGER :: i
        !
        REAL(DP) :: fact
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        REAL(DP) :: ftmp(3, nat)
        !
        TYPE(environ_density) :: local
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_fperiodic'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        !--------------------------------------------------------------------------------
        !
        IF (nat /= ions%number) &
            CALL io%error(routine, &
                          "Mismatch between input and stored number of ions", 1)
        !
        IF (.NOT. ASSOCIATED(auxiliary%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of charges and solver", 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (slab_axis => this%axis, &
                   origin => this%origin)
            !
            !----------------------------------------------------------------------------
            ! Initialize local densities
            !
            CALL local%init(auxiliary%cell)
            !
            local%of_r = auxiliary%of_r
            !
            !----------------------------------------------------------------------------
            ! Compute multipoles of the system with respect to the chosen origin
            !
            CALL local%multipoles(origin, charge, dipole, quadrupole, this%ir, this%r)
            !
            !----------------------------------------------------------------------------
            ! Interatomic forces, quadrupole is not needed, thus the same
            ! expression holds for point-like and gaussian nuclei
            !
            fact = e2 * fpi / auxiliary%cell%omega
            ftmp = 0.D0
            !
            DO i = 1, nat
                !
                ASSOCIATE (pos => ions%array(i)%pos - origin, &
                           Z => ions%array(i)%volume)
                    !
                    SELECT CASE (this%dim)
                        !
                    CASE (0)
                        ftmp(:, i) = (charge * pos - dipole) / 3.D0
                        !
                    CASE (1)
                        CALL io%error(routine, "Option not yet implemented", 1)
                        !
                    CASE (2)
                        ftmp(slab_axis, i) = charge * pos(slab_axis) - dipole(slab_axis)
                        !
                    CASE (3)
                        ftmp = 0.D0
                        !
                    CASE DEFAULT
                        CALL io%error(routine, "Unexpected system dimensions", 1)
                        !
                    END SELECT
                    !
                    ftmp(:, i) = ftmp(:, i) * fact * Z
                    !
                END ASSOCIATE
                !
            END DO
            !
            force = force + ftmp
            !
            !----------------------------------------------------------------------------
            ! Clean up local densities
            !
            CALL local%destroy()
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_fperiodic
    !------------------------------------------------------------------------------------
    !>
    !! Function that calculates the Gouy-Chapman correction and adds it to the potential
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vgcs(this, electrolyte, charges, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vgcs'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
        !
        CALL this%calc_vgcs_add(electrolyte, charge, dipole, quadrupole, v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vgcs
    !------------------------------------------------------------------------------------
    !>
    !! Adds to v, the potential of charges with the given multipoles
    !! (calc_vperiodic_moments), the Gouy-Chapman-Stern correction: the parabolic
    !! correction, shifted so that the potential matches the analytic solution at
    !! the boundary with the electrolyte, and the analytic solution in place of the
    !! potential beyond that boundary. The correction depends on v itself, which is
    !! read and updated where it is, on the device when it is there.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vgcs_add(this, electrolyte, charge, dipole, quadrupole, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        REAL(DP), INTENT(IN) :: charge, dipole(3), quadrupole(3)
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        INTEGER :: icount
        REAL(DP) :: kbt, invkbt
        REAL(DP) :: ez, fact, pfact, vstern, const, constl, constr
        REAL(DP) :: dv, vbound
        REAL(DP) :: arg, asinh, coth
        REAL(DP) :: f1, f2
        REAL(DP) :: area
        REAL(DP) :: lin_k, lin_e, lin_c
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vgcs'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (electrolyte%ntyp /= 2) &
            CALL io%error(routine, &
                          "Unexpected number of counterionic species, different from two", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        ASSOCIATE (comm => v%cell%dfft%comm, &
                   nnr => v%cell%nnr, &
                   omega => v%cell%omega, &
                   slab_axis => this%axis, &
                   axis_length => this%size, &
                   cion => electrolyte%ioncctype(1)%cbulk, &
                   zion => ABS(electrolyte%ioncctype(1)%z), &
                   permittivity => electrolyte%permittivity, &
                   xstern => electrolyte%distance)
            !
            !----------------------------------------------------------------------------
            ! Set Boltzmann factors
            !
            kbt = electrolyte%temperature * K_BOLTZMANN_RY
            invkbt = 1.D0 / kbt
            !
            area = omega / axis_length
            !
            !----------------------------------------------------------------------------
            ! Constants of the parabolic correction, which is applied first
            !
            pfact = e2 * tpi / omega
            const = -pi / 3.D0 * charge / axis_length * e2 - pfact * quadrupole(slab_axis)
            !
            !----------------------------------------------------------------------------
            ! Compute the physical properties of the interface
            !
            ez = -tpi * e2 * charge / area
            !
            ! the input charge density includes explicit and polarization charges, so
            ! tot_charge already accounts for the dielectric screening. permittivity
            ! needs not to be included
            fact = -e2 * SQRT(8.D0 * fpi * cion * kbt / e2 / permittivity)
            arg = ez / fact
            asinh = LOG(arg + SQRT(arg**2 + 1))
            vstern = 2.D0 * kbt / zion * asinh
            dv = 2.D0 * fpi * dipole(slab_axis) / area
            !
            !----------------------------------------------------------------------------
            ! Compute left/right conditions for GCS potential
            !
            arg = (vstern - dv * 0.5D0) * 0.25D0 * invkbt * zion
            coth = (EXP(2.D0 * arg) + 1.D0) / (EXP(2.D0 * arg) - 1.D0)
            constl = coth * EXP(zion * fact * invkbt * 0.5D0 * xstern)
            arg = (vstern + dv * 0.5D0) * 0.25D0 * invkbt * zion
            coth = (EXP(2.D0 * arg) + 1.D0) / (EXP(2.D0 * arg) - 1.D0)
            constr = coth * EXP(zion * fact * invkbt * 0.5D0 * xstern)
            !
            !----------------------------------------------------------------------------
            ! Compute linearized quantities
            ! note that this is simplified due to same c_ion
            !
            lin_k = SQRT(electrolyte%k2)
            lin_e = SQRT(permittivity)
            lin_c = -1.D0 * ez * lin_e / lin_k * EXP(lin_k * xstern / lin_e)
            !
            IF (electrolyte%linearized) &
                vstern = lin_c * EXP(-1.D0 * lin_k * xstern / lin_e)
            !
            !----------------------------------------------------------------------------
            ! Compute value of the reference potential at the boundary with electrolyte
            !
            CALL gcs_boundary_kernel(nnr, v%cell%ir_end, this%pdim, this%x, pfact, &
                                     const, charge, &
                                     dipole(slab_axis), ez, xstern, v%of_r, vbound, &
                                     icount)
            !
            CALL env_mp_sum(icount, comm)
            !
            CALL env_mp_sum(vbound, comm)
            !
            vbound = vbound / DBLE(icount)
            !
            !----------------------------------------------------------------------------
            ! Compute some constants needed for the calculation
            !
            f1 = -fact * zion * invkbt * 0.5D0
            f2 = 4.D0 * kbt / zion
            !
            !----------------------------------------------------------------------------
            ! Add the shifted parabolic correction, and the analytic potential in place
            ! of the source potential beyond the boundary
            !
            CALL gcs_potential_kernel(nnr, this%pdim, this%x, electrolyte%linearized, &
                                      pfact, const, charge, dipole(slab_axis), vbound, &
                                      vstern, xstern, lin_c, lin_k, lin_e, constl, &
                                      constr, f1, f2, v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vgcs_add
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_grad_vgcs(this, electrolyte, charges, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_v
        !
        REAL(DP) :: kbt, invkbt
        REAL(DP) :: ez, fact, pfact, vstern, constl, constr
        REAL(DP) :: dv
        REAL(DP) :: arg, asinh, coth
        REAL(DP) :: lin_k, lin_e, lin_c
        REAL(DP) :: f1, f2
        REAL(DP) :: area
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_grad_vgcs'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (electrolyte%ntyp /= 2) &
            CALL io%error(routine, &
                          "Unexpected number of counterionic species, different from two", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        ASSOCIATE (nnr => grad_v%cell%nnr, &
                   omega => grad_v%cell%omega, &
                   slab_axis => this%axis, &
                   cion => electrolyte%ioncctype(1)%cbulk, &
                   zion => ABS(electrolyte%ioncctype(1)%z), &
                   permittivity => electrolyte%permittivity, &
                   xstern => electrolyte%distance)
            !
            !----------------------------------------------------------------------------
            ! Set Boltzmann factors
            !
            kbt = electrolyte%temperature * K_BOLTZMANN_RY
            invkbt = 1.D0 / kbt
            !
            area = omega / this%size
            !
            !----------------------------------------------------------------------------
            ! Compute multipoles of the system with respect to the chosen origin
            !
            CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
            !
            !----------------------------------------------------------------------------
            ! Constant of the gradient of the parabolic correction, which is computed
            ! first
            !
            pfact = e2 * fpi / omega
            !
            !----------------------------------------------------------------------------
            ! Compute the physical properties of the interface
            !
            ez = -tpi * e2 * charge / area
            !
            ! the input charge density includes explicit and polarization charges, so
            ! tot_charge already accounts for the dielectric screening. permittivity
            ! needs not to be included
            fact = -e2 * SQRT(8.D0 * fpi * cion * kbt / e2 / permittivity)
            arg = ez / fact
            asinh = LOG(arg + SQRT(arg**2 + 1))
            vstern = 2.D0 * kbt / zion * asinh
            dv = 2.D0 * fpi * dipole(slab_axis) / area
            !
            !----------------------------------------------------------------------------
            ! Compute left/right conditions for GCS potential (same as in calc_1da_vgcs)
            !
            arg = (vstern - dv * 0.5D0) * 0.25D0 * invkbt * zion
            coth = (EXP(2.D0 * arg) + 1.D0) / (EXP(2.D0 * arg) - 1.D0)
            constl = coth * EXP(zion * fact * invkbt * 0.5D0 * xstern)
            arg = (vstern + dv * 0.5D0) * 0.25D0 * invkbt * zion
            coth = (EXP(2.D0 * arg) + 1.D0) / (EXP(2.D0 * arg) - 1.D0)
            constr = coth * EXP(zion * fact * invkbt * 0.5D0 * xstern)
            !
            !----------------------------------------------------------------------------
            ! Compute linearized quantities
            ! note that this is simplified due to same c_ion
            !
            lin_k = SQRT(electrolyte%k2)
            lin_e = SQRT(permittivity)
            lin_c = -1.D0 * ez * lin_e / lin_k * EXP(lin_k * xstern / lin_e)
            !
            !----------------------------------------------------------------------------
            ! Compute some constants needed for the calculation
            !
            IF (electrolyte%linearized) THEN
                f1 = -1.D0 * lin_k / lin_e
                f2 = 0.D0
            ELSE
                f1 = -fact * zion * invkbt * 0.5D0
                f2 = 4.D0 * kbt / zion
            END IF
            !
            !----------------------------------------------------------------------------
            ! Add the gradient of the parabolic correction and, in the region of the
            ! diffuse layer, the analytic gradient in place of the one of the source
            ! potential: the only contribution different from the parabolic correction
            !
            CALL gcs_gradient_kernel(nnr, this%pdim, slab_axis, this%x, &
                                     electrolyte%linearized, pfact, charge, &
                                     dipole(slab_axis), ez, xstern, lin_c, constl, &
                                     constr, f1, f2, grad_v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_grad_vgcs
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vms(this, semiconductor, charges, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_semiconductor_base), INTENT(IN) :: semiconductor
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vms'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
        !
        CALL this%calc_vms_add(semiconductor, charge, dipole, quadrupole, v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vms
    !------------------------------------------------------------------------------------
    !>
    !! Adds to v, the potential of charges with the given multipoles
    !! (calc_vperiodic_moments), the Mott-Schottky correction: the parabolic
    !! correction, shifted so that the potential matches the analytic solution at
    !! the boundary with the semiconductor, and the analytic solution of the
    !! depletion region in place of the linear term beyond that boundary. The
    !! correction depends on v itself, which is read and updated where it is, on the
    !! device when it is there.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vms_add(this, semiconductor, charge, dipole, quadrupole, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_semiconductor_base), INTENT(IN) :: semiconductor
        REAL(DP), INTENT(IN) :: charge, dipole(3), quadrupole(3)
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        !
        INTEGER :: icount
        REAL(DP) :: ez, fact, pfact, delta_vms
        REAL(DP) :: arg, const, depletion_length
        REAL(DP) :: area, vbound
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vms'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (v%cell%nnr /= this%nnr) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        ASSOCIATE (comm => v%cell%dfft%comm, &
                   nnr => v%cell%nnr, &
                   omega => v%cell%omega, &
                   slab_axis => this%axis, &
                   axis_length => this%size, &
                   xstern => semiconductor%sc_distance)
            !
            area = omega / axis_length
            !
            !----------------------------------------------------------------------------
            ! Constants of the parabolic correction, which is applied first
            !
            pfact = e2 * tpi / omega
            const = -pi / 3.D0 * charge / axis_length * e2 - pfact * quadrupole(slab_axis)
            !
            !----------------------------------------------------------------------------
            ! Compute the physical properties of the interface
            !
            ez = -tpi * e2 * charge / area
            fact = 1.D0 / tpi / e2 / 2.D0 / semiconductor%carrier_density
            arg = fact * (ez**2.D0)
            delta_vms = arg
            !
            !----------------------------------------------------------------------------
            ! Finds the total length of the depletion region
            !
            depletion_length = 2.D0 * fact * ez
            !
            IF (io%lnode .AND. io%verbosity > 0) THEN
                WRITE (io%debug_unit, *) "depletion length: ", depletion_length
                WRITE (io%debug_unit, *) "delta_vms: ", delta_vms
            END IF
            !
            !----------------------------------------------------------------------------
            ! Compute value of the reference potential at the boundary with the
            ! semiconductor
            !
            CALL gcs_boundary_kernel(nnr, v%cell%ir_end, this%pdim, this%x, pfact, &
                                     const, charge, &
                                     dipole(slab_axis), ez, xstern, v%of_r, vbound, &
                                     icount)
            !
            CALL env_mp_sum(icount, comm)
            !
            CALL env_mp_sum(vbound, comm)
            !
            vbound = vbound / DBLE(icount)
            !
            !----------------------------------------------------------------------------
            ! Add the shifted parabolic correction, and the analytic potential in place
            ! of the linear term beyond the boundary
            !
            CALL ms_potential_kernel(nnr, this%pdim, this%x, pfact, const, charge, &
                                     dipole(slab_axis), vbound, delta_vms, xstern, &
                                     depletion_length, fact, ez, v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vms_add
    !------------------------------------------------------------------------------------
    !>
    !! The Mott-Schottky correction only changes the gradient of the potential by the
    !! gradient of the parabolic correction
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_grad_vms(this, semiconductor, charges, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_semiconductor_base), INTENT(IN) :: semiconductor
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_v
        !
        REAL(DP) :: fact
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_grad_vms'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        IF (grad_v%cell%nnr /= this%nnr) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        ASSOCIATE (cell => grad_v%cell, &
                   slab_axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Compute multipoles of the system w.r.t the chosen origin
            !
            CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
            !
            !----------------------------------------------------------------------------
            ! Add the gradient of parabolic correction
            !
            fact = e2 * fpi / cell%omega
            !
            CALL parabolic_gradient_kernel(cell%nnr, this%pdim, this%dim, slab_axis, &
                                           this%x, fact, charge, dipole(1), dipole(2), &
                                           dipole(3), dipole(slab_axis), grad_v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_grad_vms
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vms_gcs(this, electrolyte, semiconductor, charges, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_semiconductor_base), INTENT(INOUT) :: semiconductor
        !
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vms_gcs'
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(v%cell, charges%cell)) &
            CALL io%error(routine, 'Missmatch in domains of potential and charges', 1)
        !
        CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
        !
        CALL this%calc_vms_gcs_add(electrolyte, semiconductor, charge, dipole, &
                                   quadrupole, v)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vms_gcs
    !------------------------------------------------------------------------------------
    !>
    !! Adds to v, the potential of charges with the given multipoles
    !! (calc_vperiodic_moments), the parabolic correction referred to the average of
    !! the corrected potential at the edge of the slab, where it is, on the device
    !! when it is there. The quantities of the Mott-Schottky model that the outer
    !! loop on the charge of the slab needs are then computed on the host from the
    !! corrected potential and stored in semiconductor.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_vms_gcs_add(this, electrolyte, semiconductor, charge, dipole, &
                                    quadrupole, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        REAL(DP), INTENT(IN) :: charge, dipole(3), quadrupole(3)
        !
        TYPE(environ_density), INTENT(INOUT) :: v
        TYPE(environ_semiconductor_base), INTENT(INOUT) :: semiconductor
        !
        INTEGER :: i, icount, ir, j, k, naxis, z_cut_idx, avg_window
        !
        REAL(DP) :: kbt, invkbt
        REAL(DP) :: ez_ms, fact, vms
        REAL(DP) :: arg, const, depletion_length
        REAL(DP) :: v_cut, v_edge, z_cut, z_val
        REAL(DP) :: asinh, coth, acoth
        REAL(DP) :: area
        !
        REAL(DP), DIMENSION(:), ALLOCATABLE :: current_pot, subtracted_pot, avgd_pot
        REAL(DP), DIMENSION(:), ALLOCATABLE :: flatband_pot
        !
        LOGICAL :: physical
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_vms_gcs'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        !--------------------------------------------------------------------------------
        !
        IF (.NOT. ASSOCIATED(v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (electrolyte%ntyp /= 2) &
            CALL io%error(routine, &
                          "Unexpected number of counterionic species, different from two", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        !--------------------------------------------------------------------------------
        !
        ASSOCIATE (comm => v%cell%dfft%comm, &
                   nnr => v%cell%nnr, &
                   omega => v%cell%omega, &
                   slab_axis => this%axis, &
                   axis_length => this%size, &
                   permittivity_ms => semiconductor%permittivity, &
                   carrier_density => semiconductor%carrier_density, &
                   electrode_charge => semiconductor%electrode_charge, &
                   xstern_ms => semiconductor%sc_distance, &
                   slab_charge => semiconductor%slab_charge)
            !
            !----------------------------------------------------------------------------
            ! Set Boltzmann factors
            !
            kbt = semiconductor%temperature * k_boltzmann_ry
            invkbt = 1.D0 / kbt
            !
            !----------------------------------------------------------------------------
            !
            area = omega / axis_length
            semiconductor%surf_area_per_sq_cm = area * 2.8002D-17
            ! value of 1 square bohr in cm^2
            !
            !----------------------------------------------------------------------------
            ! First apply parabolic correction
            !
            fact = e2 * tpi / omega
            const = -pi / 3.D0 * charge / axis_length * e2 - fact * quadrupole(slab_axis)
            !
            !----------------------------------------------------------------------------
            ! Find the edge of the slab, and the average of the corrected potential on it
            !
            CALL msgcs_edge_kernel(nnr, v%cell%ir_end, this%pdim, this%x, fact, const, &
                                   charge, dipole(slab_axis), v%of_r, comm, v_edge, &
                                   icount)
            !
            CALL env_mp_sum(icount, comm)
            !
            CALL env_mp_sum(v_edge, comm)
            !
            v_edge = v_edge / DBLE(icount)
            !
            !----------------------------------------------------------------------------
            ! Save in periodic changes to potential
            !
            CALL msgcs_potential_kernel(nnr, this%pdim, this%x, fact, const, charge, &
                                        dipole(slab_axis), v_edge, v%of_r)
            !
            !----------------------------------------------------------------------------
            ! The rest works on the host with the corrected potential
            !
            CALL v%device_update_host()
            !
            !----------------------------------------------------------------------------
            ! Compute physical properties - MS system
            !
            naxis = v%cell%nr(3)
            !
            avg_window = INT(semiconductor%sc_spread / 2.0 / v%cell%at(3, 3) * naxis)
            !
            IF (io%lnode .AND. io%verbosity >= 1) WRITE (io%debug_unit, 1000)
            !
            IF (slab_charge == 0.D0) THEN
                !
                !------------------------------------------------------------------------
                ! Save planar average of flatband potential
                !
                ez_ms = 0.D0
                v_cut = 0.D0
                !
                IF (.NOT. ALLOCATED(avgd_pot)) ALLOCATE (avgd_pot(naxis))
                !
                IF (.NOT. ALLOCATED(flatband_pot)) ALLOCATE (flatband_pot(naxis))
                !
                CALL v%cell%planar_average(nnr, naxis, 3, 0, .FALSE., v%of_r, &
                                           flatband_pot)
                !
                CALL v%cell%running_average(naxis, avg_window, flatband_pot, avgd_pot)
                !
                semiconductor%flatband_pot_planar_avg = avgd_pot
            ELSE
                !
                !------------------------------------------------------------------------
                ! Generate subtracted potential and corresponding ez_ms
                !
                IF (.NOT. ALLOCATED(current_pot)) ALLOCATE (current_pot(naxis))
                !
                IF (.NOT. ALLOCATED(subtracted_pot)) ALLOCATE (subtracted_pot(naxis))
                !
                IF (.NOT. ALLOCATED(avgd_pot)) ALLOCATE (avgd_pot(naxis))
                !
                CALL v%cell%planar_average(nnr, naxis, 3, 0, .FALSE., v%of_r, current_pot)
                !
                CALL v%cell%running_average(naxis, avg_window, current_pot, avgd_pot)
                !
                current_pot = avgd_pot
                subtracted_pot = current_pot - semiconductor%flatband_pot_planar_avg
                z_cut = this%origin(3) - xstern_ms
                !
                IF (io%lnode .AND. io%verbosity > 1) WRITE (io%debug_unit, 1001) z_cut
                !
                z_cut_idx = INT(z_cut / v%cell%at(3, 3) * naxis)
                !
                v_cut = 0.0
                ez_ms = 0.0
                icount = 0
                !
                !------------------------------------------------------------------------
                ! Averaging v_cut and ez_ms for stability
                !
                DO i = 1, naxis
                    !
                    IF (ABS(z_cut_idx - i) < INT(avg_window / 2)) THEN
                        v_cut = v_cut + subtracted_pot(z_cut_idx)
                        !
                        ez_ms = ez_ms + &
                                (subtracted_pot(z_cut_idx + 1) - &
                                 subtracted_pot(z_cut_idx)) / (v%cell%at(3, 3) / naxis)
                        !
                        icount = icount + 1
                    END IF
                    !
                END DO
                !
                CALL env_mp_sum(icount, comm)
                !
                CALL env_mp_sum(v_cut, comm)
                !
                CALL env_mp_sum(ez_ms, comm)
                !
                v_cut = v_cut / DBLE(icount)
                ez_ms = ez_ms / DBLE(icount)
                !
                !------------------------------------------------------------------------
                ! Calculate what charge ez_ms corresponds to with Gauss law
                !
                semiconductor%ss_v_cut = v_cut
                semiconductor%ss_chg = ez_ms * area / tpi / e2
                !
                IF (io%lnode .AND. io%verbosity > 1) THEN
                    WRITE (io%debug_unit, 1002) v_cut
                    WRITE (io%debug_unit, 1003) ez_ms
                END IF
                !
            END IF
            !
            fact = 1.D0 / carrier_density * permittivity_ms
            arg = fact * (ez_ms**2.D0)
            !
            IF (ez_ms < 0) THEN
                vms = arg
            ELSE
                vms = -arg
            END IF
            !
            IF (io%lnode .AND. io%verbosity >= 1) WRITE (io%debug_unit, 1004) vms
            !
            depletion_length = ABS(2.D0 * fact * ez_ms)
            !
            !----------------------------------------------------------------------------
            ! Set bulk fermi
            !
            semiconductor%bulk_sc_fermi = vms + semiconductor%flatband_fermi + v_cut
            !
            !----------------------------------------------------------------------------
            ! Write potentials
            !
            IF (io%lnode .AND. io%verbosity > 1) THEN
                !
                OPEN (93, file='subtracted_pot.dat', status='replace')
                OPEN (94, file='current_pot.dat', status='replace')
                OPEN (95, file='flatband_pot.dat', status='replace')
                !
                DO i = 1, naxis
                    z_val = i * v%cell%at(3, 3) / naxis
                    WRITE (95, *) z_val, semiconductor%flatband_pot_planar_avg(i)
                    !
                    IF (slab_charge /= 0.D0) THEN
                        WRITE (93, *) z_val, subtracted_pot(i)
                        WRITE (94, *) z_val, current_pot(i)
                    END IF
                    !
                END DO
                !
                CLOSE (93)
                CLOSE (94)
                CLOSE (95)
            END IF
            !
            !----------------------------------------------------------------------------
            !
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
        !
1000    FORMAT(/, 4('%'), " MS-GCS ", 68('%'),/)
        !
1001    FORMAT(1X, "MS/DFT cutoff (bohr)       = ", F14.6,/)
        !
1002    FORMAT(1X, "Potential at cutoff        = ", G18.10,/)
        !
1003    FORMAT(1X, "Electric field at cutoff   = ", G18.10,/)
        !
1004    FORMAT(1X, "MS potential               = ", F14.6)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_vms_gcs_add
    !------------------------------------------------------------------------------------
    !>
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_1da_grad_vms_gcs(this, electrolyte, semiconductor, charges, grad_v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(core_1da), INTENT(IN) :: this
        TYPE(environ_electrolyte_base), INTENT(IN) :: electrolyte
        TYPE(environ_semiconductor_base), INTENT(IN) :: semiconductor
        TYPE(environ_density), INTENT(IN) :: charges
        !
        TYPE(environ_gradient), INTENT(INOUT) :: grad_v
        !
        REAL(DP) :: fact
        REAL(DP) :: charge, dipole(3), quadrupole(3)
        !
        CHARACTER(LEN=80) :: routine = 'calc_1da_grad_vms_gcs'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock(routine)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, charges%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and charges", 1)
        !
        IF (.NOT. ASSOCIATED(grad_v%cell, this%cell)) &
            CALL io%error(routine, "Mismatch in domains of potential and solver", 1)
        !
        IF (electrolyte%ntyp /= 2) &
            CALL io%error(routine, &
                          "Unexpected number of counterionic species, different from two", 1)
        !
        IF (this%dim /= 2) &
            CALL io%error(routine, &
                          "Option not yet implemented: 1D Poisson-Boltzmann solver only for 2D systems", 1)
        !
        ASSOCIATE (cell => grad_v%cell, &
                   slab_axis => this%axis)
            !
            !----------------------------------------------------------------------------
            ! Compute multipoles of the system with respect to the chosen origin
            !
            CALL this%calc_vperiodic_moments(charges, charge, dipole, quadrupole)
            !
            !----------------------------------------------------------------------------
            ! Add the gradient of parabolic correction, without its dipole term.
            !
            ! This routine used to declare its dipole with bounds 0:3 and read element
            ! slab_axis, which for a slab along z the multipoles never set and which
            ! was zero in practice: the correction has always been applied without the
            ! dipole term, and the ms_gcs example does not converge to a meaningful
            ! state with it. The zero is now explicit; the multipoles are only used for
            ! the charge.
            !
            fact = e2 * fpi / cell%omega
            !
            CALL parabolic_gradient_kernel(cell%nnr, this%pdim, this%dim, slab_axis, &
                                           this%x, fact, charge, 0.D0, 0.D0, 0.D0, &
                                           0.D0, grad_v%of_r)
            !
        END ASSOCIATE
        !
        CALL env_stop_clock(routine)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_1da_grad_vms_gcs
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !
    !                            KERNELS OF THE CORRECTIONS
    !
    ! Plain-array kernels, offloaded with OpenACC: the arrays that are on the device
    ! are used there, the others are copied. The displacements of the grid points
    ! from the origin of the correction are read from x, which update_origin keeps
    ! on the device: the correction is discontinuous half a cell away from its
    ! origin, so a displacement recomputed there could select the other periodic
    ! image of a point that lies on the discontinuity.
    !
    !------------------------------------------------------------------------------------
    !------------------------------------------------------------------------------------
    !>
    !! sums = sum over the first n points (the points owned by this process) of rho
    !! (1), of rho * x (2:4) and of rho * x**2 (5:7). For dim = 2 x only has the
    !! component along slab_axis, and the other components of the sums are zero.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE parabolic_moments_kernel(nnr, n, pdim, dim, slab_axis, x, rho, sums)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, n, pdim, dim, slab_axis
        REAL(DP), INTENT(IN) :: x(pdim, nnr), rho(n)
        !
        REAL(DP), INTENT(OUT) :: sums(7)
        !
        INTEGER :: i
        REAL(DP) :: c, d1, d2, d3, q1, q2, q3
        !
        !--------------------------------------------------------------------------------
        !
        c = 0.D0
        d1 = 0.D0
        d2 = 0.D0
        d3 = 0.D0
        q1 = 0.D0
        q2 = 0.D0
        q3 = 0.D0
        !
        IF (dim == 0) THEN
            !
            !$acc parallel loop copyin(rho, x) reduction(+:c, d1, d2, d3, q1, q2, q3)
            DO i = 1, n
                c = c + rho(i)
                d1 = d1 + rho(i) * x(1, i)
                d2 = d2 + rho(i) * x(2, i)
                d3 = d3 + rho(i) * x(3, i)
                q1 = q1 + rho(i) * x(1, i)**2
                q2 = q2 + rho(i) * x(2, i)**2
                q3 = q3 + rho(i) * x(3, i)**2
            END DO
            !
        ELSE
            !
            !$acc parallel loop copyin(rho, x) reduction(+:c, d1, q1)
            DO i = 1, n
                c = c + rho(i)
                d1 = d1 + rho(i) * x(1, i)
                q1 = q1 + rho(i) * x(1, i)**2
            END DO
            !
        END IF
        !
        sums = 0.D0
        sums(1) = c
        !
        IF (dim == 0) THEN
            sums(2) = d1
            sums(3) = d2
            sums(4) = d3
            sums(5) = q1
            sums(6) = q2
            sums(7) = q3
        ELSE
            sums(1 + slab_axis) = d1
            sums(4 + slab_axis) = q1
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE parabolic_moments_kernel
    !------------------------------------------------------------------------------------
    !>
    !! v = v + coef * (-charge * x**2 + 2 * dipole . x) + const, with x the
    !! displacement from the origin (dim = 0, dipole = d1, d2, d3) or its component
    !! along the axis of the slab (dim = 2, dipole = ds)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE parabolic_potential_kernel(nnr, pdim, dim, x, coef, const, charge, d1, &
                                          d2, d3, ds, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim, dim
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: coef, const, charge, d1, d2, d3, ds
        !
        REAL(DP), INTENT(INOUT) :: v(nnr)
        !
        INTEGER :: i
        REAL(DP) :: t
        !
        !--------------------------------------------------------------------------------
        !
        IF (dim == 0) THEN
            !
            !$acc parallel loop copy(v) copyin(x) private(t)
            DO i = 1, nnr
                t = 0.D0
                t = t - charge * x(1, i)**2 + 2.D0 * d1 * x(1, i)
                t = t - charge * x(2, i)**2 + 2.D0 * d2 * x(2, i)
                t = t - charge * x(3, i)**2 + 2.D0 * d3 * x(3, i)
                t = coef * t + const
                v(i) = v(i) + t
            END DO
            !
        ELSE
            !
            !$acc parallel loop copy(v) copyin(x) private(t)
            DO i = 1, nnr
                t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
                t = coef * t + const
                v(i) = v(i) + t
            END DO
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE parabolic_potential_kernel
    !------------------------------------------------------------------------------------
    !>
    !! grad = grad + fact * (dipole - charge * x) / 3 (dim = 0, dipole = d1, d2, d3),
    !! or the same without the factor 1 / 3 for the component along slab_axis only
    !! (dim = 2, dipole = ds)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE parabolic_gradient_kernel(nnr, pdim, dim, slab_axis, x, fact, charge, &
                                         d1, d2, d3, ds, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim, dim, slab_axis
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: fact, charge, d1, d2, d3, ds
        !
        REAL(DP), INTENT(INOUT) :: grad(3, nnr)
        !
        INTEGER :: i
        !
        !--------------------------------------------------------------------------------
        !
        IF (dim == 0) THEN
            !
            !$acc parallel loop copy(grad) copyin(x)
            DO i = 1, nnr
                grad(1, i) = grad(1, i) + (d1 - charge * x(1, i)) / 3.D0 * fact
                grad(2, i) = grad(2, i) + (d2 - charge * x(2, i)) / 3.D0 * fact
                grad(3, i) = grad(3, i) + (d3 - charge * x(3, i)) / 3.D0 * fact
            END DO
            !
        ELSE
            !
            !$acc parallel loop copy(grad) copyin(x)
            DO i = 1, nnr
                grad(slab_axis, i) = grad(slab_axis, i) + (ds - charge * x(1, i)) * fact
            END DO
            !
        END IF
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE parabolic_gradient_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Sum, over the points beyond the boundary with the electrolyte or with the
    !! semiconductor (|x| >= xstern),
    !! of the corrected potential referred to that boundary,
    !!
    !!     v + pfact * (-charge * x**2 + 2 * ds * x) + const - ez * (|x| - xstern)
    !!
    !! and number of those points
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gcs_boundary_kernel(nnr, ir_end, pdim, x, pfact, const, charge, ds, ez, &
                                   xstern, v, vbound, icount)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, ir_end, pdim
        REAL(DP), INTENT(IN) :: x(pdim, nnr), v(nnr)
        REAL(DP), INTENT(IN) :: pfact, const, charge, ds, ez, xstern
        !
        REAL(DP), INTENT(OUT) :: vbound
        INTEGER, INTENT(OUT) :: icount
        !
        INTEGER :: i
        REAL(DP) :: t
        !
        !--------------------------------------------------------------------------------
        !
        vbound = 0.D0
        icount = 0
        !
        !$acc parallel loop copyin(x, v) private(t) reduction(+:vbound, icount)
        DO i = 1, ir_end
            !
            IF (ABS(x(1, i)) >= xstern) THEN
                t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
                t = pfact * t + const
                icount = icount + 1
                vbound = vbound + v(i) + t - ez * (ABS(x(1, i)) - xstern)
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gcs_boundary_kernel
    !------------------------------------------------------------------------------------
    !>
    !! v = v + parabolic correction - vbound + vstern up to the boundary with the
    !! electrolyte, and the analytic Gouy-Chapman-Stern solution (linearized or not)
    !! beyond it, written as v + (analytic - v) as in the expressions it replaces
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gcs_potential_kernel(nnr, pdim, x, linearized, pfact, const, charge, ds, &
                                    vbound, vstern, xstern, lin_c, lin_k, lin_e, constl, &
                                    constr, f1, f2, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim
        LOGICAL, INTENT(IN) :: linearized
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: pfact, const, charge, ds, vbound, vstern, xstern
        REAL(DP), INTENT(IN) :: lin_c, lin_k, lin_e, constl, constr, f1, f2
        !
        REAL(DP), INTENT(INOUT) :: v(nnr)
        !
        INTEGER :: i
        REAL(DP) :: t, arg, acoth, vtmp
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copy(v) copyin(x) private(t, arg, acoth, vtmp)
        DO i = 1, nnr
            t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
            t = pfact * t + const
            t = t - vbound + vstern
            !
            IF (linearized) THEN
                !
                IF (ABS(x(1, i)) >= xstern) THEN
                    !
                    vtmp = lin_c * EXP(-1.D0 * lin_k * ABS(x(1, i)) / lin_e)
                    ! linearized Gouy-Chapmann-Stern analytic solution on the outside
                    !
                    t = vtmp - v(i)
                    ! remove source potential and add analytic one
                    !
                END IF
                !
            ELSE IF (ABS(x(1, i)) >= xstern) THEN
                !
                !------------------------------------------------------------------------
                ! Gouy-Chapmann-Stern analytic solution on the outside, left or right
                !
                IF (x(1, i) <= -xstern) THEN
                    arg = constl * EXP(ABS(x(1, i)) * f1)
                ELSE
                    arg = constr * EXP(ABS(x(1, i)) * f1)
                END IF
                !
                IF (ABS(arg) > 1.D0) THEN
                    acoth = 0.5D0 * LOG((arg + 1.D0) / (arg - 1.D0))
                ELSE
                    acoth = 0.D0
                END IF
                !
                vtmp = f2 * acoth
                !
                t = vtmp - v(i)
                ! remove source potential and add analytic one
                !
            END IF
            !
            v(i) = v(i) + t
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gcs_potential_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Component along slab_axis of grad: plus the gradient of the parabolic
    !! correction up to the boundary with the electrolyte; beyond it, the gradient of
    !! the analytic Gouy-Chapman-Stern solution (linearized or not) minus the linear
    !! term ez, in place of the gradient of the source potential
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE gcs_gradient_kernel(nnr, pdim, slab_axis, x, linearized, pfact, charge, &
                                   ds, ez, xstern, lin_c, constl, constr, f1, f2, grad)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim, slab_axis
        LOGICAL, INTENT(IN) :: linearized
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: pfact, charge, ds, ez, xstern
        REAL(DP), INTENT(IN) :: lin_c, constl, constr, f1, f2
        !
        REAL(DP), INTENT(INOUT) :: grad(3, nnr)
        !
        INTEGER :: i
        REAL(DP) :: g, arg, dvtmp_dx
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copy(grad) copyin(x) private(g, arg, dvtmp_dx)
        DO i = 1, nnr
            g = ds - charge * x(1, i)
            g = g * pfact
            !
            IF (ABS(x(1, i)) >= xstern) THEN
                !
                IF (linearized) THEN
                    arg = f1 * ABS(x(1, i))
                    dvtmp_dx = lin_c * f1 * EXP(arg)
                ELSE
                    !
                    IF (x(1, i) <= -xstern) THEN
                        arg = constl * EXP(ABS(x(1, i)) * f1)
                    ELSE
                        arg = constr * EXP(ABS(x(1, i)) * f1)
                    END IF
                    !
                    dvtmp_dx = f1 * f2 * arg / (1.D0 - arg**2)
                END IF
                !
                g = -grad(slab_axis, i) + (dvtmp_dx - ez) * ABS(x(1, i)) / x(1, i)
                ! remove source potential (linear) and add analytic one
                !
            END IF
            !
            grad(slab_axis, i) = grad(slab_axis, i) + g
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE gcs_gradient_kernel
    !------------------------------------------------------------------------------------
    !>
    !! v = v + parabolic correction - vbound - delta_vms and, beyond the boundary
    !! with the semiconductor (|x| >= xstern), the Mott-Schottky solution of the
    !! depletion region in place of the linear term ez * (|x| - xstern)
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE ms_potential_kernel(nnr, pdim, x, pfact, const, charge, ds, vbound, &
                                   delta_vms, xstern, depletion_length, fact, ez, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: pfact, const, charge, ds, vbound, delta_vms, xstern
        REAL(DP), INTENT(IN) :: depletion_length, fact, ez
        !
        REAL(DP), INTENT(INOUT) :: v(nnr)
        !
        INTEGER :: i
        REAL(DP) :: t, distance, vtmp
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copy(v) copyin(x) private(t, distance, vtmp)
        DO i = 1, nnr
            t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
            t = pfact * t + const
            t = t - vbound - delta_vms
            !
            IF (ABS(x(1, i)) >= xstern) THEN
                distance = ABS(x(1, i)) - xstern
                !
                !------------------------------------------------------------------------
                ! Only applies parabolic equation if still within the depletion width
                !
                IF (distance <= depletion_length) THEN
                    !
                    vtmp = (distance)**2.D0 / fact / 4.D0 + ez * (distance)
                    ! Mott-Schottky analytic solution on the outside
                    !
                ELSE
                    vtmp = 0.D0
                END IF
                !
                t = t + vtmp - ez * distance
                ! remove source potential (linear) and add analytic one
                !
            END IF
            !
            v(i) = v(i) + t
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE ms_potential_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Average of the corrected potential at the edge of the slab: sum of
    !!
    !!     v + pfact * (-charge * x**2 + 2 * ds * x) + const
    !!
    !! over the points within 0.1 of the largest x, and their number
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE msgcs_edge_kernel(nnr, ir_end, pdim, x, pfact, const, charge, ds, v, &
                                 comm, v_edge, icount)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, ir_end, pdim, comm
        REAL(DP), INTENT(IN) :: x(pdim, nnr), v(nnr)
        REAL(DP), INTENT(IN) :: pfact, const, charge, ds
        !
        REAL(DP), INTENT(OUT) :: v_edge
        INTEGER, INTENT(OUT) :: icount
        !
        INTEGER :: i
        REAL(DP) :: t, max_axis
        !
        !--------------------------------------------------------------------------------
        !
        max_axis = 0.0
        !
        !$acc parallel loop copyin(x) reduction(max:max_axis)
        DO i = 1, ir_end
            max_axis = MAX(max_axis, x(1, i))
        END DO
        !
        CALL env_mp_max(max_axis, comm)
        !
        v_edge = 0.D0
        icount = 0
        !
        !$acc parallel loop copyin(x, v) private(t) reduction(+:v_edge, icount)
        DO i = 1, ir_end
            !
            IF (max_axis - x(1, i) <= 0.1) THEN
                t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
                t = pfact * t + const
                icount = icount + 1
                v_edge = v_edge + v(i) + t
            END IF
            !
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE msgcs_edge_kernel
    !------------------------------------------------------------------------------------
    !>
    !! v = v + pfact * (-charge * x**2 + 2 * ds * x) + const - v_edge
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE msgcs_potential_kernel(nnr, pdim, x, pfact, const, charge, ds, v_edge, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr, pdim
        REAL(DP), INTENT(IN) :: x(pdim, nnr)
        REAL(DP), INTENT(IN) :: pfact, const, charge, ds, v_edge
        !
        REAL(DP), INTENT(INOUT) :: v(nnr)
        !
        INTEGER :: i
        REAL(DP) :: t
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop copy(v) copyin(x) private(t)
        DO i = 1, nnr
            t = -charge * x(1, i)**2 + 2.D0 * ds * x(1, i)
            t = pfact * t + const
            t = t - v_edge
            v(i) = v(i) + t
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE msgcs_potential_kernel
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_core_1da
!----------------------------------------------------------------------------------------
