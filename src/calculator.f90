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
!!
!----------------------------------------------------------------------------------------
MODULE class_calculator
    !------------------------------------------------------------------------------------
    !
    USE class_io, ONLY: io
    !
    USE environ_param, ONLY: DP, e2
    !
    USE class_environ
    USE class_setup
    !
    USE class_cell
    USE class_density
    USE class_gradient
    !
    USE class_boundary_electronic
    USE class_boundary_ionic
    !
    USE environ_mixing, ONLY: screen_density_change
    !
    USE env_write_cube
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
    TYPE, PUBLIC :: environ_calculator
        !--------------------------------------------------------------------------------
        !
        TYPE(environ_main), POINTER :: main => NULL()
        !
        LOGICAL :: updating = .FALSE. ! the last potential was computed, not kept
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !
        PROCEDURE :: force => calc_fenviron
        PROCEDURE :: energy => calc_eenviron
        PROCEDURE :: denergy => calc_deenviron
        PROCEDURE :: potential => calc_venviron
        PROCEDURE :: dpotential => calc_dvenviron
        PROCEDURE :: screen_drho => calc_screened_drho
        !
        !--------------------------------------------------------------------------------
    END TYPE environ_calculator
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
CONTAINS
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the Environ contribution to the local potential. All
    !! the Environ modules need to be called here. The potentials are
    !! all computed on the dense real-space grid and added to vtot.
    !
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_venviron(this, update, local_verbose)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        LOGICAL, INTENT(IN) :: update
        INTEGER, OPTIONAL, INTENT(IN) :: local_verbose
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        !
        TYPE(environ_density) :: aux
        TYPE(environ_density) :: de_dboundary
        TYPE(environ_density) :: dedielectric
        LOGICAL :: ldedielectric, lcharges, lcavdev, lsame
        !
        TYPE(environ_main), POINTER :: main
        TYPE(environ_setup), POINTER :: setup
        !
        !--------------------------------------------------------------------------------
        !
        CHARACTER(LEN=80) :: routine = 'calc_venviron'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock('env_calc_v')
        !
        this%updating = update
        !
        main => this%main
        setup => main%setup
        !
        !--------------------------------------------------------------------------------
        ! If not updating, add old potentials and exit
        !
        IF (.NOT. update) THEN
            !
            IF (PRESENT(local_verbose)) THEN
                !
                CALL write_cube(main%dvtot, main%system_ions, local_verbose)
                !
                IF (setup%lelectrostatic) THEN
                    !
                    CALL write_cube(main%vreference, main%system_ions, local_verbose)
                    !
                    CALL write_cube(main%velectrostatic, main%system_ions, local_verbose)
                    !
                    CALL main%system_charges%printout(local_verbose)
                    !
                END IF
                !
                IF (setup%lconfine) &
                    CALL write_cube(main%vconfine, main%system_ions, local_verbose)
                !
                IF (setup%lsoftcavity) &
                    CALL write_cube(main%vsoftcavity, main%system_ions, local_verbose)
                !
            END IF
            !
            CALL env_stop_clock('env_calc_v')
            !
            RETURN
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! If updating, calculate new potentials
        !
        ! When the system cell and the environment cell are the same, mapping a
        ! potential to the system cell is a copy (lsame): the terms are then added to
        ! the total directly, without the copy and its work field. With an
        ! electrostatic term the total is first assigned, not added to, and does not
        ! need to be set to zero.
        !
        lsame = ASSOCIATED(setup%mapping%large, setup%mapping%small)
        !
        IF (.NOT. setup%lelectrostatic) main%dvtot%of_r = 0.D0
        !
        ldedielectric = .FALSE.
        lcavdev = cavity_on_device(.FALSE.)
        !
        IF (.NOT. lsame) CALL aux%init(setup%system_cell, zero=.FALSE.)
        ! written in full by the mapping
        !
        !--------------------------------------------------------------------------------
        ! If any form of electrostatic embedding is present, calculate its contribution
        !
        IF (setup%lelectrostatic) THEN
            !
            !----------------------------------------------------------------------------
            ! Electrostatics is also computed inside the calling program,
            ! need to remove the reference #TODO to-be-decided
            !
            CALL setup%reference%calc_v(main%system_charges, main%vreference)
            !
            CALL write_cube(main%vreference, main%system_ions)
            !
            !----------------------------------------------------------------------------
            ! With a dielectric, of_potential below takes the gradient of the potential
            ! and reads the charges on the device: the solver is asked to leave the
            ! potential there, and the charges are placed there for the solver and for
            ! of_potential (with an electrolyte of_potential works on another density).
            ! Neither is changed on the host before both are removed again below.
            !
            main%velectrostatic%device_keep = &
                main%environment_charges%include_dielectric
            !
            lcharges = main%environment_charges%include_dielectric .AND. &
                       .NOT. main%environment_charges%include_electrolyte
            !
            IF (lcharges) CALL main%environment_charges%density%device_enter(.TRUE.)
            !
            CALL setup%outer%calc_v(main%environment_charges, main%velectrostatic)
            !
            ! IF (this%setup%lexternals) CALL this%environment_charges%update()
            ! #TODO keep for now until external tests are fully debugged
            !
            CALL write_cube(main%velectrostatic, main%system_ions)
            !
            IF (lsame) THEN
                main%dvtot%of_r = main%velectrostatic%of_r - main%vreference%of_r
            ELSE
                !
                CALL setup%mapping%to_small(main%velectrostatic, aux)
                !
                main%dvtot%of_r = aux%of_r - main%vreference%of_r
            END IF
            !
            !----------------------------------------------------------------------------
            ! The polarization charge and the contribution of the dielectric to the
            ! derivative of the energy with respect to the boundary, which is added
            ! below, both need the gradient of this potential: when both are wanted
            ! they are computed together
            !
            ldedielectric = .FALSE.
            !
            IF (setup%lsoftcavity .AND. setup%lsoftsolvent .AND. setup%lstatic) &
                ldedielectric = main%environment_charges%include_dielectric .AND. &
                                ASSOCIATED(main%environment_charges%dielectric, main%static)
            !
            !----------------------------------------------------------------------------
            ! When the potential of the cavity is put together on the device (see
            ! below), the contribution of the dielectric stays there for it
            !
            lcavdev = cavity_on_device(ldedielectric)
            !
            IF (ldedielectric) THEN
                !
                CALL dedielectric%init(setup%environment_cell, zero=.FALSE.)
                ! written in full by of_potential
                !
                IF (lcavdev) CALL dedielectric%device_enter(.FALSE.)
                !
                CALL main%environment_charges%of_potential(main%velectrostatic, &
                                                           dedielectric)
                !
            ELSE
                CALL main%environment_charges%of_potential(main%velectrostatic)
            END IF
            !
            IF (lcharges) CALL main%environment_charges%density%device_delete()
            !
            CALL main%velectrostatic%device_release()
            !
            CALL main%environment_charges%printout()
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! #TODO add brief description of confine
        !
        IF (setup%lconfine) THEN
            !
            CALL main%solvent%scaled%device_sync_host()
            !
            CALL main%solvent%vconfine(setup%confine, main%vconfine)
            !
            CALL write_cube(main%vconfine, main%system_ions)
            !
            IF (lsame) THEN
                main%dvtot%of_r = main%dvtot%of_r + main%vconfine%of_r
            ELSE
                !
                CALL setup%mapping%to_small(main%vconfine, aux)
                !
                main%dvtot%of_r = main%dvtot%of_r + aux%of_r
            END IF
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Compute the total potential depending on the boundary
        !
        ! For a solvent boundary that keeps its fields on the device, with no term
        ! other than surface, volume and dielectric, the terms are added and
        ! multiplied by the derivative of the boundary there, and only the potential
        ! comes to the host. Otherwise all of it is done on the host.
        !
        IF (setup%lsoftcavity .AND. lcavdev) THEN
            !
            SELECT TYPE (solvent => main%solvent)
                !
            TYPE IS (environ_boundary_electronic)
                !
                ! a field that is not used is replaced by dscaled in the call
                !
                ASSOCIATE (n => setup%environment_cell%nnr, &
                           dscaled => solvent%dscaled%of_r, &
                           v => main%vsoftcavity%of_r)
                    !
                    IF (setup%lsurface .AND. setup%lstatic) THEN
                        !
                        CALL cavity_potential_kernel(n, .TRUE., setup%lvolume, .TRUE., &
                                                     setup%surface_tension, &
                                                     setup%pressure, &
                                                     solvent%dsurface%of_r, &
                                                     dedielectric%of_r, dscaled, v)
                        !
                    ELSE IF (setup%lsurface) THEN
                        !
                        CALL cavity_potential_kernel(n, .TRUE., setup%lvolume, .FALSE., &
                                                     setup%surface_tension, &
                                                     setup%pressure, &
                                                     solvent%dsurface%of_r, &
                                                     dscaled, dscaled, v)
                        !
                    ELSE IF (setup%lstatic) THEN
                        !
                        CALL cavity_potential_kernel(n, .FALSE., setup%lvolume, .TRUE., &
                                                     setup%surface_tension, &
                                                     setup%pressure, dscaled, &
                                                     dedielectric%of_r, dscaled, v)
                        !
                    ELSE
                        !
                        CALL cavity_potential_kernel(n, .FALSE., setup%lvolume, .FALSE., &
                                                     setup%surface_tension, &
                                                     setup%pressure, dscaled, &
                                                     dscaled, dscaled, v)
                        !
                    END IF
                    !
                END ASSOCIATE
                !
            END SELECT
            !
            IF (ldedielectric) CALL dedielectric%device_delete()
            !
            CALL write_cube(main%vsoftcavity, main%system_ions)
            !
            IF (lsame) THEN
                main%dvtot%of_r = main%dvtot%of_r + main%vsoftcavity%of_r
            ELSE
                !
                CALL setup%mapping%to_small(main%vsoftcavity, aux)
                !
                main%dvtot%of_r = main%dvtot%of_r + aux%of_r
            END IF
            !
        ELSE IF (setup%lsoftcavity) THEN
            main%vsoftcavity%of_r = 0.D0
            !
            CALL de_dboundary%init(setup%environment_cell)
            !
            IF (setup%lsoftsolvent) THEN
                de_dboundary%of_r = 0.D0
                !
                IF (setup%lsurface) CALL main%solvent%dsurface%device_sync_host()
                ! read on the host below
                !
                ! if surface tension greater than zero, calculate cavity contribution
                IF (setup%lsurface) &
                    CALL main%solvent%desurface_dboundary(setup%surface_tension, &
                                                          de_dboundary)
                !
                ! if external pressure different from zero, calculate PV contribution
                IF (setup%lvolume) &
                    CALL main%solvent%devolume_dboundary(setup%pressure, &
                                                         de_dboundary)
                !
                ! if confinement potential not zero, calculate confine contribution
                IF (setup%lconfine) &
                    CALL main%solvent%deconfine_dboundary(setup%confine, &
                                                          main%environment_charges%electrons%density, &
                                                          de_dboundary)
                !
                ! if dielectric embedding, calculate dielectric contribution
                IF (setup%lstatic) THEN
                    !
                    IF (ldedielectric) THEN
                        de_dboundary%of_r = de_dboundary%of_r - dedielectric%of_r
                    ELSE
                        CALL main%static%depsilon%device_sync_host()
                        !
                        CALL main%static%de_dboundary(main%velectrostatic, de_dboundary)
                    END IF
                    !
                END IF
                !
                ! if solvent-aware interface correct the potential
                IF (main%solvent%solvent_aware) &
                    CALL main%solvent%sa_de_dboundary(de_dboundary)
                !
                SELECT TYPE (solvent => main%solvent)
                    !
                TYPE IS (environ_boundary_electronic)
                    CALL solvent%dscaled%device_sync_host()
                    !
                    main%vsoftcavity%of_r = de_dboundary%of_r * solvent%dscaled%of_r
                    !
                END SELECT
                !
            END IF
            !
            IF (setup%lsoftelectrolyte) THEN
                de_dboundary%of_r = 0.D0
                !
                CALL main%electrolyte%de_dboundary(de_dboundary)
                ! if electrolyte is present add its non-electrostatic contribution
                !
                ! if solvent-aware interface correct the potential
                IF (main%electrolyte%boundary%solvent_aware) &
                    CALL main%electrolyte%boundary%sa_de_dboundary(de_dboundary)
                !
                SELECT TYPE (boundary => main%electrolyte%boundary)
                    !
                TYPE IS (environ_boundary_electronic)
                    !
                    CALL boundary%dscaled%device_sync_host()
                    !
                    main%vsoftcavity%of_r = main%vsoftcavity%of_r + &
                                            de_dboundary%of_r * boundary%dscaled%of_r
                    !
                END SELECT
                !
            END IF
            !
            CALL write_cube(main%vsoftcavity, main%system_ions)
            !
            IF (lsame) THEN
                main%dvtot%of_r = main%dvtot%of_r + main%vsoftcavity%of_r
            ELSE
                !
                CALL setup%mapping%to_small(main%vsoftcavity, aux)
                !
                main%dvtot%of_r = main%dvtot%of_r + aux%of_r
            END IF
            !
            CALL de_dboundary%destroy()
            !
        END IF
        !
        IF (.NOT. lsame) CALL aux%destroy()
        !
        IF (ldedielectric) CALL dedielectric%destroy()
        IF (main%setup%lsmearedions)  &
            main%dvtot%of_r = main%dvtot%of_r + main%environment_ions%potential_shift
        !
        CALL write_cube(main%dvtot, main%system_ions, local_verbose)
        !
        CALL env_stop_clock('env_calc_v')
        !
        !--------------------------------------------------------------------------------
    CONTAINS
        !--------------------------------------------------------------------------------
        !>
        !! Whether the potential of the cavity can be put together on the device: the
        !! solvent boundary is electronic and keeps its fields there, the dielectric
        !! term (if any) was computed by of_potential (ldiel) from fields that are
        !! there, and there is no confinement, solvent-aware or electrolyte term
        !!
        !--------------------------------------------------------------------------------
        LOGICAL FUNCTION cavity_on_device(ldiel)
            !----------------------------------------------------------------------------
            !
            LOGICAL, INTENT(IN) :: ldiel
            !
            !----------------------------------------------------------------------------
            !
            cavity_on_device = .FALSE.
            !
            IF (.NOT. (setup%lsoftcavity .AND. setup%lsoftsolvent)) RETURN
            !
            IF (setup%lsoftelectrolyte .OR. setup%lconfine) RETURN
            !
            IF (setup%lstatic) THEN
                !
                IF (.NOT. ldiel) RETURN
                !
                IF (.NOT. main%static%fields_on_device) RETURN
                !
            END IF
            !
            IF (main%solvent%solvent_aware) RETURN
            !
            SELECT TYPE (solvent => main%solvent)
                !
            TYPE IS (environ_boundary_electronic)
                cavity_on_device = solvent%fields_on_device
                !
            END SELECT
            !
            !----------------------------------------------------------------------------
        END FUNCTION cavity_on_device
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_venviron
    !------------------------------------------------------------------------------------
    !>
    !! Potential of the cavity for an electronic boundary, on the device:
    !! v = (surface term + volume term - dielectric term) * dscaled, with the terms
    !! and the order of calc_desurface_dboundary, calc_devolume_dboundary and the
    !! subtraction of the dielectric term in calc_venviron. The fields are on the
    !! device; only v is copied to the host.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE cavity_potential_kernel(n, lsurface, lvolume, ldielectric, &
                                       surface_tension, pressure, dsurface, de, &
                                       dscaled, v)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: n
        LOGICAL, INTENT(IN) :: lsurface, lvolume, ldielectric
        REAL(DP), INTENT(IN) :: surface_tension, pressure
        REAL(DP), INTENT(IN) :: dsurface(n), de(n), dscaled(n)
        !
        REAL(DP), INTENT(OUT) :: v(n)
        !
        INTEGER :: i
        REAL(DP) :: x
        !
        !--------------------------------------------------------------------------------
        !
        !$acc parallel loop present(dsurface, de, dscaled) copyout(v) private(x)
        DO i = 1, n
            x = 0.D0
            !
            IF (lsurface) x = x + surface_tension * dsurface(i) * e2 / 2.D0
            !
            IF (lvolume) x = x + pressure * e2 / 2.D0
            !
            IF (ldielectric) x = x - de(i)
            !
            v(i) = x * dscaled(i)
        END DO
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE cavity_potential_kernel
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the Environ contribution to the energy. We must remove
    !! int v_environ * rhoelec that is automatically included in the
    !! energy computed as the sum of Kohn-Sham eigenvalues.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_eenviron(this, total_energy)
        !--------------------------------------------------------------------------------
        !
        ! USE embedding_confine, ONLY: calc_econfine #TODO to-be-decided
        !
        IMPLICIT NONE
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        REAL(DP), INTENT(INOUT) :: total_energy
        !
        REAL(DP) :: ereference
        !
        TYPE(environ_main), POINTER :: main
        TYPE(environ_setup), POINTER :: setup
        !
        CHARACTER(LEN=80) :: routine = 'calc_eenviron'
        !
        !--------------------------------------------------------------------------------
        !
        main => this%main
        setup => main%setup
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock('env_calc_e')
        !
        main%eelectrostatic = 0.D0
        main%esurface = 0.D0
        main%evolume = 0.D0
        main%econfine = 0.D0
        main%eelectrolyte = 0.D0
        !
        setup%niter_scf = setup%niter_scf + 1
        !
        !--------------------------------------------------------------------------------
        ! If electrostatic is on, compute electrostatic energy
        !
        IF (setup%lelectrostatic) THEN
            !
            CALL setup%reference%calc_e(main%system_charges, main%vreference, ereference)
            !
            CALL setup%outer%calc_e(main%environment_charges, main%velectrostatic, &
                                    main%eelectrostatic)
            !
            main%eelectrostatic = main%eelectrostatic - ereference
        END IF
        !
        !--------------------------------------------------------------------------------
        !
        ! if surface tension not zero, compute cavitation energy
        IF (setup%lsurface) &
            CALL main%solvent%esurface(setup%surface_tension, main%esurface)
        !
        IF (setup%lvolume) CALL main%solvent%evolume(setup%pressure, main%evolume)
        ! if pressure not zero, compute PV energy
        !
        ! if confinement potential not zero compute confine energy
        IF (setup%lconfine) &
            main%econfine = main%environment_electrons%density%scalar_product(main%vconfine)
        !
        ! if electrolyte is present, calculate its non-electrostatic contribution
        IF (setup%lelectrolyte) CALL main%electrolyte%energy(main%eelectrolyte)
        !
        total_energy = total_energy + main%eelectrostatic + main%esurface + &
                       main%evolume + main%econfine + main%eelectrolyte
        !
        CALL env_stop_clock('env_calc_e')
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_eenviron
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the Environ contribution to the forces. Due to
    !! Hellman-Feynman only a few of the Environ modules have an
    !! effect on the atomic forces.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_fenviron(this, nat, force_environ)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nat
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        REAL(DP), INTENT(INOUT) :: force_environ(3, nat)
        !
        INTEGER :: i
        TYPE(environ_density) :: de_dboundary
        TYPE(environ_gradient) :: partial
        !
        REAL(DP), DIMENSION(3, nat) :: freference, felectrostatic
        REAL(DP) :: fboundary(3)
        !
        TYPE(environ_main), POINTER :: main
        TYPE(environ_setup), POINTER :: setup
        TYPE(environ_cell), POINTER :: environment_cell
        !
        CHARACTER(LEN=80) :: routine = 'calc_fenviron'
        !
        !--------------------------------------------------------------------------------
        !
        CALL env_start_clock('env_calc_f')
        !
        main => this%main
        setup => main%setup
        environment_cell => setup%environment_cell
        !
        !--------------------------------------------------------------------------------
        ! Compute the electrostatic embedding contribution to the interatomic forces.
        ! If using doublecell, take the difference of contributions from the full charge
        ! density computed in the environment cell (outer solver) and those from the
        ! charge density of ions/electrons computed in the system cell (reference solver)
        !
        force_environ = 0.D0
        !
        IF (setup%lelectrostatic) THEN
            !
            IF (setup%ldoublecell) THEN
                !
                CALL setup%reference%calc_f(nat, main%system_charges, freference, &
                                            setup%ldoublecell)
                !
            ELSE
                freference = 0.D0
            END IF
            !
            CALL setup%outer%calc_f(nat, main%environment_charges, felectrostatic, &
                                    setup%ldoublecell)
            !
            force_environ = felectrostatic - freference
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Compute the total forces depending on the boundary
        !
        IF (setup%lrigidcavity) THEN
            !
            CALL de_dboundary%init(environment_cell)
            !
            CALL partial%init(environment_cell)
            !
            IF (setup%lrigidsolvent) THEN
                de_dboundary%of_r = 0.D0
                !
                CALL main%solvent%sync_host_force()
                !
                IF (setup%lstatic) CALL main%static%depsilon%device_sync_host()
                ! the fields of the boundary and of the dielectric are read on the host
                !
                ! if surface tension greater than zero, calculate cavity contribution
                IF (setup%lsurface) &
                    CALL main%solvent%desurface_dboundary(setup%surface_tension, &
                                                          de_dboundary)
                !
                ! if external pressure not zero, calculate PV contribution
                IF (setup%lvolume) &
                    CALL main%solvent%devolume_dboundary(setup%pressure, de_dboundary)
                !
                ! if confinement potential not zero, calculate confine contribution
                IF (setup%lconfine) &
                    CALL main%solvent%deconfine_dboundary(setup%confine, &
                                                          main%environment_charges%electrons%density, &
                                                          de_dboundary)
                !
                ! if dielectric embedding, calculate dielectric contribution
                IF (setup%lstatic) &
                    CALL main%static%de_dboundary(main%velectrostatic, de_dboundary)
                !
                ! if solvent-aware, correct the potential
                IF (main%solvent%solvent_aware) &
                    CALL main%solvent%sa_de_dboundary(de_dboundary)
                !
                IF (main%solvent%field_aware) CALL main%solvent%ion_field_partial()
                !
                !------------------------------------------------------------------------
                ! Multiply by derivative of the boundary w.r.t ionic positions
                !
                ! (de_dboundary is placed on the device for the loop over the ions, for
                ! the boundaries that integrate there)
                !
                CALL de_dboundary%device_enter(.TRUE.)
                !
                DO i = 1, nat
                    !
                    CALL main%solvent%force_of_dboundary_dions(i, de_dboundary, partial, &
                                                      fboundary)
                    !
                    force_environ(:, i) = force_environ(:, i) - fboundary
                    !
                END DO
                !
                CALL de_dboundary%device_delete()
                !
            END IF
            !
            IF (setup%lrigidelectrolyte) THEN
                de_dboundary%of_r = 0.D0
                !
                CALL main%electrolyte%boundary%sync_host_force()
                !
                ! if electrolyte is present, add its non-electrostatic contribution
                CALL main%electrolyte%de_dboundary(de_dboundary)
                !
                ! if solvent-aware, correct the potential
                IF (main%electrolyte%boundary%solvent_aware) &
                    CALL main%electrolyte%boundary%sa_de_dboundary(de_dboundary)
                !
                IF (main%electrolyte%boundary%field_aware) &
                    CALL main%electrolyte%boundary%ion_field_partial()
                !
                !------------------------------------------------------------------------
                ! Multiply by derivative of the boundary w.r.t ionic positions
                !
                ! (de_dboundary is placed on the device for the loop over the ions, for
                ! the boundaries that integrate there)
                !
                CALL de_dboundary%device_enter(.TRUE.)
                !
                DO i = 1, nat
                    !
                    CALL main%electrolyte%boundary%force_of_dboundary_dions(i, &
                                                                            de_dboundary, &
                                                                            partial, &
                                                                            fboundary)
                    !
                    force_environ(:, i) = force_environ(:, i) - fboundary
                    !
                END DO
                !
                CALL de_dboundary%device_delete()
                !
            END IF
            !
            CALL partial%destroy()
            !
            CALL de_dboundary%destroy()
            !
        END IF
        !
        CALL env_stop_clock('env_calc_f')
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_fenviron
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the Environ contribution to the response potential in TD calculations
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_dvenviron(this, nnr, dv)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        REAL(DP), INTENT(INOUT) :: dv(nnr)
        !
        TYPE(environ_density) :: aux
        TYPE(environ_density) :: dvreference
        TYPE(environ_density) :: dvelectrostatic
        TYPE(environ_density) :: dvsoftcavity
        TYPE(environ_density) :: dv_dboundary
        !
        TYPE(environ_main), POINTER :: main
        TYPE(environ_setup), POINTER :: setup
        TYPE(environ_cell), POINTER :: system_cell, environment_cell
        !
        CHARACTER(LEN=80) :: routine = 'calc_dvenviron'
        !
        !--------------------------------------------------------------------------------
        !
        main => this%main
        setup => main%setup
        system_cell => setup%system_cell
        environment_cell => setup%environment_cell
        !
        !--------------------------------------------------------------------------------
        !
        IF (setup%optical_permittivity == 1.D0) RETURN
        !
        !--------------------------------------------------------------------------------
        !
        CALL aux%init(system_cell)
        !
        !--------------------------------------------------------------------------------
        ! If any form of electrostatic embedding is present, calculate its contribution
        !
        IF (setup%lelectrostatic) THEN
            !
            !----------------------------------------------------------------------------
            ! Electrostatics is also computed inside the calling program,
            ! need to remove the reference
            !
            CALL dvreference%init(system_cell)
            !
            CALL setup%reference%calc_v(main%system_response_charges, dvreference)
            !
            CALL dvelectrostatic%init(environment_cell)
            !
            CALL setup%outer%calc_v(main%environment_response_charges, dvelectrostatic)
            !
            CALL setup%mapping%to_small(dvelectrostatic, aux)
            !
            dv = dv + aux%of_r - dvreference%of_r
            !
            CALL dvreference%destroy()
            !
        END IF
        !
        !--------------------------------------------------------------------------------
        ! Compute the response potential depending on the boundary
        !
        IF (setup%lsoftcavity) THEN
            !
            CALL dvsoftcavity%init(environment_cell)
            !
            CALL dv_dboundary%init(environment_cell)
            !
            IF (setup%lsoftsolvent) THEN
                dv_dboundary%of_r = 0.D0
                !
                IF (setup%loptical) CALL main%optical%depsilon%device_sync_host()
                !
                ! if dielectric embedding, calcultes dielectric contribution
                IF (setup%loptical) &
                    CALL main%optical%dv_dboundary(main%velectrostatic, &
                                                   dvelectrostatic, dv_dboundary)
                !
                SELECT TYPE (solvent => main%solvent)
                    !
                TYPE IS (environ_boundary_electronic)
                    CALL solvent%dscaled%device_sync_host()
                    !
                    dvsoftcavity%of_r = dv_dboundary%of_r * solvent%dscaled%of_r
                    !
                END SELECT
                !
            END IF
            !
            CALL setup%mapping%to_small(dvsoftcavity, aux)
            !
            dv = dv + aux%of_r
            !
            CALL dv_dboundary%destroy()
            !
            CALL dvsoftcavity%destroy()
            !
        END IF
        !
        IF (setup%lelectrostatic) CALL dvelectrostatic%destroy()
        !
        CALL aux%destroy()
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_dvenviron
    !------------------------------------------------------------------------------------
    !>
    !! Calculates the energy corrections in PW calculations
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_deenviron(this, total_energy)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        REAL(DP), INTENT(INOUT) :: total_energy
        !
        TYPE(environ_main), POINTER :: main
        !
        !--------------------------------------------------------------------------------
        !
        main => this%main
        !
        !--------------------------------------------------------------------------------
        !
        main%deenviron = -main%system_electrons%density%scalar_product(main%dvtot)
        total_energy = total_energy + main%deenviron
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_deenviron
    !------------------------------------------------------------------------------------
    !>
    !! Screens the change of the density proposed by the mixing of the calling program,
    !! on its real-space grid (see environ_mixing). The density and the dielectric are
    !! those of the last update of the electrons. If applied is false, drho has not
    !! been changed and the calling program should use its own screening.
    !!
    !------------------------------------------------------------------------------------
    SUBROUTINE calc_screened_drho(this, nnr, drho, applied)
        !--------------------------------------------------------------------------------
        !
        IMPLICIT NONE
        !
        INTEGER, INTENT(IN) :: nnr
        !
        CLASS(environ_calculator), TARGET, INTENT(INOUT) :: this
        REAL(DP), INTENT(INOUT) :: drho(nnr)
        LOGICAL, INTENT(OUT) :: applied
        !
        INTEGER :: niter
        REAL(DP) :: error
        REAL(DP), ALLOCATABLE :: aux(:)
        !
        TYPE(environ_main), POINTER :: main
        TYPE(environ_setup), POINTER :: setup
        !
        CHARACTER(LEN=80) :: routine = 'calc_screened_drho'
        !
        !--------------------------------------------------------------------------------
        !
        main => this%main
        setup => main%setup
        !
        applied = .FALSE.
        !
        IF (.NOT. (setup%lmixing .AND. this%updating)) RETURN
        !
        CALL env_start_clock('env_mixing')
        !
        IF (nnr /= setup%system_cell%nnr) &
            CALL io%error(routine, "Inconsistent size of the density", 1)
        !
        ASSOCIATE (cell => setup%environment_cell, &
                   rho => main%environment_electrons%density%of_r, &
                   eps => main%static%epsilon%of_r)
            ! current on the device or on the host, wherever the solver finds it
            !
            IF (setup%ldoublecell) THEN
                ALLOCATE (aux(cell%nnr))
                !
                CALL setup%mapping%to_large(nnr, cell%nnr, drho, aux)
                !
                CALL screen_density_change(cell, rho, eps, aux, niter, error, applied)
                !
                IF (applied) CALL setup%mapping%to_small(cell%nnr, nnr, aux, drho)
                !
                DEALLOCATE (aux)
            ELSE
                CALL screen_density_change(cell, rho, eps, drho, niter, error, applied)
            END IF
            !
        END ASSOCIATE
        !
        IF (io%lnode .AND. io%verbosity >= 1) WRITE (io%debug_unit, 1000) niter, error
        !
        CALL env_stop_clock('env_mixing')
        !
1000    FORMAT(" Screening of the density change: ", I4, " iterations, residual ", E10.2)
        !
        !--------------------------------------------------------------------------------
    END SUBROUTINE calc_screened_drho
    !------------------------------------------------------------------------------------
    !
    !------------------------------------------------------------------------------------
END MODULE class_calculator
!----------------------------------------------------------------------------------------
