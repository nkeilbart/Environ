!----------------------------------------------------------------------------------------
!
! Copyright (C) 2018-2025 ENVIRON (www.quantum-environ.org)
!
!----------------------------------------------------------------------------------------
!
!     This file is part of Environ version 3.1.1
!
!     Environ 3.1.1 is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 2 of the License, or
!     (at your option) any later version.
!
!----------------------------------------------------------------------------------------
!
! FFT modules of Environ when it is compiled as part of Quantum ESPRESSO.
!
! Each module has the name and the public entities of the corresponding module in
! the FFTXlib copy bundled with Environ, but only renames the entities of the FFTXlib
! of the host QE. Environ then shares the FFT drivers, backends and GPU support of
! QE, and the bundled copy is not compiled.
!
! Only the entities used by Environ are exported.
!
!----------------------------------------------------------------------------------------
MODULE env_fft_types
    !------------------------------------------------------------------------------------
    !
    USE fft_types, ONLY: env_fft_type_descriptor => fft_type_descriptor, &
                         env_fft_type_init => fft_type_init, &
                         env_fft_type_deallocate => fft_type_deallocate, &
                         env_fft_stick_index => fft_stick_index
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_fft_types
!----------------------------------------------------------------------------------------
MODULE env_stick_base
    !------------------------------------------------------------------------------------
    !
    USE stick_base, ONLY: env_sticks_map => sticks_map, &
                          env_sticks_map_deallocate => sticks_map_deallocate
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_stick_base
!----------------------------------------------------------------------------------------
MODULE env_fft_ggen
    !------------------------------------------------------------------------------------
    !
    USE fft_ggen, ONLY: env_fft_set_nl => fft_set_nl
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_fft_ggen
!----------------------------------------------------------------------------------------
MODULE env_fft_interfaces
    !------------------------------------------------------------------------------------
    !
    USE fft_interfaces, ONLY: env_fwfft => fwfft, env_invfft => invfft
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_fft_interfaces
!----------------------------------------------------------------------------------------
MODULE env_scatter_mod
    !------------------------------------------------------------------------------------
    !
    USE scatter_mod, ONLY: env_scatter_grid => scatter_grid, &
                           env_gather_grid => gather_grid
    !
    IMPLICIT NONE
    !
    PUBLIC
    !
    !------------------------------------------------------------------------------------
END MODULE env_scatter_mod
!----------------------------------------------------------------------------------------
