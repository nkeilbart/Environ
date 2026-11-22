#----------------------------------------------------------------------------------------
#
# Copyright (C) 2018-2025 ENVIRON (www.quantum-environ.org)
#
#----------------------------------------------------------------------------------------
#
#     This file is part of Environ version 3.1.1
#
#     Environ 3.1.1 is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 2 of the License, or
#     (at your option) any later version.
#
#----------------------------------------------------------------------------------------
#
# CMake build of the Environ libraries as part of the Quantum ESPRESSO build
#
#     cmake -DQE_ENABLE_ENVIRON=INTERNAL -DENVIRON_ROOT=<path to this directory> <QE>
#
# The libraries are compiled with QE compilers, flags and preprocessor definitions,
# so no separate configure step is needed. Standalone builds still use configure/make.
#
#----------------------------------------------------------------------------------------

if(NOT COMMAND qe_add_library)
    message(FATAL_ERROR
        "This CMakeLists.txt builds Environ inside the Quantum ESPRESSO CMake build "
        "(-DQE_ENABLE_ENVIRON=INTERNAL -DENVIRON_ROOT=<Environ dir>). "
        "For a standalone build use ./configure and make.")
endif()

###########################################################
# env_util : utilities (MPI wrappers, clocks, error handling)
###########################################################
file(GLOB env_util_src CONFIGURE_DEPENDS UtilXlib/*.f90)
qe_enable_cuda_fortran("${env_util_src}")
qe_add_library(env_util ${env_util_src})

add_library(env_util_c UtilXlib/cptimer.c)

target_link_libraries(env_util
    PUBLIC
        env_util_c
        qe_mpi_fortran
    PRIVATE
        qe_openmp_fortran)

###########################################################
# env_fft : FFT modules, thin renames of the FFTXlib of QE
# (the bundled FFTXlib copy is only for standalone builds)
###########################################################
qe_add_library(env_fft interfaces/qe_fftxlib.f90)

target_link_libraries(env_fft
    PUBLIC
        qe_fftx)

###########################################################
# env_src : Environ
###########################################################
file(GLOB env_src_src CONFIGURE_DEPENDS src/*.f90)
qe_add_library(env_src ${env_src_src})

target_link_libraries(env_src
    PUBLIC
        env_fft
        env_util
        qe_mpi_fortran
    PRIVATE
        qe_openmp_fortran)

qe_install_targets(env_src env_fft env_util env_util_c)
