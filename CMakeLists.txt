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

# Backend of the bundled FFT drivers. Only the selected wrapper is compiled: the
# others are empty after preprocessing, which CMake Fortran scanning cannot see.
# This file is processed before QE resolves QE_FFTW_VENDOR=AUTO, and the bundled
# drivers have no backend for the FFTW copy that ships with QE.
if(QE_FFTW_VENDOR MATCHES "^(FFTW3|Intel_FFTW3|ArmPL)$")
    set(env_fft_backend FFTW3)
elseif(QE_FFTW_VENDOR STREQUAL "Intel_DFTI")
    set(env_fft_backend DFTI)
elseif(QE_FFTW_VENDOR STREQUAL "IBMESSL")
    set(env_fft_backend ESSL)
else()
    message(FATAL_ERROR
        "Environ needs an explicit external FFT library: set QE_FFTW_VENDOR to "
        "FFTW3, Intel_DFTI, Intel_FFTW3, ArmPL or IBMESSL (now: ${QE_FFTW_VENDOR}).")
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
# env_fft : FFT drivers
###########################################################
file(GLOB env_fft_src CONFIGURE_DEPENDS FFTXlib/*.f90)
list(FILTER env_fft_src EXCLUDE REGEX "fft_scalar\.(FFTW3|DFTI|ESSL|SX6)\.f90$")
list(APPEND env_fft_src ${CMAKE_CURRENT_SOURCE_DIR}/FFTXlib/fft_scalar.${env_fft_backend}.f90)
if(NOT QE_ENABLE_CUDA)
    # modules in these files exist only with __CUDA
    list(FILTER env_fft_src EXCLUDE REGEX "fft_scatter(_2d)?_gpu\.f90$")
endif()
qe_enable_cuda_fortran("${env_fft_src}")
qe_add_library(env_fft ${env_fft_src})

target_link_libraries(env_fft
    PUBLIC
        env_util
        qe_mpi_fortran
    PRIVATE
        qe_ext_fft
        qe_openmp_fortran)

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
