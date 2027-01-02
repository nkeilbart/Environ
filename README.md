# Copyright (C) 2018-2025 ENVIRON (www.quantum-environ.org)

### This file is part of Environ version 3.1.1

    Environ 3.1.1 is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 2 of the License, or
    (at your option) any later version.

    Environ 3.1.1 is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more detail, either the file
    `License' in the root directory of the present distribution, or
    online at <http://www.gnu.org/licenses/>.

#

# Authors

| Name               | Institution                                                     |
| ------------------ | --------------------------------------------------------------- |
| Oliviero Andreussi | Department of Chemistry and Biochemistry, Boise State University|
| Francesco Nattino  | THEOS and NCCR-MARVEL, Ecole Polytechnique Federale de Lausanne |
| Iurii Timrov       | PSI Zurich and NCCR-MARVEL                                      |
| Ismaila Dabo       | Department of Materials Science and Engineering, Penn State     |
| Nicola Marzari     | THEOS and NCCR-MARVEL, Ecole Polytechnique Federale de Lausanne |
| Quinn Campbell     | Sandia National Labs                                            |
| Edan Bainglass     | PSI Zurich and NCCR-MARVEL                                      |
| Matthew Truscott   | Department of Physics, University of North Texas                |
| Gabriel Medrano    | Department of Physics, University of North Texas                |

#

# Compilation instructions for Environ module

    This distribution of the Environ module is intended for Quantum ESPRESSO.
    The steps below will cover the following:

    - configuration of QE and Environ
    - Environ compilation
    - QE compilation

    Note that Environ now uses its own FFTXlib and UtilXlib libraries modeled
    respectively after the FFTXlib and UtilXlib libraries of QE 6.7
    (except when it is compiled as part of the QE cmake build, see below)

    If there are any problems with the QE compilation step, look for solutions
    on the PW-forum, or refer to the Quantum ESPRESSO documentation and/or website:

      http://www.quantum-espresso.org/

# QE + Environ 3.1.1 Installation

    The following instructions refer to Environ 3.0 installed on QE >= 7.1
    For previous versions, please refer to the instructions on the website:

      https://environ.readthedocs.io/en/latest/install/install.html

#

## From Environ root:
#### Note: Environ root can not be a subdirectory of QE root unless it is inside QE/external

1. configure Environ with

   - `./configure --with-qe=<absolute_path_to_QE>`
   - the script will attempt to find the necessary libraries/compilers
     - if it fails, the user may need to manually modify `make.inc`

2. compile Environ with

   - `make -jN compile`
   - `N` = number of cores for compilation (default = 1)
     - if issues arise, retry with `N` = 1
#

## From QE root:

### using make

1. configure QE with

   - `./configure --with-environ=<absolute_path_to_Environ>`
   - the script will attempt to find the necessary libraries/compilers
     - if it fails, the user may need to manually modify `make.inc`

2. compile desired QE package with

   - `make -jN <package>`
   - `N` = number of cores for compilation (default = 1)
     - if issues arise, retry with `N = 1`
   - Environ supports the following QE packages: PW, CP, TDDFPT, XSpectra, NEB

### using cmake

1. create and navigate to a new directory (`build/` is a common choice)
2. generate build environment with

   - `cmake -DCMAKE_Fortran_COMPILER=<...> -DCMAKE_C_COMPILER=<...> -DENVIRON_ROOT=<absolute_path_to_Environ> ..`
   - more information can be found at https://gitlab.com/QEF/q-e/-/wikis/Developers/CMake-build-system

3. compile desired QE package as described above

Alternatively, Environ can be compiled as part of the QE cmake build, without a
separate Environ configure step. This builds the Environ libraries used by QE, not
the standalone programs in `programs/`, and is the only build with GPU support. QE 7.6 does not implement this option yet and
needs a small patch to `external/environ.cmake`, provided with Environ:

1. from the QE root, apply the patch with

   - `patch -p1 < <absolute_path_to_Environ>/install/qe-patches/qe-7.6-environ-internal.patch`

2. from the build directory, configure with

   - `cmake -DQE_ENABLE_ENVIRON=INTERNAL -DENVIRON_ROOT=<absolute_path_to_Environ> <...> ..`
   - in this mode Environ uses the FFTXlib and UtilXlib of QE (and so the FFT backend
     selected for QE) instead of its bundled copies, which `./configure` and `make`
     still use

Optional: `install/qe-patches/qe-7.6-environ-mixing.patch`, applied in the same way,
lets Environ screen the density mixing of `pw.x` (`env_mixing = .true.` in `environ.in`
together with `mixing_mode = 'local-TF'`). It is meant for metallic slabs in a solvent; for
molecules the SCF can become erratic, and `mixing_mode = 'plain'` is the safer choice.

If using cmake, modify the ESPRESSO_ROOT variable in the following files to reflect the build dir:

- Environ/tests/environment
- Environ/examples/qe/environment
###
#
# Uninstall Environ 3.1.1

From Environ root:

- `make clean`

- (OPTIONAL) `make veryclean` to also remove configuration files

---
