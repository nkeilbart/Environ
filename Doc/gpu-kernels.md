# Grid kernels: numerical agreement and reproducibility

This note records where the kernels that generate functions on the real-space grid
(soft-sphere boundary, smeared ions) differ numerically from the loops they replaced,
how large the differences were measured to be, and what to change if exact agreement
with the stored-coordinate arithmetic is ever required. It also explains why two runs
of the same CPU binary can give different last digits, which has a separate cause.

## What the kernels do differently

The kernels are in `src/function_erfc.f90` (`erfc_*` routines under "GENERATION ON THE
GRID") and `src/function_gaussian.f90` (`gaussian_density_kernel`,
`gaussian_gradient_kernel`). Compared with the loops they replaced:

1. **Positions are computed, not read.** The original loops call
   `cell%get_min_distance`, which reads the position of a grid point from
   `cell%coords(:, ir)` and applies `displacement` and `minimum_image`. The kernels
   call `cell_grid_distance` (`src/cell.f90`), which computes the position from the
   index of the point, as `ir2coords` does, and then applies the same displacement and
   minimum-image steps written out with scalar expressions. The mathematics is the
   same; the order of the floating-point operations is not, so the distance can differ
   in its last digits.

2. **Only a box of points is visited.** `cell%grid_box` returns the grid indices
   that can lie within the cutoff of a function, and the kernels loop over that box
   instead of the whole grid. Every visited point still goes through the same test on
   the distance as before, and points outside the box are beyond the cutoff, where the
   function is exactly constant. This changes which points are visited, not the value
   at any point. Each MPI process restricts the loop to the planes it owns
   (`cell_box_owned`).

3. **The soft-sphere boundary is built sphere by sphere** (`erfc_product_boundary`),
   and its force term is integrated where it is computed
   (`erfc_gradient_times_others_integral`), instead of through whole-grid temporaries.
   The products and sums are therefore accumulated in a different order.

4. **On the device,** `EXP`, `SQRT` and the divisions are those of the device, and the
   error function is evaluated by the routines in `src/tools_math.f90` that are
   marked `!$acc routine seq`.

## Measured differences from the original loops

Reference: the original whole-grid loops with stored coordinates. Other side: the
kernels. Both were evaluated in the same run on the same input and compared element
by element. Boundary and density figures are the largest difference in any element
divided by the largest absolute value in the array; force figures are absolute.

| Quantity | CPU (gfortran 15.2) | GPU (nvfortran 26.11) |
|---|---|---|
| Smeared-ion Gaussians (density) | 1.3e-14 | 2e-16 |
| Soft-sphere boundary function | 1.5e-14 | 1.3e-15 |
| Gradient of the boundary | 1.9e-14 | 5e-11 |
| Laplacian of the boundary | 4e-14 | 4e-11 |
| Surface derivative (`dsurface`) | 1.1e-11 | 1.3e-11 |
| Force integrals | 1.0e-16 Ry/bohr | 6.4e-16 Ry/bohr |

Inputs: every input of the two test suites (`tests/`), plus cells chosen to stress
the box logic: a 20 bohr cube, cells barely larger than the cutoff, triclinic, 60 and
130 degree skewed, hexagonal, a slab, and atoms far outside the cell. CPU runs used 1,
3 and 4 MPI ranks; GPU runs used 1 rank.

Reading of the table:

- The boundary function, the Gaussians and the force integrals agree at rounding
  level.
- The derivatives agree to about 1e-11, which is more than rounding. The probable
  cause, **not isolated by a dedicated test**, is the hard cutoff of the function: at
  the cutoff radius (`erfc_cutoff`, 5 spreads beyond the width) the gradient is still
  about exp(-25) = 1.4e-11 and is then set to zero. A grid point that sits on that
  radius can fall inside with one way of computing its position and outside with the
  other. This truncation is in the original code; the kernels only expose it through
  last-digit differences in the distance.
- With gfortran part of the last-digit difference comes from floating-point
  contraction (fused multiply-add), which the compiler applies differently to the two
  forms of the same expression. Building with `-ffp-contract=off` is the way to
  separate that from a real change when comparing two versions on the CPU.

### Electrostatic force on the smeared ions

`force_fft` sums over the G-vectors of each ion in the kernel `calc_force_fft`. On the
host the terms are added in the original order and the result is identical to the
original loop. On the device the sum is a reduction, so the order differs: over the 55
calls of the test suite the largest difference is 4.4e-14 of the largest force
component. To get the original order on the device as well, remove the
`!$acc parallel loop` directive in front of the loop over the G-vectors in
`calc_force_fft` (`src/core_fft.f90`); the loop then runs on the host and needs
`!$acc update host(auxg)` in front of it.

### Force of a boundary that depends on the core electrons

For an electronic boundary in 'full' mode with Gaussian cores,
`calc_force_of_dboundary_dions` in `src/boundary_electronic.f90` no longer stores the
derivative of the boundary with respect to the position of an ion on the grid. The
gradient of the core is generated on the device, and the kernel `sccs_core_force`
multiplies it by the derivative of the switching function and accumulates the integral
with the derivative of the energy and the spurious force, where the original code made
three whole-grid statements, `update_modulus`, `integrate` and three `DOT_PRODUCT`
per ion on the host. The sums are accumulated in the loop, so they can differ from
`DOT_PRODUCT` in the last digits; total forces of the two tests that use this mode are
identical to the printed digits on both builds. To go back, remove the binding of
`force_of_dboundary_dions` in `environ_boundary_electronic`: the general procedure of
`class_boundary` is then used.

### What was compared with what

Two kinds of check were made during the work, and they should not be confused:

- **Kernel against kernel.** When the box (`grid_box`), the sphere-by-sphere product
  and the in-place force integral were introduced, each new kernel was compared with
  the previous whole-grid kernel. Those comparisons show that the box and the
  restructuring lose no point; they say nothing about the original loops.
- **Kernel against the original loops.** The table above. This is the measurement
  that states the deviation from the code before the port.

## Why positions are computed

Reading stored coordinates inside the kernels would require `cell%coords` and
`cell%ir` on the device: 3 reals and 1 integer, 28 bytes per grid point, for each cell
(twice that when the environment cell differs from the system cell). Computing the
position from the index needs no device memory. The differences above were judged
acceptable on that basis.

## How to switch the kernels to stored coordinates

If agreement with the stored-coordinate arithmetic becomes necessary:

1. **Put the coordinates on the device.** In `src/cell.f90`, at the end of
   `update_environ_cell_coords`, add
   `!$acc enter data copyin(this%coords, this%ir)` (or `!$acc update device(...)` if
   they are already present, since the routine is called again when the cell
   changes). In `destroy_environ_cell`, add
   `!$acc exit data delete(this%coords, this%ir)` before the `DEALLOCATE` statements.

2. **Add a distance routine that reads them.** Next to `cell_grid_distance`, add a
   routine with `!$acc routine seq` that takes the stored position of the point
   (`coords(:, ir)`) and `ir(ir)` instead of `ngrid`, `step` and `origin`, and returns
   `r`, `r2` and `physical`. Its arithmetic must repeat `displacement` followed by
   `minimum_image` exactly: `r = coords - pos`; the `dim`/`axis` projection;
   `s = MATMUL(r, bg)`; `s = s - FLOOR(s)`; `r = MATMUL(at, s)`; then the search over
   `corners(:, 2:8)`. The second half of `cell_grid_distance` is already that
   sequence with the products written out; keep the same order of operations as
   `MATMUL` if bit-for-bit agreement on the CPU is the goal.

3. **Change the kernels.** Every call of `cell_grid_distance` in
   `src/function_erfc.f90` and `src/function_gaussian.f90` is inside a kernel that
   receives `ngrid`, `step`, `origin` as plain arguments from a driver. Pass
   `cell%coords` and `cell%ir` from the drivers instead (as whole arrays: mapping a
   section of an array next to the whole array fails on the device as "partially
   present"), add them to the `present(...)` or data clauses of the kernels, and call
   the new routine. `cell%grid_box` and `cell_box_index` are unaffected: they only
   choose the points.

4. **Measure again.** Reinstate the original loops next to the kernels in a
   temporary build (they are in the history of `src/function_erfc.f90`,
   `src/function_gaussian.f90` and `src/boundary_ionic.f90` before the commit
   "Generate erfc functions on the grid with OpenACC kernels"), evaluate both in the
   same call, and print the number of differing elements and the largest difference,
   reduced over the MPI ranks:
   `SUM(MERGE(1, 0, a /= b))` and `MAXVAL(ABS(a - b)) / MAXVAL(ABS(b))`.
   Run both test suites and cells of the kinds listed above on the CPU and GPU
   builds, with more than one rank on the CPU.

What this would and would not achieve:

- On the CPU the distances become those of the original code, provided the compiler
  contracts the two copies of the arithmetic in the same way (check with
  `-ffp-contract=off`). The different order of accumulation in the product and in the
  force integral (item 3 of the first section) remains.
- On the GPU the result still would not be bit-for-bit equal to the CPU result,
  because `EXP` and the error function are evaluated by different code.

## The parabolic correction reads stored displacements

The kernels of the parabolic periodic-boundary correction (`src/core_1da.f90`,
`parabolic_*_kernel`) do not follow the choice made above. They read the displacement
of each grid point from the origin of the correction from the stored array `x`, on
the CPU and on the device, where `update_origin` keeps a copy of it: 8 bytes per grid
point for a slab, 24 for an isolated system.

The reason is that this correction is discontinuous half a cell away from its origin.
A grid point that lies on that plane has two periodic images at the same distance,
and a displacement recomputed from the index can differ from the stored one in the
last digit and select the other image. A first version that computed the positions
on the device differed from the original at such points by up to 12 percent of the
largest value of the potential (71 of 1619 calls over the test suites), which is not
a rounding difference. The functions of the first section are continuous at their
cutoff to within exp(-25), so they do not have this problem.

Measured against the original array expressions, in the same run, on the points
owned by the process (both test suites, plus two inputs that combine the fixed-point
solver with the correction, isolated and slab, for the gradient):

| Quantity | CPU (gfortran 15.2) | GPU (nvfortran 26.11) |
|---|---|---|
| Correction of the potential | identical | identical |
| Multipoles of the charges | identical | 5e-12 relative |
| Correction of the gradient | 2e-16 relative | 1e-16 relative |

On the device the multipoles are sums in a different order. For a slab only the
component of the dipole and of the quadrupole along the axis is computed there, the
only one the correction uses. The last-digit difference of the gradient is present
on both builds and was not traced further; the arithmetic is the same, and the
multiplication and the addition that were in separate loops are now in one.

The Gouy-Chapman-Stern correction (`gcs_*_kernel`) is built on the parabolic one and
reads the same stored displacements. Against the original routines, in the same run
(the two runs of `tests/pw_gcs` and the same two with `electrolyte_linearized`
switched): potential within 1e-16 relative on the CPU (identical in all but one
call) and 4e-16 on the GPU; gradient within 1e-17 on the CPU and 2e-19 on the GPU.
On the device the average of the potential beyond the boundary with the electrolyte
is a sum in a different order, and `EXP` and `LOG` are those of the device.

The Mott-Schottky correction (`ms_potential_kernel`, and the parabolic kernel for
its gradient) is treated in the same way. Against the original routines, in the same
run (the two runs of `tests/pw_ms`): potential identical on the CPU and within 2e-16
relative on the GPU; gradient within 2e-16 on the CPU and 1e-17 on the GPU. The
combined Mott-Schottky and Gouy-Chapman-Stern correction (`ms-gcs`) is treated in
the same way (`msgcs_*_kernel`, and the parabolic kernel for its gradient); the
quantities of the Mott-Schottky model that follow are still computed on the host from
the corrected potential. Against the original expressions, in the same run, on the
`ms_gcs` example (`examples/qe/pw/ms_gcs`), the only input that uses it: potential
identical on the CPU and within 1e-16 relative on the GPU, gradient within 2e-16 and
2e-17, multipoles identical and within 6e-14.

The gradient of the `ms-gcs` correction has no dipole term. The original routine
declared its dipole with bounds `0:3` and read element `slab_axis`, which the
multipoles never set for a slab along z: it was zero with both compilers, so the term
was absent in practice, and the example was produced that way. With the dipole term
(bounds `1:3`) the example converges to about -49 V instead of -0.22 V. The kernel is
now called with an explicit zero. Whether the term should be there is a question
about the model, not about this port.

The array `x` is now set to zero when it is allocated. Its elements for the points
that are not physical, or not owned by the process, were never assigned before.

## Fields kept on the device

The G-vectors, their squared moduli and the correction to the Coulomb kernel are
placed on the device when they are generated and stay there
(`cell_device_keep`/`refresh`/`release` in `src/cell.f90`). Before that the Poisson
kernel copied two of them at every call, which was 53 to 78 percent of everything
Environ uploaded.

The fields of the electronic (SCCS) boundary, and the fields of a dielectric built on
such a boundary, also stay on the device from one SCF step to the next:

- `boundary_of_density` builds the boundary on the device and no longer copies it
  back. It sets `fields_on_device` and marks each field as out of date on the host
  (`device_mark_stale`, the flag `host_stale` of `environ_density` and
  `environ_gradient`).
- `dielectric_of_boundary` then runs its kernels on the device from those fields and
  keeps its own results there in the same way; `dielectric_of_potential` computes the
  gradient of the potential on the device and only brings back the polarization
  charge and the boundary term.
- Host code that reads one of these fields first calls `device_sync_host` on it, which
  copies it from the device only if it is out of date; `boundary%sync_host` and
  `dielectric%sync_host` do it for all the fields of the object. Only what is read on
  the host is copied, once per update.

**Rule for new code:** anything that reads `of_r` of a field of the boundary
(`scaled`, `dscaled`, `d2scaled`, `gradient`, `laplacian`, `dsurface`) or of the
dielectric (`epsilon`, `depsilon`, `gradlog`, `gradient`, `factsqrt`) on the host must
sync it first. Nothing fails if it does not: it reads the values of an earlier step.
To find such a place, add to `device_mark_stale` of both types, under
`#if defined(_OPENACC)`, a statement that sets `of_r` to NaN
(`ieee_value(1.D0, ieee_quiet_nan)`), build the GPU binary and run the test suites: a
missed sync then gives NaN instead of plausible numbers. This was done for this change
and no output contained a NaN.

Boundaries that are built on the host side (soft spheres, system, solvent-aware) keep
their fields current on the host and their flags unset. Their dielectric is built on
the host and then copied to the device, where the solvers and `of_potential` use it;
its host copies stay current. When whole fields are printed (`verbose >= 3`) the
electronic boundary is handled in this way too.

The sqrt-preconditioned solvers (`generalized_sqrt`, `linearized_pb_sqrt`) do all
their set-up on the device and read no field of the dielectric on the host. The other
solvers sync what they read at their entry points.

Only fields that are read on the device stay there. The second derivative of the
switching function and the modulus of `gradlog` are deleted once used, and the
electronic boundary of an electrolyte, which is read on the host, keeps nothing
(`keep_fields` is set for the solvent only): `scaled` and `dscaled` are copied back.
On the 32-water grid (108x108x160) about 18 arrays of the size of the grid remain,
roughly 270 MB.

Building the dielectric on the device changes its fields at rounding level (2e-15
relative, see below), because `EXP` and `LOG` are those of the device. Total energies
of the test suites move by 1e-7 Ry or less, except three runs with a slab or external
charges that move by 1.4e-7, 1.0e-6 and 2.8e-6 Ry.

### The potential and the charges between the solver and `of_potential`

With a dielectric, `calc_venviron` sets `velectrostatic%device_keep` and places the
charge density on the device before the solve. The sqrt-preconditioned solvers then
leave the potential on the device (`device_leave`: the values are copied to the host,
the copy on the device stays, flag `device_kept`), and `of_potential` finds both
there. `calc_venviron` removes them again right after `of_potential`
(`device_release`), so nothing outlives the step.

Here host and device hold the same values, unlike the fields above: the copy on the
device is only valid while the host array is not written. Code that changes the
potential on the host after a solver returned it must call `device_release` first, as
`calc_velectrostatic` does for the nested solvers. To switch this off, remove the
assignment to `device_keep` in `calc_venviron` (`src/calculator.f90`).

### The potential of the cavity

For an electronic (SCCS) solvent boundary that keeps its fields on the device,
`calc_venviron` puts the potential of the cavity together there
(`cavity_potential_kernel` in `src/calculator.f90`): surface term, volume term and
dielectric term are added and multiplied by the derivative of the boundary in one
loop, and only the result is copied to the host. The contribution of the dielectric
from `of_potential` stays on the device for it and is never copied to the host; the
derivative of the surface and the derivative of the boundary are no longer synced to
the host at every step.

The kernel is used when there is no confinement, no solvent-aware correction and no
electrolyte boundary, and the dielectric term (if any) comes from `of_potential`
with the fields of the dielectric on the device (`cavity_on_device`). In every other
case the original statements run on the host, as before.

Against the original statements, in the same run, every element of the potential of
the cavity (32 runs of the test suites, about 250 calls per build): identical with
gfortran and with nvfortran on the device. To switch it off, make `cavity_on_device`
return `.FALSE.`.

## Where the kernels of the dielectric run

`dielectric_of_boundary` (`src/dielectric.f90`) is written as plain-array kernels
without work arrays. They run on the device when the boundary keeps its fields there,
and as ordinary loops otherwise: when the fields live on the host, copying them to the
device and back at every call costs more than the loops. For 32 water molecules (96 atoms) on a
108x108x160 grid: 19 ms per call offloaded with copies, 9 ms as host loops, 32 ms
before the kernels.

The kernels that update the derivatives of the solvent-aware interface
(`sa_*_kernel` in `src/boundary.f90`) were host loops for the same reason: against the
original statements, in the same run, identical with gfortran and within 1e-16
relative with nvfortran. They are now offloaded, because `solvent_aware_boundary`
places everything it works on (local interface, probe, filling function, derivatives
of the interface and of the convolution) on the device once, for its duration, and
copies the fields of the boundary back at the end. The filling function, the
interface, the modulus of the gradient of the convolution and the derivative of the
surface are computed by kernels too (`sa_fill_kernel`, `sa_d2fill_kernel`,
`sa_interface_kernel`, `sa_modulus_kernel`, `sa_dsurface_kernel`), with the operations
of the statements they replace in the same order; on the device `EXP` and the error
function of the filling function are those of the device. Total energies and forces of
the `pw_solvent-aware` tests are identical to the host loops to the printed digits on
both builds. A solvent-aware electronic (SCCS) boundary is itself built on the device
as well (`boundary_of_density` in `src/boundary_electronic.f90`): its hessian is
computed and chained there (`sccs_chain_hessian`, and the trace and surface derivative
in `calc_dsurface` of `src/boundary.f90` when called with `on_device`), and all its
fields are brought to the host at the end of the step; they are not kept on the device
between steps. The interface function, its gradient, laplacian, hessian and surface
derivative are not copied to the host by the build: it sets `sa_handover`, and
`solvent_aware_boundary`, which `update` calls right after it, finds them on the device
and copies the corrected fields to the host. To switch the hand-over off, set `lhand`
to `.FALSE.` in `boundary_of_density`. Energies and forces of the tests are again
identical to the printed digits on both builds. To build it on the host as before, set
`ldevice = .NOT. this%solvent_aware` in `boundary_of_density`. A solvent-aware
soft-sphere boundary with the 'lowmem' derivatives is built sphere by sphere on boxes
of grid points like the other soft-sphere boundaries (`erfc_product_boundary`, which
returns the hessian of the product to it); energies and forces of its test are
identical to the original procedure to the printed digits on both builds. To go back,
restore `.AND. .NOT. this%solvent_aware` in the test of `boundary_of_functions`
(`src/boundary_ionic.f90`) that selects the product. To go back to host loops, remove the `device_enter` calls in
`solvent_aware_boundary`: the kernels then copy their arguments at every call, which
is slower than the original loops, so remove their directives as well.

The corrected hessian is only read by `sa_dsurface_kernel` and is deleted afterwards.
The probe is computed again only if the cell or its origin changes.
With FFT derivatives `boundary_of_density` computes none for a solvent-aware boundary,
and places none on the device:
`solvent_aware_boundary` takes them from the corrected interface.

Against the original whole-array expressions, in the same run, every element of every
field (42 runs of the test suites with a dielectric, uniform and with regions, both
kinds of boundary): within 1e-15 relative with gfortran and 2e-15 with nvfortran. The
loops evaluate the same expressions point by point, which lets the compiler combine
operations that were in separate array statements.

## Newton step of the Poisson-Boltzmann solver

`pb_newton` (`src/solver_newton.f90`) computed the electrolyte charge and the
screening of the next step with about fifteen whole-array statements per ion type and
three work fields, on the host, between two inner solves that run on the device.
`newton_update_kernel` does the same operations point by point, in the same order, in
one loop, and `newton_total_kernel` forms the charge of the linearized problem. The
charges, the interface function of the electrolyte, the electrolyte charge and the
copy of the previous potential stay on the device for the whole iteration; the total
charge and the screening are copied to the host, where the inner solver reads them.

What differs from the original statements:

- The residual `v - vold` is not stored. Its sum of squares and the integral of the
  electrolyte charge are accumulated in the loop instead of by `DOT_PRODUCT` and
  `SUM`, so they can differ in the last digits. They decide when the iteration stops
  and are printed; they do not enter the potential.
- On the device `EXP` and the power of the Boltzmann factor are those of the device.

Measured on the `pw_electrolyte` system with `electrolyte_linearized = .false.`
(120^3 grid, with and without a maximum concentration, 12 and 27 inner solves): total
energy, total force and the number of Newton steps of every solve are identical to
the original statements to the printed digits with gfortran and with nvfortran on the
device; the printed accuracy of one solve of four differs in the second digit with
nvfortran (8.8e-9 and 9.0e-9) and in none with gfortran. To go back, restore the
loop body of `pb_newton` from the commit before this section was added.

## Field-aware boundary: what is restructured and what is not

Of the four routines of the field-aware ionic boundary (`src/boundary_ionic.f90`),
the two that run in the SCF loop work on the boxes of the soft spheres and keep no
sphere on the grid: `calc_ion_field` (the flux of the field through each sphere) and
`calc_dion_field_drho` (its derivative with respect to the density). Against the
original routines, in the same run, on the field-aware test: ion field within 6e-15
relative with gfortran and 5e-15 with nvfortran, its density derivative within 9e-16
and 4e-16 on every grid point.

The two routines of the forces, `calc_ion_field_partial` and
`calc_field_aware_dboundary_dions`, keep the algorithm of the original code: they
still generate every sphere over the whole grid and keep one array per ion, and their
cost grows with the square to the cube of the number of ions. Only the heaviest part
of `calc_ion_field_partial` was moved, without changing what is computed: for every
pair of ions the hessian of the potential of the smeared ion, the hessian of the soft
sphere and their integrals stay on the device (`fa_hessian_flux`), work fields that
are written in full are not set to zero, and the flux of each sphere, which was
integrated but never used, is not computed. The integrals are accumulated in the loop
instead of by `DOT_PRODUCT`. On the field-aware test (3 atoms, 144^3 grid) the forces
are identical to the original code to the eight printed digits on both builds, and the
time in `calc_fenviron` on the GPU build went from 2.17 s to 1.40 s; about half of
what is left is `calc_field_aware_dboundary_dions`, which runs on the host as before
(the derivative of an error function with respect to its width has no kernel).

The routines were not restructured further because the forces they produce do not
agree with the energy. Finite
differences on the molecule of `tests/pw_field-aware` (`pw.in` with `fa-ss.in`), SCF
converged to 1e-10, GPU build, atom 1 displaced by +-0.01 bohr:

| | Direction | Finite difference | Reported force | Difference |
|---|---|---|---|---|
| `field_aware = .TRUE.` | x | 0.003210 | 0.002740 | 15% |
| | y | -0.017318 | -0.014863 | 14% |
| `field_aware = .FALSE.` | x | 0.003215 | 0.003265 | 1.5% |
| | y | -0.017336 | -0.017450 | 0.7% |

(forces in Ry/bohr). The same molecule without the field-aware scaling agrees to about
one percent, which is what this kind of check gives here, so the disagreement is
specific to the field-aware forces. The finite-difference forces are almost the same
with and without the scaling: in this test it hardly changes the energy, yet it
changes the reported force.

Two statements of `calc_field_aware_dboundary_dions` are the likely place, though no
corrected expression has been derived or tested:

- `aux%of_r = aux%of_r + local(j)%of_r` adds the other spheres to the derivative of
  one sphere with respect to its width, where `calc_dboundary_dions` multiplies the
  gradient of one sphere by the others;
- `partial%of_r = partial%of_r * auxg%of_r` multiplies the derivative of the boundary
  with respect to the ion by the field-aware term, where a chain rule would add the
  two. When the scaling of every ion is inactive (field below `field_min` or above
  `field_max`) that term is zero and the contribution of the boundary to the force
  vanishes.

The expressions of these routines were not changed: the behaviour is the one of the
original code.
To repeat the check, run the test input with `conv_thr = 1.D-10` at the original
positions and with the x (or y) coordinate of the first atom changed by +0.01 and
-0.01 bohr, and compare `-(E(+) - E(-)) / 0.02` with the force printed for that atom;
then do the same with `field_aware = .FALSE.`. If the forces are corrected, the two
routines can be restructured like the other two: every term of
`calc_ion_field_partial` contains the gradient or the hessian of one sphere, so it
lives on the box of that sphere, and the hessian of the potential of a smeared ion,
which is now transformed once for every pair of ions, only depends on one of them.

## Speed and memory

Whole `pw.x` runs with QE 7.6. "Before" is the code with the CMake build inside QE but
without the kernels, built in the same way. GPU: NVHPC 26.11, RTX 5080, 1 rank. CPU:
GCC 15.2, 4 ranks. Shortest of three runs (one run for "before", except the first
line), on an otherwise idle machine. The first two cases are 32 water molecules (96
atoms) on a 108x108x160 grid. The GPU memory is the peak of the whole run, QE included.

| Case | GPU before | GPU now | CPU before | CPU now | GPU memory before | now |
|---|---|---|---|---|---|---|
| SCCS boundary | 26.7 s | 4.4 s | 16.8 s | 14.3 s | 4943 MB | 5339 MB |
| Soft spheres | 403 s | 5.3 s | 156 s | 27.5 s | 5040 MB | 5273 MB |
| Solvent-aware, SCCS | 104 s | 6.5 s | 47.2 s | 34.5 s | 2090 MB | 2588 MB |
| Field-aware, soft spheres | 27.8 s | 3.8 s | 13.2 s | 7.8 s | 1986 MB | 2231 MB |
| Linearized PB, SCCS | 11.6 s | 2.2 s | 7.1 s | 6.1 s | 1511 MB | 1837 MB |

Before the kernels nearly all of Environ ran on the host also in the GPU build, with one
process. Soft spheres gain on the CPU as well, because each sphere is evaluated only on
its box. The highest peak memory of a CPU rank is not larger than before in these runs.

## Peak memory of the CPU build

With the kernels the CPU build reports a higher peak memory on an SCCS run with a
surface term (32 water molecules (96 atoms), 108x108x160 grid, 4 ranks: 2641 MB before the
kernels, 2763 MB after), although no array was added. The difference is freed memory
that the C library keeps on its heap, not memory in use: with a fixed threshold for
separate mappings (`MALLOC_MMAP_THRESHOLD_=131072` in the environment) the same
binary peaks at 2614 MB, below the original code, at the price of 15% more run time.

The trigger was the work array of `calc_dsurface_fft` with the six components of the
hessian (22 MB per rank here): glibc raises the size up to which it serves requests
from the heap to the largest block freed so far, up to 32 MB, and the hessian of nine
components that the original code allocated was above that limit. The work array is
now two arrays of three components, the size of a gradient, which brings the peak to
2724 MB. The remaining 83 MB are the same effect from the other work arrays and
depend on the grid size; they were not pursued.

## CPU runs are not reproducible to the last digit

Two runs of the same CPU binary on the same input can give energies that differ by
1e-7 to 1e-5 Ry. On a 96-atom water box with soft spheres, runs of one unchanged
commit differed by up to 8e-6 Ry; in a set of 24 small cases run twice with the same
binary, 19 were identical to the printed digits and 5 differed by 1e-8 to 1.3e-6 Ry.
Among the small tests, `tests/pw_mt` with `neutral.in` and `dielectric-default.in`
shows it within seconds. This predates the kernels and does not come from Environ:

- QE's FFTW3 driver (`FFTXlib/src/fft_scalar.FFTW3.f90` in the QE tree) creates its
  plans with `FFTW_MEASURE`. FFTW then times several algorithms at start-up and keeps
  the fastest; the winner can change from run to run, and different algorithms round
  differently. Every FFT can therefore differ in its last digit between runs.
- Environ's iterative solvers stop when a residual falls below a tolerance. A
  last-digit difference can change the iteration at which they stop, which turns
  1e-15 into 1e-7 to 1e-5 Ry in the energy. Plain QE without Environ, with the same
  binary, agreed to printed precision.
- Ruled out by test: uninitialized memory (`MALLOC_PERTURB_`), address randomization,
  and the number of MPI ranks (1 rank also varies).
- The GPU build is reproducible: it uses the device FFT library.

Consequences: CPU energies of two commits can only be compared down to about 1e-5 Ry
with a normal build. Element-by-element checks made inside one run are not affected.

### An example where it shows: `ms_gcs`

The `ms_gcs` example converges its SCF to 1e-12 and then adjusts the charge of the
slab in an outer loop until two Fermi levels match. Last-digit differences change the
number of outer steps. Four runs of the same CPU binary (4 ranks) took 3 to 5 SCF
runs and ended at -0.219, -0.226, -0.225 and -0.228 V; the first SCF energy was the
same in all of them. With `FFTW_ESTIMATE` four runs were identical in every energy,
every step count and the final potential (-0.22501498 V). The reference output
shipped with the example (-0.229 V) is one sample of such a spread. The GPU build
gives the same result at every run.

### Workaround for validation runs

Build QE with deterministic planning, in the QE source tree:

```
sed -i 's/FFTW_MEASURE/FFTW_ESTIMATE/g' FFTXlib/src/fft_scalar.FFTW3.f90
cmake --build <build directory> --target pw
git checkout -- FFTXlib/src/fft_scalar.FFTW3.f90
```

`FFTW_ESTIMATE` chooses the algorithm from a fixed rule without timing anything. With
this build the test above gave identical energies and identical `environ.debug` files
over six runs on 1 rank and six on 4 ranks, and the 96-atom system gave identical
energy and total force over three runs. Rebuild after the `git checkout` to return to
the normal binary. The effect of `FFTW_ESTIMATE` on run time was not measured, so
this is meant for validation, not production.

### Not investigated

With deterministic planning the `pw_mt` test above gives -34.29501263 Ry on 1 rank and
-34.29500093 Ry on 4 ranks (1.2e-5 Ry apart). This is presumably the same sensitivity
of the solver's stopping point, to the parallel layout instead of the FFT plan, but
it has not been confirmed.
