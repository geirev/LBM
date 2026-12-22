# Release notes

### December 2026 — STL-based urban geometry

Added support for importing urban geometry from binary and ASCII STL files, enabling simulations of realistic city
environments without hard-coded building configurations. The implementation includes automatic coordinate
translation, independently configurable buffer zones in all three spatial directions, grid-dimension validation,
and a `stl_info` utility for inspecting STL files and configuring the computational domain. The discretized
elevation is cached in `elevation.uf` to accelerate subsequent model initializations, with automatic regeneration
when the STL geometry, grid dimensions, grid spacing or buffer configuration changes.

### December 2026 — Improved restart I/O and reduced host memory usage

The restart routines have been updated to use unformatted stream I/O for the distribution functions, avoiding the
limitations associated with large sequential Fortran records. GPU–host transfers are performed one horizontal
plane at a time, substantially reducing temporary host memory requirements. Additional header and file-size
validation improves restart robustness, while the reader retains support for compatible legacy restart files.

## December 2026 — MPI correctness, regression testing, and diagnostics

### MPI correctness and communication

Corrected the distribution of initial perturbations, turbine velocity interpolation across tile boundaries, and
the population halo exchanges required by the wall boundary conditions. Communication has been reduced by
combining the macroscopic halo exchanges used for turbine interpolation and restricting the additional
wall-related exchanges to the required populations where applicable. The general halo exchange is retained for
other boundary configurations. Performance gains on separate GPUs remain to be established.

### Regression testing

Regression testing now supports a global reference file independent of the MPI domain decomposition, allowing
serial and MPI simulations to be compared against the same reference. Diagnostics include the global mean and
maximum absolute errors, the global coordinates of the maximum error, and the mean and maximum errors for each
global lateral plane in `testing_misfit.dat`. Tests with one and two tiles show agreement at approximately
single-precision roundoff, with mean absolute errors of order 1e-8 and maximum errors below 1e-6.

### Timing diagnostics

Reorganised the timing framework to provide more comprehensive routine-level measurements, with separate elapsed
times for initialisation, time stepping and finalisation. MPI runs report rank-0, mean and maximum timings across
ranks. Overlapping turbulence-generation subtimers are reported separately to avoid double counting, and
unaccounted time-stepping time is reported explicitly.

### Scalar advection

Introduced specialised predictor and corrector kernels for single-scalar advection, while retaining generic
kernels for multiple tracers. This reduces register usage and provides a modest performance improvement in the
short regression tests.

### Time averaging and turbulence intensity

The time-averaging routines now use Welford's online algorithm to compute velocity means and variances, improving
numerical accuracy during long single-precision LES simulations without increasing GPU memory requirements.
Averaging counters are reset after finalisation.

The diagnostic variable `Ti` now represents dimensionless, resolved three-component turbulence intensity: the root
mean square of the three velocity fluctuations divided by the local time-averaged horizontal wind speed. For
example, `Ti=0.10` corresponds to 10%. Existing postprocessing should no longer divide `Ti` by the mean velocity.
Values are set to zero in solid cells and where the mean horizontal speed is at or below 0.1 m/s; such points
should be masked when interpreting turbulence intensity.

### Diagnostic output corrections

Corrected turbulence-intensity halos across MPI tiles, Tecplot variable ordering and column indexing, and NetCDF
metadata for `Ti`. The velocity statistics are time averaged, while density, potential temperature and tracer
concentrations in the averaged output remain instantaneous. The latest averaging changes have passed numerical and
source-level checks; CUDA compilation and MPI execution validation remain to be completed.

## December 2026 — GPU kernel and inflow turbulence performance improvements

The CUDA Fortran LBM kernels have been substantially optimised through compact second- and third-order Hermite
representations, reuse of second-order moments in the Vreman SGS model, fused collision and regularisation,
analytical exact-difference forcing integrated into the collision kernel, and warp-based streaming and macroscopic
moment calculations. Diagnostic halo management has also been consolidated in the diagnostic routine.

The CPU-based inflow turbulence generator has also been optimised using precomputed spectral amplitudes,
persistent FFTW plans, and OpenMP parallel sections for the three velocity components. Optional reproducible
random-phase generation supports regression testing.

### Build and runtime configuration

- CUDA Fortran is now enabled by default (`CUDA=1`), alongside OpenMP (`MP=1`). A GPU build requires only `make -j8 CASE=12`; for GPU MPI use `make -j8 CASE=2 MPI=1
  GPU_ARCH=cc80`. Use `CUDA=0` for NVIDIA Fortran CPU builds. `GFORTRAN=1` automatically disables CUDA, even if `CUDA=1` is supplied (e.g., `make -j8 CASE=12
  GFORTRAN=1`). `GFORTRAN=0` selects NVIDIA Fortran on Linux; macOS automatically selects GNU Fortran before compiler and flag selection. Add `MP=0` for a build
  without OpenMP. The default GPU architecture remains `ccnative`. Plain `make` or `make help` displays the available cases and options; specify `CASE` to build. Clean
  before switching build configurations.

- OpenMP is now enabled by default (`MP=1`) for CPU and CUDA builds. Use `MP=0` for a build without OpenMP and
  clean before switching settings.
- The inflow turbulence generator explicitly requests three OpenMP threads, one for each velocity component, and
  disables dynamic team-size adjustment. External OpenMP environment variables are not required for this region.
  Thread affinity and placement remain under runtime or scheduler control.
- For OpenMPI GPU runs, use `mpirun -np 2 --map-by slot:PE=3 --bind-to core --report-bindings boltzmann` (adjust
  the rank count to `ntiles`). MPI binding is set by the launcher, not by the internal OpenMP configuration. An
  optional `lbmmpi` shell function is documented in [README.md](README.md).
- For GPU jobs submitted through Slurm, reserve three CPU slots per task by adding the following directive to the
  job script:

  ```bash
  #SBATCH --cpus-per-task=3
  ```

  For MPI runs, retain one rank per configured tile and use `srun --cpu-bind=cores boltzmann` where supported by
  the site and ensure CPU binding allows the requested team to execute. See [README.md](README.md) for compilation
  and runtime instructions.
- The `reproducible_turbulence` input flag defaults to `F` and is automatically enabled for regression tests
  (`ltesting=T`). It uses reproducible random-phase generation while retaining parallel component calculations.
- A one-thread-per-cell fused streaming alternative was tested but was slower than the retained warp-based kernel
  (10.05 versus 6.21 s in the short regression test).  The population-first array layout is retained.

A subsequent short regression run in a clean terminal, without explicit OpenMP environment settings, measured
0.86555 s for turbulence generation, compared with 0.86808 s with explicit settings. The mean and maximum absolute
errors against the reference were 1.1156e-8 and 7.6741e-7, respectively. These results support the default runtime
configuration on the laptop; the actual team size should be checked in the startup diagnostic. This is a separate
test from the long benchmark below, and does not establish MPI performance on the cluster.

### Performance benchmarks

Eight Git commits were benchmarked on the RTX 5090 Laptop GPU using the same ALM simulation configuration and GPU
performance setting. Historical commits were instrumented with timer 19 where necessary, without changing the
numerical algorithms. All commits used `CUDA=1 CASE=7`; the final commit additionally used `MP=1` with three
OpenMP threads. All timings below are measured in seconds, without GPU-power or turbine-cost normalisation. The
new measurements supersede the previous estimated timing corrections.

| Commit | Optimisation | Postcoll | Forcing | Drift + macrovars | Turbulence | Total | Speedup |
|---|---|---:|---:|---:|---:|---:|---:|
| `7954705` | Baseline (optimised turbine forcing) | 321.27 | 117.00 | 134.28 | 65.35 | 686.43 | 1.00x |
| `fb07dd3` | Compact Hermite tensors and Vreman | 147.32 | 142.19 | 138.47 | 64.47 | 542.81 | 1.26x |
| `f474b0c` | Fused collision and regularisation | 148.63 | 145.10 | 138.98 | 64.67 | 547.64 | 1.25x |
| `6925c99` | Analytical forcing | 148.44 | 145.54 | 138.19 | 64.36 | 546.66 | 1.26x |
| `c0eedf2` | Fused collision and forcing | 158.72 | — | 144.12 | 63.63 | 417.66 | 1.64x |
| `4bce341` | Warp-based drift and macrovars | 148.80 | — | 131.53 | 65.67 | 396.62 | 1.73x |
| `bf73eb5` | Updated diagnostic halos | 149.14 | — | 131.53 | 65.23 | 396.27 | 1.73x |
| `514f941` | Optimised turbulence generator | 146.08 | — | 130.81 | 10.94 | 337.50 | 2.03x |

A dash indicates forcing is included in the postcollision kernel. Total is the accumulated main-routine timing,
including initialisation and turbulence generation.

### Independent wall-clock measurements

| Commit | Time stepping (s) | Elapsed (s) | Elapsed speedup |
|---|---:|---:|---:|
| `7954705` | 685.80 | 697.44 | 1.00x |
| `fb07dd3` | 542.18 | 553.84 | 1.26x |
| `f474b0c` | 547.02 | 558.64 | 1.25x |
| `6925c99` | 546.03 | 557.57 | 1.25x |
| `c0eedf2` | 417.04 | 428.71 | 1.63x |
| `4bce341` | 396.00 | 407.75 | 1.71x |
| `bf73eb5` | 395.64 | 407.39 | 1.71x |
| `514f941` | 337.23 | 349.22 | 2.00x |

### Computational components

| Component | Baseline (s) | Final (s) | Time reduction |
|---|---:|---:|---:|
| Collision and forcing | 438.28 | 146.08 | 66.7% |
| Drift and macrovars | 134.28 | 130.81 | 2.6% |
| **Combined LBM kernels** | 572.56 | 276.90 | 51.6% |
| Turbine calculations | 11.38 | 11.17 | 1.9% |
| Boundary conditions | 12.74 | 13.60 | -6.8% |
| Tracer advection | 14.65 | 14.96 | -2.1% |
| Buoyancy forcing | 6.49 | 6.68 | -3.1% |
| Turbulence forcing and application | 2.62 | 2.96 | -13.0% |
| Turbulence generation | 65.35 | 10.94 | 83.3% |
| **Total simulation** | **686.43** | **337.50** | **50.8%** |

Negative reductions indicate increased measured execution time. The compact Hermite implementation reduced postcollision time by 54.1%. Fusing collision and forcing
reduced their combined cost by 46.0% relative to the preceding commit. The warp-based drift and macrovars merger reduced their combined cost by 8.7% relative to its
immediate predecessor; concurrent changes in postcollision timing cannot be attributed to the merger alone. The intermediate collision/regularisation fusion slightly
increased runtime.

The final turbulence optimisation reduced timer 19 from 65.23 to 10.94 s relative to the preceding commit (5.96x speedup), accounting for 54.29 s of the 58.77 s
overall improvement in that step. Turbulence generation now accounts for 3.2% of the total accumulated time, compared with 9.5% at the baseline. The final subtimers
31–34 are diagnostic sums across component work and may overlap under OpenMP; they must not be added to the main-routine total.

Overall, the combined LBM kernels are **2.07 times faster**, turbulence generation is **5.98 times faster**, and the complete simulation is **2.03 times faster**
(50.8% less accumulated execution time). Independent elapsed time decreased from 697.44 to 349.22 s (2.00x speedup). The baseline already includes earlier turbine
forcing optimisations, which are not included in these speedups.

These are single-run measurements; small timing differences may reflect GPU execution variability. The final comparison includes both algorithmic changes and enabling
OpenMP, so it does not isolate their individual contributions. Diagnostic output and MPI communication were inactive, so their performance and correctness are not
established by these benchmarks.


### MPI CPU binding and shared-GPU regression tests

A short CASE 7 test compared one tile with two MPI tiles on the same RTX 5090 Laptop GPU. The two-tile build retained the global grid dimensions. The following timings
are in seconds and are separate from the long single-tile benchmarks above.

| Component | One tile | Two tiles, default binding | Two tiles, no binding | Two tiles, three cores/rank |
|---|---:|---:|---:|---:|
| Postcollision | 7.228 | 3.586 | 3.595 | 3.553 |
| Drift and macrovars | 6.544 | 5.506 | 5.699 | 5.675 |
| Turbulence generation (19) | 0.866 | 2.160 | 1.402 | 1.437 |
| FFT (33, overlapping subtimer) | 0.941 | 2.555 | 1.079 | 1.094 |
| Turbine deposition | 0.067 | 3.809 | 2.571 | 3.813 |
| MPI halo communication | — | 1.815 | 1.712 | 1.776 |
| Total accumulated time | 17.518 | 21.391 | 20.832 | 21.028 |

Allocating three cores per rank reduced the accumulated FFT subtimer by 57.2% relative to default MPI binding, consistent with CPU contention under the default
binding. Removing binding gave similar turbulence timings. Explicit allocation is recommended for predictable CPU resources; the small difference in total time between
the two alternatives does not establish a performance advantage.

The two-tile run remains slower overall on the shared GPU. Turbine deposition and distribution warrant further MPI profiling. The apparent reduction in collision
timing must be interpreted cautiously: per-rank timers and GPU synchronisation can redistribute waiting time. Independent elapsed times, rank-wise timings and repeated
runs are needed to establish actual throughput. These tests do not establish strong scaling across separate GPUs or validate cluster performance. Comparisons assume
identical physical inputs and timestep counts.

## Nov 2026 — Vertical inflow shear, bottom wall model, and actuator-line smearing correction

### Vertical inflow profile and bottom wall model

- Set `wind_profile` to `T` in `infile.in` to apply a neutral logarithmic vertical profile at the inflow. The prescribed inflow speed is the reference speed at `zref`,
  and `z0` sets the surface roughness length. Both heights are specified in metres. The generated profile is written to `uvel_shear.dat`.
- Set `wall_model` to `T` with a free-slip lower boundary, for example `kbnd=22` for free slip at both vertical boundaries. The wall model uses the local horizontal
  velocity at the first fluid node and a logarithmic wall law to compute surface shear stress. It applies the stress as a horizontal force that opposes the flow in the
  first fluid layer.
- The profile and wall model are controlled independently on the `wind_profile, wall_model, zref, z0` line in `infile.in`.

### Actuator-line near-wake smearing correction

- Added the Meyer Forsting near-wake correction for the actuator line model. It corrects the sampled axial and tangential velocities at the blade sections for the
  effect of Gaussian force spreading before evaluating the blade forces.
- The default CUDA implementation uses an explicit update. It uses the previous time step's induced-velocity correction to predict circulation at the current step and
  evaluates the corresponding correction without nonlinear iterations. The CPU implementation uses the iterative method.
- The turbine input has separate logical switches for smearing correction and Prandtl tip loss. The smearing correction applies to the actuator line model.

If you are reusing an older `infile.in`, generate a fresh template in a separate run directory and transfer your settings. The input reader expects the new fields in order.

### Build configuration and scripts

- Select a predefined grid and MPI tile layout at build time with `CASE=N`. From `src/`, plain `make` or `make help` prints the available cases and build options. The
  case table is generated from `mod_dimensions.F90` by `bin/list_cases.awk`.
- CUDA builds use `GPU_ARCH=ccnative` by default. Set `GPU_ARCH=cc80` for A100 or `GPU_ARCH=cc120` for RTX 5090 when targeting a specific architecture.
- The Makefile calls `bin/mksource.sh` to generate the source lists and `bin/mkdepend.pl` to generate Fortran module dependencies. `make tags` uses `bin/tags.sh` to
  generate Vim-compatible Fortran tags with Perl.

## Aug 2026 — Second update: Generalized turbine model, external turbine definitions, and turbine control

The turbine implementation has been substantially generalized and reorganized. Hard-coded blade geometry and aerodynamic data have been removed, turbine-type
properties have been separated from the state of individual turbines, and turbine geometry and airfoil data are now read from external files. The turbine controller
has also been extended to include rotor-speed and collective-pitch control in addition to yaw control.

### Blade geometry and turbine definition

- Added a turbine definition file (`turbine_def.in`) containing rotor dimensions, blade geometry, aerodynamic twist, operating parameters, and references to the
  corresponding airfoil files.
- Blade geometry is defined by blade-element length (`DC`), radial position (`RELM`), chord, twist, and associated airfoil file.
- Added consistency checks to ensure that blade elements start at the hub radius and terminate at the specified rotor radius.
- Blade geometry is read in physical units and automatically converted to lattice units during initialization.
- Turbine-type properties such as rotor and blade geometry are stored globally in `mod_turbine_def` and shared by all turbines of the same type.

### Airfoil database

- Airfoil polars are stored in individual text files, with one aerodynamic lookup table for each blade element.
- Each file contains a four-column table:

  ```text
  # angle[deg]    Cl      Cd      Cm
  ```

- Comment lines beginning with `#` or `!` are ignored.
- The number of aerodynamic data points in each airfoil file is detected automatically, while `nrd` specifies the maximum permitted table size.
- Airfoil tables are automatically transferred to the GPU during initialization.
- Removed the previous `nfoil()` mapping; each blade element now directly references its aerodynamic lookup table.

### Turbine and actuator-model configuration

- Farm-wide turbine and actuator-model settings are read from `infile.in`.
- `actuator_model` selects between the actuator line model (`0`) and rotating actuator disk model (`1`).
- `nazim` specifies the number of azimuthal sampling points per radial position for the rotating actuator disk model.
- Prescribed RPM, tip-speed ratio, pitch angle, tip-loss model, and controller parameters are specified as common turbine-model parameters.
- Each turbine is assigned an individual number, name, hub position, yaw angle, and tilt angle.
- Hub coordinates are specified directly as physical `(x,y,z)` coordinates in meters rather than grid indices, making turbine placement independent of grid resolution.

### Turbine control

The original yaw controller introduced in the previous August update has been integrated into a more general turbine-control framework.

- `localwind=0`: use the yaw angle specified for each turbine in `infile.in`.
- `localwind=1`: control each turbine using its locally resolved upstream wind.
- `localwind=2`: align the turbines using the externally prescribed inflow direction.
- For local control, the resolved velocity is averaged over an upstream sampling plane and may be low-pass filtered to reduce sensitivity to turbulent fluctuations.
- Yaw motion is limited by a specified maximum yaw rate and yaw deadband.
- If a target tip-speed ratio (TSR) is specified, rotor RPM is dynamically adjusted to maintain that TSR below rated conditions.
- Rotor speed is limited to the specified rated RPM.
- Above rated conditions, collective blade pitch is adjusted to regulate aerodynamic power toward the specified rated turbine power.
- Pitch control is constrained by minimum and maximum pitch angles and a maximum pitch rate.
- Aerodynamic power is obtained from the resolved actuator forces and rotor torque and fed back to the pitch controller.
- Controller updates are performed at the specified `dtcontrol` interval rather than every CFD timestep.
- Each turbine is controlled independently and can therefore respond to local wake-induced variations in wind speed and direction.

### Internal implementation

- Removed all hard-coded NREL 5 MW blade geometry and aerodynamic tables.
- Separated turbine-type properties from individual turbine state.
- `turbine_t` now contains only quantities associated with an individual turbine, such as name, hub position, rotor phase, yaw, tilt, angular velocity, and pitch angle.
- Blade geometry, rotor properties, operating limits, and aerodynamic data are stored globally in `mod_turbine_def`.
- Actuator-point data are constructed from the shared turbine definition and the instantaneous state of each turbine.
- The same blade geometry and aerodynamic force calculations are used by both the actuator line and rotating actuator disk models.

### Example `turbine_def.in`

```text
rotorradius   = 75.0         ! [m]
hubradius     = 2.00         ! [m]
nrchords      = 25
nrd           = 150
ratedrpm      = 12.1         ! [rev/min]
ratedpower    = 6.0e6        ! [W]
pitch_min     = 0.0          ! [deg]
pitch_max     = 30.0         ! [deg]
pitchrate_max = 8.0          ! [deg/s]

Foil          DC      RELM     Chord       Twist      foilfile
foil_1   3.28949   3.64474    3.5000   54.654600    af_1.dat
...
foil_25  0.65790  76.67135    0.7140   -3.632710    af_25.dat
```

### Example airfoil file

```text
# angle[deg]      Cl          Cd          Cm
-180.0      -0.00100     0.60000     0.00000
...
   0.0       0.02315     0.00972    -0.01284
...
 180.0       0.00100     0.60000     0.00000
```

### Updated turbine section in `infile.in`

```text
# Turbine definitions
 2                ! nturbines       : Number of turbines
 NREL6MW          ! turbname        : Turbine type
 0                ! actuator_model  : Actuator line (0), actuator disk (1)
 36               ! nazim           : Number of azimuthal points per radius in ADM
 1                ! localwind       : 0-infile yaw, 1-local upstream wind, 2-external wind direction
 1.0              ! dtcontrol       : Controller update interval [s]
 0.3              ! yawrate_max     : Maximum yaw rate [deg/s]
 2.0              ! yaw_deadband    : Yaw-controller deadband [deg]
 3.0              ! filter_time     : Local-wind filter time scale [s]
 0.0              ! pitchangle      : Prescribed collective pitch angle [deg]
 8.95             ! turbrpm         : Prescribed turbine RPM
 0.00             ! tipspeedratio   : Target TSR; if > 0, overrides prescribed RPM
 0                ! itiploss        : Tip loss: 0-none, 1-Prandtl, 2-Shen

# Turbine number/name and hub position [m], yaw and tilt [deg]
 1 T1 250.0  480.0  90.0  0.0  0.0
 2 T2 250.0  680.0  90.0  0.0  0.0
```


## Aug 2026 — Boundary-condition rewrite, yaw control, and rotating actuator disk model

### Boundary conditions

- Reworked the inflow/outflow boundary conditions in both the `i` and `j` directions to support time-varying inflow directions over the full 0–360° range.
- Boundary faces automatically switch between inflow and outflow according to the instantaneous flow direction.
- Added smooth transitions between inflow and outflow treatment near changes in boundary orientation.
- Updated corner treatment for consistency with the directional inflow/outflow conditions.

### Turbine yaw control

- Introduced local yaw control for individual turbines.
- Added three yaw modes through `localwind`:
  - `0`: use the prescribed turbine yaw angles.
  - `1`: align each turbine using the locally resolved upstream wind direction.
  - `2`: align turbines using the externally prescribed inflow direction.
- Added controller update interval, maximum yaw rate, yaw deadband, and local-wind filtering parameters.
- The yaw-control implementation was subsequently incorporated into the more general turbine controller described in the second August update above.

### Rotating actuator disk model

- Added a rotating actuator disk model (ADM-R) as an alternative to the actuator line model (ALM).
- ADM-R uses the same blade geometry, airfoil data, and aerodynamic force calculation as the ALM, but distributes the blade forces over multiple azimuthal sample points at each radial position.
- Added an input option for selecting ALM or ADM-R.
- The number of ADM-R azimuthal sampling points is controlled by `nazim`.

### Corrections

- Fixed a drag-sign error in the turbine blade-force calculation.

## (Jan 2026): Code upgraded to allow for MPI parallelization and buoyancy forcing
**Previous version**
  - As this release is a major upgrade, I may have introduced some issus. The previous operational code is stored under the ```version_gpu``` branch.
  - The Netcdf diagnostics dump needs an update for use with MPI tiles and the Buoyancy (potential temperature) variable.

**MPI parallelization**
  - Historical build syntax (before CUDA became enabled by default): To use MPI, compile with MPI=1. (```make -B MPI=1 CUDA=1``` for multiple GPU boards, and ```make -B MPI=1``` for multiple CPUs).
    The MPI parallelization should scale almost linearly on multiple CPUs and GPUs, and is much more efficient than using OPEN-MP.
  - The MPI parallelization splits the model domain into a number of tiles in the ```j```-direction.
  - Edit mod_dimensions where ```ny``` is now the local tile dimension, and ```nyg``` is the global grid dimension in the ```j```-direction.
    And note that ```nyg = nrtiles x ny```.
  - I have completely rewritten the actuatorline model for MPI parallelization, allowing blades and forces to intersect tile boundaries.
    You can also add a tilt and yaw angle to the rotor in the infile.in where the format for turbines is slightly updated.
  - Restart and diagnostic files now include the tile number in the file name, e.g., ```tec_0002_020050.plt``` and ```restart_0002_020050.uf```,
    which refer to a diagnostic file and a restart file for tile number 2 at the timestep 20050. For plotting, you will now have to read multiple
    files per timestep. For consistency, all runs, also without MPI parallelization, include a tile number in the file name (0000 in the non-MPI case).
    Due to the larger number of output files, I am now dumping them in directories: output, restart, and testing
  - To start an MPI simulation to run on 4 GPUs or 4 CPUs, type
```text
   ulimit -s unlimited (when running on CPUs)
   mpirun -np 4 boltzmann
```

**Buoyancy forcing**
  - infile.in now includes additional lines specifying if buoyancy forcing is included and if the atmospheric boundary layer is stable, neutral, or unstable.
```text
 # Atmospheric boundary layer
 2                ! iablvisc      : mode for ABL (0-none, 1-mechanical layer, 2-bouyancy scheme)
 400.0            ! ablheight     : height of ABL in meters
 1                ! istable       : Stability of ABL when iablvisc=2 (1=stable, 0=netural, -1=unstable)
```
  - When including buoyancy forcing, the model includes an additional macroscopic potential temperature variable that is advected and diffused by solving
    an advection-diffusion equation using an RK2 method with upstream spatial differences for the advection term. Input to the advection-diffusion solver is
    the macroscopic fluid velocities and the eddy diffusivity calculated from tau, but with some constraints introduced for stability.
  - The buoyancy force is a global force applied in every grid point (which adds to the computational cost).
  - The stable case uses Dirichlet boundary conditions on inflow and the closed boundaries, and a radiation condition for the outflow.
  - The unstable case uses periodic conditions in the x direction, a Neumann condition for heat flux on the surface boundary, and a Dirichlet condition for
    constant temperature at the top boundary.

**Notes**
  - The forcing_apply currently uses only second order Hermite expansion for saving some cpu time. Revert to 3rd order in case of instabilities
    related to strong forces.

  - Note also the minor change in infile.in where I replaced lnodump with ldump and where ldump needs to be true for saving diagnostics and restart files.
```text
 T                ! ldump         : Saving of diagnostics and restarts files
```

## (Oct 2025) The latest pushes have been major upgrades. Speedup is now around 100 on GPU relative a single CPU core.
  - The code uses pointers to switch beteen f1 and f2 every second timestep. This allows for a significant simplification
    for the implementation of boundary conditions and reduces the load on the GPU for the postcoll routine.
  - postcoll now replaces fequil2, regularization, vreman and collisions, which are all done in one common kernel.
  - The actuatorline model was a mess, and I have now cleaned it up and tested it again.
  - I have changed the format of the infile.in. Also, if there is no infile.in present, running boltzmann will generate one for you.
  - I have developed a relatively robust test environment. If you activate ltesting in infile.in the code will dump the whole distribution function
    f in a file at the end of the simulation e.g., ```testing000200.uf``` if you run 200 time-steps. All subsequent 200 time-steps runs will then compute the
    difference between the latest simulations and the reference ```testing000200.uf``` file. A tolerance of (RMSE=0.1E-06 and MAXERR=0.1E-05) are acceptable in
    single precision.
