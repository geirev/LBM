# LBM quickstart

Choose a compiled grid, generate an input file in a separate run directory, then set the geometry, flow conditions and optional turbines. The examples
use the layout in [geirev/LBM](https://github.com/geirev/LBM) with the December 2026 updates. See [README.md](README.md) for installation details.

## 1. Build the model

Install GNU Make, Perl and FFTW development libraries (on Ubuntu, `libfftw3-dev`). Use NVIDIA HPC SDK with `nvfortran` for CUDA Fortran, or `gfortran`
for a CPU build. For CUDA with MPI, load a CUDA-aware MPI installation whose `mpif90` wrapper uses `nvfortran`.

```sh
git clone https://github.com/geirev/LBM.git
cd LBM
export LBM_ROOT="$PWD"
cd src
make help
make -j8 CASE=12
```

Plain `make` also shows the case table. Supply `CASE` explicitly to build. The executable is installed as `$HOME/bin/boltzmann` by default.

| Option | What it controls |
| --- | --- |
| `CASE=N` | Compile-time grid and tile layout in [src/mod_dimensions.F90](src/mod_dimensions.F90). |
| `CUDA=1`, `CUDA=0` | CUDA Fortran is enabled by default. Use `CUDA=0` for CPU builds. |
| `GPU_ARCH=...` | The default `ccnative` detects the local GPU. Use `cc80` for A100, `cc120` for RTX 5090, or `cc80,cc120` for both architectures. |
| `GFORTRAN=1` | GNU Fortran CPU build; automatically disables CUDA (even if `CUDA=1` is supplied). Example: `make -j8 CASE=12 GFORTRAN=1`. |
| `MP=1`, `MP=0` | OpenMP is enabled by default for CPU and CUDA builds. Use `MP=0` to disable it. |
| `MPI=1` | Build with the `mpif90` wrapper. Use for cases with multiple tiles. |
| `DP=1`, `D3Q19=1` | Double precision or D3Q19. The default is single precision with D3Q27. |
| `NETCDF=1`, `NCFDIR=/path/to/netcdf` | Build with NetCDF Fortran support and set its installation prefix if needed. |
| `BINDIR=/absolute/path` | Install the executable in a different directory. Useful for keeping builds for different cases. |
| `-j8` | Run up to eight build jobs. This controls compilation only, not runtime threads or MPI ranks. |

Run `make clean` in `src/` before changing the case or compiler flags. CUDA and OpenMP are enabled by default; explicitly use `CUDA=0` and `MP=0` to disable them. Other switches (`MPI`, `DP`, `D3Q19`, `NETCDF`) are tested for nonempty definitions: omit them to disable them rather than assigning `0`.

For a CPU build with NVIDIA Fortran, use `make -j8 CASE=12 CUDA=0`. For a single-core GNU Fortran build, use `make -j8 CASE=12 GFORTRAN=1 MP=0`. For CPU MPI builds, specify `CUDA=0 MPI=1` with NVIDIA Fortran or `GFORTRAN=1 MPI=1` with GNU Fortran, and use the appropriate compiler wrapper. On macOS, GNU Fortran is selected automatically; on Linux, `GFORTRAN=0` selects NVIDIA Fortran.

For a new grid, start from the closest preset or add a branch to `src/mod_dimensions.F90` and update its unknown-case error message. Set `nx`, `nz`,
the per-tile width `ny` and `ntiles`. The global width is `nyg = ntiles*ny`. Use `ntiles=1` for a non-MPI build. Choose the physical grid spacing
separately in `infile.in` and rebuild after changing dimensions.

## 2. Generate and edit `infile.in`

```sh
export PATH="$HOME/bin:$PATH"
mkdir -p "$HOME/lbm-runs"
cd "$HOME/lbm-runs"
mkdir city2-test
cd city2-test
boltzmann
```

With no `infile.in` present, `boltzmann` writes the template and stops before allocating the simulation grid. Run this step once directly, including
for an MPI executable, since template generation happens before MPI initialization. The template initially selects `city2` with zero turbines
regardless of the compiled case.

Edit the values in place. The reader expects positional records, so keep the section headers, line order and leading space before the averaging switch.
Keep labels after `!`. For an initial run, use `nt0=0`, a short `nt1` such as `100`, and `ldump=T`. Then run `boltzmann` again for a single-GPU or CPU
build. For a CPU run, set `ulimit -s unlimited` if needed and set `OMP_NUM_THREADS` to control the other OpenMP regions.

### OpenMP and inflow turbulence

With the default OpenMP build, the CPU-based inflow turbulence generator requests three threads automatically, one for each velocity component,
with dynamic thread adjustment disabled. No external OpenMP environment variables are required for normal GPU runs. Ensure that three CPU cores
are available to the process. The actual team size is reported when turbulence generation starts. With `MP=0`, turbulence generation is serial.
Thread affinity and placement are left to the runtime and scheduler.

The generator uses precomputed spectral amplitudes and persistent FFTW plans. Set `reproducible_turbulence=T` in the current input template
when repeatable random-phase generation is needed. The default is `F` for production runs; `ltesting=T` automatically enables reproducible
mode for regression testing. This does not imply bitwise-identical solutions across different hardware or compiler configurations.
When migrating older input files, generate a fresh template in a separate directory and transfer the settings, preserving record order.

The CUDA implementation also uses fused collision and forcing and warp-based streaming and macroscopic moment calculations.
See [RELEASE_NOTES.md](RELEASE_NOTES.md) for implementation details and benchmarks.

### Input options in template order

| Section | Values and units |
| --- | --- |
| Development | `ltiming` prints timing diagnostics. `ltesting` enables development checks on the final solution. `ldump` enables field diagnostics and restart writes. `ntx nty ntz` are GPU threads per block. Leave the template settings initially. `lmeasurements` enables predicted measurements for data assimilation experiments. |
| Experiment | `experiment` selects the solid geometry. Use `city`, `city2`, `city3`, `barcelona_2m`, `barcelona_3m`, `barcelona_4m` or `cylinder`. Use `windfarm` or another unrecognized name for a domain without solid objects. `ibgk=2` or `3` selects equilibrium order. `ihrr=1` enables regularization and `0` disables it. `ivreman=1` enables Vreman subgrid mixing and `0` disables it. The second value on that line is the mixing coefficient labelled `smagor` in the template. |
| Atmospheric boundary layer | `iablvisc=0` disables the ABL scheme, `1` selects the mechanical layer, and `2` includes buoyancy through potential temperature. `ablheight` is the ABL height in metres. For mode 2, `istable=1,0,-1` selects stable, neutral or unstable stratification. The vertical wind profile and wall stress have separate switches below. |
| Time stepping and output | `nt0=0` starts fresh. A positive `nt0` reads a checkpoint at that step and requires compatible grid and tile settings. `nt1` is the final step and must exceed `nt0`. `iout` and `irestart` are output and checkpoint intervals in steps. `iprt1 iprt2 dprt` add output every `dprt` steps at or before `iprt1` and at or after `iprt2`. Keep the intervals positive. The final step also writes diagnostics and a checkpoint when `ldump=T`. `itecout=0` writes full fields, `2` writes solution-only output alongside a separate grid, and `3` selects the full-field layout intended for NetCDF. The build flag `NETCDF=1` selects the NetCDF writer. |
| Boundary conditions | `ibnd`, `jbnd`, `kbnd` apply in the x, y and z directions. Use `0` for periodic or `1` for open inflow/outflow in x and y. Closed pairs use `11`, `12`, `21` or `22`, with the first digit for the lower face and the second for the upper face. A digit of `1` means no-slip and `2` means free-slip. For example, `kbnd=12` sets a no-slip ground and a free-slip top. |
| Inflow | `uini` is wind speed in m/s and `udir` is the direction the wind blows **toward**, measured in degrees from +x toward +y. At `0` the wind blows along +x. `wind_profile wall_model zref z0` enables logarithmic shear and bottom wall stress independently, with reference height and roughness length in metres. Use positive `zref` and `z0` for the log profile. Here `uini` is the speed at `zref`. For wall stress, use a free-slip bottom, for example `kbnd=22`. The next line contains `inflowturbulence turbulence_ampl nrturb` (switch, forcing amplitude, stored steps). Keep `nrturb` positive even when forcing is off. |
| Physical variables | Kinematic viscosity in m²/s, reference density in kg/m³, grid spacing `dx` in metres, and velocity conversion scale `C_u` in m/s. The timestep is `dx/C_u` and the reference lattice speed is `uini/C_u`. The program recommends a lattice inflow speed below 0.2. With shear or time-varying inflow, check peak speeds as well. |
| Averaging | `laveraging` enables field averages. `avestart` is the start threshold and `avesave` is the step at which averages are written. The accumulation uses steps strictly between the two. Choose `avestart < avesave <= nt1`. |
| Turbines | `nturbines=0` skips the rest of the turbine section. A positive value enables it and requires one row per turbine. See the turbine setup below. |

To prescribe time-varying inflow, place `uvel_time.dat` in the run directory with three whitespace-separated columns and no header: time in seconds (in
increasing order), wind speed in m/s and direction in degrees. The model interpolates between samples and holds the endpoint values outside the file's
time range. With `wind_profile=T`, the model writes the calculated shear profile to `uvel_shear.dat`.

## 3. Set up geometry or turbines

### Urban flow

- For a quick built-in example, use `CASE=12`, `experiment=city2` and `nturbines=0`. This grid has only two vertical cells and is suitable for a layout
  check. For a three-dimensional city setup, start from `CASE=11` with `experiment=city`, or configure a taller grid.

- For idealized buildings, adapt [src/m_city2.F90](src/m_city2.F90) or the other city routines. Specify the building footprint with global `i,j`
  indices and mark the occupied vertical layers in `blanking`. For a rectangular building, `blanking(i1:i2,j1:j2,1:kroof)=.true.` marks a solid from
  the first fluid layer through the roof. Keep your bounds within the interior grid and rebuild.

- For a rasterized city, `CASE=16` pairs with `experiment=barcelona_4m` and `bathymetry_4m.uf`. `CASE=17` pairs with `experiment=barcelona_2m` and
  `bathymetry_2m.uf`. Set the matching grid spacing in the input. Put the geometry file in the run directory. These masks must be supplied separately.
  The `barcelona_3m` selector similarly expects a matching compiled grid and `bathymetry_3m.uf`.

[src/m_read_bathymetry.F90](src/m_read_bathymetry.F90) reads two Fortran sequential unformatted records. The first contains the three integers
`nx,nyg,nz`. The second contains a logical array `blanking(0:nx+1,0:nyg+1,0:nz+1)`, including ghost layers. Use matching Fortran binary conventions
when writing the file. Set occupied interior cells to `.true.` and leave ghost cells `.false.`.

### Cylinder, airfoil or another solid body

For the built-in cylinder, build `CASE=14` with `MPI=1` and run with two ranks. For a single-GPU variant of the same global grid, add a preset with
`nx=400, ny=100, nz=5, ntiles=1`. In the input use `experiment=cylinder`, `nturbines=0`, and disable the atmospheric profile and wall stress for
uniform inflow. [src/m_cylinder.F90](src/m_cylinder.F90) sets the radius (seven cells), centre and span. Scale the physical diameter with `dx` or
change the radius in cells and rebuild. Use `kbnd=0` for a spanwise-periodic cylinder.

For an airfoil or another object, rasterize the shape into the same solid mask. For an extruded airfoil, mark the lattice points inside the closed
section polygon on each occupied spanwise plane. A new geometry routine can fill the global mask, following the cylinder example. Register its
`experiment` name in both MPI and serial branches of [src/m_solid_objects_init.F90](src/m_solid_objects_init.F90). For file-based geometry, register a
call to the existing mask reader with a new suffix and supply the matching `bathymetry_<suffix>.uf`. MPI distributes the global mask across tiles at
initialization. The built-in `experiment=airfoil` currently stops in both branches. [src/m_airfoil.F90](src/m_airfoil.F90) contains an older NACA 2412
example that can be adapted to populate the global mask.

### One or more NREL 5 MW turbines

Start with a turbine-sized grid such as `CASE=9` (one tile). Select `experiment=windfarm` for an open domain without buildings. From your run
directory, link the complete turbine definition directory so its blade geometry and airfoil polar files can be read together.

```sh
ln -s "$LBM_ROOT/NREL5MW" NREL5MW
ls NREL5MW/turbine_def.in
```

Update the turbine section in place. The example below fits the `CASE=9` grid at `dx=4 m`. It sets out two turbines along a +x inflow. For one turbine,
set the count to `1` and keep only the first turbine row.

```text
# Turbine-definitions
 2                             ! nturbines
 NREL5MW                       ! turbname (directory under run directory)
 0                             ! actuator_model
 36                            ! nazim
 1                             ! irotorcontrol
 0                             ! localwind
 1.0                           ! dtcontrol
 0.3                           ! yawrate_max
 2.0                           ! yaw_deadband
 3.0                           ! filter_time
 0.0                           ! pitchangle
 8.95                          ! turbrpm
 7.55                          ! tipspeedratio
 0.93                          ! powerloss
 F F                           ! Smearing Prandtl
# id name x[m] y[m] z[m] yaw[deg] tilt[deg]
 1 T1 250.0 480.0 90.0 0.0 0.0
 2 T2 900.0 480.0 90.0 0.0 0.0
```

| Value | Meaning |
| --- | --- |
| `turbname` | Directory containing `turbine_def.in` and the referenced polar files. All turbines share this definition. |
| `actuator_model`, `nazim` | `0` selects the actuator line and `1` the rotating actuator disk. `nazim` sets disk azimuthal sampling. |
| `irotorcontrol`, `pitchangle`, `turbrpm`, `tipspeedratio` | `0` is dynamic rotor speed and pitch control, `1` is fixed RPM, `2` targets TSR using local wind, and `3` targets TSR using prescribed inflow speed. Specify initial or imposed pitch in degrees and initial or fixed RPM. Modes 2 and 3 require positive TSR. |
| `localwind` | `0` uses the yaw angles in the turbine rows, `1` uses locally sampled upstream flow, and `2` uses the prescribed inflow direction. |
| `dtcontrol`, `yawrate_max`, `yaw_deadband`, `filter_time` | Control update interval (s), yaw rate limit (deg/s), yaw deadband (deg) and local wind filter time (s). |
| `powerloss`, `Smearing Prandtl` | Power multiplier for drivetrain and generator efficiency, followed on the next line by two independent logical switches. The first enables near-wake smearing correction for the actuator line, and the second enables Prandtl tip loss. |
| Turbine rows | Give each turbine a unique ID and name. Hub positions are global coordinates in metres. Yaw and tilt are in degrees. Leave room for the full rotor, force kernel and upstream sampling plane. |

## 4. Run with MPI (one or multiple GPUs)

Build with `MPI=1` (CUDA is enabled by default), select an architecture supported by the allocated GPUs, and launch exactly `ntiles` MPI ranks. The domain is split along y.
Every rank owns `nx × ny × nz` interior cells. Use a shared run directory and keep turbine links and input files accessible from every node.

For example, the 5 m Dudgeon preset uses eight ranks. Supply the farm layout and the physical inputs separately, including `dx=5 m`. For a smaller
two-rank turbine setup start from `CASE=10`.

```sh
cd "$LBM_ROOT/src"
make clean
make -j8 CASE=2 MPI=1 GPU_ARCH=cc80
```

For OpenMPI GPU runs, explicitly allocate three CPU cores per rank so that the three OpenMP turbulence threads are not restricted to a single core. For a two-tile case:

```bash
mpirun -np 2 --map-by slot:PE=3 --bind-to core --report-bindings boltzmann
```

Use the configured number of tiles for `-np`. The `--report-bindings` option can be omitted after verifying the allocation. MPI mapping and binding are established by the launcher before the executable starts; the internal OpenMP settings cannot override the MPI CPU allocation portably.

For convenience, add this optional function to `~/.bashrc` (and reload it with `source ~/.bashrc`):

```bash
lbmmpi() {
    mpirun -np "$1" --map-by slot:PE=3 --bind-to core boltzmann
}
```

Then use `lbmmpi 2` or `lbmmpi 8`, as appropriate. This avoids changing OpenMPI defaults for unrelated applications. Ensure sufficient allocated CPU cores and GPU memory. These settings are intended for GPU runs with OpenMP enabled; CPU-only runs may need a different allocation.

For the eight-tile Dudgeon example, use `lbmmpi 8` or the equivalent OpenMPI command. On a Slurm cluster, use the site's supported launcher. For example, an allocation with four GPUs per node can use one rank per GPU.

```sh
srun --nodes=2 --ntasks=8 --ntasks-per-node=4 --cpus-per-task=3 --gpus-per-task=1 --cpu-bind=cores --label boltzmann
```

For Slurm batch jobs with inflow turbulence, request three CPU cores per MPI rank (also for single-GPU jobs):

```bash
#SBATCH --cpus-per-task=3
```

Request the same CPU allocation in an interactive job. The three-thread turbulence team is configured internally; no OpenMP environment exports
are needed. For CPU-only simulations, configure `OMP_NUM_THREADS` separately to match the allocated resources for other parallel regions.
GPU counts, rank counts and launcher options must match the local cluster configuration. Verify CPU binding and the reported OpenMP team size at startup.

The executable maps node-local ranks to visible CUDA devices. Verify the rank, host and GPU assignments printed at startup. With per-task GPU
visibility, ranks on different physical GPUs can each print device `0`. If the machine has fewer GPUs than tiles, multiple ranks can share a GPU when
the scheduler exposes the same GPU set to those ranks. Their combined allocation must fit in GPU memory. For D3Q27 single precision, just the two
population arrays require about `2 × 27 × 4 × (nx+2) × (ny+2) × (nz+2)` bytes per rank. Allow extra memory for flow fields, halo exchange, and enabled
physics.

## 5. Check the first run

Review startup output for grid size, scaling, geometry, turbine positions and MPI mapping. When inflow turbulence is enabled in an OpenMP build, verify that the reported turbulence team size is three. Run a few timesteps and inspect the solid mask and flow
fields in `output/`. With `itecout=2` in a Tecplot build, load the grid file with the matching tile's solution files. With `itecout=0`, each full field
includes grid indices and the solid mask. Check turbine power and rotor-speed diagnostics for turbine runs. Restart files are under `restart/`. To
continue, keep a compatible build and input, set `nt0` to an available checkpoint step, and increase `nt1`.

## 6. Plotting
The current code version outputs Tecplot plt files read by tec360.

An alternative to Tecplot is the open-source program Paraview which also reads Tecplot files. However ensure that the option `tecout` is set to `0` to
dump full Tecplot files.

Note also the option to output netcdf files by setting `tecout` to `3` in `infile.in` and compiling with NETCDF=1.

