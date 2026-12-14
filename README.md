# Lattice-Boltzmann-Model
This repository contains a 3D implementation of a Lattice-Boltzmann model on a D3Q19 or D3Q27 lattice for high Reynolds number flow.
I (Geir Evensen) have received support from [EQUINOR](https://www.equinor.com), the [UrbanAIR](https://www.urbanair-project.eu/) project,
and [NORCE](https://www.norceresearch.no) while developing the code.

The Fortran code supports serial and OpenMP CPU execution, as well as CUDA Fortran on NVIDIA GPUs. MPI supports distributed runs on CPUs and GPUs. The code uses single precision by default and can also be built in double precision. CUDA and OpenMP are enabled by default (`CUDA=1`, `MP=1`).

The collision operator is a single relaxation time with relaxation to a third-order Hermite expansion of the equilibrium distribution similar to the approach taken by
[Jacob et al (2018)](https://hal.science/hal-02114308) and [Feng et al, (2018)](https://doi.org/10.1029/2020MS002107), but excluding the hybrid regularization using
finite differences that I did not yet need.  It is also possible to use the code for viscous flow without regularization and turbulence closure, and using a
second-order BGK expansion.

The turbulence closure scheme is the one described by [Vreman (2004)](https://doi.org/10.1063/1.1785131).

The model supports periodic and closed no-slip or free-slip boundaries in all three directions, and open inflow/outflow boundaries in the horizontal directions. Atmospheric runs can use a logarithmic vertical inflow profile and apply a wall stress at the free-slip bottom boundary.

The code allows solid bodies within the domain, for example to simulate flow around an airfoil or a cylinder.

Wind-farm simulations support multiple turbines with external blade geometry and airfoil data, rotor yaw and tilt, and dynamic turbine control. The code provides an actuator line model with an optional near-wake smearing correction and a rotating actuator disk model.

Inflow turbulence is mimicked or introduced at a section inside the inflow boundary at i=1 (typically at the slice i=10) by applying a smooth in space
and time, pseudo-random force on the fluid. The generator uses FFTW with persistent plans and precomputed spectral amplitudes, and generates the three velocity components concurrently using OpenMP.

The optimised CUDA implementation combines collision, regularisation and exact-difference forcing in one kernel, and uses warp-based fused streaming and macroscopic moment calculations. The December 2026 benchmark achieved a 2.03x speedup in accumulated simulation time and a 5.98x speedup in turbulence generation on the RTX 5090 Laptop GPU; see the [release notes](RELEASE_NOTES.md) for the benchmark configuration and limitations.

The model also allows including buoyancy forcing by advecting potential temperature as a passive tracer.

The forcing function for the inflow turbulence, the turbines, and the buoyancy forcing is the one of Kupershtokh (2009).

<p align="center">
<img src="plots/windfarm2.png" width="1200">
</p>

## Quick start instructions

See [QUICKSTART.md](QUICKSTART.md) for a short instruction to compiling and running LBM.

## Release notes

See [RELEASE_NOTES.md](RELEASE_NOTES.md) for the latest changes and release history.

## License

This project is dual-licensed to accommodate both academic/research and commercial use:

1. **Academic / Research License**
   - Free for non-commercial academic and research purposes.
   - Based on [Apache License 2.0](LICENSE-APACHE.txt) terms (with non-commercial restriction).
   - See [LICENSE-Academic.txt](LICENSE-Academic.txt) for full details.
   - **Commercial use is not permitted under this license.**

2. **Commercial / Proprietary License**
   - Required for any commercial, proprietary, or for-profit use.
   - See [LICENSE-Commercial.txt](LICENSE-Commercial.txt) for details.
   - To obtain a commercial license, please contact: [Geir Evensen] – [geir.evensen@gmail.com]


**Summary:**
Academic/research users can use the software freely under the Academic License.
Commercial users must obtain a commercial license before using the software in any for-profit or proprietary project.

## A note on the forcing function

Previously, for the turbine forcing, it was also possible to run with the forcing formulations of Guo et al (2002). However, when using regularization, we
project the non-equilibrium distribution onto the third-order Hermite polynomials. The significant difference between the Guo scheme's equilibrium
distribution computed on the forcing-updated velocities leads to a poor representation using Hermite polynomials, and we partly lose the effect of the
forcing.  Thus, in the Guo scheme with regularization, it is necessary to compute the regularization first on R(fneq)=R(f-feq(u)) and then recover
f=feq(u)+R(fneq) before computing the updated forcing velocities u+du and the forcing distribution df. Next we must compute feq(u+du) and fneq(u+du)=
f-feq(u+du), which goes into the collision and vreman calls. Thus, the cost of Guo is therefore much higher as it requires two calls to fequil and an extra
computation of f=feq +R(fneq) and extra computation of fneq= f-feq(u+du). It is possible to reduce the computational cost by updating only at the turbine
locations, but for now, it is not worth the effort.



---

# Installation:

## 1. Building the Project

If you plan to collaborate or contribute anything to the project, use the <a href="#1b-advanced-installation">Advanced Installation</a> option.

### 1a. Basic installation

Clone the LBM repository.

```bash
git clone git@github.com:geirev/LBM.git
```

### 1b. Advanced installation

   - Make a personal github account unless you already have one.
   - Fork the LBM repository.
   - Next clone the forked repositories where you need to replace <userid> with your github userid.
   - Set upstream to the original repositories.

```bash
git clone git@github.com:<userid>/LBM.git
pushd LBM
git remote add upstream https://github.com/geirev/LBM
popd
```
or, if you have not set up git-ssh (or see instructions below)
```bash
git clone git@github.com:<userid>/LBM.git
pushd LBM
git remote add upstream https://github.com/geirev/LBM
```

If you are new to Git, read the section <a href="#8-git-instructions">Git instructions</a>

## 2. Required Packages

### FFTW3 Package

```bash
sudo apt-get -y update
sudo apt-get -y install libfftw3-dev  # fft library used when sampling pseudo-random fields
```

### Gfortran compiler
```bash
sudo apt-get -y install gfortran
```

### NVIDIA CUDA NVfortran
Nvidia Cuda fortran compiler and utilities installation:

Install the NVIDIA HPC SDK from [https://developer.nvidia.com/hpc-sdk-downloads](https://developer.nvidia.com/hpc-sdk-downloads)

Nvidia CUDA toolkit and drivers can be installed from [https://developer.nvidia.com/cuda-downloads](https://developer.nvidia.com/cuda-downloads)

Add the following in your .bachrc file
```bash
# path to executable
PATH="$PATH:$HOME/bin"
# nvfortran paths
export NVHPC=/opt/nvidia/hpc_sdk
export PATH=$NVHPC/Linux_x86_64/2025/compilers/bin:$PATH
export LD_LIBRARY_PATH=$NVHPC/Linux_x86_64/2025/math_libs/lib64:$LD_LIBRARY_PATH
```

### Optional: mpi
Optionally, you can compile with OPEN-MPI to run on multiple GPUs by installing
```bash
sudo apt install openmpi-bin libopenmpi-dev
```
and add the following in your .bachrc file
```bash
export PATH="$PATH:$HOME/bin"
# nvfortran paths
export PATH=$NVHPC/Linux_x86_64/2025/compilers/bin:$PATH
export PATH=$NVHPC/Linux_x86_64/2025/comm_libs/mpi/bin:$PATH
export LD_LIBRARY_PATH=$NVHPC/Linux_x86_64/2025/comm_libs/mpi/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=$NVHPC/Linux_x86_64/2025/math_libs/lib64:$LD_LIBRARY_PATH
export HWLOC_HIDE_ERRORS=1
# Clean NVIDIA MPI defaults (no IB hardware)
export OMPI_MCA_coll_hcoll_enable=0
export UCX_TLS=sm,tcp,cuda_copy,cuda_ipc
export HWLOC_HIDE_ERRORS=1
```

### Optional: Netcdf
Optionally, you can use netcdf for output and if you wish using netcdf you must then install it on your system.
```bash
sudo apt install netcdf-bin libnetcdf-dev libnetcdff-dev
```
In case of problems you can use the included installation script with manual compilation:
```bash
./bin/install_netcdf.sh
```
Some editing of paths and makefile may be necessary in this case.

## 3. Compile the `LBM` code

Run the build commands from the repository's `src/` directory.

```bash
cd LBM/src
make help
```

Plain `make` also shows the case table and build options. Supply `CASE` on the command line to build a predefined grid and tile layout from [`src/mod_dimensions.F90`](src/mod_dimensions.F90). Some examples follow.

| Configuration | Command |
| --- | --- |
| City2 on one CPU core (gfortran) | `make -j8 CASE=12 GFORTRAN=1 MP=0` |
| City2 with OpenMP (gfortran) | `make -j8 CASE=12 GFORTRAN=1` |
| City2 on CPU (nvfortran, OpenMP) | `make -j8 CASE=12 CUDA=0` |
| City2 on one NVIDIA GPU | `make -j8 CASE=12` |
| Dudgeon at 5 m with CUDA and MPI on A100 | `make -j8 CASE=2 MPI=1 GPU_ARCH=cc80` |
| Turbine smearing test in double precision on RTX 5090 | `make -j8 CASE=9 GPU_ARCH=cc120 DP=1` |

CUDA and OpenMP are enabled by default (`CUDA=1`, `MP=1`). Use `CUDA=0` for CPU builds and `MP=0` to disable OpenMP. `GFORTRAN=1` automatically disables CUDA, including for MPI builds, even if `CUDA=1` is supplied. On macOS, GNU Fortran is selected automatically. `GFORTRAN=0` selects NVIDIA Fortran on Linux. Omit `MPI`, `DP`, `D3Q19` and `NETCDF` when disabled: these switches are tested for nonempty definitions, so assigning `0` does not disable them. Clean the build before changing these settings. The `-j8` option controls compilation jobs, not simulation threads.

CUDA uses `GPU_ARCH=ccnative` by default. Set `GPU_ARCH=cc80,cc120` to build for both listed architectures. The source selects the lattice unless you pass `D3Q19=1`. For NetCDF output, pass `NETCDF=1` and set `NCFDIR` to the installation prefix if needed.

The build installs `boltzmann` in `$HOME/bin` by default. Set `BINDIR` to use a different directory and put that directory on your `PATH`. Clean the build before switching cases or compiler settings, or pass `-B` to force recompilation.

Running in single precision is about 3 faster than using double precision.

Running on the D3Q19 lattice reduces the CPU time with around 40 % but seems to introduce some noise for high Reynolds number flow.

A test running 200 time steps on single CPU, with OPEN-MP, and GPU for a domain of 121x121x928 gave the following wall times. The commands in this historical benchmark predate the `CASE` option and the CUDA/OpenMP defaults; they are retained for historical reference, not as current build commands:

```bash
single-core     (gfortran)  :  753.83 s   (make -B GFORTRAN=1)
single-core     (nvfortran) : 1096.98 s   (make -B)
open-mp 18 cores (nvfortran):  176.39 s   (make -B MP=1)
open-mp 24 cores (gfortran) :  140.07 s   (make -B GFORTRAN=1 MP=1)
GPU             (nvfortran) :    7.00 s   (make -B CUDA=1)
```
The simulations were run on a "Lenovo Legion 7 Pro" laptop with a "Core Ultra 9 275 HX" (having 24 independent cores)
and the gpu card is "Nvidia RTX 5090."


<p align="center">
<img src="plots/gpu.png" width="500">
</p>

This plot clearly shows that GPU is the optimal choice for heavy simulations, while CPU scaling beyond 10-16 cores is inefficient.
Also, for single core and OPEN-MP gfortran is faster than nvfortran with the compiler flags currently used.

## 4. Run the code

Build the desired case from `src/`, then create a separate run directory, preferably on a scratch disk or work area.

```bash
mkdir rundir
cd rundir
boltzmann
```

If `infile.in` is missing, `boltzmann` generates a template. Edit that template before starting the simulation. `CASE=12` selects the small City2 grid. For turbine runs, provide the directory named by `turbname` in the run directory. It must contain `turbine_def.in` and the referenced airfoil files. Specify turbine hub positions in metres in `infile.in`.

For vertical inflow shear or a bottom wall model, set the `wind_profile` and `wall_model` flags and supply `zref` and `z0` in metres. For the bottom wall model, use a free-slip lower boundary. For actuator-line smearing correction, enable the first logical switch on the `Smearing Prandtl` line in the turbine input. See the [release notes](RELEASE_NOTES.md) for details.

### OpenMP and inflow turbulence generation

Run a single-GPU build with `boltzmann`. With OpenMP enabled, the turbulence generator explicitly requests three threads and disables dynamic team-size adjustment. No external OpenMP environment variables are required for this operation, provided three threads are available. Thread affinity and placement use the runtime defaults unless explicitly configured. For CPU runs, set `ulimit -s unlimited` before starting and use `OMP_NUM_THREADS` to control other OpenMP regions; the turbulence region requests three threads independently.

Set `reproducible_turbulence` to `T` in `infile.in` to enable reproducible random-phase generation. This is automatically enabled when `ltesting=T`; otherwise the default is `F` for production runs. When migrating an older input file, generate a fresh template and transfer the settings.

### MPI and Slurm

For MPI runs, use one rank per configured tile. For example, the 5 m Dudgeon case (`CASE=2`) uses eight ranks.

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

For Slurm GPU jobs with OpenMP enabled, include the following directive in the job script before executable commands:

```bash
#SBATCH --cpus-per-task=3
```

This reserves three CPU slots per MPI task (or for the single task in a non-MPI job). Ensure the site's CPU binding permits all three threads to run. Keep the existing node, GPU, memory and task allocations appropriate for the case. For an MPI build, launch with the site's supported MPI launcher, for example `srun --cpu-bind=cores boltzmann` on a suitably configured cluster. No `OMP_NUM_THREADS`, `OMP_DYNAMIC`, `OMP_PROC_BIND` or `OMP_PLACES` exports are required for turbulence generation. For CPU-only simulations, allocate and configure additional threads as appropriate for the other OpenMP regions.

In the case table, `ny` is the number of grid cells per tile and `nyg = ntiles * ny` is the global number in the `j` direction.

## 5. Code profiling
To profile the code run, e.g.,
```bash
nsys profile --stats=true boltzmann
```
or on prehistoric GPU architectures
```bash
nvprof boltzmann
```
which gives a detailed listing of the CPU time used by each kernel.

To obtain more realistic profiling, removing the device to host copying which starts dominating for short GPU runs, set
`ldump` to `false` and  `ltiming` to `false` in `infile.in`. This avoids writing diagnostic and restart files and
eliminates all the syncs before and after kernel launches which the profiling
reacts on but which has little impact on the total simulation time.


## 6. Plotting
The boltzmann program stores all diagnostic output files in a catalog ```output```. There are a lot of Tecplot files, in particular when
using MPI, as we store every tile in its own file.  Similarly, we store the restart files to a catalog named ```restart``` and the testing files
in the catalog ```testing```.

The current code version outputs Tecplot plt files read by tec360.

The plotting routine is m_diag.F90 that dumpis a file tecGRID.plt containing the grid layout, i.e., the i, j, and k indices and the blanking variable.
For each solution time the routine saves the density and three velocity components in each grid point.
When using Tecplot one must load the tecGRID.plt file as the first file and add any number of solution files.
Thus, the diagnostic saved is minimal, and we compute absolute velocity and vorticity, and Q-criterion diagnostics within Tecplot using the loaded velocity
fields.

Additionally, it is possible to compute the averages over any number of time-steps and these are then saved to tecAVERAGE.plt. This file also contains the
turbulent kinetic energy.

An alternative to Tecplot is the open-source program Paraview which also reads Tecplot files. However ensure that the option `tecout` is set to `0` to dump
full Tecplot files.

Note also the option to output netcdf files by setting `tecout` to `3` in `infile.in` and compiling with NETCDF=1.


---

## 7. Code standards

If you plan to change the code note the following:

I always define subroutines in new modules:

```Fortran90
module m_name_of_subroutine
! define global variables here
contains
subroutine name_of_subroutine
! define local variables here
...
end subroutine
end module
```

in the main program you write

```Fortran90
program name
use m_name_of_subroutine
call  name_of_subroutine
end program
```

The main program then has access to all the global variables defined in the module, and
knows the header of the subroutine and the compiler checks the consistency between the call
and the subroutine definition.

The Makefile invokes the scripts in [`bin/`](bin/) using relative paths. `mksource.sh` generates `src/source.files`, and `mkdepend.pl` generates the Fortran module dependency rules in `src/depends.file`. From `src/`, `make tags` runs `tags.sh` to generate Vim-compatible Fortran tags using Perl.

---

## 8. Git instructions

When working with git repositories other than the ones you own, and when you expect to contribute to the code,
a good way got organize your git project is described in https://opensource.com/article/19/7/create-pull-request-github
This link is also a good read: <a href="https://dev.to/valeriavg/main-git-in-7-minutes-gai">Git tutorial</a>

This organization will allow you to make changes and suggest them to be taken into the original code through a pull request.

So, you need a github account.
Then you fork the repository to your account (make your personal copy of it) (fork button on github.com).
This you clone to your local system where you can compile and run.

```bash
git clone https://github.com/<YourUserName>/LBM
git remote add upstream https://github.com/geirev/LBM
git remote add origin git@github.com:<YourUserName>/LBM
git remote -v                   #   should list both your local and remote repository
```

To keep your local main branch up to date with the upstream code (my original repository)

```bash
git switch main             #   unless you are not already there
git fetch upstream              #   get info about upstream repo
git merge upstream/main       #   merges upstream main with your local main
```

If you want to make changes to the code:

```bash
git switch -c branchname      #   Makes a new branch and moves to it
```

Make your changes

```bash
git add .                       #   In the root of your repo, stage for commit
git status                      #   Tells you status
git commit                      #   Commits your changes to the local repo
```

Push to your remote origin repo

```bash
git push -u origin branchname   #   FIRST TIME to create the branch on the remote origin
git push                        #   Thereafter: push your local changes to your forked  origin repo
```

To make a pull request:

1. Commit your changes on the local branch

```bash
git add .                       #   In the root of your repo, stage for commit
git status                      #   Tells you status
git commit -m"Commit message"   #   Commits your changes to the local repo
git commit --amend              #   Add changes to prevous commit
git push --force                #   If using --amend and previous commit was pushed
```

2. Update the branch where you are working to be consistent with the upstream main

```bash
git switch main             #   unless you are not already there
git fetch upstream              #   get info about upstream repo
git merge upstream/main       #   merges upstream main with your local main
git switch brancname          #   back to your local branch
git rebase main               #   your branch is updated by adding your local changes to the updated main
```

3. squash commits into one (if you have many commits)

```bash
git log                      #   lists commits
git rebase -i indexofcommit  #   index of commit before your first commit
```

Change pick to squash for all commits except the latest one.
save and then make a new unified commit message.

```bash
git push --force             #   force push branch to origin
```

4. open github.com, chose your branch, make pullrequest, check that there are no conflicts

Then we are all synced.

If you manage all this you are a git guru.
Every time you need to know something just search for git "how to do something" and there are tons of examples out there.

For advanced users:
Set the sshkey so you don't have to write a passwd everytime you push to your remote repo: check settings / keys tab
Follow instructions in
https://help.github.com/en/github/using-git/changing-a-remotes-url

To make your Linux terminal show you the current branch in the prompt include the follwoing in your .bashrc

```bash
parse_git_branch() {
     git branch 2> /dev/null | sed -e '/^[^*]/d' -e 's/* \(.*\)/(\1)/'
}
export PS1="\[\033[01;32m\]\u@\h\[\033[00m\]:\[\033[1;31m\]\w\[\033[0;93m\]\$(parse_git_branch)\[\033[0;97m\]\$ "
```
---
