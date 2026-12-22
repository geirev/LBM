## STL-based urban geometry

The LBM model can import urban geometry directly from STL surface meshes, without hard-coding the individual buildings. The implementation supports both binary and ASCII STL files and is compatible with CPU, CUDA and MPI builds. It is intended for simulations of urban flows and microclimates over ground-connected buildings and terrain.

### 1. Configure an STL case

Place the STL file (e.g. `paris.stl`) in the run directory. In the existing `infile.in`, set the experiment name to the STL filename and select the desired physical lattice spacing:

```text
 paris.stl        ! experiment
```

```text
 4.0              ! C_l - Length of a lattice cell in meters [m]
```

Edit the corresponding existing input records, rather than inserting new records. Filenames ending in `.stl` (case insensitive) automatically activate the STL geometry reader. The legacy experiment name `city_stl` selects `city.stl`.

Each STL case has a corresponding Fortran namelist file, named by replacing `.stl` with `_stl.in`. For example, `paris_stl.in` can contain:

```fortran
&stl_grid
  buffer_min_m = 200.0, 200.0,   0.0
  buffer_max_m = 200.0, 200.0, 200.0
/
```

The three components of each array are ordered as (x, y, z), and all six buffer distances are nonnegative and specified in metres. The low- and high-side horizontal buffers can be set independently. STL coordinates are assumed to be in metres.

The geometry is automatically translated so that its minimum x and y coordinates coincide with the requested low-side horizontal buffers. The original z datum is retained, apart from the specified lower-z offset. Normally, `buffer_min_m(3)` should be zero: a positive value raises the geometry's datum but does not create a fluid gap beneath buildings.

If the namelist file is missing, the model reads the STL, prints its extent and the required grid dimensions, creates a configuration file with zero buffers, and terminates before allocating the simulation arrays. Edit the generated configuration, then relaunch.

### 2. Determine the grid dimensions

The standalone Fortran utility `stl_info` uses the same STL reader and grid-layout calculations as the LBM model. Compile it separately from the main program, using the paths to the two source files:

```bash
nvfortran -O2 m_city_stl.F90 stl_info.F90 -o stl_info
```

Compile with the same default REAL precision as the LBM executable so that both calculations use the same grid spacing. Run the utility from the run directory (put `stl_info` on your PATH or use its absolute path):

```bash
stl_info paris.stl 4.0
stl_info paris.stl 4.0 200 200 200 200 0 200
```

The arguments in the second command are the STL filename, grid spacing, and six buffers in the order `xmin xmax ymin ymax zmin zmax`. Supplying buffers updates the same `paris_stl.in` used by the model. A shorter form, `stl_info paris.stl 4.0 200 200`, sets all four horizontal buffers to 200 m and the upper-z buffer to 200 m (retaining any existing lower-z offset).

The utility reports the original and translated coordinate bounds, city extent, padded domain extent, grid extent and minimum number of interior cells. If no grid spacing is supplied, the default is 1 m.

For example, a Paris STL with horizontal extents of 3.225 km and 2.845 km, and a maximum height of 101.85 m above z=0, requires a minimum grid of `907 x 812 x 76` with the example buffers and a 4 m cell size. The rounded grid extent is 3.628 km x 3.248 km x 0.304 km.

Use the resulting dimensions in `src/mod_dimensions.F90`. For a single-tile Paris configuration, add or update a suitable CASE branch, e.g.:

```fortran
#elif CASE == 20
   ! Paris, dx=4 m
   integer, parameter :: nx=907, ny=812, ntiles=1, nz=76
   integer, parameter :: ntracer=0
```

Recompile the LBM model in the `src` directory:

```bash
make clean
make -j8 CASE=20
```

For MPI runs, `ny` denotes the local tile width and `nyg = ny*ntiles` denotes the global width. Round the minimum global y dimension up to a multiple of `ntiles`, and compile with `MPI=1`. All dimensions exclude ghost cells. The grid can be larger than the minimum; choose sufficient horizontal and vertical clearance for the intended flow and boundary conditions. The model checks the compiled grid against the STL and buffer configuration during initialization and stops if it is too small.

### 3. Construction and caching of the elevation mask

The module `m_city_stl.F90` rasterizes the STL triangles on the horizontal grid. For each horizontal cell centre, the algorithm interpolates the height of the intersecting nonvertical triangles and retains the highest occupied vertical cell index, `top(i,j)`. The solid-object routine constructs the 3D logical mask by blanking cells from the ground to this index. Thus, `.true.` denotes a solid (blanked) cell and `.false.` denotes an active fluid cell. Geometry is discretized at cell-centre locations, without blanking ghost cells.

The first successful initialization saves the global 2D elevation field in the native-endian unformatted binary stream file `elevation.uf` in the run directory. Subsequent runs reuse the cached elevation instead of parsing and rasterizing the triangles again. The file contains the format version, global grid dimensions (`nx, nyg, nz`), grid spacing, six buffer distances, STL file size and CRC64 fingerprint, and the integer array `top(nx,nyg)`.

If the STL contents, grid dimensions, grid spacing or buffer configuration change, the model automatically regenerates the cache. The original STL and its configuration file must remain available for validation. The cache is independent of the MPI decomposition as long as the global grid is unchanged. Rank 0 constructs the global mask and distributes its tiles; each GPU receives its local mask.

To force the elevation to be recomputed:

```bash
rm -f elevation.uf
```

The existing elevation output (`output/tec_elevationXXXX`, one file per tile) can be used for visualization in Tecplot. The elevation is expressed in lattice units; multiply by the physical lattice spacing if plotting in metres. The binary cache is for model initialization, not Tecplot input.

**Geometry limitations:** This is a ground-connected elevation representation, not a general 3D inside/outside voxelization of a closed STL mesh. Sloping roofs and nonvertical terrain surfaces are supported, but overhangs, bridges, tunnels and other geometries with fluid below a solid surface are filled down to the ground. Adequate grid resolution is required to resolve narrow buildings, streets and other small features.
