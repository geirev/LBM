# LBM: turbulence-intensity diagnostics

Based on the saved LBM-main (16 December 2026) source snapshot and the
LBM-timing-update archive for m_averaging_full.F90 and m_diag.F90.
The latest GitHub revision has not been checked.

## Files

Six complete replacement files in src/:

* m_averaging_full.F90
* m_averaging_full_kernel.F90
* m_averaging_full_kernelfin.F90
* m_diag.F90
* m_tecout.F90
* m_netcdfout.F90

No changes to main.F90, the Makefile, mod_dimensions or the MPI exchange
interfaces are required. This uses the newer indexed timing interface
(cpustart(icpu), cpufinish(icpu)), timer 8 for averaging and timer 10 for
diagnostics. Field-output time is excluded from averaging time.

From the LBM repository root, on a clean test branch, extract the archive
there and review git diff before rebuilding. Alternatively, use
averaging_update.patch with git apply --check followed by git apply
if you prefer a patch against your current sources. Do not both copy the
replacements and apply the patch.

## Statistics

The six mean/second-moment arrays now hold running means and Welford M2
(sums of squared deviations). The population variances are M2/N.
GPU memory consumption is unchanged, and neither the running means nor M2
need to be divided again during finalization.

The output variable Ti is now *dimensionless*, not an RMS fluctuation in
lattice velocity units:

    Ti = sqrt((var_u + var_v + var_w)/3) / sqrt(mean_u**2 + mean_v**2)

This is the resolved three-component TI, normalized by the mean horizontal
wind speed, not the longitudinal TI or the subgrid contribution. Multiply
by 100 for percentages. For example, Ti=0.10 corresponds to 10%.
Remove any old postprocessing that divides Ti by a mean velocity again.

The minimum mean wind speed for computing Ti is 0.1 m/s
(umin_phys in m_averaging_full.F90). Ti is set to zero in solid cells and
where the local mean horizontal velocity is at or below this threshold.
Mask these points when interpreting turbulence plots; zero there is a
sentinel, not evidence of zero turbulence.

The same sample interval (avestart < it <= avesave) is preserved.
The counters reset after finalization. Velocity means and Ti are averaged;
rho, potential temperature and tracer output remain instantaneous.
Averaging accumulators are not saved in restart files. These limitations
are unchanged. NetCDF's existing lack of tracer output is also unchanged.

## Output

* MPI: exchange Ti's halo before field output; use the neighboring
  interior plane for the overlap, wrap for periodic y where appropriate,
  and duplicate the local last plane at a nonperiodic outer boundary.
* Tecplot: variable labels follow writer order (tracers before Ti).
  Initialize the column counter for grid, solution and combined output.
  Check the final written variable count. Scalar writer dummies accept
  the existing small placeholders used when scalar output is disabled.
* NetCDF: Ti is labeled with units "1" and a resolved turbulence-intensity
  long_name attribute.

## Verification

All six files preprocess in all eight combinations of _CUDA, MPI and
NETCDF. CPU preprocessed variants were inspected with the NumPy Fortran
source parser (not a compiler). Single-precision Python implementations
of the recurrence passed tests for constant velocity, one sample, known
two-sample variance, rotated flow, velocity-unit rescaling, solid and
zero-mean exceptions, and 100,000 samples of low-amplitude fluctuations.

Fortran/CUDA compilation and execution were not available here. Recommended
first tests: CASE=3 and CASE=7 with the same averaging interval, flow and
random seed; compare mean velocity and Ti, particularly across the MPI
seam. An example synthetic check is u=7 and 9 m/s in two consecutive
samples, v=w=0: mean_u=8 m/s, var_u=1 (m/s)^2 and Ti=0.0721688.
