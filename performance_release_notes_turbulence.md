## December 2026 — GPU kernel performance improvements

The CUDA Fortran LBM kernels have been substantially optimised through compact second- and third-order Hermite representations, reuse of second-order moments in the Vreman SGS model, fused collision and regularisation, analytical exact-difference forcing integrated into the collision kernel, and warp-based streaming and macroscopic moment calculations. Diagnostic halo management has also been consolidated in the diagnostic routine.

### Performance benchmarks

Seven Git commits were benchmarked on the RTX 5090 Laptop GPU using the same ALM simulation configuration and GPU performance setting. Individual routine timings are measured in seconds; no GPU-power or turbine-cost normalization is applied. The original timing instrumentation excluded turbulence generation. To estimate complete execution times, 62.71695 s (measured in a subsequent run) is added to each historical total, assuming unchanged turbulence-generation workload. Corrected totals and associated speedups are therefore estimates.

| Commit | Optimisation | Postcoll | Forcing | Drift + macrovars | Corrected total | Speedup |
|---|---|---:|---:|---:|---:|---:|
| `7954705` | Baseline (optimised turbine forcing) | 307.02 | 108.98 | 124.47 | 647.11 | 1.00x |
| `fb07dd3` | Compact Hermite tensors and Vreman | 141.61 | 133.91 | 127.93 | 512.00 | 1.26x |
| `f474b0c` | Fused collision and regularisation | 156.36 | 141.28 | 131.58 | 539.91 | 1.20x |
| `6925c99` | Analytical forcing | 152.57 | 139.71 | 129.64 | 531.00 | 1.22x |
| `c0eedf2` | Fused collision and forcing | 165.76 | — | 135.42 | 412.93 | 1.57x |
| `4bce341` | Warp-based drift and macrovars | 141.50 | — | 123.31 | 374.61 | 1.73x |
| `bf73eb5` | Updated diagnostic halos | 140.75 | — | 123.34 | 374.00 | 1.73x |

A dash indicates forcing is included in the postcollision kernel.

### Computational components

| Component | Baseline (s) | Final (s) | Time reduction |
|---|---:|---:|---:|
| Collision and forcing | 416.00 | 140.75 | 66.2% |
| Drift and macrovars | 124.47 | 123.34 | 0.9% |
| **Combined LBM kernels** | **540.47** | **264.09** | **51.1%** |
| Turbine calculations | 8.90 | 9.22 | -3.6% |
| Boundary conditions | 12.32 | 13.64 | -10.7% |
| Tracer advection | 13.56 | 14.60 | -7.7% |
| Buoyancy forcing | 6.46 | 6.74 | -4.3% |
| Turbulence forcing and application | 2.06 | 2.36 | -14.8% |
| Turbulence generation (estimated) | 62.72 | 62.72 | 0.0% (assumed) |
| **Corrected total simulation** | **647.11** | **374.00** | **42.2%** |

Negative reductions indicate increased measured execution time. The compact Hermite implementation reduced postcollision time by 53.9%. Fusing collision and forcing subsequently reduced their combined cost by 43.3% relative to the preceding commit. The warp-based drift and macrovars merger reduced their combined cost by 8.9% relative to its immediate predecessor; the concurrent reduction in postcollision time cannot be attributed to the merger alone without profiling. The intermediate collision/regularisation fusion initially increased runtime.

Overall, the combined LBM kernels are **2.05 times faster**, and the estimated complete simulation is **1.73 times faster** (42.2% less execution time). The baseline already includes the turbine forcing optimisations, so earlier turbine improvements are not included in these speedups.

These are single-run measurements; small timing differences may reflect GPU execution variability. Diagnostic output and MPI communication were inactive, so their performance and correctness are not established by these benchmarks.

The subsequent run with turbulence generation explicitly timed gave a total accumulated time of 381.73 s, including 62.72 s for turbulence generation (16.5% of time-stepping cost). The difference from the corrected final historical total (374.00 s) reflects differences in the other measured routine timings between runs. Historical corrected totals are not direct wall-clock measurements.
