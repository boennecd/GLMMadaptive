# Timing and profiling GLMMadaptive

Install each revision in a separate R library. Use the same compiler flags and
BLAS for all three installations. Install quadLik in a shared library that the
workers can find. Run the scripts from a scratch directory with a copy of the
files in this directory.

| Library | Revision | Purpose |
| --- | --- | --- |
| master | 90d40ba | Original implementation |
| Rgrid | 7112ced | quadLik rules with the R fitting code |
| native | This PR | Native canonical fits and the R path for other families |

## Timing

Set the three paths to the directories that contain the installed packages.
On Linux, use the same available CPU for all runs. The R workers inherit the
CPU affinity of the parent process.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript study.R "$master" "$Rgrid" "$native"
Rscript accuracy.R
Rscript refit.R "$native"
```

The three R workers take turns. Each gets one warm-up per case. The six timed
rounds use all six orders of the implementations. The additional grid
comparisons run on the native revision. Read elapsed and CPU times from
`study.csv`. Exclude round zero and check convergence before computing
medians. The timer includes model construction, estimation and inference.
It excludes simulation, process startup, package loading and output files.

For a longer check of the zero-inflated Poisson case alone, use
`CUSTOM_ONLY=yes Rscript study.R "$master" "$Rgrid" "$native"`. This runs
30 measured rounds with the same ordering scheme and writes `custom.csv`.

The accuracy script evaluates the likelihood directly at each native fit's
parameters with two higher orders of tensor Gauss-Hermite quadrature. It uses
the reported posterior modes and covariance matrices to center and scale
the integration. It compares values of the integral at the same parameters.
Different fitted parameters can also change the log likelihood.
The refit script compares the fitted coefficients, covariance entries and
standard errors with those of a higher-order adaptive fit, holding the
convergence settings fixed. Each column gives the largest absolute difference.

## Profiling

Run these scripts after the timing runs. For each case, the script collects
R allocation records for one fit and samples the R call stack over repeated
fits. The allocation records exclude allocations outside R's allocator.

```sh
Rscript profiles.R "$master" master
Rscript profiles.R "$Rgrid" Rgrid
Rscript profiles.R "$native" native
```

To sample C++ calls on Linux, first build the optional wrapper for gperftools
in the scratch directory. Keep symbols in the installed shared library.

```sh
gcc -O2 -shared -fPIC sampling.c -lprofiler -o sampling.so
CPUPROFILE_FREQUENCY=200 Rscript profiles.R "$native" native cpu
google-pprof --text "$(R RHOME)/bin/exec/R" native-slope_GH11.cpu
```

R and native CPU percentages include time in callees unless the output
specifies self time. Do not add percentages for nested calls.

## Smaller logistic example

For the separate comparison of fixed and adaptive rules, run
`Rscript /path/to/benchmark/compare.R "$master" "$native"` and then
`Rscript logistic.R` in the same scratch directory. The latter prints the
case, revision, reference log likelihood, absolute difference between the
order 64 and 96 references and absolute error relative to order 96.
It integrates over the prior, independently of any fitted modes.
