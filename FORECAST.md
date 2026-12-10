# Experimental forecast: Future A and Future B

## Scope

`forecastBuild` builds the experimental datasets using three completed sector-only cold-chain ROOT files. `forecastReplay` evaluates the existing physics model and exports the active measurement blocks, their precision matrices, and predictions. The main fit uses its existing `--forecast-file` option; the theoretical likelihood, priors and PT engine are not changed by the builder.

The builder replaces the previous `future.py`, `forecast_tools.py` (combination helpers), `forecast_stage2.py` (matrix reader), and `verify_future.py` workflow. No Python or NumPy is needed for this workflow. Other exploratory analyses, including sensitivity ranking, are not part of this replacement.

## Build

In the existing source tree, keep the already-defined `forecastReplay` target and add this line to `CMakeLists.txt` if it is not already present:

```cmake
add_executable(forecastBuild forecastBuild.cpp)
```

Then use your existing CMake configuration (ROOT, BAT, MPI and Boost):

```sh
cmake --build build-forecast --target forecastBuild forecastReplay mainGM -j4
./build-forecast/forecastBuild --self-test
```

Alternatively, the new builder alone has no library dependencies beyond C++17:

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic forecastBuild.cpp -o build-forecast/forecastBuild
```

Runtime: Linux/POSIX shell and `sha256sum`, and the separately built `forecastReplay`. Run the builder as a single process, not through an MPI launcher. Each replay is single rank. The output directory must not already exist. Keep enough disk space for the wide replay TSVs.

## Reproduce the sector-reference benchmark

Use the exact original sector chains, not an earlier V-only run. The paths below may be symlinks.

```sh
./build-forecast/forecastBuild \
  --ponly inputs/POnly.root --vonly inputs/VOnly.root --donly inputs/DOnly.root \
  --replay build-forecast/forecastReplay \
  --candidate-file futureB_candidates_Dupdated.tsv \
  --scenario both --su3 0.3 --ewp 0.03 --factor 3 --stride 10 \
  --shared-centers sample --out future_datasets/sector_reference_cpp_v1
```

The benchmark uses fixed CKM moduli, free gamma with the original prior, SU(3) sigma 0.3, the EWP limit 0.03, and absolute SU(3) weights. Use the same model version and likelihood as the original sector chains. The replay compares stored and recomputed likelihoods and refuses mismatches. The builder checks four cold chains per sector and fixed CKM moduli. Stride 10 is the deterministic subsample used for the original benchmark. `--stride 1` is available but will define a different numerical selection problem.

## Statistical construction

For each sector, the representative production sample minimizes the sum of squared deviations from the marginal medians of active measured coordinates, divided by the squares of their central 68% interval half-widths. Zero-width terms and the BR(Bs -> J/psi pi0) upper-limit proxy are excluded from this distance. Periodic coordinates are linearized about their circular mean. The relevant shared parameters are included in the distance for their owning sector.

The joint reference takes the sector-specific hadronic parameters from these samples, and the shared parameters from their owners: phi_d, gamma and theta_P from P; phi_s from V; the fixed CKM moduli from P after checking all three sectors. All predictions, including cross-sector ratios, are recomputed in the full PVD model at this common state. The optional `--shared-centers median` changes only phi_d and phi_s to their literal sector medians and is NOT the original benchmark. No phase is fixed in the subsequent fit; no artificial direct measurement of a phase is added. This is a conditional reference-point forecast, not an average over the global posterior. A second reference branch may be needed to assess multimodal dependence.

Experimental blocks are combined by adding their precision matrices in the unique coordinate space, using the active model audit, with explicit angular metadata. Duplicate evaluations and inconsistent aliases are rejected. The unique covariance is divided by factor squared, retaining the existing correlation structure. Future A retains the original upper-limit Gaussian proxy unchanged. Future B replaces that proxy with a hypothetical detection and adds the enabled candidate rows as independent experimental assumptions, with their absolute or relative errors and floors. No Belle II update is included. The benchmark has 90 and 132 coordinates for A and B respectively; the actual count is checked against the historical dataset in the comparison step.

## Outputs and validation

- `FutureA.dat`, `FutureB.dat`: the exact format accepted by `mainGM --forecast-file` (center, sigma, angle flag, standardized inverse correlation).
- `FutureA.tsv`, `FutureB.tsv` and covariance TSVs: readable measurement definitions.
- `reference_state.tsv`, `reference_parameters.tsv`, `selected_samples.tsv`: joint state and sector ownership, selected chain entries and likelihood mismatch checks.
- `center_diagnostics.tsv`: comparison to sector medians and central 68% intervals; shifts in future-sigma units are a diagnostic, not a goodness-of-fit statistic.
- `settings.tsv`, `SHA256SUMS`: run settings and SHA-256 hashes of input chains, executables, candidate table, state and dataset files. Record the source commit separately. These files are not a replacement for the historical Python-run `manifest.json`.
- `P`, `V`, `D`, `PVD_reference`, `check_*` TSVs/logs and `verify_*` logs: replay audit and validation details.

For both datasets the builder evaluates the actual model loader at the center and at a displaced mixing-phase state. It checks closure at the center except for the retained upper limit, compares the experimental likelihood to an independent Cholesky solve in covariance space, and confirms that the nonexperimental contribution does not change.

### Regression against the actual production inputs

Do not replace, delete or overwrite the original generated files. After building the C++ version, compare to the directory that generated the submitted jobs:

```sh
./build-forecast/forecastBuild --compare \
  future_datasets/sector_reference_v1 \
  future_datasets/sector_reference_cpp_v1
```

This checks both reference parameter vectors, coordinate order/angle flags, centers in units of their original errors (tolerance 1e-7), relative errors (1e-9), and standardized precision entries (scaled tolerance 1e-9). It does not demand byte identity, because the floating-point linear algebra differs. If comparison fails, retain the original files and investigate before adopting the port. No new PT fit is required if the production input files are unchanged.

Development validation: compiled with GCC C++17 and warnings enabled; built-in matrix/quantile/angle/upper-limit tests passed. A synthetic four-chain integration fixture with a correlated block, alias, angular coordinate and hypothetical detection was processed with the original Python generator and the new C++ generator: identical reference and centers/errors, maximum scaled precision difference 2.22e-16 for both datasets. ROOT/BAT production validation on the actual chains remains to be performed in the original environment.

## Production and provenance

The existing full-PVD command accepts `--forecast-file path/to/FutureA.dat` or `FutureB.dat`. Use the original SLURM scripts with distinct proposal, checkpoint and output paths; archive the exact submitted scripts, original `.dat`/`.tsv`/covariance files, historical `manifest.json`, reference state and diagnostics. Do not commit ROOT chains, wide replay tables, build directories, compiled executables, or credentials. Store the chains and original Python generator/source snapshot separately (e.g. a historical release archive or tag); the original manifest points to that version. The C++ builder is the maintained implementation after regression validation, not a claim that the original production jobs used this builder.

## Benchmark datasets

The reference point is constructed from the P-only, V-only
and D-only posterior chains obtained with SU(3) breaking
sigma = 0.3 and EWP limit = 0.03.

The D-only fit is performed without an external Gaussian
prior on phi_s.

The archived benchmark datasets contain:

- Future A: 90 experimental coordinates.
- Future B: 132 experimental coordinates.

These datasets correspond to the experimental inputs
before the Belle II 2026 update.

The C++ implementation reproduces the archived benchmark
datasets within floating-point precision.
