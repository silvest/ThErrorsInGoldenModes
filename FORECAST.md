# Experimental forecast: Future A and Future B

## Scope

`forecastBuild` constructs experimental datasets from three completed sector-only cold-chain ROOT files or one full PVD file. `forecastReplay` evaluates the physics model offline, skipping histogram creation, and exports the active measurement blocks, their precision matrices, and predictions. A full PVD fit can then use one of the datasets through `mainGM --forecast-file`.

The builder replaces the previous `future.py`, `forecast_tools.py` (combination helpers), `forecast_stage2.py` (matrix reader), and `verify_future.py` workflow. No Python or NumPy is needed for this workflow. Other exploratory analyses, including sensitivity ranking, are not part of this replacement.

## Build

Build all three targets in a CMake directory configured with ROOT, BAT, MPI and Boost.

```sh
cmake --build build-forecast --target forecastBuild forecastReplay mainGM -j4
./build-forecast/forecastBuild --self-test
```

You can also compile the builder alone with a C++17 compiler.

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic forecastBuild.cpp -o build-forecast/forecastBuild
```

Dataset generation requires a POSIX shell, `sha256sum` and the separately built `forecastReplay`. Run the builder directly as a single process. Each replay uses one MPI rank. Choose a new output directory and keep enough disk space for the wide replay TSVs.

## Ideal truth from a full PVD fit

For the current-data fit, add `--zero-subleading` to a full PVD parallel-tempering run. Use `--indSU3 --flagBJPSIP --flagBJPSIV --flagBDDb --pt-full-priors --nChains 4 --gaussianCKM --su3_sigma 0.3 --su3_weight abs --ewp_limit 0.03` and your chosen `--pt-temperatures` ladder. Use a fresh proposal and output prefix.

The restriction fixes the moduli and phases of all 60 amplitudes exclusive to the λu bracket and all 20 shared electroweak penguin (EWP) amplitudes. Each shared EWP vanishes in **both** CKM brackets, even for a positive EWP prior width. The CKM matrix and mixing parameters keep their ordinary definitions. Regenerate any restricted chains produced with shared EWP active.

Build both datasets from the new cold chains with the same settings.

```sh
./build-forecast/forecastBuild \
  --pvd inputs/ideal_cold_chains.root --zero-subleading yes \
  --replay build-forecast/forecastReplay \
  --candidate-file futureB_candidates_Dupdated.tsv \
  --cms-inputs published --su3 0.3 --ewp 0.03 --stride 10 \
  --out future_datasets/ideal_pvd
```

The builder uses a single sampled state, including all shared parameters. It ignores roundoff in constant coordinates when computing distances. It passes `--zero-subleading` to every replay, including the reference and the center and shift checks. For an unrestricted PVD reference use `--zero-subleading no` with an unrestricted chain.

In ideal truth, Bs → J/ψ π⁰ and Bs → J/ψ ρ⁰ have zero rates. Their CP asymmetries and polarization observables are undefined. Both datasets keep the existing π⁰ upper-limit proxy. Future B omits the proposed detections and associated observables for these two modes. With the supplied candidates, Future A has 90 coordinates and ideal Future B has 127.

For the **subsequent fit**, pass `--forecast-file` with the generated dataset and omit `--zero-subleading`. A positive `--ewp_limit` lets EWP amplitudes vary again.

## Reproduce the sector-reference benchmark

Both `forecastBuild` and `forecastReplay` accept `--cms-inputs published|pas`. The default, `published`, uses the CMS results from commit `43083d3`. The archived benchmark used CMS-PAS-BPH-26-005 and predates the Belle II 2026 update. To reproduce it, select `pas` and use the exact P-only, V-only and D-only chains identified by the hashes in `future_datasets/sector_reference_v1/manifest.json`. The paths below may be symlinks.

```sh
./build-forecast/forecastBuild \
  --ponly inputs/POnly.root --vonly inputs/VOnly.root --donly inputs/DOnly.root \
  --replay build-forecast/forecastReplay \
  --candidate-file futureB_candidates_Dupdated.tsv \
  --scenario both --cms-inputs pas --su3 0.3 --ewp 0.03 --factor 3 --stride 10 \
  --shared-centers sample --out future_datasets/sector_reference_cpp_v1
```

The benchmark uses fixed CKM moduli, free gamma with its Gaussian prior, absolute SU(3) weights and no external Gaussian prior on phi_s in the D-only fit. The builder checks for four cold chains per sector and fixed CKM moduli. Keep `--stride 10` to reproduce the original subsample. Changing the stride can change the selected reference state.

For each retained chain sample, replay checks the recomputed log likelihood and log prior against the stored values. It reads `LogPrior` when available and otherwise uses `LogProbability - LogLikelihood`. The prior check is mandatory even with `--allow-logl-mismatch`. It rejects incompatible posteriors, including older D-only chains with a Gaussian phi_s prior and chains generated with a different EWP prior width.

## Statistical construction

For each sector, the representative production sample minimizes the sum of squared deviations from the marginal medians of active measured coordinates, divided by the squares of their central 68% interval half-widths. Zero-width terms and the BR(Bs -> J/psi pi0) upper-limit proxy are excluded from this distance. Periodic coordinates are linearized about their circular mean. The relevant shared parameters are included in the distance for their owning sector.

The joint reference takes hadronic parameters from each selected sector sample. P supplies phi_d, gamma, theta_P and the fixed CKM moduli after checks across all three sectors. V supplies phi_s. The full PVD model recomputes all predictions, including cross-sector ratios, at this common state. The optional `--shared-centers median` replaces only phi_d and phi_s with their sector medians. Both phases remain free in the subsequent fit without artificial direct measurements. The forecast is conditional on the reference point. For multimodal posteriors, consider a second reference branch.

Experimental blocks are combined by adding their precision matrices in the unique coordinate space, using the active model audit, with explicit angular metadata. Duplicate evaluations and inconsistent aliases are rejected. The unique covariance is divided by factor squared, retaining the existing correlation structure.

Future A retains the original upper-limit Gaussian proxy unchanged. For unrestricted references, Future B replaces that proxy with a hypothetical detection and adds the enabled candidate rows as independent experimental assumptions, with their absolute or relative errors and floors. Each candidate's `obs__` or `pred__` column must match its declared observable after alias normalization. For example, `obs__C_Bdjpsieta` matches `CBdjpsieta`. The archived datasets have 90 coordinates for A and 132 for B.

## Outputs and validation

- `FutureA.dat`, `FutureB.dat`: the exact format accepted by `mainGM --forecast-file` (center, sigma, angle flag, standardized inverse correlation).
- `FutureA.tsv`, `FutureB.tsv` and covariance TSVs: readable measurement definitions.
- `reference_state.tsv`, `reference_parameters.tsv`, `selected_samples.tsv`: joint state and sector ownership, selected chain entries and likelihood mismatch checks.
- `center_diagnostics.tsv`: comparison to sector medians and central 68% intervals; shifts in future-sigma units are a diagnostic, not a goodness-of-fit statistic.
- `settings.tsv`, `SHA256SUMS`: run settings and SHA-256 hashes of input chains, executables, candidate table, state and dataset files. Record the source commit separately. These files are not a replacement for the historical Python-run `manifest.json`.
- `P`, `V`, `D`, `PVD_reference`, `check_*` TSVs/logs and `verify_*` logs: replay audit and validation details.

For both datasets the builder evaluates the actual model loader at the center and at a displaced mixing-phase state. It checks closure at the center except for the retained upper limit, compares the experimental likelihood to an independent Cholesky solve in covariance space, and confirms that the nonexperimental contribution does not change.

### Regression against the actual production inputs

Keep the original generated files intact. After rebuilding from the original chains, compare the new directory with the archive.

```sh
./build-forecast/forecastBuild --compare \
  future_datasets/sector_reference_v1 \
  future_datasets/sector_reference_cpp_v1
```

This checks both reference parameter vectors, coordinate order/angle flags, centers in units of their original errors (tolerance 1e-7), relative errors (1e-9), and standardized precision entries (scaled tolerance 1e-9). It does not demand byte identity, because the floating-point linear algebra differs. If comparison fails, retain the original files and investigate before adopting the port. No new PT fit is required if the production input files are unchanged.

The archived datasets were checked using the supplied joint reference state. The original sector chains were unavailable for this check, so reproducing the selection of that state from the chains remains a separate validation step.

## Production and provenance

`mainGM` uses published CMS inputs for ordinary fits. For a full indSU3 PVD forecast, pass `--forecast-file path/to/FutureA.dat` or `--forecast-file path/to/FutureB.dat`. The file supplies the experimental likelihood as generated. The CMS selection applies only to the offline tools. Supplying `--forecast-file` with a missing or empty path is an error.

Use distinct proposal, checkpoint and output paths for each job. Archive the submitted SLURM scripts, original datasets and covariances, historical `manifest.json`, reference state and diagnostics. Store the ROOT chains and original Python generator snapshot separately. Keep large replay tables, build artifacts and credentials out of version control.
