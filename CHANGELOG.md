# Changelog

All notable changes to OCELOT will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).
Versioning is date based: `YY.MM.patch`.

## [Unreleased]

### Security

- Fixed arbitrary Python execution when importing shared lattice files.
  `read_lattice_elegant()` now parses numeric survey and parameter fields
  with `float()`. `madx2ocelot()` now builds elements directly from supported
  MAD-X sequence declarations and arithmetic expressions. It rejects macros
  and file inclusion. RF cavities specified by harmonic number also require
  an explicit `FREQ` in MHz. Thanks to
  @r3vpwnx for reporting [#329](https://github.com/ocelot-collab/ocelot/issues/329).

### Added

- Added `element.entrance`, `element.centre` and `element.exit` observations
  for optics, transport, matching and process scheduling. Reused elements
  accept a zero-based occurrence. `MagneticLattice.first_order_transfer_matrix()`
  uses the reference energy at the lattice entrance.
- Added RF voltage scans over selected cavities for dispersion measurements.
- Added zero-length `SRot` and `YRot` elements for EuXFEL surveys. They rotate
  the downstream frame about the local longitudinal and vertical axes,
  respectively, and use identity particle maps.
- Analytical XYQuadrupole transfer maps and survey support, with CSR reference
  trajectories and physics regression tests. Entrance directions `x_angle`
  and `y_angle` extend the map, arrival time, survey and CSR field geometry
  according to the updated paper; both default to zero for compatibility.
- ExactDriftTM for finite-angle, finite-energy drift tracking.
- Matcher phase-advance targets and explicit lattice-occurrence resolution for
  repeated element instances.
- Release commands in `tasks.py` with explicit PyPI/Anaconda upload flags,
  clean tagged-source checks, and a restored release checklist.
- Demo execution reports, per-example logs, copied input trees and timeouts.

### Changed

- Generated lattice files now name the initial Twiss object `twiss0`.
  Lattice export functions still accept the legacy `tws0` keyword.
- Exposed `energy_loss`, `quant_diff`, `filling_coeff`, `radius`, and `step`
  as named keyword parameters of `SpontanRadEffects`. Misspelled constructor
  options now raise a `TypeError`.
- `errors_seed` now returns one alignment record per lattice occurrence.
  Use `records[i]` for sequence index `i`. This replaces the dictionary
  keyed by element ID and supports repeated elements and duplicate IDs.
- Periodic design optics requires an uncoupled transverse one-turn map.
  Use `periodic_twiss(ring, reference_orbit="closed")` for coupled normal modes.

- Renamed CSR `x_qbin` to `charge_binning_fraction` and `step_unit` to
  `mesh_step_quantum`. The old constructor arguments and attribute assignments
  now raise errors naming the replacements. Documented the binning blend,
  mesh-spacing rounding and units.
- Reduced CSR binning and kernel allocation overhead without changing the mesh,
  smoothing or integration settings. Added a reproducible timing benchmark
  with optional comparison against an earlier CSR implementation.
- Separate `periodic_twiss()` from propagation with `twiss()`; unstable periodic
  solutions raise `UnstableLatticeError`. Update callers that relied on implicit
  periodic initialization.
- Use lazy public imports to reduce startup costs.
- RK tracking uses mechanical normalized momenta, corrected finite-beta rigidity
  and flight time, and a common entrance reference for curvilinear slices.
  Global tau is relative to the straight Cartesian Z axis.
- Global RK tracking retains only the current state and path, avoiding full
  trajectory storage for large bunches; SR keeps its sampled trajectories.
- Update RK tutorials, coordinate documentation and affected regression references.
- Development/release scripts are consolidated in `tasks.py`. Local preparation
  no longer pushes or uploads automatically, and failed checks stop the command.
- Raised the minimum supported Python version from 3.10 to 3.11 in the Python
  package and conda recipe, matching the pandas 3 and scikit-learn 1.9 minimums.
- Added scikit-learn and TFS-Pandas dependencies and synchronized their conda
  requirements with the Python package.
- Added `mpi` and `moga` installation extras. Kept the `openpmd` extra for
  openPMD I/O and expanded `pmd` to include both openPMD and openpmd-beamphysics.
- Replaced the obsolete `pmd-beamphysics` distribution with the maintained
  `openpmd-beamphysics` package and its `beamphysics` import, fixing PMD file
  writing with NumPy 2.
- Added separate script and notebook exclusions to the demo runner.

### Fixed

- `MachineLayout.survey()` rejects ambiguous anchor IDs. Use an observation
  such as `d.centre(occurrence=1)` to select the exact branch point.
- Orbit correction, corrector conversion and bunch compressor geometry
  now reject repeated selected devices before changing their state.
  Corrector conversion distinguishes consecutive kicks at the same position.
- Legacy matching requires unique `->` references and `delta` endpoints.
  Photon `OpticsLine` rejects repeated start or stop objects.
- `Navigator.activate_apertures()` now raises `ValueError` for repeated
  `start` or `stop` objects. It validates all selected aperture locations
  before registering any cuts.
- Corrected the longitudinal intrabeam scattering rate and the on-axis
  longitudinal space-charge impedance for a uniform round beam.
- Corrected trajectory and dispersion response matrices and preserved the
  initial corrector settings during tracking probes.
- Fixed reference-energy tracking in beam-based alignment and restricted the
  SASE1 example fit to quadrupoles observable in its measurements.
- `LatticeEnergyProfile` preserves physical transverse momenta as well as
  individual particle energies when switching to a magnetic section's design
  reference. This corrects fixed-magnet tracking of off-energy bunches.

- Corrected `SpontanRadEffects` mean loss in helical undulators and both
  radiation moments in dipoles. Quantum variance scales with magnetic length.
  Per-particle energy kicks preserve the direction of the electron momentum.
- Corrected open-beamline Twiss propagation and matching through transverse
  coupling. Rolled quadrupoles and solenoids now transport cross-plane
  correlations and dispersion. Projected emittances and rms betatron sizes
  include coupling and the geometric emittance damping of accelerating maps.
  Generating a bunch from coupled entrance Twiss parameters preserves the specified transverse correlations.
- Preserve particle energies and transverse momenta in
  `recalculate_ref_particle()` by rescaling normalized momentum coordinates
  when the reference energy changes.
- Fixed the survey of a thin `Multipole`. The normal and skew dipole components
  of `kn[0]` turn the reference direction at zero length, using the same
  design tilt convention as `SBend`. Higher-order strengths alone preserve
  the survey frame.
- CSR reference trajectories now join analytical arcs and RK field orbits in
  transported element frames, including bends in different planes. RK bends
  stop at the specified arc length without duplicate endpoint samples.
- Map Navigator distance to physical CSR trajectory arc length for undulators,
  use the physical kick length, normalize sampled tangents, honor field-map
  lengths and exclude the process stop element from preparation.
- Honor undulator phase and vertical strength in CSR fields. Preserve all
  magnetic-field components in line and rectangular field maps, including
  repeated maps and unordered six-column grids.
- CSR density reconstruction now preserves total charge at overlapping-bin
  boundaries and normalizes sampled Gaussian contributions. Fixed rectangular
  and triangular smoothing indices, endpoint sampling, and charge binning for
  unequal particle weights.
- Corrected CSR kernel interpolation on repeated or nonmonotonic retarded
  coordinates, analytic branch selection, and the final convolution sample.
  CSR now honors `step_unit` and applies kicks shorter than `traj_step`.
  Added focused regression tests and updated affected tracking references.
- SaferCSR now uses the CSR region's local origin and actual trajectory spacing
  for curvature checks, handles boundary indices and tiny-width warnings, and
  accepts CSR constructor keyword arguments.
- Cavity and TWCavity longitudinal maps now consistently use the time-like
  coordinate `tau = c * (t - t_ref)`: corrected RF phase and energy-kick beta
  factors, matched the tracking Jacobian to the linear map, and stabilized
  first- and second-order flight-time coefficients at either zero crossing
  and at vanishing voltage. Updated the R-matrix notebook derivation.
- Keep Genesis beam-rematching Twiss parameters real when NumPy returns complex
  eigenpair arrays with zero imaginary parts, preventing CPBD phase errors on
  subsequent propagation.
- SR momentum/slope conversion, endpoint timing and restoration, trajectory
  sampling, and normalization when radiation energy loss changes beam energy.
- MAD second-order map integrals and singular limits; Twiss phase advances
  between pi and 2*pi; cumulative particle propagation in `trace_z`.
- Matcher matrix energies after acceleration and success reporting when targets
  remain unmet; preserve metadata and loss tracking when extracting particles.
- Release commits with staged differences and Conda source-tag version updates.
- Kept extracted and loaded response matrices writable with pandas 3 so callers
  can continue editing and injecting response-matrix values.
- Corrected the longitudinal-coordinate sign when importing PMD particle groups,
  preserving bunch order through an export/import round trip.
- Added an absolute tolerance of `1e-15` to the CSR particle and space-charge
  Twiss reference comparisons so roundoff near zero does not fail relative
  checks. Reference data and simulation algorithms are unchanged.
- Documented a Numba `workqueue` workaround for conflicting OpenMP runtimes in
  mixed conda/pip environments on macOS.

### Removed

- Removed the inactive CSR options `filter_order`, `n_mesh`, and `debug`.
  Passing them to the constructor now raises `TypeError`; use `pict_debug`
  for wake plots and Python logging for diagnostic messages.
- Removed the unused `docs` extra and Sphinx dependencies. Public documentation
  is built with Docusaurus in the website repository.

## [26.06.1] - 2026-06-08

### Added

- Added `scripts/publish_release.py` for explicit PyPI and Anaconda artifact
  publishing after release preparation.
- Added `scripts/RELEASE.md` with the recommended release checklist and command
  order.

### Changed

- Made global lattice transfer-map requests permissive and silent when an
  element family does not support the requested active transformation. The
  element now falls back to its `default_tm`, while explicit unsupported
  family-specific requests still raise an error.
- Updated element architecture documentation to describe explicit versus global
  transfer-map selection.
- Ignored generated `*.egg-info/` package metadata directories.
- Cleaned up selected electron-beam demo scripts.

### Fixed

- Fixed the conda release build script metadata for the `ocelot-collab`
  package.
- Removed repeated global transfer-map fallback warnings for cavities during
  common optics and tracking calls such as `twiss`.

## [26.06.0] - 2026-06-07

### Added

- Added Runge-Kutta transfer maps for arbitrary magnetic fields, including the
  OCELOT and global-frame RK variants, constructor parameters, field tests, and
  tutorial material.
- Added element offset support in constructors and tests covering offset-aware
  RK tracking.
- Added the object-oriented matcher module, matcher tests, SVD weights, and
  ParticleArray Twiss matching support.
- Added BBA utilities, response-matrix caching, per-measurement launch modes,
  tutorial material, and unit tests.
- Added LongWake and LinLongWake tracking support with tests and reference data.
- Added lattice layout and survey tooling, including 2D/3D plotting helpers,
  survey demos, and survey tests.
- Added architecture contract tests for element transfer-map selection,
  slicing, wrapper atoms, matrix maps, energy gain, and undulator behavior.
- Added legacy matching tutorial notebooks and updated THz source, R-matrix,
  compression, and high-resolution optics tutorials.
- Added release-preparation automation in `scripts/prepare_release.py`.

### Changed

- Refactored `ocelot.cpbd.beam` into a package with dedicated modules for core
  beam objects, particles, generation, analysis, utilities, and noise.
- Clarified and documented CPBD element and transfer-map contracts, parameter
  containers, wrapper APIs, slice behavior, and supported methods.
- Updated lattice serializers and adaptors to use the public wrapper API.
- Cleaned up default element transfer-map selection rules and matrix slice atom
  naming.
- Made `numexpr`, `pyfftw`, and `numba` required package dependencies in
  `setup.py`; the public installation docs previously listed them as optional
  speed-up dependencies.
- Declared Python 3.10+ package support.

### Fixed

- Fixed sliced Runge-Kutta tracking behavior and revised the RK tracking
  tutorial.
- Fixed RBend edge angles after angle updates and deduplicated first-order bend
  edge matrix calculations.
- Fixed Twiss emittance handling when energy is not provided.
- Fixed adaptor attribute access and TFS import behavior.
- Fixed MPI imports so MPI is imported only when used.
- Fixed cavity second-order terms for the phase-90-degree removable singularity
  and negative-gain fallback behavior.
- Fixed matching edge cases, including Drift length variables and delta
  constraints.
- Fixed floating-point handling reported in issue #293.

### Removed

- Removed the monolithic `ocelot/cpbd/beam.py` implementation in favor of the
  new `ocelot.cpbd.beam` package structure.

[Unreleased]: https://github.com/ocelot-collab/ocelot/compare/v26.06.1...HEAD
[26.06.1]: https://github.com/ocelot-collab/ocelot/compare/v26.06.0...v26.06.1
[26.06.0]: https://github.com/ocelot-collab/ocelot/compare/v25.07.0...v26.06.0
