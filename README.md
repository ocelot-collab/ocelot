Accelerator, radiation and x-ray optics simulation framework

# Ocelot

Ocelot is an open-source multiphysics simulation toolkit for accelerator physics.
It is designed to model Free Electron Lasers (FELs), storage rings, and transport lines using a modular and scriptable Python interface.

- **Website**: [https://www.ocelot-collab.com](https://www.ocelot-collab.com)
- **Documentation**: [https://www.ocelot-collab.com/docs/docu/intro](https://www.ocelot-collab.com/docs/docu/intro)
- **Tutorials**: [https://www.ocelot-collab.com/docs/tutorial/intro](https://www.ocelot-collab.com/docs/tutorial/intro)
- **Source code**: [https://github.com/ocelot-collab/ocelot](https://github.com/ocelot-collab/ocelot)
- **Bug reports**: [https://github.com/ocelot-collab/ocelot/issues](https://github.com/ocelot-collab/ocelot/issues)
- **License**: [GPL-3.0 license](https://github.com/ocelot-collab/ocelot/blob/master/LICENSE)
- **Agent guide**: [AGENTS.md](./AGENTS.md)

---

## Features

Ocelot provides:

- A modular framework for beam dynamics simulations (tracking, optics, matching)
- Physics processes including:
  - Space charge
  - Coherent synchrotron radiation (CSR)
  - Wakefields
  - and many more
- A framework for FEL-related studies and synchrotron calculation
- Jupyter-based interactive tutorials for education and development


---

## Getting Started

Ocelot requires Python 3.11 or newer. Python 3.10 is no longer supported.

For requirements and installation instructions, see the official guide:
👉 [**Installation & Setup**](https://www.ocelot-collab.com/docs/docu/intro)

To explore tutorials, visit:
👉 [**Tutorial Overview**](https://www.ocelot-collab.com/docs/tutorial/intro)
👉 [**Student-Friendly Introduction**](https://www.ocelot-collab.com/docs/tutorial/tutorial-beam-dynamics/for_students)

## Plotting optics and electron beams

When writing an accelerator example or tutorial, first check the plotting
functions in `ocelot.gui.accelerator`. Use `plot_opt_func` to see how the
beta functions and dispersion vary through the magnets. Use `show_e_beam`
to inspect a `ParticleArray` at one location, including its current, slice
emittances and longitudinal phase space.

```python
import matplotlib.pyplot as plt
import ocelot as ocl
from ocelot.gui.accelerator import plot_opt_func, show_e_beam

d = ocl.Drift(l=0.5)
lat = ocl.MagneticLattice([d, ocl.Quadrupole(l=0.2, k1=1.0), d])
entrance = ocl.Twiss(E=0.13, beta_x=3, beta_y=2, emit_xn=0.5e-6, emit_yn=0.5e-6)
optics = ocl.twiss(lat, entrance, nPoints=80)
plot_opt_func(lat, optics, top_plot=["alpha_x", "alpha_y"])

bunch = ocl.generate_parray(tws=entrance, nparticles=20_000)
show_e_beam(bunch, nparts_in_slice=500, title="Bunch at the entrance")
plt.show()
```

For custom curves above a lattice, `plot_API` returns the figure and plotting
axes. For a single particle-density view, `show_density` accepts a Matplotlib
axis. Use Matplotlib directly or customize the Ocelot panels when that makes
the physics clearer. See the [double-bend achromat demo](demos/ebeam/dba.py)
and the [injector tracking tutorial](demos/ipython_tutorials/2_tracking.ipynb).

## Import and Startup Notes

Legacy tutorial code using `from ocelot import *` remains supported, but it is
not recommended for new scripts, tests, demos, or generated lattice files.

For user scripts and tutorials, prefer:

```python
import ocelot as ocl

d = ocl.Drift(l=0.5)
qf = ocl.Quadrupole(l=0.2, k1=0.3)
qdh = ocl.Quadrupole(l=0.1, k1=-0.3)
lat = ocl.MagneticLattice((qdh, d, d, qf, d, d, qdh))
tws = ocl.periodic_twiss(lat)
```

This keeps one memorable namespace while avoiding star-import side effects. For
library code, tests, and agent-authored changes, prefer explicit imports from
the submodule that owns the API:

```python
from ocelot.cpbd.elements import Drift, Quadrupole
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.optics import periodic_twiss, twiss
from ocelot.cpbd.beam import Twiss, ParticleArray, generate_parray
```

The root facade is curated and lazy-loaded, so short-lived scripts can start
quickly without importing plotting, radiation, pandas, SciPy, or optional
acceleration modules until those features are actually used.

`twiss(lat, tws0)` propagates explicitly supplied initial Twiss parameters.
Use `periodic_twiss(lat, tws0=None)` when the lattice should determine the
initial periodic optics. An unstable lattice raises `UnstableLatticeError`
instead of logging a warning and returning `None`:

```python
from ocelot.cpbd.optics import UnstableLatticeError, periodic_twiss

try:
    tws = periodic_twiss(lat)
except UnstableLatticeError as exc:
    print(f"Periodic optics are unavailable: {exc}")
```

### Coupled optics in beamlines

Through a rolled quadrupole or solenoid, `twiss(lat, tws0)` transports the
transverse betatron covariance in `(x, px, y, py)` and the four transverse
dispersion components. The matcher uses the resulting projected beta, alpha,
geometric emittance and rms betatron size in each plane. Supply both entrance
emittances for a physical beam. For a correlated entrance beam, set the central
moments `xy`, `xpy`, `ypx` and `pxpy` after subtracting dispersion.

When both emittances are omitted, the projected optics assume equal entrance
emittances. The beam sizes and physical emittances then remain zero. The
plane phases `mux` and `muy` have their Courant–Snyder interpretation for
uncoupled motion. The design periodic solver requires an uncoupled transverse
one-turn matrix and matches the same first-order maps used for propagation.

### Optics about a displaced orbit

See how a displaced quadrupole steers a particle into a sextupole and changes
the focusing in the [misalignment and tracked-orbit optics tutorial](demos/docs/19_misalignment_and_orbit_optics.ipynb).

Pass `reference_orbit=ocl.Particle()` to `twiss` to launch at zero coordinates
at the beam energy given by `tws0.E`. For a horizontal launch offset of 1 mm,
pass `ocl.Particle(x=1e-3)`. Ocelot tracks that particle and evaluates the
focusing along its path. Choose a nonlinear tracking method for magnets whose feed-down you
want to include. Here a steered orbit passes through a sextupole.

```python
import ocelot as ocl

line = ocl.MagneticLattice(
    [ocl.Quadrupole(l=0.2, k1=2.0, dx=1e-3),
     ocl.Drift(l=0.8), ocl.Sextupole(l=0.3, k2=80.0)],
    method={ocl.Sextupole: ocl.SecondTM},
)
tws0 = ocl.Twiss(E=1.0, beta_x=3.0, beta_y=2.0)  # entrance Twiss parameters
optics = ocl.twiss(line, tws0, reference_orbit=ocl.Particle())
print(optics[-1].x, optics[-1].beta_x)
```

For a fixed-momentum ring, `periodic_twiss(ring, reference_orbit="closed")`
finds the transverse closed orbit and evaluates the one-turn Jacobian there.
When supplied, the two geometric emittances weight the horizontal-like and vertical-like normal modes.
The reported emittances, beta and alpha describe the projected beam ellipses.
The phase of each mode follows its position projection in the corresponding
plane. That projection can rotate backwards or vanish in a coupled lattice.
At a zero projection its phase is undefined. Closely spaced observations
resolve phase wrapping between elements.

Each returned sample includes the reference coordinates. Orbit-based dispersion
is the derivative with respect to the local momentum coordinate. This includes
arrival-time feedback through RF. Design optics retains its historical
normalization for incoming dispersion across accelerating cavities.

## Repeated Elements and Position Lookups

A lattice may reuse the same element object at several positions. This is
useful when those placements intentionally share parameters, but the object by
itself then does not identify one position:

```python
import ocelot as ocl

d = ocl.Drift(l=1.0, eid="D")
q = ocl.Quadrupole(l=0.3, k1=1.0, eid="Q")
lat = ocl.MagneticLattice((d, q, d))

lat.find_element_indices(d)                 # [0, 2]
lat.resolve_element_index(d, occurrence=0) # 0
lat.resolve_element_index(d, occurrence=1) # 2
```

Every element exposes three immutable observations. The entrance precedes
the entrance edge, the centre is halfway through the body, and the exit
follows the exit edge. A thin element's centre is its exit.

```python
seed = ocl.Twiss(E=1.0, beta_x=10.0, beta_y=12.0)
second_d = d.centre(occurrence=1)
points = ocl.twiss(lat, seed, observations=[q.entrance, q.centre, q.exit, second_d])
R = lat.first_order_transfer_matrix(energy=seed.E, start=q.exit, stop=second_d)
B, R_map, T = lat.transfer_maps(energy=points[2].E, start=q.exit, stop=second_d)
```

`second_d` above selects the same position as `ocl.Observation(2, "centre")`
or `ocl.Observation("D", "centre", occurrence=1)`. An integer is an absolute
sequence index. An occurrence counts from zero among matches of the object
or ID. Twiss samples retain the requested order, even for multiple thin
elements at the same longitudinal position. A thick `Matrix` has no known
interior transport, so selecting its centre raises `ValueError`.

Both methods take `energy` in GeV. For `first_order_transfer_matrix`, pass the
energy at the lattice entrance. Ocelot accounts for upstream acceleration.
For `transfer_maps`, pass the energy at the selected start (`q.exit` here).
The latter includes second-order feed-down when present. Both include plain
start and stop elements in full.

For a branch in `MachineLayout`, use `anchor_element_id=second_d` to inherit
the position and orientation at the second drift's centre. A string such
as `"Q"` selects the exit of a unique ID. Legacy matching also accepts
observations for `->` references and both endpoints of a `delta` constraint.

Use distinct objects for each selected BPM or corrector in `Orbit`, each
corrector passed to `convert_cors2dipoles` and the four dipoles of a bunch
compressor. These routines need one physical placement per selected object.
Reusing a selected object raises `ValueError`. Give devices unique IDs when
addressing response matrix rows or columns by name.

For photon propagation, `OpticsLine` includes both boundary elements.
Each boundary object must occur once, even when elements within the line
are shared.

`navi.activate_apertures(start=first, stop=last)` includes `first` and
excludes `last`. Plain boundaries and selected apertures must be unique.
To activate just the second placement of a shared aperture, pass
`start=ap.entrance(occurrence=1), stop=ap.exit(occurrence=1)`.
Navigator process boundaries default to element entrances. Use
`navi.add_physics_proc(proc, q.entrance, q.exit)` for the whole magnet.

Attaching calculated Twiss parameters directly to elements remains available
as a convenience for small scripts. Attach only selected unique elements when
the lattice contains reused objects:

```python
tws0 = ocl.Twiss(beta_x=10.0, beta_y=12.0)
tws = ocl.twiss(lat, tws0, attach2elem=[q])
print(q.tws.beta_x)  # Twiss at the exit of the unique q occurrence
```

`attach2elem=True` requires every element instance in the lattice to be unique.
A selected repeated instance also raises because one `element.tws` attribute
cannot represent several locations. Matcher results can address deliberate
repetitions explicitly with `state.twiss_at(element, occurrence=n)`.

### Magnet alignment errors

`errors_seed` updates the lattice in place. Each targeted occurrence gets
independent transverse offsets and a mechanical roll error. To give two slices
of one physical magnet the same draw, pass their zero-based sequence indices
in `shared_groups`.

```python
import ocelot as ocl
from ocelot.cpbd.errors import errors_seed

left = ocl.Quadrupole(l=0.2, k1=1.0)
right = ocl.Quadrupole(l=0.2, k1=1.0)
lat = ocl.MagneticLattice([left, ocl.Marker(), right])
rms = {ocl.Quadrupole: {"offset": 100e-6, "dtilt": 0.0}}
lat, records = errors_seed(lat, rms, shared_groups=[(0, 2)])
assert records[0] == records[2] and records[1] is None
```

`records[i]` holds the absolute `dx` and `dy` in metres and `dtilt` in radians
for `lat.sequence[i]`. A zero RMS sets that component to zero. Untargeted
occurrences keep their alignment and have a `None` record. If a reused element
object needs different alignments, Ocelot copies it, so later strength changes
apply separately to each copy.

In a sector bend, Ocelot measures `dx` and `dy` in the local transverse
axes at each face. Mechanical roll is a rigid rotation about the displaced
entrance axis. For one rolled bend tracked in sections, slice a single bend
element so every section uses the same pivot. Separate bend elements given
the same random draw each have their own entrance pivot.

Replay the draw with `ocelot.cpbd.errors.apply_alignment_errors(other_lat, records)`
on a lattice in the same sequence order. For MPI tracking, pass `errors=records`
to `track_nturns_mpi` on rank zero. With multiple superperiods, records and
slice indices refer to the full repeated sequence.

---

## Core Modules & API Reference

Ocelot's core functionality is organized into key modules:

### 📘 Lattice Elements & Design
- [**Elements**](./ocelot/cpbd/elements/) - Lattice element definitions (dipoles, quadrupoles, cavities, etc.)
  - `OpticElement`, `Element`, `Magnet` - Base classes with inheritance hierarchy
  - `Drift`, `Bend`, `RBend`, `SBend`, `Quadrupole`, `XYQuadrupole`, `Sextupole`, `Octupole`
  - `Cavity`, `TDCavity`, `Undulator`, `Marker`, `Monitor`, `Aperture`

`XYQuadrupole` provides first-order transport and survey about a reference
trajectory entering a quadrupole with offsets and entrance angles in both
transverse planes (`x_offs`, `y_offs`, `x_angle`, `y_angle`).
Its weak-curvature model retains the varying reference curvature, and slices
preserve that same trajectory. See
[XYQuadrupole physics and slices](./ocelot/cpbd/elements/README.md#xyquadrupole-physics-and-slices)
for coordinate conventions, validity limits, and supported tracking methods.

### 🔬 Beam Physics & Tracking
- [**Beam**](./ocelot/cpbd/beam/) - Beam models and particle arrays
  - `Beam`, `Twiss` - Beam envelopes and Twiss parameters
  - `ParticleArray`, `Particle` - Individual particle tracking
  - `generate_parray()`, `ellipse_from_twiss()` - Beam generation utilities

### 🎯 Tracking & Optics
- [**Tracking**](./ocelot/cpbd/track.py) - Particle and beam tracking algorithms
- [**Optics**](./ocelot/cpbd/) - Optics calculations and transfer maps
  - `MagneticLattice` - Core lattice object for simulations
  - `Navigator` - Lattice navigation utilities

RK field tracking supports both fixed Cartesian coordinates and coordinates
relative to a bending reference. See [RK coordinate conventions and current
limits](./ocelot/cpbd/README_RK_COORDINATES.md) and the executed
[Runge–Kutta tutorial](./demos/docs/18_runge_kutta_tracking.ipynb), including
synchrotron-radiation use of the Cartesian integrator.

### Orbit and dispersion response matrices

For a linac, `LinacRmatrixRM` calculates the orbit response
$R_{ij}=\partial u_i/\partial\theta_j$, where $u_i$ is the horizontal or vertical
position at a BPM centre and $\theta_j$ is a corrector angle in radians.
The dispersion response matrix (DRM) gives the change in BPM dispersion per
radian of corrector kick. Choose the excitation to match the measurement.

| Excitation | Ocelot method | Definition |
| --- | --- | --- |
| Energy offset at the lattice entrance | `LinacDisperseTmatrixRM` | $\partial R_{ij}/\partial\delta_0$ at $\delta_0=0$, with $\delta_0=(E_{\rm particle}-E_0)/(p_0 c)$. The method differentiates the active tracking maps directly. |
| Voltage change at one cavity or an RF station | `LinacCavityScanRM` | $[R_{ij}(V+\Delta V)-R_{ij}(V)]/\eta$, with $\eta=\Delta V/E_{\rm norm}$ for electrons using GV and GeV. The corresponding BPM dispersion is $[u_i(V+\Delta V)-u_i(V)]/\eta$. |

Pass the reference energy **at the lattice entrance** in `Twiss(E=...)`.
Ocelot applies the cavity gains along the line. For a voltage scan,
`normalization_energy` is the energy used to normalize the measured voltage
span, for example the nominal section energy. Each selected cavity receives
its weight times the signed end-to-end voltage change. Its RF phase determines
the actual energy gain. BPMs upstream of the first scanned cavity have zero
scan response. Magnets keep their nominal calibration at both voltage settings.

```python
from functools import partial
import ocelot as ocl
from ocelot.cpbd.orbit_correction import Orbit
from ocelot.cpbd.response_matrix import LinacCavityScanRM, LinacRmatrixRM

rf1 = ocl.Cavity(l=1.0, v=0.285, eid="RF1")
rf2 = ocl.Cavity(l=1.0, v=0.285, eid="RF2")
h = ocl.Hcor(angle=0.0002, eid="H")
v = ocl.Vcor(eid="V")
bpm = ocl.Monitor(eid="B")
lat = ocl.MagneticLattice((rf1, rf2, h, v, ocl.Drift(l=2), bpm),
                          method={"global": ocl.SecondTM})

scan = partial(LinacCavityScanRM, cavity_weights={rf1: 0.5, rf2: 0.5},
               voltage_step=0.001, normalization_energy=0.700)
orbit = Orbit(lat, rm_method=LinacRmatrixRM, disp_rm_method=scan)
entrance = ocl.Twiss(E=0.130)
orbit.response_matrix.calculate(entrance)
orbit.disp_response_matrix.calculate(entrance)
drm = orbit.disp_response_matrix.get_matrix()  # rows X then Y, columns H then V
dispersion = orbit.get_dispersion()            # model minus design, in metres
```

To calculate just the scan dispersion, call
`dx, dy = orbit.disp_response_matrix.method.read_virtual_dispersion(E0=entrance.E)`.
Here a 1 MV station scan adds 0.5 MV per cavity. For a single cavity use
`cavity_weights={rf1: 1.0}`. For entrance dispersion, pass
`disp_rm_method=LinacDisperseTmatrixRM` from the same module. Use chromatic
tracking maps such as `SecondTM` for the magnets and drifts when calculating
a DRM. A linear `TransferMap` omits their second-order dependence on energy.
`LinacSimRM` and `LinacDisperseSimRM` provide corrector-step tracking checks
for the orbit and entrance-dispersion responses, respectively. The latter
uses a finite entrance offset of 0.01, which can matter in a nonlinear line.

### ⚡ Physics Processes
- [**Space Charge**](./ocelot/cpbd/sc.py) - Space charge effects
- [**CSR**](./ocelot/cpbd/csr.py) - Coherent synchrotron radiation
- [**Wake Fields**](./ocelot/cpbd/wake3D.py) - Longitudinal and transverse wake effects
- [**Physics Processes**](./ocelot/cpbd/physics_proc.py) - Extensible framework for custom effects

### 🔧 Advanced Features
- [**Chromaticity Compensation**](./ocelot/cpbd/chromaticity.py)
- [**Beam Matching**](./ocelot/cpbd/match.py) - Automated optics matching
- [**Beam Parameter Calculations**](./ocelot/cpbd/beam_params.py)

---

## We welcome feedback, contributions, and new ideas

- [How to create a pull request](https://www.ocelot-collab.com/docs/docu/how-to/pull_request)
- [How to add unit tests](https://www.ocelot-collab.com/docs/docu/how-to/unit_test)
- [How to create your own Physics Process class](https://www.ocelot-collab.com/docs/docu/how-to/phys_proc)

## Note to Developers
### Installation
For development, use Python 3.11 or newer to create a virtual environment and
install the development dependencies:
```bash
#!/usr/bin/env bash

python3.11 -m venv .venv

. .venv/bin/activate # or for Windows: .venv\Scripts\activate
pip install --upgrade pip
pip install -e ".[dev]"
```
This automatically installs all dependencies locally into the folder `.venv` whithout changing your system Python installation.
This package is then added to the environment as is (editable mode) so that changes to the source code are immediately reflected in this environment.

### Optional features

Install additional dependencies for the features you use:

```bash
pip install -e ".[openpmd]"  # openPMD file I/O and viewer
pip install -e ".[pmd]"      # openPMD tools plus openpmd-beamphysics
pip install -e ".[mpi]"      # MPI bindings (requires an MPI runtime)
pip install -e ".[moga]"     # multi-objective optimization with DEAP
pip install -e ".[plotly]"   # interactive 3D machine layouts
pip install -e ".[tutorials]"  # notebook tools and optional tutorial dependencies
```

Survey calculations and 2D plotting do not require Plotly. The `tutorials` extra
includes Plotly, and `dev` includes the tutorial dependencies. Seaborn is not
required: the example heatmaps use Matplotlib. For a non-editable installation,
use `pip install "ocelot-collab[tutorials]"` (or `ocelot-collab[plotly]`).
Specialized examples may also need the feature extras listed above.

Extras can be combined, for example `pip install -e ".[dev,openpmd,moga]"`.
The public documentation uses Docusaurus in the separate
[website repository](https://github.com/ocelot-collab/ocelot-collab.github.io).
The unused `docs` extra and Sphinx dependencies have been removed.

### OpenMP conflicts on macOS

A pip environment created from a conda Python can load pyFFTW's bundled
`libomp.dylib` alongside the conda runtime used by Numba. Parallel calculations
can then abort with `OMP: Error #15` or a segmentation fault. This can be
reproduced with pyFFTW and Numba alone, without Ocelot.

For simulations launched sequentially from one Python thread, select Numba's
built-in `workqueue` backend before starting Python:

```bash
export NUMBA_THREADING_LAYER=workqueue
python -m pytest unit_tests -q
# Or run your simulation with the same environment setting.
```

This changes the threading backend, not the radiation calculation. Numba's
`workqueue` backend does not support concurrent or nested parallel calls. For
those workflows, use an environment with compatible OpenMP libraries or a
supported TBB installation; see the
[Numba threading documentation](https://numba.readthedocs.io/en/stable/user/threading-layer.html).
Setting `KMP_DUPLICATE_LIB_OK=True` does not resolve the incompatible runtimes
and can turn the initialization error into a crash.

### Tools

See [development checks and release publishing](RELEASE.md) for the complete
workflow. Checks do not prepare a release, and publishing requires explicit upload
flags. Demo logs and execution reports are saved under `tmp/demo-check-*`.

Useful tools for development can be found in the `tasks.py` script for automating common development tasks. Use `inv --list` to see available commands (requires `invoke` package automatically installed by the previous step).

For example if you want to run the unit tests and demos, you can use the command:
```bash
inv run-tests run-demos
```

## **Disclaimer**
The OCELOT code comes with absolutely NO warranty. The authors of the OCELOT do not take any responsibility for any damage to equipments or personnel injury that may result from the use of the code.
