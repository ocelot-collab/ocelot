# CPBD Element Architecture: Developer Note

This note is for developers working inside `ocelot.cpbd`.

It has two goals:

1. explain how the current element machinery works
2. describe a safe evolution path that makes the current architecture clearer without changing user-visible behavior

The public Ocelot documentation already explains how to use elements such as
`Bend`, `SBend`, `RBend`, `Cavity`, and `Quadrupole`. What is harder to see
from the outside is the internal contract between wrappers, atoms, parameter
containers, and transformations. That contract is the part that matters when
reading or modifying the current implementation.

In this note:

- `wrapper` means the public element object that users and lattices usually hold, typically an `OpticElement` subclass such as `Quadrupole` or `Cavity`
- `atom` means the internal physics object stored on the wrapper, usually as `wrapper.element`
- `parameter container` or `TMParams` means the structured data object built by the atom and passed to a transformation, for example `FirstOrderParams`, `SecondOrderParams`, or `CavityParams`
- `transformation` means the tracking algorithm object built from the element hooks and `TMParams`, for example `TransferMap`, `SecondTM`, `KickTM`, or `CavityTM`

## Bottom Line

The current implementation already has a clear high-level split:

- element physics lives on atoms, while tracking algorithms live in transformations
- one element family can support more than one active tracking method
- first-order optics can remain available even when active tracking uses another TM
- the public wrapper preserves a stable user-facing API across lattice and tracking code

The main source of complexity is that much of the contract is still implicit.

In the current code, a developer often has to infer important rules from
implementation details:

- `OpticElement` participates directly in framework behavior; it is not just a thin facade
- wrapper forwarding hides where physics state is actually stored
- TM support and edge behavior have historically been inferred from hook presence, wrapper restrictions, and fallback rules
- some family behavior is only obvious after reading both the wrapper and the atom

The current work therefore focuses on making the existing contract explicit
rather than replacing the architecture first.

That work has already started in three ways:

1. the current contract is being documented explicitly in this note
2. architecture-level unit tests now freeze the important behavior
3. wrapper TM declarations and edge behavior are being made more explicit

The next steps continue in the same direction:

1. finish making per-family capabilities visible
2. keep tightening contract tests around edge and TM behavior
3. simplify local parts of the current design only where that improves clarity without changing physics

Users should only see the results as clearer developer-facing behavior, safer
maintenance, and preserved physics results within tolerance.

## The Current Runtime Model

One logical beamline element is usually split into four parts:

1. a public wrapper in `elements/<name>.py`
2. a physics implementation object in `elements/<name>_atom.py`
3. a `TMParams` container in `tm_params/`
4. a tracking transformation in `transformations/`

In short:

- wrapper = public facade and framework behavior
- atom = physics state and element-specific formulas
- `TMParams` = typed data contract between element physics and tracking
- transformation = algorithm that applies the map

Every public element wrapper also has a family default active tracking method
(`default_tm`).

- for many families this default is `TransferMap`, meaning the first-order linear map
- some families use a different default, for example `CavityTM`, `TWCavityTM`, or `MultipoleTM`

If the user does not request anything else, the wrapper starts with that family
default.

There are three common ways to request a different active TM:

1. at construction time:

```python
from ocelot.cpbd.elements import Quadrupole, Octupole
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.transformations.kick import KickTM

quad = Quadrupole(l=0.4, k1=1.2, tm=SecondTM)
octu = Octupole(l=0.2, k3=3.0, tm=KickTM)
```

2. on an existing element:

```python
from ocelot.cpbd.transformations.second_order import SecondTM

quad.set_tm(SecondTM)
```

3. for a whole lattice or selected element families through `MagneticLattice`:

```python
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.transformations.second_order import SecondTM
from ocelot.cpbd.transformations.kick import KickTM
from ocelot.cpbd.elements import Octupole

lat = MagneticLattice(cell, method={"global": SecondTM, Octupole: KickTM, "nkick": 5})
```

If `method` is changed after lattice construction, call:

```python
lat.update_transfer_maps()
```

Important:

- not every family allows every TM to stay active
- families such as `Cavity`, `TWCavity`, `Multipole`, and `XYQuadrupole` expose only one active TM by declaring `supported_tms = {default_tm}`
- those single-method families still keep their `TransferMap` path in `first_order_tms` for optics / Twiss calculations, not for active beam tracking; explicit requests for another active TM raise. See the `TM Roles` section below.
- broad global lattice requests such as `method={"global": SecondTM}` are allowed to fall back silently to `default_tm`

This is the central call chain:

```text
MagneticLattice.update_transfer_maps()
    -> element.set_tm(...)
    -> OpticElement._create_tms(...)
    -> Transformation.from_element(...)
    -> atom.create_*_params(...)
    -> TMParams
    -> Transformation.map_function(...)
```

## Worked Examples

The abstract split is easier to understand when traced through representative
families.

For most developers with a physics background, the most useful mental model is:

- wrapper = the public beamline element and its usage policy
- atom = the physics model and formulas
- transformation = the tracking method / propagator
- `TMParams` = the coefficients or structured data passed from the physics model to the propagator

### Example 1: Quadrupole

```python
from ocelot.cpbd.elements import Quadrupole
from ocelot.cpbd.transformations.second_order import SecondTM

q = Quadrupole(l=0.4, k1=1.2)
```

What exists conceptually after construction:

- the public lattice element is the `Quadrupole` wrapper
- inside it, `q.element` is a `QuadrupoleAtom`
- the default active tracking method is `TransferMap`
- because `Quadrupole` has no edges, CPBD builds only one `MAIN` map

So the runtime picture is:

```text
Quadrupole wrapper
    -> QuadrupoleAtom physics
    -> create_first_order_main_params(...)
    -> FirstOrderParams
    -> TransferMap(MAIN)
```

If you later switch the active method:

```python
q.set_tm(SecondTM)
```

the physical quadrupole does not change. What changes is the active
transformation:

```text
same QuadrupoleAtom
    -> create_second_order_main_params(...)
    -> SecondOrderParams
    -> SecondTM(MAIN)
```

Important:

- `q.tms` now uses `SecondTM` for active tracking
- `q.first_order_tms` still exists and still uses `TransferMap`
- therefore one quadrupole keeps a linear optics view and a possibly different active tracking view

#### Following `q.first_order_tms` to the real matrix

One common source of confusion is that:

```python
q.first_order_tms
```

does not return an `R` matrix directly. It returns a list of transformation
objects.

For a quadrupole without edges, the practical result is conceptually:

```text
[TransferMap(MAIN)]
```

Important:

- `q.first_order_tms` is a property, not a method; write `q.first_order_tms`, not `q.first_order_tms()`
- for a no-edge family such as `Quadrupole`, the list usually has one `MAIN` transformation
- for an edge-aware family such as `Bend` or `Cavity`, the list may contain `ENTRANCE`, `MAIN`, and `EXIT`

The actual first-order params appear only when energy is known:

```python
q = Quadrupole(l=0.4, k1=1.2)
tm = q.first_order_tms[0]
params = tm.get_params(energy=1.0)

R = params.get_rotated_R()
B = params.B
```

So the real runtime chain is:

```text
q.first_order_tms
    -> TransferMap object
    -> tm.get_params(energy)
    -> FirstOrderParams
    -> params.get_rotated_R()
```

Why the extra step exists:

- the transformation object is lazy
- many maps depend on the incoming reference energy
- some families such as cavities also change that energy along the beamline
- therefore CPBD usually cannot materialize every map correctly at element construction time

For a whole transformation sequence, energy must be advanced after each map:

```python
E = 1.0
Rs = []
for tm in q.first_order_tms:
    Rs.append(tm.get_params(E).get_rotated_R())
    E += tm.get_delta_e()
```

That bookkeeping is exactly why helper methods such as `q.R(energy)` and
`q.B(energy)` exist: they already perform the `get_params(...)` call and the
energy propagation through the sequence.

### Example 2: Cavity

```python
from ocelot.cpbd.elements import Cavity

c = Cavity(l=0.3, v=0.002, freq=1.3e9, phi=20.0)
```

`Cavity` is the clearest example of why wrappers and atoms are separate.

Physics side:

- `CavityAtom` stores RF voltage, phase, coupler-kick data, and energy gain
- it can build both first-order optics parameters and cavity-specific tracking parameters

Wrapper side:

- the wrapper declares `supported_tms = {CavityTM}`
- therefore active tracking uses `CavityTM`, not `TransferMap`
- but `first_order_tms` is still built with `TransferMap` for optics / Twiss

So for cavity the two TM roles are different:

```text
active tracking: CavityTM
optics / Twiss:  TransferMap
```

Because `Cavity` has `has_edge=True`, it does not build one map but three:

```text
ENTRANCE -> MAIN -> EXIT
```

Conceptually this means:

- entrance coupler / edge effect
- cavity body
- exit coupler / edge effect

This is why `Cavity` is a useful reference family when reading the
architecture: it shows that the linear optics path and the active tracking path
are separate concepts.

### Example 3: Bend

```python
from ocelot.cpbd.elements import Bend

b = Bend(l=1.0, angle=0.1, e1=0.02, e2=0.03)
```

`Bend` is the most natural edge-aware example because accelerator physicists
already think about it as entrance face, body, and exit face.

For first-order tracking the structure is:

```text
TransferMap(ENTRANCE), TransferMap(MAIN), TransferMap(EXIT)
```

If the active method is changed to `SecondTM`, the structure becomes:

```text
SecondTM(ENTRANCE), SecondTM(MAIN), SecondTM(EXIT)
```

So the wrapper contract for an edge-aware family is not "one element gives one
map". The current contract is:

- no-edge family: one `MAIN` map
- edge-aware family: `ENTRANCE -> MAIN -> EXIT`

### Example 4: What `MagneticLattice` actually does

```python
from ocelot.cpbd.elements import Quadrupole, Cavity
from ocelot.cpbd.magnetic_lattice import MagneticLattice
from ocelot.cpbd.transformations.second_order import SecondTM

cell = (
    Quadrupole(l=0.4, k1=1.2, eid="Q1"),
    Cavity(l=0.3, v=0.002, freq=1.3e9, phi=0.0, eid="C1"),
)

lat = MagneticLattice(cell, method={"global": SecondTM})
```

`MagneticLattice` does not do the element physics itself. It asks each wrapper
to choose its active TM according to wrapper policy.

Conceptually:

```text
MagneticLattice
    -> wrapper decides whether requested TM is allowed
    -> atom builds params for the selected TM
    -> transformation tracks particles
```

In this example:

- `Quadrupole` accepts `SecondTM`, so its active tracking becomes second-order
- `Cavity` does not expose `SecondTM` as an active TM, so the global request falls back to `CavityTM`
- `Cavity` still keeps its first-order `TransferMap` optics path in `first_order_tms`

This is the most important practical reading rule for the current
architecture:

- one physical element family may support more than one active tracking method
- optics / Twiss still uses the always-available first-order path
- wrapper declarations decide what users are allowed to select explicitly

## Edge Contract

`has_edge` is not cosmetic metadata. It changes how CPBD builds both the
always-available optics path and the active tracking path.

- `has_edge = False` means the element builds only one `MAIN` map
- `has_edge = True` means the element builds a three-map sequence: `ENTRANCE -> MAIN -> EXIT`
- this rule applies to `first_order_tms` as well as to the active `tms`
- therefore an edge-aware family must always provide first-order entrance and exit hooks, even if its active tracking TM is a custom family-specific one

For slices built with `get_section_tms(...)`, the current contract is:

- `start_l == 0` includes `ENTRANCE`
- `start_l + delta_l == l` includes `EXIT`
- middle slices rebuild only the `MAIN` map for the requested `delta_l`
- copied edge maps are not rescaled
- `ignore_edges=True` suppresses entrance and exit maps explicitly

If a family declares support for a TM and also has `has_edge=True`, then that
TM must be able to build entrance, main, and exit maps from the atom hooks. If
it cannot, that is a bug in the wrapper contract, not a user mistake.

## TM Roles

Before discussing element families, keep these four notions separate.

### 1. Linear optics / Twiss path

For current `OpticElement` wrappers, `first_order_tms` is always built with
`TransferMap`.

In practice, `TransferMap` is the historical name for the linear first-order
map, i.e. the `R`-matrix-based path used by Twiss and other linear optics
code.

That path is used for:

- Twiss / linear optics code
- the always-available first-order cache
- helper accessors such as `R()` and `B()` unless the active method is `SecondTM`

So a family can have a real `TransferMap` optics path even when the wrapper
does not allow `TransferMap` to stay active as the tracking method.

This is the important distinction:

- every `OpticElement` family is expected to support the `TransferMap` first-order optics path through `first_order_tms`
- but `TransferMap` belongs in `supported_tms` only when that family also allows `TransferMap` as an active particle / beam tracking method for `tms`

So there are two distinct questions:

1. can the family build the linear `TransferMap` optics path for Twiss and `R()`
2. is `TransferMap` also allowed to stay active for `ParticleArray` tracking

For example, `Cavity` answers:

- yes for the optics / Twiss path, because `first_order_tms` is still built with `TransferMap`
- no for active tracking, because `supported_tms = {CavityTM}`

### 2. Active tracking TM

This is `element.tms`, selected through `set_tm(...)` or lattice method
selection.

Examples:

- `TransferMap`
- `SecondTM`
- `KickTM`
- `RungeKuttaGlobalTM`
- `RungeKuttaTM` (legacy name for `RungeKuttaGlobalTM`)
- `RungeKuttaOcelotTM`
- `CavityTM`
- `MultipoleTM`

For RK tracking there are now two coordinate contracts:

- `RungeKuttaGlobalTM` integrates and returns the fixed Cartesian field-frame
  positions and normalized mechanical momenta; the legacy `RungeKuttaTM` name
  inherits this behavior. Only the low-level `rk_track_in_field` uses slopes
- `RungeKuttaOcelotTM` uses the same RK field integration but tracks an
  internal zero reference particle and converts the beam back to Ocelot
  coordinates relative to the transported reference trajectory. Slices use the
  original element-entrance reference, and all particle coordinates reach the
  same exit normal plane. No canonical vector-potential terms are added.

See [RK corrections and remaining work](../README_RK_COORDINATES.md) for timing,
slicing, CSR/SR integration and the limits of the mechanical coordinate convention.

### 3. Atom hook surface

Atoms decide what is mechanically buildable through their
`create_*_params(...)` methods.

Examples:

- `Element` gives generic first-order and second-order hooks
- `Magnet` adds generic kick hooks
- `BendAtom` adds edge hooks and Runge-Kutta hooks
- `MultipoleAtom` adds a dedicated `MultipoleTM` hook while still keeping a first-order optics hook

This hook surface may be broader than the wrapper contract.

### 4. Meaning of `supported_tms`

Recommended meaning:

- `supported_tms` should list wrapper-selectable active particle / beam tracking methods
- it should not be used to encode the always-available `TransferMap` optics path
- if a family keeps a `TransferMap` path only for `first_order_tms`, that should be documented separately
- for audited multi-method wrappers, `supported_tms` should match the TM families that the atom can really build for active tracking
- a family that intentionally exposes only one active TM should use `supported_tms = {default_tm}`, even if its atom can build more internal paths for optics or legacy helper code

So, in short:

- `first_order_tms` answers: what linear `TransferMap` path exists for optics / Twiss
- `supported_tms` answers: what tracking methods may be selected for beam tracking

One more important point:

- `SecondTM` is not applied as "`TransferMap` plus a correction map"
- it is its own transformation class with `R`, `B`, and `T`
- many atoms build the `R` / `B` part by calling their own first-order helper internally, but runtime still applies only the `SecondTM`

## Public Element Capability Inventory

This inventory is based on current code behavior, not on an idealized future
design.

The columns below deliberately separate:

- the always-available linear optics path
- wrapper-declared / wrapper-selectable active tracking methods
- additional hook-based or internal paths that exist today but should not be confused with the public wrapper contract

### Passive and utility families

| Family | Has edge | Linear optics / Twiss path | Declared / selectable active TMs | Extra internal or legacy-buildable paths | Notes |
| --- | --- | --- | --- | --- | --- |
| `Aperture` | No | `TransferMap` via generic `Element` first-order fallback | `TransferMap`, `SecondTM` | none | No dedicated aperture-specific transformation; mainly a holder for aperture metadata and offsets. |
| `Marker` | No | `TransferMap` via generic `Element` first-order fallback | `TransferMap`, `SecondTM` | none | Zero-length reference point. |
| `SRot` / `YRot` | No | Identity | `TransferMap`, `SecondTM` | none | EuXFEL survey-only rotations with identity particle maps. From aligned axes, `SRot(a)` gives `PSI = +a` and `YRot(a)` gives `THETA = -a`. Each acts about its local axis at zero length. |
| `Monitor` | No | `TransferMap` via generic `Element` first-order fallback | `TransferMap`, `SecondTM` | none | Diagnostic state such as `x`, `y`, `x_ref`, `y_ref` lives on the atom. |
| `Matrix` | No | `TransferMap` from stored `R` / `B` data | `TransferMap`, `SecondTM` | none | Full-element maps use the stored `R` / `B` / `T` data. Partial slices are intentionally limited: `first_order_only=True` returns a drift-like first-order optics approximation with linearly scaled `delta_e`, while active partial tracking slices raise. |
| `UnknownElement` | No | `TransferMap` via inherited `Magnet` first-order hook | `TransferMap`, `SecondTM`, `KickTM` | none | Legacy placeholder family, but its generic `Magnet` hook surface is now declared explicitly. |
| `Pulse` | n/a | n/a | n/a | n/a | Separate helper object for time-dependent kicks; not part of the `OpticElement` wrapper/atom/TM stack. |

### Magnet-like families

| Family | Has edge | Linear optics / Twiss path | Declared / selectable active TMs | Extra internal or legacy-buildable paths | Notes |
| --- | --- | --- | --- | --- | --- |
| `Drift` | No | `TransferMap` via `DriftAtom` first-order hook | `TransferMap`, `SecondTM`, `ExactDriftTM`, `KickTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | Useful no-edge reference family; `ExactDriftTM` keeps the normal linear optics path but uses exact field-free particle tracking and path-length update. With an attached `mag_field`, RK can behave as a generic field region. |
| `Quadrupole` | No | `TransferMap` via inherited `Magnet` first-order hook | `TransferMap`, `SecondTM`, `KickTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | Wrapper also exposes convenience properties `k1l` and `k2l`; RK uses the hard-edge quadrupole field unless `mag_field` is attached. |
| `Sextupole` | No | `TransferMap` via inherited `Magnet` first-order hook | `TransferMap`, `SecondTM`, `KickTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | `KickTM` remains the compact nonlinear tracking path; RK uses the hard-edge sextupole field unless `mag_field` is attached. |
| `Octupole` | No | `TransferMap` via inherited `Magnet` first-order hook | `TransferMap`, `SecondTM`, `KickTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | `k3` enters `KickTM` and the hard-edge RK field; `SecondTM` still comes from inherited generic `Magnet` second-order hooks. |
| `Solenoid` | No | `TransferMap` via solenoid-specific first-order hook | `TransferMap`, `SecondTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | `SecondTM` currently comes from the generic `Element` second-order fallback; RK uses a hard-edge longitudinal field. |
| `Hcor` / `Vcor` | No | `TransferMap` via `CorAtom` first-order hook | `TransferMap`, `SecondTM` | none | These are not `Magnet` subclasses, so they do not inherit generic kick hooks. |
| `XYQuadrupole` | No | analytical weak-curvature `TransferMap` via `XYQuadrupoleAtom` | `TransferMap` only | inherited magnetic hooks are not supported tracking paths; the second-order hook raises explicitly | Position-dependent curvature requires the family-specific slice builder. |
| `Bend`, `SBend`, `RBend` | Yes | `TransferMap` via bend entrance/main/exit first-order hooks | `TransferMap`, `SecondTM`, `KickTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | none | `KickTM` is declared here because the bend atoms do provide the full inherited `Magnet` kick hook family, including edges. |

### RF, field-integrated, and special families

| Family | Has edge | Linear optics / Twiss path | Declared / selectable active TMs | Extra internal or legacy-buildable paths | Notes |
| --- | --- | --- | --- | --- | --- |
| `Cavity` | Yes | `TransferMap` via cavity-specific first-order entrance/main/exit hooks | `CavityTM` only | first-order `TransferMap` exists for optics but is not exposed as an active tracking method | Most important complex reference family for edge handling and `delta_e`. |
| `TWCavity` | Yes | `TransferMap` via traveling-wave cavity first-order hooks | `TWCavityTM` only | first-order `TransferMap` exists for optics but is not exposed as an active tracking method | The atom currently warns that this family is unfinished. |
| `TDCavity` | No | `TransferMap` via `TDCavityAtom` first-order hook | `TransferMap`, `SecondTM` | none | A straightforward no-edge RF family that follows the normal wrapper-declared TM contract. |
| `Undulator` | No | `TransferMap` via `UndulatorAtom` first-order hook | `TransferMap`, `SecondTM`, `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM`, `UndulatorTestTM` | none | `MagneticLattice.update_transfer_maps()` also has special-case length handling when a field map is attached. |
| `Multipole` | No | `TransferMap` via `MultipoleAtom` first-order hook | `MultipoleTM` only | first-order `TransferMap` exists for optics but the wrapper intentionally exposes only `MultipoleTM` as an active tracking method | This first-order path is a linearized multipole optics map, not a pure drift. |

### XYQuadrupole Physics and Slices

`XYQuadrupole` implements the analytical linear model from S. Tomin,
*Beam Transport Through a Quadrupole with Offsets in Both Transverse Planes*,
revised v4 (October 2026 update), Eqs. (37)-(42) and Appendices A-B.

- `x_offs=a` and `y_offs=b` are reference entrance offsets from the magnetic
  axis, measured in the unrolled magnet frame. `x_angle=theta_x0` and
  `y_angle=theta_y0` are the entrance unit-tangent components `dX/ds` and
  `dY/ds`, approximately angles in radians. They are not `dX/dZ`, `dY/dZ`.
  Both default to zero, preserving parallel entry and existing lattices.
- `l` is reference arc length. Maps act between planes normal to that
  reference, not the fixed laboratory magnet faces.
- Particles are deviations from the moving reference. The offsets generate
  dispersion, not an affine orbit kick; separate `dx`/`dy` translations still
  use `B = (I - R_rotated) d`.
- The reference curvatures vary as `hx(s)=k1*(a*Cx(s)+theta_x0*Sx(s))` and
  `hy(s)=-k1*(b*Cy(s)+theta_y0*Sy(s))`. The transverse focusing remains the ordinary quadrupole
  focusing; curvature-squared focusing is omitted. The geometric terms
  quadratic in offsets and entrance angles in `R56`, including their cross
  terms, are retained as required by the Hamiltonian.
- The fifth coordinate is Ocelot's `tau=-sigma`; the paper's longitudinal
  row changes sign. `energy=0` selects the usual ultrarelativistic convention.
- Dispersion and arrival integrals use regular power series at weak gradient
  to avoid cancellation in `S-L*C` and the angle-squared timing term.
- `get_section_tms(delta_l, start_l)` builds
  `R(start_l + delta_l) @ inv(R(start_l))` for both tracking and optics.
  Reusing the entrance map at every slice would reset the reference and give
  step-dependent dispersion and timing.
- `get_transfer_geometry()` integrates the Bishop position/frame equations
  with the same varying curvatures, returning midpoint and exit geometry.
  It returns `d=W_in.T @ (r-r_in)` and `Q=W_in.T @ W` as in Appendix B.
  Thus the initial frame is identity in these incoming-reference coordinates;
  the entrance rotation must not be applied a second time. `tilt` rolls these
  relative positions and frames about the incoming tangent.
  SciPy is loaded only when a curved survey is requested.
- CSR's analytical trajectory uses these same curvatures. Its RK trajectory
  instead follows the ideal magnet field, transformed with the paper's
  minimal-rotation entrance frame. This includes the field's longitudinal
  component in incoming-reference coordinates for angled entry.

For example, `XYQuadrupole(l=1, k1=1, x_offs=0.02, y_offs=0.03,
x_angle=0.01, y_angle=-0.005)` has both entrance offsets and directions.
See `demos/ebeam/xyquadrupole.py` for a runnable optics and survey example.

The model requires small reference angles and `abs(k1)*X0(s)**2 << 1` and
`abs(k1)*Y0(s)**2 << 1` along the magnet. It is a first-order body model;
fringe fields and the paper's cubic-Hamiltonian extension are not implemented.
The mechanical face length `L_Z` is not an alternative constructor length:
stopping at `Z=L_Z` and projecting particles onto that face remain separate
operations. Survey here follows the analytical reference, not the exact
ideal-field Lorentz reference used when CSR's RK option is enabled.
`SecondTM` remains unsupported. Focused physics and integration tests live in
`unit_tests/cpbd/elements/test_xyquadrupole.py`.

### Matrix Slice Policy

`Matrix` is a special case because it stores a full black-box map (`R`, `B`,
optional `T`, and `delta_e`) for the whole element, but it does not define a
simple or trustworthy internal physics model for arbitrary partial lengths.

This is currently treated as a deliberate one-off family exception, not as a
general template for other elements.

Current policy:

- the full element is exact and uses the stored `R` / `B` / `T` data
- a partial slice requested with `first_order_only=True` is allowed only as an optics / Twiss approximation
- that approximation intentionally behaves like a drift-like first-order slice with linearly scaled `delta_e`
- a partial slice requested for active tracking (`first_order_only=False`) is rejected explicitly

Implementation note:

- `elements/matrix.py` uses a small internal helper class, `_MatrixApproxSliceAtom`
- this helper is not a new public element family; it is only a local way to reuse the existing `DriftAtom -> TransferMap` first-order path for optics interpolation
- it carries the requested slice length plus the wrapper-visible geometry fields (`dx`, `dy`, `tilt`) and scaled `delta_e`

The explicit tracking guard lives in `Matrix.get_section_tms(...)`: if the
request is for a partial slice and `first_order_only` is not set, the wrapper
raises instead of silently inventing an active interior tracking map.

## Layer 1: Public Wrapper

Typical examples:

- `elements/bend.py`
- `elements/cavity.py`
- `elements/quadrupole.py`

Most public classes subclass `OpticElement`.

That wrapper does more than forward constructor arguments. It is responsible
for:

- exposing the legacy public API
- forwarding many attributes to `self.element`
- caching instantiated transformations
- invalidating those caches when physics parameters change
- selecting active tracking methods
- building `ENTRANCE`, `MAIN`, and `EXIT` transformation lists
- building partial element slices for `get_section_tms(...)`

The wrapper is therefore part of the framework contract, not just syntax.

### Public attribute access rule

Code outside the element internals should use the public element API, not raw
storage.

- read parameters with `elem.k1` or `getattr(elem, "k1")`
- write parameters with `elem.k1 = value` or `setattr(elem, "k1", value)`
- do not use `elem.__dict__["k1"]` for wrappers

Why this matters:

- physics state may live on the atom, not in the wrapper `__dict__`
- wrapper forwarding makes `elem.k1` work even when storage lives on `elem.element`
- `setattr(...)` goes through wrapper cache invalidation, while direct `__dict__` writes bypass it

For generic serializer or adaptor code, the safe pattern is:

1. discover public constructor or exported fields
2. read them with `getattr(...)`
3. write them with `setattr(...)`

## Layer 2: Atom

Typical examples:

- `elements/bend_atom.py`
- `elements/cavity_atom.py`
- `elements/quadrupole_atom.py`

Atoms usually subclass `Element`, `Magnet`, or an existing family atom.

The atom owns:

- physics state such as `l`, `angle`, `k1`, `k2`, `v`, `freq`, `phi`
- geometry offsets and tilt
- edge-specific coefficients when needed
- hook methods that compute transformation parameters

Important hook families include:

Here `*` is a placeholder for the map location:

- `main` for the body of the element
- `entrance` for the entrance edge
- `exit` for the exit edge

So, for example, `create_first_order_*_params(...)` means methods such as:

- `create_first_order_main_params(...)`
- `create_first_order_entrance_params(...)`
- `create_first_order_exit_params(...)`

Elements without edges usually implement only the `main` variant.

- `create_first_order_*_params(...)`
- `create_second_order_*_params(...)`
- `create_exact_drift_*_params(...)`
- `create_cavity_tm_*_params(...)`
- `create_kick_*_params(...)`
- `create_runge_kutta_*_params(...)`
- `create_delta_e(...)`

The atom does not usually track particles directly. It computes the data a
transformation needs.

## Layer 3: `TMParams`

Typical examples:

- `tm_params/first_order_params.py`
- `tm_params/second_order_params.py`
- `tm_params/exact_drift_params.py`
- `tm_params/cavity_params.py`
- `tm_params/kick_params.py`
- `tm_params/runge_kutta_params.py`
- `tm_params/multipole_params.py`
- `tm_params/undulator_test_params.py`

These objects are the explicit contract between the atom and the
transformation.

Overview:

| TMParams class | Main contents | Used by | What it means |
| --- | --- | --- | --- |
| `TMParams` | base marker class | all transformations | shared boundary type between atom hooks and transformations |
| `FirstOrderParams` | `R`, `B`, `tilt` | `TransferMap` and as base for several other param classes | linear map plus additive offset and roll angle |
| `SecondOrderParams` | `R`, `B`, `T`, `tilt`, `dx`, `dy` | `SecondTM` | linear part plus second-order tensor and source offsets used when the atom built the nonlinear map |
| `ExactDriftParams` | `dx`, `dy`, `tilt` | `ExactDriftTM` | wrapper-visible geometry for the exact field-free drift map; energy-dependent longitudinal factors are computed by the transformation |
| `CavityParams` | `R`, `B`, `tilt`, `v`, `freq`, `phi` | `CavityTM`, `TWCavityTM` | linear cavity map plus RF settings needed for energy gain and longitudinal RF terms |
| `KickParams` | `dx`, `dy`, `tilt`, `angle`, `k1`, `k2`, `k3` | `KickTM` | strengths and offsets for algorithmic kick tracking rather than a prebuilt matrix |
| `RungeKuttaParams` | `mag_field` callable | `RungeKuttaGlobalTM`, `RungeKuttaOcelotTM`, `RungeKuttaTM`, `RungeKuttaTrTM` | field callback used by the integrator; global RK returns fixed-frame trajectory coordinates, Ocelot RK converts back to coordinates relative to the transported reference trajectory |
| `MultipoleParams` | `kn` | `MultipoleTM` | multipole coefficient list for the dedicated multipole kick polynomial |
| `UndulatorTestParams` | `lperiod`, `Kx`, `ax` | `UndulatorTestTM` | minimal metadata for the simplified/test undulator map |

Two practical notes:

- some `TMParams` classes are pure data holders, while others add small helpers such as `get_rotated_R()` or `get_rotated_T()`
- these classes are not just documentation; they are the explicit boundary that lets one atom family feed more than one transformation without mixing all algorithm-specific data into the atom itself

This boundary is one reason the current system can support multiple tracking
algorithms per element family.

## Layer 4: Transformation

Typical examples:

- `transformations/transfer_map.py`
- `transformations/second_order.py`
- `transformations/exact_drift.py`
- `transformations/cavity.py`
- `transformations/kick.py`
- `transformations/runge_kutta.py`

The transformation:

- binds to atom hooks in `from_element(...)`
- requests params for a given energy via `get_params(energy)`
- applies the actual map in `map_function(...)`

Why these objects are lazy:

- `first_order_tms` and `tms` return transformation objects, not fully materialized matrices or `TMParams`
- the real params are created only when code calls `get_params(energy)`
- this is necessary because many maps depend on the incoming reference energy, and some families such as cavities also change that energy along the lattice
- therefore CPBD usually cannot safely precompute every map at element construction time; the correct params are known only when tracking or Twiss propagation provides the actual beam energy
- the lazy transformation object is the carrier that remembers which atom hook to call, which TM type it is (`ENTRANCE`, `MAIN`, `EXIT`), and what slice length should be used
- this also lets CPBD reuse one abstraction for full elements, slices, tracking, and optics, while still caching params for a specific energy once they are requested

Examples:

- `TransferMap` applies `R` and `B`
- `SecondTM` applies `R`, `B`, and `T`
- `ExactDriftTM` computes field-free drift algorithmically from the full longitudinal momentum
- `CavityTM` uses cavity-specific metadata in addition to the linear map
- `KickTM` computes the kick algorithmically instead of consuming a ready-made matrix

## Current Architectural Properties

Before discussing cleanup, it is useful to state the stable properties that the
current implementation already relies on.

### 1. Physics and algorithm are separated

`CavityAtom` computes cavity-specific matrices and RF parameters. `CavityTM`
decides how to apply those parameters to particles. The current contract
depends on that separation.

### 2. One element family can support multiple tracking methods

A magnet family can expose first-order, second-order, kick-based, or
Runge-Kutta tracking without forcing every algorithm into one monolithic class.

### 3. First-order optics stay available

`OpticElement` always keeps first-order maps available even when the active
method is different. Twiss, partial tracing, and other linear optics routines
depend on that behavior.

### 4. Edge handling is uniform

The `ENTRANCE -> MAIN -> EXIT` convention is shared across bends, cavities, and
other edge-aware elements. That is an important current invariant.

## Where The Current Design Is Too Implicit

Most developer confusion comes from this area.

### 1. The wrapper is more than a facade

The wrapper owns important framework behavior:

- lazy map construction
- invalidation of cached maps
- tracking-method switching
- slice construction in `get_section_tms(...)`
- public attribute forwarding

Any cleanup that changes the wrapper has to preserve those semantics
explicitly.

### 2. TM selection policy must stay explicit

This part of the architecture used to be inconsistent. The current direction is
to keep it explicit and centralized in `OpticElement`.

Current rule:

- if `Quadrupole.supported_tms = {TransferMap, SecondTM, KickTM, RungeKuttaGlobalTM, RungeKuttaOcelotTM, RungeKuttaTM, RungeKuttaTrTM}`, that means a beam may be tracked through this wrapper with first-order `TransferMap`, second-order `SecondTM`, kick-based `KickTM`, or RK field integration
- if the user requests `SecondTM` on that `Quadrupole`, the wrapper treats that as an explicitly supported active tracking method
- if `Quadrupole.supported_tms` contains `TransferMap`, that also means `TransferMap` may be used as the active beam-tracking method for `ParticleArray` tracking
- if the user requests an undeclared TM directly through `quad.set_tm(...)` or a constructor `tm=...`, the wrapper raises because that is an explicit unsupported request
- if a lattice applies an undeclared global method, the same undeclared request is treated as permissive: the wrapper falls back to `default_tm`
- if `Cavity.supported_tms = {CavityTM}` and the user requests `TransferMap` directly, the wrapper raises because `Cavity` exposes only one active tracking TM
- if a lattice applies `method={"global": SecondTM}` to a sequence containing a `Cavity`, the wrapper falls back to `CavityTM`

This also explains the `TransferMap` / `SecondTM` case under global lattice
assignment:

- if a family does not list `TransferMap` or `SecondTM` in `supported_tms`, then `MagneticLattice(method={"global": TransferMap})` or `MagneticLattice(method={"global": SecondTM})` does not force that family to use those methods
- instead, the wrapper falls back silently to its `default_tm`
- `Cavity` is the clearest example: global `TransferMap` or global `SecondTM` still leaves the active tracking method at `CavityTM`, while the `TransferMap` optics path remains available in `first_order_tms`

Internally, `OpticElement.set_tm(...)` distinguishes these cases with
`request_source`:

- `Quadrupole(..., tm=...)` uses `request_source="explicit"`
- `quad.set_tm(...)` uses `request_source="explicit"`
- `MagneticLattice(method={Quadrupole: ...})` uses `request_source="explicit"`
- `MagneticLattice(method={"global": ...})` uses `request_source="global"`

That distinction is the reason the wrapper can stay strict for direct
family-specific requests while remaining permissive for broad global lattice
requests such as `method={"global": SecondTM}`.

Current outcomes are:

- declared request:
  keep the requested TM active
- explicit undeclared request:
  raise an error
- global undeclared request:
  fall back silently to `default_tm`
- declared support that cannot actually be built from atom hooks:
  raise an error, because that is a broken wrapper declaration

So the intended user-facing rule is:

- specific requests should be strict
- broad `method={"global": ...}` requests should be permissive
- families with `supported_tms = {default_tm}` should keep that single active TM even under global reassignment

This is intentionally different from the old broad hook-based fallback path.
The remaining cleanup should continue by auditing families and either:

- declaring support explicitly in `supported_tms`
- or, for families with only one allowed active TM, keeping `supported_tms = {default_tm}`
- or, for rare unaudited families, leaving only the family `default_tm` as the safe path

### 3. The wrapper/atom split is still externally relevant

This remains a compatibility point.

Historically, parts of CPBD and related adaptors inspected `element.element`
directly. The known serializer/adaptor cases have been migrated to the public
wrapper API, so this is no longer the main blocker. The split is still not an
implementation detail because:

- `OpticElement` itself stores physics on `self.element`
- wrapper forwarding and cache invalidation depend on that split
- some code paths still assume an `OpticElement` instance rather than a raw physics object

That means a direct one-class element design is not only a local change inside
`elements/`. It still affects compatibility surfaces even after those
serializer/adaptor cleanups.

### 4. Hook-based capability discovery is hard to read

Today capability is often inferred from whether a method exists:

- if a transformation wants `create_first_order_main_params`, the atom must provide it
- if the element has edges, entrance and exit hooks must also exist
- failure often appears as `AttributeError` or an ad hoc wrapper restriction

This works, but it is hidden and fragile.

### 5. The magic forwarding hides where data lives

`OpticElement.__getattr__` and `__setattr__` are useful for backward
compatibility, but they also hide the true storage location of physics state
and the exact moment cache invalidation happens.

## Cavity As A Reference Example

`Cavity` is a useful reference family because it exercises several important
parts of the architecture at once.

### Current split

- `Cavity` is the public wrapper
- `CavityAtom` owns RF parameters and coupler-kick coefficients
- `CavityParams` is the contract object
- `CavityTM` owns the longitudinal tracking algorithm

In current code:

- the wrapper preserves the old public API
- the atom computes `R`, `B`, and cavity-specific metadata
- the transformation implements the nonlinear cavity update

## Important Invariants To Preserve

Any future cleanup should preserve the following behavior.

### User-facing invariants

- public classes such as `Bend`, `Cavity`, `Drift`, `Quadrupole`, and `SBend` stay stable
- constructor signatures stay compatible unless a migration plan is provided
- `MagneticLattice(method=...)` continues to work
- numerical optics and tracking results remain unchanged within accepted tolerance

### Framework invariants

- first-order maps remain available even when active tracking uses another method
- edge elements still behave as `ENTRANCE -> MAIN -> EXIT`
- sliced tracking preserves current semantics for families that support active partial slices; `Matrix` is intentionally limited to optics-only partial slices
- `create_delta_e(...)` scales correctly for sliced maps
- caches are invalidated when tracking-relevant physics parameters change
- the public wrapper API used by serialization and adaptor code remains stable

## Recommended Improvement Plan

The current contract is easiest to evolve in stages.

### Phase 0: Freeze the current contract

Do this first:

- tighten this documentation
- add architecture-level unit tests
- list the current per-family behavior for supported transformations

Goal:

- remove guesswork about what the existing system guarantees

### Phase 1: Finish making capabilities explicit

This is already part of the main architecture, not just a future idea.

Current state:

- representative public wrappers already declare `default_tm`
- representative public wrappers already declare `supported_tms`
- architecture contract tests already freeze that behavior

What still needs to be completed for each family:

- what its `TransferMap` / `first_order_tms` optics path means
- `has_edge`
- which edge hooks exist and how `ENTRANCE -> MAIN -> EXIT` is formed for that family

Current policy in the main architecture:

- `default_tm` is the family fallback for active tracking
- `supported_tms`, when declared, should list wrapper-selectable active tracking TMs
- wrappers treat constructor `tm=...`, direct `set_tm(...)`, and `MagneticLattice(method={Family: ...})` as explicit requests
- wrappers treat `MagneticLattice(method={"global": ...})` as a global request
- the `TransferMap` optics path used by `first_order_tms` is a separate concept and may exist even when `TransferMap` is not an allowed active TM for the wrapper
- declared TMs must actually build from the atom hooks; otherwise that is treated as a bug in the declaration
- explicit undeclared requests raise
- global undeclared requests fall back silently to `default_tm`
- families with `supported_tms = {default_tm}` therefore stay on that single active TM unless they are asked for it explicitly

Goal:

- make supported behavior visible without relying on missing-method exceptions
- reduce wrapper constructor duplication by letting `tm=None` resolve to the class `default_tm` instead of repeating the same TM in both the `__init__` signature and the class metadata

### Phase 2: Make edge behavior more explicit

The next high-value clarification is edge behavior.

Current situation:

- `has_edge` already controls whether `ENTRANCE` and `EXIT` maps are built
- that behavior is important, but it is still easy to miss by just reading wrappers
- slicing rules in `get_section_tms(...)` depend on it directly

What to improve:

- make `has_edge` visually obvious in the family inventory
- document which families really implement entrance and exit hooks
- keep dedicated tests for `ENTRANCE -> MAIN -> EXIT` semantics
- avoid hidden assumptions that every magnetic family behaves like a bend

Goal:

- make edge-aware behavior readable without digging through hook names

### Phase 3: Keep TM-selection policy centralized

Current rule:

- declared support that cannot be built raises clearly
- explicit undeclared requests raise clearly
- global lattice requests fall back silently to `default_tm`
- families that expose only `supported_tms = {default_tm}` therefore keep that TM active under global reassignment

This keeps user-facing behavior conservative while still making bad
declarations fail fast in tests and development.

There is still real code that relies on broad lattice-level TM requests such as
`MagneticLattice(method={"global": SecondTM})`. That is why the permissive
fallback now lives only on the explicit global lattice path, not on direct
family-specific or user-specific requests.

Goal:

- keep method selection readable, centralized, and testable

### Phase 4: Review `TMParams` containers carefully

`TMParams` already provides an explicit boundary between atom physics code and
transformation code.

Potential benefits of dataclasses:

- clearer field lists
- less boilerplate in simple containers
- easier debugging and repr output

Current risks / limits:

- some params classes already have behavior, not just fields
- inheritance is used (`SecondOrderParams` extends `FirstOrderParams`)
- refactoring them now gives less value than clarifying TM selection and edge behavior

Recommended approach:

- do not start with a broad dataclass conversion
- if this is revisited later, start with the simplest leaf containers first
- keep the current constructor contract stable until tests clearly freeze it

Goal:

- improve readability of params objects without creating churn in a stable boundary

### Phase 5: Extract the framework contract only if needed

Before any deeper refactor, identify the exact framework services currently
provided by `OpticElement`:

- forwarding
- cache invalidation
- slicing
- TM creation
- compatibility with current public APIs

Then extract that contract into a reusable base or protocol.

Goal:

- make the current architecture easier to understand before considering deeper refactoring

## What To Do If You Add A New Element Today

Until the architecture is clarified further, the lower-risk extension path is
still the current one:

1. start from the closest existing family
2. keep the wrapper-plus-atom split
3. reuse existing `TMParams` and transformations when the algorithm is unchanged
4. add new `TMParams` or a new transformation only when the tracking algorithm really changes
5. support first-order hooks even if the active method will usually be something else
6. add edge hooks only when `has_edge=True`
7. add tests before trying to optimize the structure

For new work today, that is lower risk than creating new public direct-style
elements.

### Adding A New Transformation To An Existing Element

This is the lower-risk extension path when the element family already exists
and only the tracking algorithm changes.

Recommended order:

1. decide whether the new algorithm is only another active tracking method for an existing family, or whether the family physics itself also changes
2. check whether an existing `TMParams` container already matches the data the new transformation needs
3. add the atom hook family that builds those params
4. implement the new transformation class
5. declare the new transformation on the wrapper only after the atom hooks and transformation can actually build
6. add contract tests for selection, buildability, and any edge behavior

About `TMParams`:

- you do not always need a new `TMParams` class
- if the new transformation can consume an existing contract such as `FirstOrderParams`, `SecondOrderParams`, `KickParams`, or `RungeKuttaParams`, reuse it
- add a new `TMParams` class only when the transformation needs a new data boundary that is not already represented cleanly

Typical cases:

- new algorithm, same first-order data:
  reuse `FirstOrderParams`
- algorithmic kick tracking:
  reuse `KickParams`
- field-integrator style tracking:
  reuse `RungeKuttaParams`
- transformation needs genuinely new metadata:
  add a new `TMParams` class and a matching atom hook family

Mechanically, the pieces are:

1. Atom:
   add `create_<hook_family>_main_params(...)`
   if `has_edge=True`, also add the entrance and exit variants

2. Transformation:
   add `transformations/<name>.py`
   implement `from_element(...)`
   bind to the new atom hook family
   implement `map_function(...)`

3. Wrapper:
   if the family should expose the new algorithm as an active method, add it to `supported_tms`
   if it should become the family default active method, also update `default_tm`

4. Tests:
   add or extend architecture tests so the wrapper contract is explicit

Example decision rule:

- if you add a `RungeKutta`-style tracking option to a family whose atom can already provide `mag_field`, you probably only need a new hook family or reuse the existing one plus wrapper declaration
- if you add a brand-new algorithm with brand-new per-element metadata, you need all three pieces: new hook family, new `TMParams`, and new transformation

### Adding A New Element From Scratch

For a new family, keep the current wrapper-plus-atom split unless there is a
very strong reason not to.

Recommended checklist:

1. start from the closest existing family and copy the structure, not just the formulas
2. create the public wrapper in `elements/<name>.py`
3. create the physics atom in `elements/<name>_atom.py`
4. choose the family `default_tm`
5. declare `supported_tms`
6. implement the required atom hooks for the declared methods
7. make sure the always-available first-order optics path exists
8. add edge hooks only if `has_edge=True`
9. add architecture tests before adding broader physics regression coverage

Minimum structure for a normal new family:

1. Wrapper:
   subclass `OpticElement`
   set `default_tm`
   set `supported_tms`
   construct the atom and pass `tm` through

2. Atom:
   subclass `Element`, `Magnet`, or the closest existing atom family
   store the physics state
   implement at least `create_first_order_main_params(...)`
   implement `create_delta_e(...)` only if the family changes reference energy

3. If the family has edges:
   set `has_edge=True`
   implement first-order entrance and exit hooks
   implement entrance and exit hooks for every declared active TM

4. If the family needs custom active tracking:
   either reuse an existing transformation and its `TMParams`
   or add a new transformation plus a new `TMParams` boundary

Safe default rule:

- if you are unsure, first make the family work with the linear `TransferMap` optics path
- then add one extra active tracking method at a time
- only after that widen `supported_tms`

What to avoid:

- declaring a TM in `supported_tms` before the atom hooks really exist
- treating the always-available `TransferMap` optics path as if it were always an allowed active tracking method
- adding `has_edge=True` without implementing the required entrance and exit hooks
- bypassing the wrapper and exposing only the atom as the public element API

## Unit Tests That Protect Future Cleanup

The most useful tests are not only physics regression tests. The architecture
also needs contract tests.

The best approach is to add one architecture-focused test area and keep a few
representative element-family tests around it.

Current contract test area:

- `unit_tests/cpbd/architecture_contract/test_wrapper_atom_contract.py`
- `unit_tests/cpbd/architecture_contract/test_tm_selection_contract.py`
- `unit_tests/cpbd/architecture_contract/test_declared_capabilities_contract.py`
- `unit_tests/cpbd/architecture_contract/test_edge_slicing_contract.py`
- `unit_tests/cpbd/architecture_contract/test_energy_gain_contract.py`
- `unit_tests/cpbd/architecture_contract/test_matrix_contract.py`
- `unit_tests/cpbd/architecture_contract/test_undulator_contract.py`
- `unit_tests/cpbd/architecture_contract/test_lattice_compatibility_contract.py`

### A. Core wrapper and cache contract

These tests protect the current public behavior and should be added first.

1. Wrapper reads and writes are forwarded to the atom.
   Example: changing `quad.k1` updates `quad.element.k1`.

2. Changing a tracking-relevant public attribute invalidates both cached active maps and cached first-order maps.
   This is essential for safe refactoring of `__setattr__`.

3. `first_order_tms` always exists even when the active method is `SecondTM`, `KickTM`, or `CavityTM`.

4. `R(...)`, `B(...)`, and `T(...)` use the intended TM list for the current method.

5. `set_tm(...)` behavior is explicit and tested for both supported and unsupported methods.
   This should include current special cases such as `Cavity` and `Multipole`.

### B. Slice and edge contract

These tests are high value because slicing is easy to break during cleanup.

1. No-edge element:
   `get_section_tms(...)` returns only one `MAIN` map.

2. Edge element full slice:
   `get_section_tms(start_l=0, delta_l=l)` returns `ENTRANCE`, `MAIN`, `EXIT`.

3. Edge element start slice:
   `get_section_tms(start_l=0, delta_l=l/2)` returns `ENTRANCE`, `MAIN`.

4. Edge element end slice:
   `get_section_tms(start_l=l/2, delta_l=l/2)` returns `MAIN`, `EXIT`.

5. Edge maps are copied, not rescaled, while the main map is rebuilt for the requested slice.

6. `first_order_only=True` is covered explicitly.
   This should be tested carefully because this logic is subtle and easy to make inconsistent.

### C. Energy-gain contract

These tests protect cleanup around cavities and other active elements.

1. Only the `MAIN` map contributes `delta_e`.

2. `create_delta_e(total_length, delta_length)` scales correctly for supported slices or documented optics-only approximations.

3. Full-element `delta_e` equals the sum of slice `delta_e` values within tolerance.

### D. Representative family tests

We do not need one architecture test per element immediately. We do need one
representative test per important family.

Recommended coverage:

- `Drift`: simplest no-edge element
- `Quadrupole`: standard magnetic element with wrapper convenience properties
- `Bend` or `SBend`: edge-aware magnetic element
- `Cavity`: edge-aware RF element with custom transformation and energy gain
- `Multipole`: element that restricts the active transformation strongly
- `Undulator` or another nontrivial custom-tracking family when cleanup reaches that area

### E. Cavity-specific contract tests

For future architecture work, `Cavity` deserves dedicated tests beyond
`remove_coupler_kick()`.

Recommended additions:

1. Constructor always normalizes unsupported TM choices to `CavityTM`.

2. `len(cavity.tms) == 3` and TM types are `ENTRANCE`, `MAIN`, `EXIT`.

3. Entrance and exit maps do not change reference energy; main map does.

4. `remove_coupler_kick()` changes the entrance and exit maps as expected after cache invalidation.

5. A sliced cavity preserves the same edge semantics as the full cavity.

6. Periodic Twiss and lattice-level behavior remain unchanged for the existing cavity regression cases.

### F. Compatibility tests outside `elements/`

Before migrating away from the wrapper-plus-atom model, add at least a few
tests that protect the current external expectations.

Recommended coverage:

1. `MagneticLattice(method=...)` still applies family-specific TM selection correctly.

2. `latticeIO` still serializes representative elements correctly.

3. Public wrapper based serialization / adaptor paths continue to work without reintroducing direct `wrapper.element` access.
