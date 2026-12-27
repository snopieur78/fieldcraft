# Heat transfer and thermal stress

`solve.heat` computes steady or transient heat conduction in solid elements: temperatures, heat
flux and the heat flow at prescribed temperatures, under surface fluxes, convection, radiation to
the surroundings and internal heat sources. [Thermal couplings](#heat-transfer-across-a-gap)
transfer heat between independently meshed solids by conduction, radiation or both.
The gap needs no volume elements. A coupled temperature–displacement step solves the steady conduction and then the
static equilibrium of the thermal strains it causes; a static step can also take temperatures
directly as loads. Conduction uses the Galerkin form with the solid elements' shape functions and
the generalized trapezoidal method in time; thermal strain enters every solid, 2D and truss
element as an equivalent load.

| | |
|---|---|
| **Commands** | `solve.heat` (heat transfer steps), `solve.static` (coupled steps and temperature loads), `solve.run`; `solve.probe`, `results.contour` (`temperature`), `results.frame`, `results.export.vtu` |
| **Step procedure** | `{"type": "heat_transfer", "transient"}`; `{"type": "coupled_temperature_displacement"}`; temperature loads in `static`, `buckle`, `nonlinear_static` and `explicit_dynamic` steps |
| **Solver** | `crates/solver` (CPU, f64), sparse Cholesky |
| **Method** | Galerkin conduction (Zienkiewicz, Taylor & Zhu 2013, §3.2 and ch. 7; Hughes 2000, ch. 1, §8.1); generalized trapezoidal integration (Hughes 2000, §8.2); radiation by Newton's method (Incropera et al. 2011, §1.2.3 and §12.6 for the gray surface to large surroundings) |
| **Gap exchange** | `interaction.thermal`, `interaction.thermal.radiative`, `model.conductivity_table.create`, `model.conductivity_table.generate`. Layer conductivity uses Picard updates. The radiation correction uses a symmetric slope and the residual uses the fourth-power flux. |
| **Verified by** | [`thermal-gap`](../../../tests/oracle/thermal-gap/), `tie-heat-series`, `tie-heat-series-quadratic`, `radiation-plate`, `radiation-lumped-cube`, `j2-heated-bar`, `nl-thermal-expansion`; `crates/solver/tests/thermal.rs`, `thermal_coupling.rs`, `quadratic_ties.rs`, `radiation.rs`, `plane.rs` (thermal), `hybrid.rs` (thermal); `nafems-le11` pending |

## Synopsis

```json
[
  {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3},
    "density": 7.85e-9, "thermal": {"conductivity": 45, "specific_heat": 4.6e8, "expansion": 1.2e-5, "reference_temperature": 20}}},
  {"command": "model.boundary_condition.create", "params": {"name": "hot", "type": "temperature", "target": {"set": "base"}, "value": 90}},
  {"command": "model.load.create", "params": {"name": "air", "type": "convection", "set": "fins", "film": 0.01, "sink": 20}},
  {"command": "model.step.create", "params": {"name": "Heat", "procedure": {"type": "heat_transfer",
    "transient": {"end_time": 600, "increment": 5, "theta": 1, "initial_temperature": 20}},
    "boundary_conditions": ["hot"], "loads": ["air"]}},
  {"command": "solve.heat", "params": {"step": "Heat"}}
]
```

Without `transient` the step is steady. For thermal stress, a `coupled_temperature_displacement`
step lists the thermal and the mechanical conditions together and is solved by `solve.static`.

### Applying a temperature to a group

For a heat solve, choose **New Boundary Condition → Prescribed temperature** and select the
group as the target. **New Load → Thermal expansion temperature** supplies a temperature
for mechanical strain. It cannot hold the group at a temperature in a heat solve.

The creation form selects **Active in step** when exactly one step is compatible. You can
choose **Inactive** instead. When several steps fit, choose one explicitly. When none fit,
create the definition first and assign it after creating the step. In **Loads & BCs**, a
filled green dot means at least one step uses the item. A hollow dot means none does.
Select the item to see the step names. Right-click **Active in step** to change membership.
The eye controls visibility only. Solve again after a change to update the results.

Scripts can pass `"activate_in": "Thermique"` to `model.boundary_condition.create` or
`model.load.create` for an existing step. Omitting it leaves the definition inactive until
a step lists it or `model.step.activate` assigns it.

## Parameters

### `solve.heat`

| Field | Value | Default | Meaning |
|---|---|---|---|
| `step` | step name | the only heat transfer step | |
| `max_dofs` | 1 to 6 000 000 | 6 000 000 | cap on the temperatures; may only be lowered |
| `max_factor_entries` | 1 to 2 000 000 000 | 400 000 000 | as for `solve.static` ([Linear solvers](linear-solvers.md#memory-limits)) |
| `threads` | 1 to 256 | the session's | changes the time, never the result |

### Transient integration (`procedure.transient`)

| Field | Value | Default | Meaning |
|---|---|---|---|
| `end_time` | > 0 | — | the step's duration |
| `increment` | > 0, at most 100 000 increments over the step | — | Δt; the step takes n = ⌈end_time / increment⌉ equal increments of end_time / n |
| `theta` | 0.5 to 1 | 1 | θ: 1 backward Euler, ½ Crank–Nicolson; unconditionally stable over the range |
| `initial_temperature` | finite | 0 °C | the uniform temperature at the start |

### Thermal conditions

| Definition | Form | Acts in |
|---|---|---|
| boundary condition `temperature` | `target` (`{"set"}`), `value` | heat transfer and coupled steps: a prescribed temperature |
| load `surface_flux` | `set` (faces), `flux` | heat per area into the faces (positive heats the body) |
| load `convection` | `set` (faces), `film` h or `law`, `sink` T∞ | heat flux h (T∞ − T) into the faces |
| load `solar_flux` | `set` (faces), `absorptivity`, `profile` | absorbed fraction of the irradiance into the faces |
| load `radiation` | `set` (faces), `emissivity` ε (above 0, at most 1), `ambient` T_amb (absolute, ≥ 0 K) | heat flux ε σ (T⁴ − T_amb⁴) out of the faces, to the surroundings only |
| load `heat_source` | `set` (elements), `power` | heat per volume |
| load `temperature` | `target`, `value` | stress steps: a temperature field that strains the material |

### Convection and sunlight

Choose **New Load → Convection** and a face group. The sink is the fluid temperature.
For constant h, enter **Film coefficient** as before. For a variable h, omit `film` and
choose one of the following laws. These command examples use seconds, °C and W/(m² K).

| Convection law | Example value of `law` |
|---|---|
| McAdams | `{"type":"mcadams","alpha":2,"exponent":0.25}` |
| Table h(T) | `{"type":"temperature","basis":"surface","points":[[20,5],[60,10]]}` |
| Table h(t) | `{"type":"time","points":[[0,5],[3600,10]]}` |
| Table h(T, t) | `{"type":"time_temperature","basis":"film","grid":[[0,20,5],[0,60,10],[3600,20,8],[3600,60,14]]}` |

McAdams uses h = α (|T − T∞| / 1 K)ⁿ. Supply α (the value of h at a 1 K difference)
and n for the fluid, geometry and regime. The absolute difference keeps h real and
nonnegative during heating and cooling. The signed difference sets the heat flow direction.

The solver evaluates h at each face quadrature point. Choose **Surface temperature**
for T or **Mean of surface and fluid** for (T + T∞)/2. Enter increasing coordinates.
For the combined table, enter time, temperature and h in that order. Repeat the same
temperature grid at each time. Interpolation is linear along each axis and holds endpoint
values outside the table. Time starts at zero in each transient heat step. The θ method
samples convection at increment endpoints, so use increments that resolve the changes in h.

Choose **New Load → Solar Flux** and enter absorptivity from 0 to 1. The input G is the
incident power per unit area on the selected plane, including any orientation or shadow
correction you need. The absorbed flux is absorptivity × G. Choose **Constant** for a
steady or transient calculation. **Day / night** and **Table G(t)** require transient heat.

```json
{"command":"model.load.create","params":{"name":"Sun","type":"solar_flux","set":"Top",
  "absorptivity":0.8,"profile":{"type":"periodic","flux":800,"period":"24 h","start":"6 h","duration":"12 h"}}}
```

The example supplies 640 W/m² from 06:00 until 18:00 each day and zero at night.
For a measured history use e.g. `{"type":"table","points":[[0,0],["12 h",800],["24 h",0]]}`.
The table holds its first and last values beyond the supplied times. The solver integrates
the prescribed solar flux over each increment, including sunrise, sunset and table knots.
The load readout shows instantaneous end power, which can be zero even when the last
increment received sunlight. Try the [solar plate example](../../../examples/thermal-solar/).

The [finned heat sink example](../../../examples/test-dissipateur/README.md)
combines solar heating, convection, thermal interfaces and radiative enclosures
on 20,316 solid elements. Use **Results → Step** to compare the steady cases
and the 24-hour transient. Its README includes the regression test commands.

### Material data

Material properties: `thermal.conductivity` (k, or [kx, ky, kz] along the global axes),
`thermal.specific_heat` with `density` (transient steps), `thermal.expansion` and
`thermal.reference_temperature` (thermal strain) ([Materials](materials.md#thermal-properties-thermal)).
`temperature_dependent` tables of the conductivity (isotropic), specific heat and density,
`[[kelvin, value], …]` in SI, replace those constants (each table needs its constant beside it);
the [material library](material-library.md) adds cited ones. Mechanical boundary conditions and
loads are ignored by heat transfer steps.

### Element groups for thermal zones

Open **Interactions → Thermal Couplings → New Element Group…** or **Geometry → Regions → Set**.
The browser lists the saved names under **Groups (Sets)**. Edit a group there to update the
region used by every definition that names it.

1. Choose **Elements** and click or drag a box. Picks accumulate. Hold Shift to remove
   items, Ctrl or Cmd to toggle them, or press Esc to clear the selection.
   Switch to **Ids** to review or change the list, for example `12-16, 23`. Correct any missing
   numbers before saving.
2. Keep **Volume** for a heat source. To define an interface, choose the local face number
   and check the highlighted area. Face numbering follows each element's node order. Where
   local numbers differ, use **El. faces** and pick the faces directly or type `12-16:2, 23:4`.
3. Give the group a name and create it. For a coupling, repeat on the opposing surface and
   choose the two groups as **Surface A** and **Surface B**. Their planar patches must cover
   one another. The meshes can have different subdivisions.

**Include parent elements** saves both the faces and their elements in one group. Coupling
and surface flux use the faces. A heat source uses the elements and takes power per unit
volume. A prescribed temperature acts on **all nodes** of the group, including those on
the other side of each parent element. Leave the option off to prescribe just the face nodes.

Numbered groups belong to the current mesh. Review them after remeshing. For a whole CAD
face that should follow a remesh, use a geometry face instead.

## Theory

### Conduction

Transient conduction ρc Ṫ = ∇·(k∇T) + Q with flux and convection on the boundary gives, element
by element with one temperature per node (`heat::HEAT_DOFS`, kind `T`):

```text
K = ∫ ∇Nᵀ k ∇N dV  (+ h ∫ N Nᵀ dA on convection faces)
C = ∫ ρc N Nᵀ dV
f = ∫ N Q dV + ∫ N q dA + h T∞ ∫ N dA
C Ṫ + K T = f
```

k is the diagonal conductivity in the global axes. K uses the element's full rule, C its mass rule
(consistent). Faces (tri3, tri6, quad4, quad8) are integrated on their own geometry with the
model's face rule, the one pressures use, exact for N Nᵀ on flat faces (`heat::face_weights`,
`face_film`). The heat flux −k∇T is computed at the integration points, extrapolated and averaged
at the nodes like stresses.

**Steady**: K T = f. **Transient**, the generalized trapezoidal (θ) method with n equal
increments from a uniform initial temperature, prescribed temperatures held from the first
increment on:

```text
(C + θΔt K) Tₙ₊₁ = (C − (1 − θ)Δt K) Tₙ + Δt f
```

The left-hand matrix is factored once for the step, or again after each reassembly when
temperature tables make the properties follow the temperature.

**Radiation to the surroundings.** A radiation load makes a face lose, per node,

```text
r(T) = ∫ N ε σ (T⁴ − T_amb⁴) dA,   J(T) = ∂r/∂T = ∫ N Nᵀ 4 ε σ T³ dA
```

with T = Σ N T_j at the face's points (the consistent form of the film; a point below 0 K is
taken as 0 K) and σ = 5.670374419 × 10⁻⁸ W/(m²·K⁴) (the model is SI, so it applies as it is). The
temperatures are absolute: the model stores kelvin whatever the display shows. The surface is
gray and sees the surroundings at T_amb. For two surfaces in the model use a
[thermal coupling](#heat-transfer-across-a-gap). The ambient term is nonlinear, so each solve is Newton's
method, K T + r(T) = f linearised about the last iterate Tᵏ:

```text
(K + J(Tᵏ)) Tᵏ⁺¹ = f − r(Tᵏ) + J(Tᵏ) Tᵏ
```

refactored each iteration until the heat out of balance, f − K T − r(T) in every free equation,
is at most 10⁻¹⁰ of the largest net heat flow at a node (|f| + |K T| + |r|) plus that
equation's round-off, 16 ε (|f| + |K| |T| + |r|) with ε the machine epsilon. The residual, unlike
the change between two iterates, stays at round-off however badly the mesh conditions K, so a
converged solution is never reported as not converging; the round-off allowance is per equation,
so it is large only where large conductances meet, and the rest of the model is held to 10⁻¹⁰.
Each solve
takes at most 50 iterations (more is "did not converge", naming the increment), and at most
`Limits::max_newton_iterations`: every increment has its own count, so a transient's work is
bounded by its increments and a long one runs to its end. A steady solve starts from the lumped
balance, the uniform T at which the radiating faces shed the heat supplied,
(Σf / Σ εσA + mean T_amb⁴)^¼, or the highest prescribed temperature when that is higher: Newton
then converges in a handful of iterations (q(T) is convex, so the iterates approach from above).
When that start is 0 K (surroundings at 0 K, no heat supplied, no temperature held) every
temperature would be 0 K, where radiation has no tangent: the solve is refused with that reason
("add heat, hold a temperature or raise the ambient"). A transient increment weights
the radiation by θ as it does K, (C + θΔt K) Tₙ₊₁ + θΔt r(Tₙ₊₁) = (C − (1 − θ)Δt K) Tₙ − (1 − θ)Δt
r(Tₙ) + Δt f, from Tₙ, so with constant properties Crank–Nicolson stays second order. (With
temperature tables C and K are taken at the end of the increment, fully implicit in the
properties, and θ = ½ is first order in them.) Without a radiation load or temperature tables
the solve is the linear one above, unchanged.

**Constraints and reactions.** Prescribed temperatures and ties are eliminated by the
transformation of the structural solver (`constraints::Reduction`), T = T_f q + T_p T̄. A tie makes
each secondary node's temperature the mortar-weighted average of the main nodes under it,
T_A = Σ_J w_AJ T_J, with the displacement tie's weights: the interface has no resistance and the
heat leaving one side enters the other. The heat each prescribed node supplies is the reaction
T_pᵀ (K T + C Ṫ − f), Ṫ over the last increment in a transient step.

**Temperature-dependent properties.** With property tables K = K(T) and C = C(T): the problem
is nonlinear and solved by Picard iteration. Each element takes its conductivity and ρc at the
mean of its nodal temperatures (linear between table points, the end value outside a table);
the system is assembled, factored and solved again until no temperature moves by more than
10⁻¹⁰ of the largest, at most 100 solves for a steady step or for each increment (fully
implicit: the properties at the end of the increment). The steady step starts from the
constants and each increment from the previous one's temperatures. A run that reaches the cap
without convergence stops with an error. Temperatures outside a table's range produce a warning.
With radiation as well, both nonlinearities share one loop.
Each Newton iteration first takes the properties at the last temperatures (reassembling K and C),
then linearises the radiation there, and the solve ends when the heat balances (the radiation's
criterion above) and the properties have settled (the 10⁻¹⁰ above), within the radiation's 50
iterations. Failure of either criterion stops the calculation. With k linear in T across a slab held at T₀ and T₁, the
Kirchhoff transform θ = ∫k dT is linear in x (Carslaw and Jaeger 1959, §1.7) and linear elements
reproduce it exactly at the nodes: `crates/solver/tests/temperature_dependent.rs` checks this with
the library's EN 1993-1-2 steel curve (20 to 700 C, the profile sagging 45 K below the straight
line of a constant conductivity).

![Thermal conditions on a conducting solid](../../media/manual/structural-heat-transfer-1.svg)

### Thermal strain and stress

ε_th = α (T − T_ref) along the material axes. A solid takes the load ∫ Bᵀ D ε_th dV and its
stress is D (ε − ε_th); 2D elements take the same pair, plane stress leaving εzz free (σzz = 0),
plane strain holding it (σzz = −D₃·ε_th), axisymmetric elements straining the hoop direction too;
trusses take the axial part Σ αₖ tₖ² ΔT along their tangent. Hybrid elements split it: ∫ Bᵀ D_dev
ε_th on the nodes and, through the pressure, K G M⁻¹ ∫ N_p tr ε_th, so a confined heated nearly
incompressible solid carries its bulk stress −3KαΔT. A node that no temperature reaches stays at
its material's reference temperature.

**Coupled temperature–displacement.** The steady temperatures of the step's thermal conditions
are solved first, then the equilibrium with their thermal strains. The coupling is one way
(temperature strains the solid; deformation does not heat it), which is the whole of linear
quasi-static thermoelasticity without thermoelastic dissipation, so solving the two in turn is the
monolithic solution.

**Nonlinear static steps** take temperature loads, or the steady conduction of their thermal
conditions solved first, ramped with the load factor from each material's reference temperature;
with nonlinear geometry the deformation gradient splits as F = F_m F_θ, F_θ = diag(1 + αᵢ ΔT)
(Lubarda 2004) ([Nonlinear static](nonlinear-static.md)).

**Explicit dynamics** takes a step's temperature loads as a thermal strain rate per element,
α ΔT / end time (the change reached linearly over the step), subtracted from each increment's
strain increment before the constitutive update, so it feeds J2 and Johnson–Cook plasticity
alike; isotropic expansion only ([Explicit dynamics](explicit-dynamics.md)).

![Coupled temperature–displacement step](../../media/manual/structural-heat-transfer-2.svg)

## Heat transfer across a gap

Open **Interactions → Thermal Couplings** and select **Conductive Thermal Coupling** or
**Radiative Thermal Coupling**. Choose two face sets on
separately meshed solids. Select the coupling under **Interactions** to
highlight both sets. The highlight follows the selected faces while editing.
**Geometric gap** shows the measured normal distance between their planes in
display units. The distance is read-only. Only a layer using **From geometry**
uses it for the heat transfer coefficient.

For a fixed conductance, choose **Direct** under **Conductance law**. Here is
an example in the metre–kilogram–second system.

```json
{"command":"interaction.thermal","params":{"name":"Gap","surface_a":"HotFace","surface_b":"ColdFace","law":"direct","conductance":4}}
```

The coupling applies to every heat solve, including the thermal part of a coupled
step. Use `interaction.thermal.edit` with the full definition to change it or
`interaction.thermal.delete` with its name to remove it. For radiation the equivalent commands are
`interaction.thermal.radiative.edit` and `interaction.thermal.radiative.delete`. The two sides retain
independent temperatures. At each point, power per area from A to B equals
h (T_A − T_B). A 1 m² interface held at 573.15 K and 323.15 K with h = 4 W/(m² K)
transfers 1 000 W. A loses 1 000 W and B gains 1 000 W. Older scripts can still supply
`max_gap`. This parameter no longer limits separation. Check the highlighted
pair when revisiting a model that relied on that limit.

Each side must be planar, with consistently oriented linear triangles or
quadrilaterals. Their outward normals must oppose each other and their projections
must coincide fully. Different mesh densities are allowed. The solver rejects
overlapping faces on one side, a repeated mechanism, faces already in a tie and shared nodes.
It integrates both shape functions on each overlap and adds ∫ h bᵀ b dA to K,
where b = [N_A, −N_B]. This symmetric term vanishes for equal temperatures.
At steady state at least one thermal boundary must anchor each connected group.
Deck export refuses steps that require this coupling.

### Conducting layers and shared conductivity tables

For a massless layer, choose **λ/e** under **Conductance law**.

- **Thickness mode → From geometry** uses the current mesh at each solve.
  This default requires a positive distance.
- **Thickness mode → User defined** enables **Layer thickness**. The entered
  thickness remains fixed when the geometry changes. Coincident surfaces with
  distinct nodes can use this mode or a direct conductance.
- **Conductivity → Constant** enables **Constant λ** and displays the resulting
  **Calculated conductance**. With λ = 0.04 W/(m·K) and a 2 mm gap, the automatic
  value is 20 W/(m²·K). A user-defined thickness of 20 mm gives 2 W/(m²·K).
- **Conductivity → Variable** enables **λ(T) table**. The coefficient depends
  on the local mean temperature and is evaluated during the solve.

Only the visible physical inputs are submitted. Existing layers with an
explicit thickness reopen in **User defined** mode. In scripts, choose
`law` and provide the inputs for that row. The three examples below assume
SI display units and a measured gap of 2 mm.

| Conductance law | Command parameters | Conductive coefficient |
| --- | --- | --- |
| Direct | `"law":"direct","conductance":4` | 4 W/(m²·K) |
| Layer from geometry | `"law":"layer","thickness_mode":"geometry","conductivity":0.04` | 20 W/(m²·K) |
| User-defined layer | `"law":"layer","thickness_mode":"manual","thickness":0.02,"conductivity":0.04` | 2 W/(m²·K) |

For either layer, replace `"conductivity":0.04` with
`"conductivity_mode":"table","conductivity_table":"Gas"` to reference the table below.

Use **Interactions → Thermal Couplings → Conductivity Table** to enter 2–256
[temperature, conductivity] rows in display units. Temperatures must strictly
increase and conductivity must be positive. The solver interpolates linearly
and holds the first or last value outside the table. Every coupling that names
the table shares it. Editing its points invalidates the dependent results.
Renaming updates the references. Remove those references before deleting the table.

Use **Interactions → Constraints → Generate Conductivity Table** to sample a formula on an evenly
spaced temperature interval. The limits follow the display units. Within the
formula, T always means kelvin and the output is always W/(m·K). Use decimal or
scientific numbers, T, parentheses, +, − (typed as `-`), *, /, ^, exp, ln and
sqrt. Multiplication must be explicit. Powers associate to the right. The model
stores editable samples. The solver interpolates these samples, so use enough
points for a curved law. These two alternatives give the same illustrative
linear table. Choose one and substitute measured values for a real gas.

```json
{"command":"model.conductivity_table.create","params":{"name":"Gas","points":[[300,0.02],[400,0.04],[500,0.06]]}}
```

```json
{"command":"model.conductivity_table.generate","params":{"name":"Gas","start":300,"end":500,"count":3,"formula":"0.02 + 0.0002*(T-300)"}}
```

### Parallel plates and combined exchange

Create a **Radiative Thermal Coupling** and enter **both** emissivities in (0, 1].
For a vacuum, use this object alone. For parallel paths create a separate
**Conductive Thermal Coupling** on the same two named face sets. Give each
object a distinct name. Each can be edited, renamed or removed independently.
An ambient radiation load on the same faces adds a separate heat sink.

```json
[
  {"command":"interaction.thermal","params":{"name":"Gap","surface_a":"HotFace","surface_b":"ColdFace","law":"layer","thickness_mode":"geometry","conductivity_mode":"table","conductivity_table":"Gas"}},
  {"command":"interaction.thermal.radiative","params":{"name":"Infrared","surface_a":"HotFace","surface_b":"ColdFace","emissivity_a":0.8,"emissivity_b":0.6}}
]
```

Each pair accepts one object per mechanism. The editor displays the
**Effective emissivity** for the selected pair of emissivities. The order of the sets may be reversed. The common
result uses the conductive object's A → B orientation and reports both
names, the component powers and the total over a single overlap. Reusing
faces in other pairs, aliases or ties is rejected.

At each overlap quadrature point, the two shape functions interpolate T_A
and T_B in kelvin. The large parallel diffuse-gray plates have a unit view
factor and a nonparticipating medium between them (Bergman et al.,
*Fundamentals of Heat and Mass Transfer*, 7th ed., chs. 3 and 13).

```text
T_m   = (T_A + T_B) / 2
h_cond = λ(T_m) / e                  or the direct conductance
ε_eff = 1 / (1/ε_A + 1/ε_B − 1)
h_rad = ε_eff σ (T_A + T_B) (T_A² + T_B²)
q_AB  = (h_cond + h_rad) (T_A − T_B)
```

The factored expression stays defined at equal temperatures. Each contribution
enters the two bodies with opposite signs. The iteration freezes λ at the
current mean (Picard). The two partial derivatives of the radiative flux
have different magnitudes, 4 ε_eff σ T_A³ and 4 ε_eff σ T_B³. Their maximum
gives a symmetric conductance for the correction, preserving the Cholesky
solve. Convergence is checked against the actual flux in every free equation
using the same residual and round-off criteria as ambient radiation. In a
transient solve both endpoints contribute with the step's θ weights.
Exhausting the iteration limit returns an error.

### Check a combined interface

The [thermal gap example](../../../tests/oracle/thermal-gap/recipe.json) has a 1 m² interface,
a 10 mm gap and different meshes on each side. Run it from the repository root.

```sh
cargo run -p fieldcraft-cli -- run tests/oracle/thermal-gap/recipe.json
cargo run -p fieldcraft-testkit --bin oracle -- --case thermal-gap --no-write
```

The first command runs the model. The second checks all five quantities against
the [analytical values](../../../tests/oracle/thermal-gap/expected.json).
Only the outer slab faces have prescribed temperatures. The interface temperatures
are 425 K and 375 K, giving a mean of 400 K and λ = 0.04 W/(m·K).
Conduction transfers 200 W and radiation adds 380.162 W. In **Results**, read
the total of 580.162 W under **Internal transfer A → B**. Either slab sees
this power with the opposite sign to the other, so it cancels in the assembly balance.

If you replace a prescribed temperature with a surface heat flux, include the
load in the step's **Active in step** selection. Keep a thermal anchor for a
steady solve. For a uniform flux over area A, the applied power is the flux
in W/m² multiplied by A in m². Check the applied power in `heat_flows.loads`
before interpreting the temperature contours.

## Algorithm

`solve.heat`:

1. **Select.** The step named, or the only heat transfer step.
2. **Mesh** (`HeatMesh::new`): every section must be a solid section ("heat transfer in kind
   sections (section `name`); it has solid elements so far"); each material needs a conductivity
   ("material `name` has no conductivity"); the temperatures are numbered by node label; more than
   `max_dofs`: "the model has N temperatures; the limit is M".
3. **Constraints.** Tie rows (linear and quadratic faces of tet4, tet10, wedge6, hex8 and hex20,
   including mixed pairs), prescribed
   temperatures (a node held at two values is refused, naming both), the nested dissection order,
   the reduction checked against the factor budget. Every temperature prescribed: "every
   temperature is prescribed; there is nothing to solve".
4. **Assemble** K (with constant films and thermal couplings), C for a transient step (an element without density and specific
   heat is refused, naming it), f; in element label order.
5. **Factor** the reduced K (steady) or C + θΔt K (transient) by Cholesky. A singular one is
   reported as "the temperature is undetermined at node N: no temperature boundary condition,
   convection or radiation reaches its part of the model". With variable convection or radiation, each Newton iteration
   factors K + J (steady) or C + θΔt (K + J) (transient) afresh.
6. **Solve.** Steady: once (with temperature tables, until the Picard iteration settles; with
   radiation, until Newton's does). Transient: n increments, each a right-hand side and a back
   substitution (with temperature tables, a new assembly and factorization per Picard solve);
   the progress counts increments and the run checks for cancellation between them.
   Frames: the initial one and, to keep at most 50 000 000 temperature values (frames × nodes),
   every k-th increment, the last always kept. A non-finite temperature is refused as
   ill-conditioned.
7. **Recover.** Heat flux at the integration points and averaged at the nodes, at the end of the
   step, reactions and the heat each load carries in. The solver warns when the heat
   supplied and removed differ by more than 10⁻⁶ of the gross heat flows.

A coupled step runs steps 2–6 (steady) inside `solve.static` and then the
[linear static](linear-static.md#algorithm) solve with the thermal loads.

## Output

`solve.heat` reply (display units):

| Key | Meaning |
|---|---|
| `step`, `dofs`, `equations`, `factor_entries` | |
| `frames`, `end_time` | the stored frames and the last time (0 for a steady step) |
| `min_temperature`, `max_temperature` | `{node, value}` at the end of the step |
| `lowest_temperature`, `highest_temperature` | transient steps: `{node, value, time, increment, frame}` over every increment, saved or not (`frame` null when it was not saved; increment 0 is the initial temperature) |
| `temperature_bounds` | transient steps: `{lower, upper}`, the range the step's conditions allow (see below); null on a side a source or flux can pass |
| `heat_supplied` | fluxes, sources, convection and radiation at the end temperatures (Σ f − K T − r) |
| `heat_removed` | the total reaction heat flow; in a steady state it cancels `heat_supplied` |
| `heat_flows` | Final `loads` (positive into the body), `reactions`, `imbalance`, optional `transfers` and `last_increment` |
| `warnings` | |

The results panel lists internal transfers separately. Each `transfers` entry gives the
coupling name, both surface names, the overlap area and signed `power_a_to_b` at
the end of the step. Internal transfers contribute zero net external power.
For nonlinear couplings, `conductive_power` and `radiative_power` give the
two signed contributions. `h_cond`, `h_rad` and `h_total` are area averages.
For nonuniform temperatures use the integrated powers directly. A product
of averages generally gives a different answer.

In transient heat, `last_increment` gives the duration, θ, weighted external power
`supplied`, storage rate `stored` and the energy change `energy` over **that increment**.
The storage rate is the sum of C (T_end − T_start) / Δt, using the capacity from
the converged system. It is a discrete balance, including when specific heat varies.
Loads at the end of the step remain instantaneous. The balance uses the same
weights as the solve, θ at the end and 1 − θ at the beginning. Its residual
is `supplied + reactions − stored`. At steady state storage is zero.
Older transient results without storage data show an unavailable imbalance
until the step is solved again.

**Temperatures outside their bounds.** Without a heat source or flux, a body's temperature stays
between the smallest and the largest of its initial, prescribed, sink and ambient temperatures
(maximum principle of the heat equation, Protter & Weinberger 1967). The ambient temperatures
include enclosure openings. An absorbed solar pulse counts as heat input even when both ends
of an increment fall outside daylight. Heat that only enters leaves
the lower bound standing, heat that only leaves the upper one. The finite element solution can
pass them: after a sudden change of a held temperature on a coarse mesh, the nodes behind the first
ones undershoot, often in the first increments only, so that the end of the step looks right (Rank,
Katz & Werner 1983). `solve.heat` then warns with the node, time and frame. The temperatures are not
clipped. Refine the mesh near the change and choose the increment with it: a smaller increment on
the same mesh can make the undershoot larger, and with `theta` below 1 a large one oscillates. The extremes and the warning belong to the solve's reply
and are not saved with the results.

The stored result has per frame the nodal temperatures and times, and at the end the nodal and
integration-point heat flux and the nodal reactions. `solve.probe` gives `temperature`,
`heat_flux` and `reaction` (heat per time) at nodes, at the end or at `frame`, with the frame's
`time`; `results.contour` draws `temperature`; `results.export.vtu` writes the temperature per
frame and the heat flux on the last. A coupled step's static result adds the nodal temperatures
(`max_temperature` in the reply, `temperature` in probes).

## Worked example

The `heated-bracket` sample: the filleted steel L-bracket with both hole bores clamped, the end of
its upright held at 120 °C and the rest of its outside cooled by still air. One coupled
temperature–displacement step solves the steady conduction and then the thermal stress of the
growth the clamps hold back.

| | |
|---|---|
| **Geometry** | `tests/corpus/filleted-bracket`: 8 mm thick L-bracket, foot 60 mm along x, upright 50 mm along y, 40 mm along z, R6 fillet, an 8 mm hole through each leg |
| **Mesh** | `mesh.tet.generate`, tet10 of 4 mm: 20 899 elements, 35 468 nodes in this run (the count differs a little between platforms) |
| **Material** | steel: E = 210 GPa, ν = 0.3, ρ = 7 850 kg/m³, k = 50 W/(m K), c = 460 J/(kg K), α = 12 × 10⁻⁶/K, T_ref = 20 °C |
| **Boundary conditions** | `Clamp`: set `holes` (both bores) fixed; `Heater`: set `hot` (the upright's end face) at 120 °C |
| **Load** | `Air`: convection on set `skin` (every other outside face), h = 10 W/(m² K), T∞ = 20 °C |
| **Step** | `Heat`, coupled temperature–displacement (steady) |
| **Units** | mm, t, s, N, MPa; °C |

```json
[
  {"command": "file.sample", "params": {"name": "heated-bracket"}},
  {"command": "solve.static", "params": {"step": "Heat"}},
  {"command": "results.contour", "params": {"step": "Heat", "field": "temperature"}},
  {"command": "results.reactions", "params": {"step": "Heat", "sets": ["holes"]}},
  {"command": "solve.probe", "params": {"step": "Heat", "at": [[60, 4, 20], [4, 50, 20], [30, 4, 20]]}},
  {"command": "results.deformed", "params": {"step": "Heat", "show": true, "scale": "auto"}},
  {"command": "results.contour", "params": {"step": "Heat", "field": "von_mises", "range": {"max": 100}}}
]
```

Results from the `solve.static` reply, `results.contour`, `results.reactions` and `solve.probe`.
Opening the sample (meshing) took 8.7 to 14.0 s and the solve 7.8 to 14.1 s wall time in three
runs (Apple M4 Max, CPU, 14 threads, with other jobs running on the machine). The step has no
mechanical load, so the clamps' reactions must sum to zero, and a steady temperature without
heat sources lies between the air's and the heater's.

| Quantity | FieldCraft | Reference | Difference |
|---|---|---|---|
| `dofs`, `equations` | 106 404, 99 537 | | |
| `factor_entries` | 95 386 629 | | |
| Temperature range (`results.contour`) | 94.76 °C (node 35) to 120.0 °C (node 29) | within [20, 120] °C | — |
| Foot's end, node 339 at (60, 2.8, 19.5) | 94.90 °C; u = (0.0180, 0.0041, −0.0004) mm | | |
| Upright's end, node 10517 at (2.8, 50, 19.4) | 120.0 °C; u = (0.0039, 0.0203, −0.0006) mm | 120 °C (held) | 0 |
| Foot between the fillet and its hole, node 8211 at (29.5, 4.2, 19.6) | 97.78 °C; von Mises 69.5 MPa | | |
| `max_displacement` | 0.0506 mm, node 27 | | |
| `max_von_mises` | 1 105 MPa, node 35419 (edge of a clamped bore) | | |
| Reaction force on `holes` | (−6.4, −6.0, 7.7) × 10⁻¹⁰ N | 0 | |

![Steady temperature on the clamped steel bracket, 120 °C at the heated end of the upright falling to 95 °C at the end of the foot](../../media/manual/examples/structural-heat-transfer.svg)

![Von Mises stress of the restrained thermal growth on the deformed bracket, legend clamped at 100 MPa, the over colour round both clamped bores](../../media/manual/examples/structural-heat-transfer-2.svg)

**What to look at.** The temperature falls from the heater along the upright,
round the fillet and along the foot: conduction through the 8 mm section against convection from
its faces, a 25 K drop over the part. The bracket grows by α (T − T_ref), 0.9 to 1.2 × 10⁻³
strain, and the two clamped bores hold it back: the clamps' reactions balance each other to
10⁻⁹ N, as a self-equilibrated thermal load requires. Away from the bores the stress is tens of
MPa (69.5 MPa between the fillet and the foot's hole); at the bores a fully fixed face is a
stress singularity and its 1 105 MPa peak grows with mesh refinement, so the second picture
clamps the legend at 100 MPa (deformation scale 173).

## Verification

| Case | Reference | Error | Tolerance | Test |
|---|---|---|---|---|
| Steady conduction through a slab, every solid and formulation | theory: linear T, q = −k ΔT / L | T < 10⁻⁹, flux < 10⁻⁸, heat balance < 10⁻⁸ | exact | `slab_steady_conduction_is_linear_with_the_fourier_flux` |
| Slab with a uniform source and a convecting end (and with a surface flux), hex20 and tet10 | theory: quadratic T, exact at the nodes | 10⁻⁹ relative; heat balance 10⁻⁹ | exact | `slab_with_a_heat_source_and_convection` |
| Hollow cylinder, radial conduction | theory: T = T₁(1 − ln r / ln 2) and the heat flow | hex20 6 × 6: < 2·10⁻⁴ of ΔT; hex8 16 × 16: < 2·10⁻³; heat flow within 10 times that | as stated | `thick_cylinder_radial_conduction` |
| Semi-infinite solid with a step temperature, 100 hex8 | theory: erfc(x / 2√(κt)) (Carslaw & Jaeger 1959, §2.4) | < 5·10⁻³ for θ = ½ (200 increments) and θ = 1 (800) | as stated | `transient_conduction_into_a_semi_infinite_solid` |
| Two blocks of k = 10 and 40, non-matching meshes tied, ends at 20 and 100 | theory: series resistances (Incropera & DeWitt, §3.1) | interface 84, T and flux −640 to < 10⁻⁴ % | 10⁻⁹ rel. | `tie-heat-series` |
| Steel slab, conductivity falling with T (EN 1993-1-2 curve), ends at 20 and 700 °C, 8 hex8 | theory: Kirchhoff transform θ = ∫k dT linear in z (Carslaw & Jaeger 1959, §1.7) | T at z = 50, 100, 150 and the flux exact; hex20 within 1.7·10⁻³ of T (kelvin) at its midside nodes; the profile sags 45 K below a constant conductivity's | 10⁻⁹ rel. (hex8) | `kirchhoff-slab-steel`, `a_conductivity_falling_with_the_temperature_bows_the_slab_profile_as_kirchhoff_says` |
| Free thermal expansion, orthotropic α, every solid | theory: ΔL = α L ΔT, no stress | 10⁻¹²; stress < 10⁻⁶ | exact | `free_thermal_expansion_is_stress_free` |
| Bar held at both ends | theory: σ = −E α ΔT for any ν | 10⁻⁸ relative | exact | `constrained_bar_carries_minus_e_alpha_dt` |
| Bimetal strip, hex20 | theory: κ = 3 Δα ΔT / (2h) (Timoshenko 1925) | tip within 2 % | 2 % | `bimetal_strip_bends_as_timoshenko_says` |
| Coupled step against a heat step then a static step | consistency | temperatures identical; displacements to 10⁻¹² | exact | `coupled_step_matches_heat_then_static` |
| Thermal expansion in plane stress, plane strain, axisymmetric; plate held on every edge | theory: σzz = −EαΔT in plane strain; σ = −EαΔT/(1 − ν) biaxial | 10⁻⁹ displacement; 10⁻⁸ stress | exact | `thermal_expansion_in_every_theory`, `a_plate_held_on_every_edge_carries_the_biaxial_thermal_stress` |
| Trusses heated along their axis (rod2, rod3) | theory | 10⁻⁹ | exact | `trusses_take_thermal_strain_along_their_axis` |
| Confined heated hybrid block | theory: σ = −3KαΔT | 10⁻⁶ | exact | `heated_confined_block_carries_the_bulk_thermal_stress` |
| Bar held at its ends heated past yield (nonlinear) | theory | < 10⁻⁴ % | 10⁻⁸ rel. | `j2-heated-bar` |
| Free expansion and held block at a thermal stretch of 1.2 (nonlinear) | theory | < 10⁻⁴ % | 10⁻⁸ rel. | `nl-thermal-expansion` |
| Plate heated on one face, radiating from the other to 293.15 K and to 0 K, every solid and formulation | theory: q = ε σ (T_L⁴ − T_amb⁴), T linear across | T < 10⁻⁹ relative; radiated heat and balance < 10⁻⁹ | exact | `plate_cooled_by_radiation_alone_balances_its_heat` |
| The same plate cooled by convection (h 10, T∞ 295 K) and radiation (ε 0.9, 300 K) together | hand calculation: h (T_L − T∞) + ε σ (T_L⁴ − T_amb⁴) = q, radiation ~45 % of q | T < 10⁻⁹ relative; each load's heat < 10⁻⁸ | exact | `plate_with_convection_and_radiation_matches_the_hand_calculation` |
| Lumped cube (one hex8) cooling by radiation alone from 1000 K to 300 K surroundings, 600 s | theory: t = (F(T₀) − F(T)) / b with F the integral of 1/(T⁴ − T_amb⁴); to 0 K, T₀ (1 + 3bT₀³t)^(−⅓) | T(600 s) = 440.53 K; θ = ½ with 80, 160, 320 increments: 0.053, 0.013, 0.0033 K (order 2.0); θ = 1 with 160, 320: 1.28, 0.64 K (order 1.0); to 0 K: 425.8595 against 425.8632 K (9·10⁻⁶) | 10⁻⁴ of T₀; order 1.8–2.2 (θ = ½), 0.8–1.2 (θ = 1) | `lumped_body_cools_by_radiation_as_the_closed_form` |
| The plate's three cases in the oracle: to 293.15 K, to 0 K, with convection | theory: as above (Incropera & DeWitt, §1.3.1) | face temperatures and each load's heat < 10⁻⁴ % | 10⁻⁹ rel. (10⁻⁸ for the radiation–convection split) | `radiation-plate` |
| The lumped cube in the oracle, θ = ½ with 320 increments, to 300 K and to 0 K | theory: the lumped closed forms (Incropera & DeWitt, §5.3) | 7.5·10⁻⁶ and 8.6·10⁻⁶ of T | 2·10⁻⁵ rel. | `radiation-lumped-cube` |
| Radiation's Newton iterations | a cap per solve | `max_newton_iterations` 1 stops with "did not converge"; an increment of 10⁸ s from 1 K under 10⁴ K surroundings stops after 50 iterations, naming increment 1 | — | `radiation_newton_iterations_are_bounded`, `a_radiation_solve_stops_after_its_most_newton_iterations` |
| A cap of 5 iterations with 200 increments; an hour at Δt 0.05 s (72 000 increments, heavy) | per-increment count; the lumped closed form | 200 increments finish within 10⁻⁴ of T₀; the hour finishes on the closed form | 10⁻⁶ of T₀ | `every_increment_has_its_own_newton_iterations`, `a_long_radiating_transient_finishes` |
| Steady, surroundings at 0 K, no heat and no held temperature | refusal | "… raise the ambient", not a singular matrix | — | `a_steady_solve_with_nothing_above_0_k_is_refused` |
| Slab stepped at one end, hex8, θ = 1, two cells and eight | hand calculation of the first increment; the maximum principle | middle node 3.0357 °C after 10 s, below the 20 °C bound; −0.7547 °C with half the increment; no excursion with eight cells and 100 s | 10⁻⁹ rel. | `a_coarse_transient_reports_the_temperatures_outside_its_bounds` |
| Refusals and caps | undetermined temperature, missing conductivity, missing specific heat, caps with the byte estimate | located errors | — | `heat_steps_refuse_what_they_cannot_solve`, `heat_factor_cap_reports_value_bytes_before_allocation` |
| NAFEMS LE11, cylinder/taper/sphere under a temperature field | benchmark (target σ_zz = −105 MPa at A) | pending: no recipe yet | — | `nafems-le11` |

## Limitations

- Conduction in solid elements only: 2D, shell, beam and truss sections are refused in heat
  transfer and coupled steps.
- Shells and beams take no thermal strain (a warning says so in static steps).
- Coupled steps are steady and one way; transient coupled analysis is not implemented.
- Radiation supports an ambient load and pairs of parallel diffuse-gray surfaces
  with constant emissivities and unit view factor. There is no enclosure solver,
  visibility calculation or participating gas model.
- Properties are constant in temperature unless the material has `temperature_dependent` tables
  (conductivity tables are isotropic). Ties are perfect conductors. Thermal couplings
  use prescribed layer properties independent of contact pressure and motion. Conductivity
  follows the global axes only.
- Transient steps use fixed, equal increments (at most 100 000).
- Ties in heat transfer take linear and quadratic solid faces (tet4, tet10, wedge6, hex8, hex20,
  including mixed pairs).
- Explicit dynamics takes isotropic expansion only and no heat conduction; explicit trusses take
  no thermal strain (a warning says so).
- The deck writers refuse heat transfer and coupled temperature–displacement steps by name.

## Implementation

| File | Contents |
|---|---|
| `crates/engine/src/cmd/solve.rs` | `HEAT` spec, `run_heat`; `run_static` for coupled steps |
| `crates/model/src/thermal_coupling.rs` | Surface pairs, shared conductivity tables and validation |
| `crates/engine/src/cmd/contact.rs`, `crates/engine/src/cmd/conductivity.rs` | Coupling commands, table editing and formula sampling |
| `crates/ui-egui/src/thermal_form.rs` | Active inputs and previews in display units |
| `crates/solver/src/heat/interface.rs` | Gap measurement, overlap integration, nonlinear fluxes and signed transfers |
| `crates/solver/src/heat.rs` | `HeatMesh`, `solve_heat`, `run` (steady and θ-method), `temperatures_at`, `fluxes`, `load_flows`, `MAX_TEMPERATURE_VALUES` |
| `crates/fem/src/heat.rs` | `Conduction` (conductivity, capacity, source, flux), `face_weights`, `face_film`, `HEAT_DOFS` |
| `crates/solver/src/analysis.rs` | `static_on`: the coupled step's temperatures and thermal loads |
| `crates/solver/src/system.rs` | `temperature_loads`, `add_thermal_loads` |
| `crates/fem/src/element.rs`, `plane.rs`, `truss.rs`, `hybrid.rs` | `thermal_load`, `stresses_with` |
| `crates/model/src/steps.rs` | `Transient` and its validation, `MAX_HEAT_INCREMENTS` |
| `crates/engine/src/results.rs` | `heat_flows` |

Verification of conductance and non-matching meshes is in
`crates/solver/tests/thermal_coupling.rs`. For two 0.1 m slabs of unit area and
unit conductivity, the thermal resistance is 0.1 + 1/4 + 0.1 K/W. A 250 K
difference between the **outer** faces gives 555.556 W through each slab.
The [thermal gap oracle](../../../tests/oracle/thermal-gap/) uses two different
slab conductivities. The freely solved interface temperatures are 425 and 375 K.
Conduction transfers 200 W and radiation transfers 380.162 W across 1 m².

## References

- O. C. Zienkiewicz, R. L. Taylor, J. Z. Zhu. *The Finite Element Method: Its Basis and Fundamentals*, 7th ed. Butterworth-Heinemann, 2013.
- T. J. R. Hughes. *The Finite Element Method.* Dover, 2000.
- M. H. Protter, H. F. Weinberger. *Maximum Principles in Differential Equations.* Prentice-Hall, 1967.
- E. Rank, C. Katz, H. Werner. *On the importance of the discrete maximum principle in transient analysis using finite element methods.* IJNME 19(12):1771–1782, 1983.
- V. A. Lubarda. *Constitutive theories based on the multiplicative decomposition of deformation gradient: thermoelasticity, elastoplasticity, and biomechanics.* Appl. Mech. Rev. 57(2):95–108, 2004.
- S. Timoshenko. *Analysis of bi-metal thermostats.* J. Opt. Soc. Am. 11(3):233–255, 1925.
- F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine. *Fundamentals of Heat and Mass Transfer*, 7th ed. Wiley, 2011.
- H. S. Carslaw, J. C. Jaeger. *Conduction of Heat in Solids*, 2nd ed. Oxford, 1959.
- NAFEMS. *The Standard NAFEMS Benchmarks*, TNSB Rev. 3, October 1990.
