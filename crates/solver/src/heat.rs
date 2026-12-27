//! Heat transfer: steady and transient conduction with prescribed temperatures, surface fluxes,
//! convection, radiation to an ambient and internal heat sources.
//!
//! Every node of the solid elements carries one temperature ([`fieldcraft_fem::heat::HEAT_DOFS`]).
//! The conductivity K (including constant films) and capacity C are assembled on the node
//! graph in element label order ([`fieldcraft_fem::heat`]); prescribed temperatures are
//! eliminated with the ties (each secondary node's temperature follows the main nodes' with the
//! displacement tie's mortar weights, [`crate::tie`]), the free ones numbered by nested
//! dissection and solved by sparse Cholesky.
//!
//! - **Steady**: K T = f.
//! - **Transient**, the generalized trapezoidal (θ) method with n equal increments Δt over the
//!   step (T. J. R. Hughes, *The Finite Element Method*, Dover 2000, §8.2; unconditionally stable
//!   for θ ≥ ½, θ = 1 backward Euler, θ = ½ Crank–Nicolson):
//!   (C + θΔt K) Tₙ₊₁ = (C − (1 − θ)Δt K) Tₙ + Δt f, from a uniform initial temperature, with
//!   the prescribed temperatures held from the first increment on. The matrix is factored once.
//!   A surface flux or heat source that follows an amplitude a(t) ([`fieldcraft_model::amplitudes`])
//!   supplies a(t) times its heat, weighted as the method weights the two ends of an increment,
//!   θ a(tₙ₊₁) + (1 − θ) a(tₙ); a prescribed temperature that follows one is a(tₙ₊₁) times its
//!   value at the end of each increment (only the prescribed part of the right-hand side changes,
//!   so the factor is kept). A steady step has no time and refuses amplitudes.
//!
//! - **Solar flux** contributes the absorbed irradiance averaged exactly over each time
//!   increment. **Variable convection** adds ∫ N h(T,t)(T − T_air) dA to the same residual
//!   as radiation, with the local temperature at each quadrature point. The laws and their
//!   references are in [`fieldcraft_model::heat_load`].
//! - **Radiation** to an ambient, a heat loss r(T) = ∫ N ε σ (T⁴ − T_amb⁴) dA from each node of
//!   the faces, is nonlinear: each solve (the steady one, or each increment, with r weighted by
//!   θ as K is) runs Newton's method on it, r(T) ≈ r(Tᵏ) + J (T − Tᵏ) with the tangent
//!   J = ∫ N Nᵀ 4 ε σ T³ dA, refactoring K (+ C) + J each iteration, until the heat out of balance
//!   in every free equation is at most [`RADIATION_TOLERANCE`] of the largest heat flow, above
//!   the equation's own round-off (at
//!   most [`MAX_RADIATION_ITERATIONS`] per solve, and at most [`Limits::max_newton_iterations`]:
//!   every increment has its own count, so a long transient is bounded by its increments). A
//!   steady solve starts from the lumped balance: the uniform temperature at which the faces
//!   radiate the heat supplied (or the highest prescribed temperature, if higher), and is refused
//!   when that is 0 K (no heat, no held temperature, surroundings at 0 K). Temperatures are
//!   absolute (the model is in kelvin). A separate thermal coupling exchanges heat
//!   between two surfaces. Its nonlinear terms enter both endpoints of the same
//!   θ rule and the same residual check, with opposite signs on the two sides.
//!
//! **Extremes over the history.** A transient step keeps the lowest and the highest temperature of
//! every increment, saved as a frame or not ([`HeatHistory`]), and the range its conditions allow:
//! by the maximum principle of the heat equation the temperature of a body without internal heat
//! stays between the smallest and the largest of its initial, prescribed, sink and ambient
//! temperatures (M. H. Protter, H. F. Weinberger, *Maximum Principles in Differential Equations*,
//! Prentice-Hall 1967, ch. 3); heat that only enters leaves the lower bound standing, heat that
//! only leaves the upper one. The Galerkin solution with a consistent capacity need not obey it: a
//! sudden change on a coarse mesh undershoots, at small increments more than at large ones (E.
//! Rank, C. Katz, H. Werner, *On the importance of the discrete maximum principle in transient
//! analysis using finite element methods*, IJNME 19:1771–1782, 1983). The temperatures are never
//! clipped; what lies outside the range is reported.
//!
//! The heat flux −k∇T is reported at the integration points and averaged at the nodes; the heat
//! flow at prescribed temperatures is the reaction K T − f (C Ṫ included in transient steps).
//!
//! **Temperature-dependent properties** ([`fieldcraft_model::curves`]): a material with
//! conductivity, specific heat or density tables makes the problem nonlinear, K(T) T = f. It is
//! solved by Picard (successive substitution) iteration: each element takes its properties at the
//! mean of its nodal temperatures, the system is assembled and solved again, until no temperature
//! moves by more than [`PICARD_TOLERANCE`] of the largest; the steady step starts from the
//! constants, each transient increment from the previous one's temperatures and properties
//! (fully implicit in the properties). At most [`MAX_PICARD_ITERATIONS`] solves per step or
//! increment (without radiation); a run that does not converge stops with an error. With radiation
//! as well, the two share one loop ([`Problem::settle`]): each Newton iteration first takes the
//! properties at the last temperatures, and the solve ends when the heat balances and the
//! properties have settled, within [`MAX_RADIATION_ITERATIONS`]. With a conductivity linear in the
//! temperature the Kirchhoff transform θ = ∫k dT is linear in x across a slab, and the element
//! mean is exact for linear elements, so the nodal temperatures are exact (H. S. Carslaw, J. C.
//! Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford 1959, §1.7).

pub mod enclosure;
mod interface;
pub use interface::geometric_gap;
use std::borrow::Cow;

use fieldcraft_fem::element::{Extrapolation, extrapolation};
use fieldcraft_fem::frame::norm;
use fieldcraft_fem::heat::{Conduction, PointFlux, face_exchange, face_film, face_radiation, face_weights};
use fieldcraft_fem::mortar::face_area_vector;
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{
    ElementKind, FilmLaw, Load, Model, Procedure, Resolved, STEFAN_BOLTZMANN, SectionKind, SolarProfile, Step, TEMPERATURE_DOF, TableRange,
    TemperatureDependent, TemperatureTable,
};

use crate::cholesky::{Factor, FactorError, UpperColumns};
use crate::constraints::{Budget, Reduction, Row};
use crate::contact::thickness;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter, add_block};
use crate::system::hold;
use crate::tie::{TieFace, TieNodes, rows_of};
use crate::{Error, Limits, Result, Stats};

/// Most temperature values a transient result keeps (frames × nodes); frames are thinned
/// evenly to stay below it, the last increment always kept.
pub const MAX_TEMPERATURE_VALUES: usize = 50_000_000;

/// Most Newton iterations of one solve with radiation (the steady solve or one increment), the
/// temperature-dependent properties' iteration included.
pub const MAX_RADIATION_ITERATIONS: usize = 50;

/// A radiation solve has converged when the heat out of balance in each free equation is at most
/// this share of the largest net heat flow at a node (supplied, conducted or stored, and
/// radiated), above the equation's round-off ([`ROUND_OFF`]).
pub const RADIATION_TOLERANCE: f64 = 1e-10;

/// The round-off allowed in a free equation's heat balance, in units of ε times the sizes of its
/// terms (|g| + |A| |T| + s |r|): where large conductances meet nearly equal temperatures, the
/// balance cannot be computed more closely than that, however well the temperatures are solved.
const ROUND_OFF: f64 = 16.0 * f64::EPSILON;

/// Most solves of a step (steady) or an increment (transient) with temperature-dependent
/// properties and no radiation.
pub const MAX_PICARD_ITERATIONS: usize = 100;

/// The Picard iteration has converged when no temperature moves by more than this fraction of
/// the largest absolute temperature.
pub const PICARD_TOLERANCE: f64 = 1e-10;

/// The temperature tables of one material, beside the constants they replace.
#[derive(Debug, Clone)]
pub struct Variable {
    pub material: String,
    /// Its conductivity, specific heat and density tables (no viscosity).
    tables: TemperatureDependent,
    /// The constants: conductivity along X, Y, Z, specific heat and density.
    k: [f64; 3],
    c: Option<f64>,
    rho: Option<f64>,
}

impl Variable {
    /// The conductivity and the capacity ρc at `kelvin`.
    fn at(&self, kelvin: f64) -> ([f64; 3], Option<f64>) {
        let value = |t: &Option<TemperatureTable>, constant: Option<f64>| t.as_ref().map(|t| t.value(kelvin)).or(constant);
        let d = &self.tables;
        // A conductivity table is isotropic; without one the constant keeps its axes.
        let k = d.conductivity.as_ref().map_or(self.k, |t| [t.value(kelvin); 3]);
        (k, value(&d.density, self.rho).zip(value(&d.specific_heat, self.c)).map(|(rho, c)| rho * c))
    }
}

/// A solid element conducting heat.
#[derive(Debug, Clone)]
pub struct HeatElem {
    pub label: u32,
    pub kind: ElementKind,
    /// Indices into [`HeatMesh::labels`].
    pub nodes: Vec<usize>,
    pub xyz: Vec<[f64; 3]>,
    /// Conductivity along X, Y, Z.
    pub conductivity: [f64; 3],
    /// ρc, when the material has a density and a specific heat.
    pub capacity: Option<f64>,
    /// The index of its material's temperature tables in [`HeatMesh::variables`].
    pub variable: Option<usize>,
}

impl HeatElem {
    fn kernel(&self) -> Result<Conduction<'_>> {
        Conduction::new(self.kind, &self.xyz).map_err(|e| Error::element(self.label, e))
    }
}

/// The conducting mesh: the nodes of the solid elements by label, and the elements by label.
#[derive(Debug, Clone)]
pub struct HeatMesh {
    pub labels: Vec<u32>,
    pub xyz: Vec<[f64; 3]>,
    pub elements: Vec<HeatElem>,
    pub layout: DofLayout,
    /// The materials with temperature tables (heat transfer is then nonlinear).
    pub variables: Vec<Variable>,
    interfaces: Vec<interface::Interface>,
    enclosures: Vec<enclosure::BoxExchange>,
}

impl HeatMesh {
    pub fn new(model: &Model, resolved: &Resolved, max_dofs: usize) -> Result<HeatMesh> {
        let mut elements = Vec::new();
        let mut variables: Vec<Variable> = Vec::new();
        for (name, section) in model.sections() {
            if !matches!(section.kind, SectionKind::Solid {}) {
                return Err(Error::NotSupported(format!(
                    "heat transfer in {} sections (section `{name}`); it has solid elements so far",
                    section.kind.name()
                )));
            }
            let material = model
                .material(&section.material)
                .ok_or_else(|| Error::Invalid(format!("section `{name}`: material `{}` is missing", section.material)))?;
            let thermal = material.thermal.unwrap_or_default();
            let conductivity =
                thermal.conductivity.ok_or_else(|| Error::Invalid(format!("material `{}` has no conductivity", section.material)))?.axes();
            let capacity = material.density.zip(thermal.specific_heat).map(|(rho, c)| rho * c);
            let variable = material.temperature_dependent.as_ref().filter(|d| d.conducts()).map(|d| {
                match variables.iter().position(|v| v.material == section.material) {
                    Some(i) => i,
                    None => {
                        variables.push(Variable {
                            material: section.material.clone(),
                            tables: TemperatureDependent { viscosity: None, ..d.clone() },
                            k: conductivity,
                            c: thermal.specific_heat,
                            rho: material.density,
                        });
                        variables.len() - 1
                    }
                }
            });
            let set = resolved.sets.get(&section.set).ok_or_else(|| Error::Invalid(format!("set `{}` is not resolved", section.set)))?;
            for &label in &set.elements {
                let el = model.element(label).ok_or_else(|| Error::Invalid(format!("element {label} is missing")))?;
                elements.push((label, el.kind, el.nodes.clone(), conductivity, capacity, variable));
            }
        }
        elements.sort_by_key(|e| e.0);
        let layout = DofLayout::uniform(elements.iter().flat_map(|e| e.2.iter().copied()), DofSet::TEMPERATURE);
        if layout.dofs() > max_dofs {
            return Err(Error::Limit(format!("the model has {} temperatures; the limit is {max_dofs}", layout.dofs())));
        }
        let labels: Vec<u32> = (0..layout.nodes()).filter_map(|s| layout.label(s)).collect();
        let xyz: Vec<[f64; 3]> = labels
            .iter()
            .map(|l| model.node(*l).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {l} is missing"))))
            .collect::<Result<_>>()?;
        let mut mesh =
            HeatMesh { labels, xyz, elements: Vec::with_capacity(elements.len()), layout, variables, interfaces: Vec::new(), enclosures: Vec::new() };
        for (label, kind, nodes, conductivity, capacity, variable) in elements {
            let idx: Vec<usize> = nodes.iter().filter_map(|n| mesh.layout.node(*n)).collect();
            let xyz = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            mesh.elements.push(HeatElem { label, kind, nodes: idx, xyz, conductivity, capacity, variable });
        }
        Ok(mesh)
    }

    /// The mean of an element's nodal temperatures `t`.
    fn mean(e: &HeatElem, t: &[f64]) -> f64 {
        e.nodes.iter().filter_map(|n| t.get(*n)).sum::<f64>() / e.nodes.len().max(1) as f64
    }

    /// Take each temperature-dependent element's properties at its mean temperature in `t`.
    fn update(&mut self, t: &[f64]) {
        for e in &mut self.elements {
            if let Some(v) = e.variable.and_then(|i| self.variables.get(i)) {
                (e.conductivity, e.capacity) = v.at(HeatMesh::mean(e, t));
            }
        }
    }

    /// The materials whose element temperatures in any of `frames` leave the range of a table
    /// the step reads (a steady one the conductivity alone).
    fn ranges(&self, frames: &[Vec<f64>], transient: bool) -> Vec<TableRange> {
        let mut span = vec![[f64::INFINITY, f64::NEG_INFINITY]; self.variables.len()];
        for t in frames {
            for e in &self.elements {
                if let Some(s) = e.variable.and_then(|i| span.get_mut(i)) {
                    let mean = HeatMesh::mean(e, t);
                    *s = [s[0].min(mean), s[1].max(mean)];
                }
            }
        }
        self.variables
            .iter()
            .zip(span)
            .filter_map(|(v, [low, high])| {
                if transient {
                    v.tables.range(&v.material, low, high)
                } else {
                    let conduction = TemperatureDependent { conductivity: v.tables.conductivity.clone(), ..TemperatureDependent::default() };
                    conduction.range(&v.material, low, high)
                }
            })
            .collect()
    }

    fn node_of(&self, what: &str, label: u32) -> Result<usize> {
        self.layout.node(label).ok_or_else(|| Error::Invalid(format!("{what}: node {label} belongs to no solid element")))
    }

    fn element(&self, label: u32) -> Option<&HeatElem> {
        self.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| self.elements.get(i))
    }
}

/// Whether the Picard iterate `next` has settled from `previous`.
fn settled(previous: &[f64], next: &[f64]) -> bool {
    let scale = next.iter().fold(0.0f64, |m, t| m.max(t.abs()));
    previous.iter().zip(next).all(|(a, b)| (a - b).abs() <= PICARD_TOLERANCE * scale)
}

/// The heat flux in one element.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ElementFlux {
    pub label: u32,
    pub kind: ElementKind,
    pub points: Vec<PointFlux>,
}

/// The lowest or highest temperature a transient step reached, and where and when first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatExtreme {
    pub value: f64,
    pub node: u32,
    pub time: f64,
    /// The increment, from 1 (0: the initial temperature).
    pub increment: usize,
    /// The saved frame of that increment, `None` when it was thinned out.
    pub frame: Option<usize>,
}

/// The temperatures of a transient step over all its increments, and the bounds its conditions set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeatHistory {
    pub min: HeatExtreme,
    pub max: HeatExtreme,
    /// The lowest temperature the conditions allow, `None` when some heat leaves by a source or
    /// flux: the body may then get colder than anything around it.
    pub lower: Option<f64>,
    /// The highest, `None` when some heat enters by a source or flux.
    pub upper: Option<f64>,
    /// The largest absolute temperature the conditions give, with or without a bound on its side.
    pub scale: f64,
}

/// An extreme lies outside its bound when it passes it by more than this share of the largest
/// absolute temperature the conditions give: far above the solves' own tolerances
/// ([`PICARD_TOLERANCE`], [`RADIATION_TOLERANCE`]), a third of a millikelvin at room temperature.
pub const BOUND_TOLERANCE: f64 = 1e-6; // unit-factors: relative to the largest bounding temperature

impl HeatHistory {
    fn tolerance(&self) -> f64 {
        BOUND_TOLERANCE * self.scale
    }

    /// The lowest temperature when it lies below its bound, with the bound.
    pub fn below(&self) -> Option<(HeatExtreme, f64)> {
        self.lower.filter(|b| self.min.value < b - self.tolerance()).map(|b| (self.min, b))
    }

    /// The highest temperature when it lies above its bound, with the bound.
    pub fn above(&self) -> Option<(HeatExtreme, f64)> {
        self.upper.filter(|b| self.max.value > b + self.tolerance()).map(|b| (self.max, b))
    }

    /// The warning about the temperatures outside their bounds, if any; `temperature` and `time`
    /// write a value with its unit.
    pub fn message(&self, temperature: impl Fn(f64) -> String, time: impl Fn(f64) -> String) -> Option<String> {
        let one = |(at, bound): (HeatExtreme, f64), what: &str, side: &str| {
            let frame = at.frame.map_or_else(|| "not a saved frame".to_string(), |f| format!("frame {f}"));
            format!(
                "{what} {} at node {} at time {} (increment {}, {frame}), {side} {}",
                temperature(at.value),
                at.node,
                time(at.time),
                at.increment,
                temperature(bound)
            )
        };
        let found: Vec<String> = self
            .below()
            .map(|b| one(b, "the lowest is", "below the smallest initial or surrounding temperature"))
            .into_iter()
            .chain(self.above().map(|b| one(b, "the highest is", "above the largest initial or surrounding temperature")))
            .collect();
        (!found.is_empty()).then(|| {
            format!(
                "temperatures passed the range the step's conditions allow: {}. The mesh and the increment do not resolve the temperature's change there: refine the mesh near it and choose the increment with it (on the same mesh a smaller increment can make this worse, and so can a larger one when theta is below 1). The results are left as computed",
                found.join("; ")
            )
        })
    }
}

/// The extremes and bounds of a transient step, gathered as it runs.
struct HistoryRecord<'m> {
    /// The temperatures the conditions prescribe, with their amplitudes.
    prescribed: Vec<(Option<&'m fieldcraft_model::Amplitude>, f64)>,
    /// The temperatures of what surrounds the body, with their amplitudes.
    surroundings: Vec<(Option<&'m fieldcraft_model::Amplitude>, f64)>,
    /// The heat sources and fluxes, with their amplitudes.
    supplies: Vec<(Option<&'m fieldcraft_model::Amplitude>, f64)>,
    range: [f64; 2],
    heated: bool,
    cooled: bool,
    /// (value, node index, time, increment, frame).
    min: (f64, usize, f64, usize, Option<usize>),
    max: (f64, usize, f64, usize, Option<usize>),
}

impl<'m> HistoryRecord<'m> {
    fn new(model: &'m Model, resolved: &Resolved, mesh: &HeatMesh, step: &Step, initial: f64) -> HistoryRecord<'m> {
        let mut prescribed = Vec::new();
        let mut surroundings = Vec::new();
        let mut supplies = Vec::new();
        for name in &step.boundary_conditions {
            let Some(bc) = model.boundary_condition(name) else { continue };
            // As [`prescribed`] does: nodes outside the mesh are not held.
            let holds = resolved.target_nodes(bc.target()).iter().any(|label| mesh.layout.node(*label).is_some());
            if let Some(v) = bc.value(TEMPERATURE_DOF).filter(|_| holds) {
                prescribed.push((model.amplitude_of_boundary_condition(name), v));
            }
        }
        for name in &step.loads {
            let amplitude = model.load_amplitude(name).and_then(|a| model.amplitude(a));
            let Some(load) = model.load(name) else { continue };
            // As [`assemble`] does: a flux, film or radiation acts on its set's faces, a source on its elements.
            let set = load.set().and_then(|s| resolved.sets.get(s));
            let acts = if matches!(load, Load::HeatSource { .. }) {
                set.is_some_and(|s| !s.elements.is_empty())
            } else {
                set.is_some_and(|s| !s.faces.is_empty())
            };
            if !acts {
                continue;
            }
            match load {
                Load::Convection { sink, .. } => surroundings.push((amplitude, *sink)),
                Load::Radiation { ambient, .. } => surroundings.push((None, *ambient)),
                Load::SolarFlux { absorptivity, profile: SolarProfile::Constant { flux }, .. } => supplies.push((amplitude, absorptivity * flux)),
                Load::SurfaceFlux { flux, .. } => supplies.push((amplitude, *flux)),
                Load::HeatSource { power, .. } => supplies.push((amplitude, *power)),
                _ => {}
            }
        }
        let start = (initial, 0, 0.0, 0, Some(0));
        HistoryRecord { prescribed, surroundings, supplies, range: [initial; 2], heated: false, cooled: false, min: start, max: start }
    }

    /// The conditions at the end `t` of an increment.
    fn conditions(&mut self, t: f64, mesh: &HeatMesh) {
        for (a, v) in &self.prescribed {
            let v = a.map_or(*v, |a| v * a.value(t));
            self.range = [self.range[0].min(v), self.range[1].max(v)];
        }
        self.exchanges(t, mesh);
    }

    /// The surroundings and the heat supplied at time `t`. The first increment takes them at 0 too when `theta` is below 1;
    /// a prescribed temperature holds from its end on.
    fn exchanges(&mut self, t: f64, mesh: &HeatMesh) {
        for v in mesh.enclosures.iter().flat_map(|e| &e.openings).filter_map(|c| c.ambient(t)) {
            self.range = [self.range[0].min(v), self.range[1].max(v)];
        }
        let at = |(a, v): &(Option<&fieldcraft_model::Amplitude>, f64)| a.map_or(*v, |a| v * a.value(t));
        for v in self.surroundings.iter().map(at) {
            self.range = [self.range[0].min(v), self.range[1].max(v)];
        }
        for q in self.supplies.iter().map(at) {
            self.heated |= q > 0.0;
            self.cooled |= q < 0.0;
        }
    }

    /// The temperatures `t` at the end of `increment`, saved as `frame`.
    fn state(&mut self, t: &[f64], time: f64, increment: usize, frame: Option<usize>) {
        for (i, v) in t.iter().enumerate() {
            if *v < self.min.0 {
                self.min = (*v, i, time, increment, frame);
            }
            if *v > self.max.0 {
                self.max = (*v, i, time, increment, frame);
            }
        }
    }

    fn finish(&self, labels: &[u32]) -> HeatHistory {
        let extreme = |(value, node, time, increment, frame): (f64, usize, f64, usize, Option<usize>)| HeatExtreme {
            value,
            node: labels.get(node).copied().unwrap_or_default(),
            time,
            increment,
            frame,
        };
        HeatHistory {
            min: extreme(self.min),
            max: extreme(self.max),
            lower: (!self.cooled).then_some(self.range[0]),
            upper: (!self.heated).then_some(self.range[1]),
            scale: self.range[0].abs().max(self.range[1].abs()),
        }
    }
}

/// The heat flow through one heat load.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct LoadFlow {
    pub name: String,
    /// `solar_flux`, `surface_flux`, `convection`, `radiation` or `heat_source`.
    pub kind: String,
    /// Heat per time into the body (negative: out of it).
    pub heat: f64,
}

/// Powers of the last accepted increment, in W. The capacity is evaluated
/// with the same properties used to solve the increment (Hughes §8.2).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct IncrementBalance {
    pub duration: f64,
    pub theta: f64,
    pub supplied: f64,
    pub stored: f64,
}

/// Internal transfer at the last frame. Positive power leaves A and enters B.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct InterfaceFlow {
    pub name: String,
    /// A parallel radiation object on this pair. Positive power follows the
    /// conductive object's A-to-B orientation, even if the second pair is reversed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radiative_coupling: Option<String>,
    pub surface_a: String,
    pub surface_b: String,
    pub area: f64,
    pub power: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub components: Option<TransferComponents>,
}

/// Signed powers (W) and area-averaged coefficients (W/(m² K)) at the final frame.
#[derive(Debug, Default, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct TransferComponents {
    pub conduction: f64,
    pub radiation: f64,
    pub h_cond: f64,
    pub h_rad: f64,
}

impl TransferComponents {
    pub fn is_finite(&self) -> bool {
        self.conduction.is_finite() && self.radiation.is_finite() && (self.h_cond + self.h_rad).is_finite() && self.h_cond >= 0. && self.h_rad >= 0.
    }
}

/// The result of a heat transfer step.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct HeatResult {
    pub step: String,
    /// Node labels with a temperature, sorted; per-node vectors follow this order.
    pub nodes: Vec<u32>,
    /// The time of each frame (one frame at time 0 for a steady step).
    pub times: Vec<f64>,
    /// Nodal temperatures per frame; the last frame is the end of the step.
    pub frames: Vec<Vec<f64>>,
    /// Heat flux averaged at the nodes, at the end of the step.
    pub flux: Vec<[f64; 3]>,
    /// Heat flux at the integration points, at the end of the step.
    pub elements: Vec<ElementFlux>,
    /// Heat supplied by each prescribed temperature, θ-weighted over the last
    /// increment for a transient step
    /// (negative where it takes heat away; zero at free nodes).
    pub reaction: Vec<f64>,
    /// The heat each heat load carries into the body at the end of the step, in the step's
    /// order (negative where it takes heat away, as a convection to a colder sink or a
    /// radiation to colder surroundings does).
    pub loads: Vec<LoadFlow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub transfers: Vec<InterfaceFlow>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub enclosure_flows: Vec<enclosure::WallFlow>,
    /// Heat supplied by fluxes, convection, radiation and sources (at the end temperatures), and the total
    /// reaction heat flow; in a steady state they cancel.
    pub applied_total: f64,
    pub reaction_total: f64,
    /// Absent for steady steps and older result files.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub last_increment: Option<IncrementBalance>,
    pub stats: Stats,
    pub warnings: Vec<String>,
    /// The temperature tables read beyond their ranges, in kelvin: warnings the caller words
    /// in its display system. Reported by the solve, not saved: the results encoding skips it
    /// (none when read back), so results saved before it read unchanged.
    #[serde(skip)]
    pub table_ranges: Vec<TableRange>,
    /// The extremes over every increment of a transient step and their bounds (`None` for a steady
    /// step). Reported by the solve, not saved, like the table ranges.
    #[serde(skip)]
    pub history: Option<HeatHistory>,
}

impl HeatResult {
    /// The temperatures at the end of the step.
    pub fn temperature(&self) -> &[f64] {
        self.frames.last().map(Vec::as_slice).unwrap_or_default()
    }

    /// Nodal heat flux in `frame`, in the order of [`Self::nodes`].
    ///
    /// The model must be unchanged since the solve. Earlier frames recover −k∇T from
    /// their temperatures with the same extrapolation and averaging as the final frame;
    /// the final frame borrows the stored flux. No additional frame history is kept.
    pub fn flux_at(&self, model: &Model, frame: usize) -> Result<Cow<'_, [[f64; 3]]>> {
        let t = self.frames.get(frame).ok_or_else(|| Error::Invalid(format!("step `{}` has no frame {frame}", self.step)))?;
        if frame + 1 == self.frames.len() {
            return Ok(Cow::Borrowed(&self.flux));
        }
        if t.len() != self.nodes.len() || t.iter().any(|v| !v.is_finite()) {
            return Err(Error::Invalid(format!("step `{}` frame {frame} has invalid temperatures", self.step)));
        }
        let mut mesh = HeatMesh::new(model, &model.resolve()?, self.nodes.len())?;
        if mesh.labels != self.nodes {
            return Err(Error::Invalid(format!("step `{}` temperatures do not match the conducting mesh", self.step)));
        }
        // The conductivity of the frame's own temperatures, where the material follows a table.
        mesh.update(t);
        Ok(Cow::Owned(fluxes(&mesh, t)?.0))
    }
}

/// Solar irradiance is prescribed on the face plane. Keep sparse nodal areas, not
/// one full vector per load. Integrate the illuminated part of each increment exactly.
struct Sun<'a> {
    profile: &'a SolarProfile,
    weights: Vec<(usize, f64)>,
}

impl Sun<'_> {
    fn add(&self, rhs: &mut [f64], flux: f64) {
        for &(i, w) in &self.weights {
            if let Some(v) = rhs.get_mut(i) {
                *v += w * flux;
            }
        }
    }
}

struct HeatSystem<'a> {
    k: Csr,
    c: Option<Csr>,
    f: Vec<f64>,
    exchange: Vec<ExchangeFace<'a>>,
    sun: Vec<Sun<'a>>,
    /// The heat supplied by the loads following each amplitude (by amplitude name), apart from
    /// `f`: it acts times a(t).
    scaled: std::collections::BTreeMap<String, Vec<f64>>,
}

/// Nonlinear ambient exchange. Radiation has εσ > 0, variable convection a film law.
struct ExchangeFace<'a> {
    label: u32,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    film: Option<&'a FilmLaw>,
    es: f64,
    ambient: f64,
    area: f64,
}

fn exchange_faces<'a>(model: &Model, resolved: &Resolved, mesh: &HeatMesh, name: &str, load: &'a Load) -> Result<Vec<ExchangeFace<'a>>> {
    let (film, es, ambient) = match load {
        Load::Radiation { emissivity, ambient, .. } => (None, emissivity * STEFAN_BOLTZMANN, *ambient),
        Load::Convection { law, sink, .. } => (Some(law), 0., *sink),
        _ => return Ok(Vec::new()),
    };
    load_faces(model, resolved, mesh, name, load)?
        .into_iter()
        .map(|(label, nodes, xyz)| {
            let area = face_weights(&xyz).map_err(|e| Error::element(label, e))?.iter().sum();
            Ok(ExchangeFace { label, nodes, xyz, film, es, ambient, area })
        })
        .collect()
}

/// Nodal losses at one endpoint. With a tangent, add s J(T) to M and return J(T) T.
fn exchange(
    faces: &[ExchangeFace<'_>],
    layout: &DofLayout,
    t: &[f64],
    time: f64,
    mut tangent: Option<(&mut Csr, f64)>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut loss = vec![0.0; t.len()];
    let mut jt = vec![0.0; if tangent.is_some() { t.len() } else { 0 }];
    for face in faces {
        let te: Vec<f64> = face.nodes.iter().map(|n| t.get(*n).copied().unwrap_or(0.0)).collect();
        let (l, mut m) = match face.film {
            Some(law) => face_exchange(&face.xyz, &te, |temp| law.loss(None, temp, face.ambient, time)),
            None => face_radiation(&face.xyz, &te, face.es, face.ambient),
        }
        .map_err(|e| Error::element(face.label, e))?;
        let mt = m.mul_vec(&te);
        for (k, n) in face.nodes.iter().enumerate() {
            if let Some(x) = loss.get_mut(*n) {
                *x += l.get(k).copied().unwrap_or(0.0);
            }
            if let Some(x) = jt.get_mut(*n) {
                *x += mt.get(k).copied().unwrap_or(0.0);
            }
        }
        if let Some((matrix, scale)) = tangent.as_mut() {
            m.data.iter_mut().for_each(|v| *v *= *scale);
            add_block(matrix, layout, &face.nodes, DofSet::TEMPERATURE, &m.data)?;
        }
    }
    Ok((loss, jt))
}

fn assemble<'a>(model: &'a Model, resolved: &Resolved, mesh: &HeatMesh, graph: &NodeGraph, step: &Step, transient: bool) -> Result<HeatSystem<'a>> {
    let layout = &mesh.layout;
    let mut k = graph.zero_matrix(layout);
    let mut c = transient.then(|| graph.zero_matrix(layout));
    let mut scatter = Scatter::new(layout.slots());
    for round in fieldcraft_parallel::blocks(mesh.elements.len(), crate::analysis::ROUND) {
        let elements = mesh.elements.get(round).unwrap_or_default();
        let computed: Vec<_> = fieldcraft_parallel::map_grained(elements.len(), crate::analysis::GRAIN, |i| -> Result<_> {
            let e = elements.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let kernel = e.kernel()?;
            let at = |err| Error::element(e.label, err);
            let cond = kernel.conductivity(e.conductivity).map_err(at)?.data;
            let cap = if transient {
                let rho_c =
                    e.capacity.ok_or_else(|| Error::Invalid(format!("element {}: its material needs a density and a specific heat", e.label)))?;
                Some(kernel.capacity(rho_c).map_err(at)?.data)
            } else {
                None
            };
            Ok((cond, cap))
        })
        .into_iter()
        .collect::<Result<_>>()?;
        let k_entries: Vec<ElementMatrix<'_>> = elements
            .iter()
            .zip(&computed)
            .map(|(e, (cond, _))| ElementMatrix::Block { nodes: &e.nodes, kinds: DofSet::TEMPERATURE, data: cond })
            .collect();
        scatter.add(&mut k, layout, &k_entries)?;
        if let Some(c) = c.as_mut() {
            let c_entries: Vec<ElementMatrix<'_>> = elements
                .iter()
                .zip(&computed)
                .filter_map(|(e, (_, cap))| {
                    let data = cap.as_deref()?;
                    Some(ElementMatrix::Block { nodes: &e.nodes, kinds: DofSet::TEMPERATURE, data })
                })
                .collect();
            scatter.add(c, layout, &c_entries)?;
        }
    }
    let mut f = vec![0.0; layout.dofs()];
    let mut scaled: std::collections::BTreeMap<String, Vec<f64>> = std::collections::BTreeMap::new();
    let mut exchange = Vec::new();
    let mut sun = Vec::new();
    let add = |f: &mut [f64], nodes: &[usize], v: &[f64]| {
        for (n, x) in nodes.iter().zip(v) {
            if let Some(y) = f.get_mut(*n) {
                *y += x;
            }
        }
    };
    for name in &step.loads {
        let load = model.load(name).ok_or_else(|| Error::Invalid(format!("load `{name}` is missing")))?;
        if load.needs_heat_time() && !transient {
            return Err(Error::Invalid(format!("load `{name}` needs a transient heat transfer step")));
        }
        let faces = || load_faces(model, resolved, mesh, name, load);
        // Where the load's heat goes: `f`, or its amplitude's own vector.
        let supplied: &mut Vec<f64> = match model.load_amplitude(name) {
            Some(a) if load.is_thermal() => scaled.entry(a.to_string()).or_insert_with(|| vec![0.0; layout.dofs()]),
            _ => &mut f,
        };
        match load {
            Load::SurfaceFlux { flux, .. } => {
                for (label, idx, xyz) in faces()? {
                    let w = face_weights(&xyz).map_err(|e| Error::element(label, e))?;
                    add(supplied.as_mut_slice(), &idx, &w.iter().map(|w| w * flux).collect::<Vec<_>>());
                }
            }
            Load::SolarFlux { absorptivity, profile, .. } => {
                let mut source = Sun { profile, weights: Vec::new() };
                for (label, idx, xyz) in faces()? {
                    let weights = face_weights(&xyz).map_err(|e| Error::element(label, e))?;
                    source.weights.extend(idx.into_iter().zip(weights.into_iter().map(|w| w * absorptivity)));
                }
                if let SolarProfile::Constant { flux } = profile {
                    source.add(supplied, *flux);
                } else {
                    sun.push(source);
                }
            }
            Load::Convection { film: Some(film), sink, .. } => {
                for (label, idx, xyz) in faces()? {
                    let at = |e| Error::element(label, e);
                    add_block(&mut k, layout, &idx, DofSet::TEMPERATURE, &face_film(&xyz, *film).map_err(at)?.data)?;
                    let w = face_weights(&xyz).map_err(at)?;
                    add(supplied.as_mut_slice(), &idx, &w.iter().map(|w| w * film * sink).collect::<Vec<_>>());
                }
            }
            Load::Convection { .. } | Load::Radiation { .. } => exchange.extend(exchange_faces(model, resolved, mesh, name, load)?),
            Load::HeatSource { set, power } => {
                for label in resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default() {
                    let e = mesh.element(*label).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {label} is not a solid element")))?;
                    let q = e.kernel()?.source(*power).map_err(|err| Error::element(e.label, err))?;
                    add(supplied.as_mut_slice(), &e.nodes, &q);
                }
            }
            // Mechanical loads and temperature fields do not act on heat conduction.
            _ => {}
        }
    }
    for block in mesh.interfaces.iter().flat_map(|i| &i.blocks) {
        add_block(&mut k, layout, &block.nodes, DofSet::TEMPERATURE, &block.matrix)?;
    }
    Ok(HeatSystem { k, c, f, exchange, sun, scaled })
}

/// The element faces of heat load `name`'s set: each face's element, node indices and
/// coordinates.
fn load_faces(model: &Model, resolved: &Resolved, mesh: &HeatMesh, name: &str, load: &Load) -> Result<Vec<(u32, Vec<usize>, Vec<[f64; 3]>)>> {
    let set = load.set().unwrap_or_default();
    resolved
        .sets
        .get(set)
        .map(|s| s.faces.as_slice())
        .unwrap_or_default()
        .iter()
        .map(|fc| {
            let labels =
                model.face_nodes(*fc).ok_or_else(|| Error::Invalid(format!("load `{name}`: element {} face {} is missing", fc.element, fc.face)))?;
            let idx: Vec<usize> = labels.iter().map(|l| mesh.node_of(&format!("load `{name}`"), *l)).collect::<Result<_>>()?;
            let xyz = idx.iter().filter_map(|i| mesh.xyz.get(*i).copied()).collect();
            Ok((fc.element, idx, xyz))
        })
        .collect()
}

/// The heat each of the step's heat loads carries into the body at temperatures `t`: a flux
/// ∫q dA, a source ∫Q dV, a convection h ∫(T∞ − T) dA, a radiation ε σ ∫(T_amb⁴ − T⁴) dA
/// (negative where it carries heat away).
fn load_flows(model: &Model, resolved: &Resolved, mesh: &HeatMesh, step: &Step, t: &[f64], time: f64) -> Result<Vec<LoadFlow>> {
    let mut out = Vec::new();
    for name in &step.loads {
        let Some(load) = model.load(name).filter(|l| l.is_thermal()) else { continue };
        let mut heat = 0.0;
        match load {
            Load::SurfaceFlux { flux, .. } => {
                for (label, _, xyz) in load_faces(model, resolved, mesh, name, load)? {
                    heat += flux * face_weights(&xyz).map_err(|e| Error::element(label, e))?.iter().sum::<f64>();
                }
            }
            // h Σ w_j (T∞ − T_j): the film matrix's columns sum to h w_j (Σ N = 1).
            Load::Convection { film: Some(film), sink, .. } => {
                for (label, idx, xyz) in load_faces(model, resolved, mesh, name, load)? {
                    let w = face_weights(&xyz).map_err(|e| Error::element(label, e))?;
                    heat += film * w.iter().zip(&idx).map(|(w, i)| w * (sink - t.get(*i).copied().unwrap_or(*sink))).sum::<f64>();
                }
            }
            Load::SolarFlux { absorptivity, profile, .. } => {
                let flux = absorptivity * profile.value(time);
                for (label, _, xyz) in load_faces(model, resolved, mesh, name, load)? {
                    heat += flux * face_weights(&xyz).map_err(|e| Error::element(label, e))?.iter().sum::<f64>();
                }
            }
            Load::Convection { .. } | Load::Radiation { .. } => {
                let faces = exchange_faces(model, resolved, mesh, name, load)?;
                heat -= exchange(&faces, &mesh.layout, t, time, None)?.0.iter().sum::<f64>();
            }
            Load::HeatSource { set, power } => {
                for label in resolved.sets.get(set).map(|s| s.elements.as_slice()).unwrap_or_default() {
                    if let Some(e) = mesh.element(*label) {
                        heat += e.kernel()?.source(*power).map_err(|err| Error::element(e.label, err))?.iter().sum::<f64>();
                    }
                }
            }
            _ => continue,
        }
        if let Some(a) = model.load_amplitude(name).and_then(|n| model.amplitude(n)) {
            heat *= a.value(time);
        }
        out.push(LoadFlow { name: name.clone(), kind: load.kind().to_string(), heat });
    }
    for enc in &mesh.enclosures {
        if let Some(flow) = enc.opening_flow(t, time)? {
            out.push(flow)
        }
    }
    Ok(out)
}

/// The prescribed temperature of every node (`None` = free) under the step's boundary
/// conditions.
fn prescribed(model: &Model, resolved: &Resolved, mesh: &HeatMesh, step: &Step) -> Result<Vec<Option<f64>>> {
    let mut out = vec![None; mesh.layout.dofs()];
    for name in &step.boundary_conditions {
        let bc = model.boundary_condition(name).ok_or_else(|| Error::Invalid(format!("boundary condition `{name}` is missing")))?;
        let Some(v) = bc.value(TEMPERATURE_DOF) else { continue };
        for &label in resolved.target_nodes(bc.target()) {
            let Some(n) = mesh.layout.node(label) else { continue };
            hold(out.get_mut(n), v, |old| format!("node {label} is held at both {old} and {v} (boundary condition `{name}` and another)"))?;
        }
    }
    Ok(out)
}

/// The prescribed temperatures that follow an amplitude: (node index, amplitude, value). A node
/// one of them holds is held by that condition alone.
fn prescribed_amplitudes<'m>(
    model: &'m Model,
    resolved: &Resolved,
    mesh: &HeatMesh,
    step: &Step,
) -> Result<Vec<(usize, &'m fieldcraft_model::Amplitude, f64)>> {
    let mut out = Vec::new();
    let mut holders = vec![0u8; mesh.layout.dofs()];
    for name in &step.boundary_conditions {
        let Some(bc) = model.boundary_condition(name) else { continue };
        let Some(v) = bc.value(TEMPERATURE_DOF) else { continue };
        let amplitude = model.amplitude_of_boundary_condition(name);
        for &label in resolved.target_nodes(bc.target()) {
            let Some(n) = mesh.layout.node(label) else { continue };
            if let Some(h) = holders.get_mut(n) {
                *h = h.saturating_add(1);
            }
            if let Some(a) = amplitude {
                out.push((n, a, v));
            }
        }
    }
    if let Some((n, ..)) = out.iter().find(|(n, ..)| holders.get(*n).is_some_and(|h| *h > 1)) {
        let label = mesh.labels.get(*n).copied().unwrap_or_default();
        return Err(Error::Invalid(format!("node {label} is held by two temperature boundary conditions, one of them following an amplitude")));
    }
    Ok(out)
}

fn factor(a: &Csr, limits: &Limits, mesh: &HeatMesh, eqs: &Reduction) -> Result<Factor> {
    Factor::new(&UpperColumns::from_symmetric(a), limits.max_factor_entries).map_err(|e| match e {
        FactorError::TooLarge { entries, limit } => Error::factor_limit(entries, limit),
        FactorError::OutOfMemory { entries } => Error::Limit(format!("not enough memory for the factorization ({entries} entries)")),
        FactorError::Internal(what) => Error::Internal(what),
        FactorError::Cancelled => Error::Model(fieldcraft_model::Error::Cancelled),
        FactorError::NotPositiveDefinite { column } | FactorError::Singular { column } => {
            let node = eqs.eq_dof.get(column).and_then(|d| mesh.layout.locate(*d)).map(|(slot, _)| slot);
            let label = node.and_then(|n| mesh.labels.get(n)).copied().unwrap_or(0);
            Error::Singular(format!(
                "the temperature is undetermined at node {label}: no temperature boundary condition, convection or radiation reaches its part of the model"
            ))
        }
    })
}

/// y = A x.
fn mul(a: &Csr, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; a.n];
    a.mul(x, &mut y);
    y
}

/// The beginning of the last increment may be absent from the saved frames.
struct IncrementStart {
    /// K T_n + r_n − f_n, at the same conductivity as the final solve.
    residual: Vec<f64>,
    supplied: f64,
    /// Difference between the integrated sunlight and θ-weighted instantaneous readings.
    solar_correction: f64,
    theta: f64,
    dt: f64,
}

/// The temperature history of a heat transfer or coupled step and what produced it.
struct Solution {
    mesh: HeatMesh,
    eqs: Reduction,
    k: Csr,
    c: Option<Csr>,
    f: Vec<f64>,
    times: Vec<f64>,
    frames: Vec<Vec<f64>>,
    /// Ṫ over the last increment (zero when steady).
    rate: Vec<f64>,
    /// Nodal losses to the ambient and across nonlinear internal interfaces.
    nonlinear_loss: Vec<f64>,
    start: Option<IncrementStart>,
    factor_entries: usize,
    warnings: Vec<String>,
    ranges: Vec<TableRange>,
    history: Option<HeatHistory>,
}

impl Solution {
    fn temperature(&self) -> &[f64] {
        self.frames.last().map(Vec::as_slice).unwrap_or_default()
    }
}

/// The faces of set `set` for tie `owner`, refused unless they are faces of conducting solid
/// elements (linear or quadratic: tri3, quad4, tri6, quad8).
fn tie_faces(model: &Model, resolved: &Resolved, mesh: &HeatMesh, owner: &str, set: &str) -> Result<Vec<TieFace>> {
    let list = resolved.sets.get(set).map(|s| s.faces.as_slice()).unwrap_or_default();
    solid_faces(model, mesh, owner, list)
}

fn solid_faces(model: &Model, mesh: &HeatMesh, owner: &str, list: &[fieldcraft_model::ElementFace]) -> Result<Vec<TieFace>> {
    list.iter()
        .map(|fc| {
            let at = |what: String| Error::Invalid(format!("{owner}: element {} face {}: {what}", fc.element, fc.face));
            let labels = model.face_nodes(*fc).ok_or_else(|| at("no such face".into()))?;
            let el = mesh.element(fc.element).ok_or_else(|| at("the element is not a solid element of the analysis".into()))?;
            if !(matches!(labels.len(), 3 | 4 | 6 | 8) && el.kind.dimension() == 3) {
                return Err(Error::NotSupported(format!(
                    "{owner} on the faces of {} elements (element {}) in heat transfer; it takes the faces of tet4, tet10, wedge6, hex8 and hex20 elements",
                    el.kind.name(),
                    fc.element
                )));
            }
            let nodes: Vec<usize> = labels.iter().map(|l| mesh.node_of(owner, *l)).collect::<Result<_>>()?;
            let x: Vec<[f64; 3]> = nodes.iter().filter_map(|n| mesh.xyz.get(*n).copied()).collect();
            let thickness = thickness(el.kind, &el.xyz, &x, face_area_vector(&x).map_or(0.0, norm));
            if !(thickness > 0.0 && thickness.is_finite()) {
                return Err(at("the face has no size".into()));
            }
            Ok(TieFace { nodes, thickness })
        })
        .collect()
}

/// The temperature constraint rows of the model's ties: each secondary node's temperature
/// follows the main nodes' with the displacement tie's mortar weights ([`crate::tie`]).
fn tie_rows<'m>(model: &'m Model, resolved: &Resolved, mesh: &HeatMesh, warnings: &mut Vec<String>) -> Result<Vec<Row<'m>>> {
    if model.ties().is_empty() {
        return Ok(Vec::new());
    }
    let nodes = TieNodes { xyz: &mesh.xyz, labels: &mesh.labels, faces: |owner: &str, set: &str| tie_faces(model, resolved, mesh, owner, set) };
    let dof = |slot: usize, kind: DofKind| mesh.layout.dof(slot, kind).ok_or_else(|| Error::Internal("node temperature".into()));
    rows_of(model, &nodes, &[DofKind::T], dof, warnings)
}

/// Solve the step's temperatures (steady unless the step is transient).
///
/// The prescribed temperatures and the ties are eliminated by transformation
/// ([`crate::constraints::Reduction`]): T = T_f q + T_p T̄ (T̄ the prescribed values), with the free temperatures q numbered
/// by nested dissection. Without ties it is the plain elimination of the prescribed values.
fn run(model: &Model, resolved: &Resolved, step: &Step, limits: &Limits) -> Result<Solution> {
    let transient = match step.procedure {
        Procedure::HeatTransfer { transient } => transient,
        _ => None,
    };
    let mut mesh = HeatMesh::new(model, resolved, limits.max_dofs)?;
    mesh.interfaces = interface::build(model, resolved, &mesh, limits)?;
    mesh.enclosures = enclosure::build(model, resolved, &mesh, step, limits)?;
    let solids = mesh.elements.iter().map(|e| e.nodes.as_slice());
    let graph = if mesh.interfaces.is_empty() {
        NodeGraph::new(mesh.labels.len(), solids)
    } else {
        // Include only local overlaps, before ordering, reduction and CSR allocation.
        let blocks = mesh.interfaces.iter().flat_map(|i| &i.blocks).map(|b| b.nodes.as_slice());
        let pattern: Vec<_> = solids.chain(blocks).collect();
        NodeGraph::bounded(mesh.labels.len(), &pattern, limits.max_factor_entries)
            .map_err(|n| Error::Limit(format!("thermal graph needs at least {n} entries")))?
    };
    let mut warnings = Vec::new();
    let rows = tie_rows(model, resolved, &mesh, &mut warnings)?;
    let fixed = prescribed(model, resolved, &mesh, step)?;
    let followed = prescribed_amplitudes(model, resolved, &mesh, step)?;
    // The prescribed values, rescaled at every increment when some follow an amplitude.
    let mut values: Vec<f64> = if followed.is_empty() { Vec::new() } else { fixed.iter().map(|v| v.unwrap_or(0.0)).collect() };
    let prescribed_any = fixed.iter().any(Option::is_some);
    let held = fixed.iter().flatten().fold(0.0_f64, |m, v| m.max(*v));
    let budget = Budget { max_bytes: limits.max_factor_entries.saturating_mul(8), pattern_entries: graph.entries(&mesh.layout), matrices: 1 };
    let eqs = Reduction::ordered(&mesh.layout, std::iter::empty(), &graph, &mesh.xyz, &rows, |_| Ok(fixed), budget)?;
    if eqs.neq() == 0 {
        return Err(Error::Invalid("every temperature is prescribed; there is nothing to solve".into()));
    }
    // A transient step's properties start at the initial temperature, a steady one's at the
    // constants.
    let taken = transient.filter(|_| !mesh.variables.is_empty()).map(|tr| vec![tr.initial_temperature; mesh.labels.len()]);
    if let Some(t) = &taken {
        mesh.update(t);
    }
    let HeatSystem { k, c, f, exchange: boundary, sun, scaled: supplied } = assemble(model, resolved, &mesh, &graph, step, transient.is_some())?;
    if (transient.is_none() || c.is_none())
        && !mesh.enclosures.is_empty()
        && !mesh.enclosures.iter().any(|e| e.reservoir().is_some())
        && !prescribed_any
        && boundary.is_empty()
        && !step.loads.iter().any(|name| matches!(model.load(name), Some(Load::Convection { .. })))
    {
        return Err(Error::Invalid("closed steady enclosure needs an external heat sink or prescribed temperature".into()));
    }
    if (transient.is_none() || c.is_none()) && !(supplied.is_empty() && followed.is_empty()) {
        return Err(Error::Invalid(
            "heat loads or temperatures that follow an amplitude need a transient heat transfer step: a steady one has no time".into(),
        ));
    }
    // The heat each amplitude scales, with the amplitude.
    let supplied: Vec<(&fieldcraft_model::Amplitude, Vec<f64>)> =
        supplied.into_iter().filter_map(|(a, g)| model.amplitude(&a).map(|a| (a, g))).collect();
    let n = mesh.labels.len();
    let mut p = Problem { model, resolved, step, limits, graph, mesh, eqs, boundary, time: 0., k, c, f, taken, factored: None, entries: 0 };
    let mut history = None;
    let mut start = None;
    let (times, frames, rate, nonlinear_loss) = match transient.filter(|_| p.c.is_some()) {
        Some(tr) => {
            let steps = tr.increments();
            let dt = tr.end_time / steps as f64;
            let every = (steps.saturating_mul(n) / MAX_TEMPERATURE_VALUES.max(1)).saturating_add(1);
            let mut t = vec![tr.initial_temperature; n];
            let mut nonlinear_loss = exchange(&p.boundary, &p.mesh.layout, &t, 0., None)?.0;
            for enc in &p.mesh.enclosures {
                enc.exchange(&t, 0., interface::Assembly { loss: &mut nonlinear_loss, tangent: None })?;
            }
            for gap in p.mesh.interfaces.iter().filter(|g| g.nonlinear()) {
                gap.exchange(&t, Some(interface::Assembly { loss: &mut nonlinear_loss, tangent: None }))?;
            }
            let mut previous = t.clone();
            let (mut frames, mut times) = (vec![t.clone()], vec![0.0]);
            let mut record = HistoryRecord::new(model, resolved, &p.mesh, step, tr.initial_temperature);
            if tr.theta < 1.0 {
                record.exchanges(0.0, &p.mesh);
            }
            // A = C + θΔt K and B = C − (1 − θ)Δt K, built once when nothing makes them follow
            // the temperature.
            let scaled = |p: &Problem| -> Result<(Csr, Csr)> {
                let c = p.c.as_ref().ok_or_else(|| Error::Internal("transient heat capacity".into()))?;
                Ok((c.add_scaled(tr.theta * dt, &p.k)?, c.add_scaled(-(1.0 - tr.theta) * dt, &p.k)?))
            };
            let fixed = if p.mesh.variables.is_empty() && p.boundary.is_empty() { Some(scaled(&p)?) } else { None };
            fieldcraft_model::progress::stage("Time increment", Some(steps as f64), "");
            for i in 1..=steps {
                fieldcraft_model::progress::count((i - 1) as f64);
                // The amplitudes over the increment: the prescribed values at its end, the heat
                // supplied weighted θ a(tₙ₊₁) + (1 − θ) a(tₙ).
                let (t_start, t_end) = ((i - 1) as f64 * dt, if i == steps { tr.end_time } else { i as f64 * dt });
                p.time = t_end;
                let solar: Vec<_> = sun.iter().map(|source| source.profile.mean(t_start, t_end)).collect();
                if !followed.is_empty() {
                    for &(d, a, v) in &followed {
                        if let Some(x) = values.get_mut(d) {
                            *x = v * a.value(t_end);
                        }
                    }
                    p.eqs.set_values(&values).map_err(|e| match e {
                        Error::Invalid(what) => Error::Invalid(format!("increment {i}, time {t_end}: {what}")),
                        e => e,
                    })?;
                }
                let weights: Vec<f64> = supplied.iter().map(|(a, _)| tr.theta * a.value(t_end) + (1.0 - tr.theta) * a.value(t_start)).collect();
                // (C + θΔt K) Tₙ₊₁ = (C − (1 − θ)Δt K) Tₙ + Δt f, the prescribed values held from the
                // first increment on (their part moves to the right-hand side), the radiation
                // weighted alike, θ r(Tₙ₊₁) + (1 − θ) r(Tₙ). C and K are those of the properties
                // last taken (fully implicit in the properties).
                let system = |p: &Problem| {
                    let (a, mut rhs) = match &fixed {
                        Some((a, b)) => (Cow::Borrowed(a), mul(b, &t)),
                        None => {
                            let (a, b) = scaled(p)?;
                            (Cow::Owned(a), mul(&b, &t))
                        }
                    };
                    for ((r, fj), lost) in rhs.iter_mut().zip(&p.f).zip(&nonlinear_loss) {
                        *r += dt * fj - (1.0 - tr.theta) * dt * lost;
                    }
                    for ((_, g), w) in supplied.iter().zip(&weights) {
                        for (r, x) in rhs.iter_mut().zip(g) {
                            *r += dt * w * x;
                        }
                    }
                    for (source, mean) in sun.iter().zip(&solar) {
                        source.add(&mut rhs, dt * mean);
                    }
                    Ok::<_, Error>((a, rhs))
                };
                let (next, lost) = p.settle(t.clone(), tr.theta * dt, system).map_err(|e| at_increment(e, i))?;
                if i == steps {
                    // Frame thinning may omit T_n. Form the old endpoint here, with
                    // the very same K as in the final, converged θ equation.
                    let mut old = mul(&p.k, &t);
                    for ((x, r), f) in old.iter_mut().zip(&nonlinear_loss).zip(&p.f) {
                        *x += r - f;
                    }
                    for (a, g) in &supplied {
                        let w = a.value(t_start);
                        for (x, y) in old.iter_mut().zip(g) {
                            *x -= w * y;
                        }
                    }
                    let supplied =
                        if tr.theta == 1.0 { 0.0 } else { load_flows(model, resolved, &p.mesh, step, &t, t_start)?.iter().map(|l| l.heat).sum() };
                    // Both endpoint residuals carry the same integrated irradiance.
                    // Per-load output remains the instantaneous value at the final time.
                    let mut solar_correction = 0.;
                    for (source, &mean) in sun.iter().zip(&solar) {
                        source.add(&mut old, -mean);
                        source.add(&mut p.f, mean);
                        let endpoints = tr.theta * source.profile.value(t_end) + (1. - tr.theta) * source.profile.value(t_start);
                        solar_correction += (mean - endpoints) * source.weights.iter().map(|(_, w)| w).sum::<f64>();
                    }
                    start = Some(IncrementStart { residual: old, supplied, solar_correction, theta: tr.theta, dt });
                }
                nonlinear_loss = lost;
                previous = std::mem::replace(&mut t, next);
                let kept = i % every == 0 || i == steps;
                // A solar pulse can fall entirely between the two endpoints.
                record.heated |= solar.iter().zip(&sun).any(|(&mean, source)| mean > 0. && source.weights.iter().any(|&(_, w)| w > 0.));
                record.conditions(t_end, &p.mesh);
                record.state(&t, t_end, i, kept.then_some(frames.len()));
                if kept {
                    frames.push(t.clone());
                    times.push(if i == steps { tr.end_time } else { i as f64 * dt });
                }
            }
            history = Some(record.finish(&p.mesh.labels));
            // The instantaneous heat supplied at the end of the step.
            for (a, g) in &supplied {
                let w = a.value(tr.end_time);
                for (x, y) in p.f.iter_mut().zip(g) {
                    *x += w * y;
                }
            }
            let rate = t.iter().zip(&previous).map(|(a, b)| (a - b) / dt).collect();
            (times, frames, rate, nonlinear_loss)
        }
        None => {
            let gap_es: f64 = p
                .mesh
                .interfaces
                .iter()
                .map(interface::Interface::radiation_area)
                .chain(p.mesh.enclosures.iter().map(enclosure::BoxExchange::radiation_area))
                .sum();
            let start = if gap_es > 0. {
                // A radiation-only gap has zero conductance at 0 K. Seed it from
                // the reservoirs and the black-body balance of incoming power.
                let sink = step
                    .loads
                    .iter()
                    .filter_map(|n| match model.load(n) {
                        Some(Load::Convection { sink, .. }) => Some(*sink),
                        _ => None,
                    })
                    .chain(p.mesh.enclosures.iter().filter_map(enclosure::BoxExchange::reservoir))
                    .fold(held, f64::max);
                let supplied = p.f.iter().sum::<f64>().max(0.);
                let guess = steady_start(&p.boundary, &p.f, sink).max(libm::pow(supplied / gap_es, 0.25));
                vec![guess; n]
            } else if p.boundary.iter().all(|face| face.film.is_some()) {
                let seed = if p.boundary.is_empty() { 0. } else { p.boundary.iter().map(|f| f.ambient).fold(held, f64::max) };
                vec![seed; n]
            } else {
                let start = steady_start(&p.boundary, &p.f, p.boundary.iter().filter(|f| f.film.is_some()).map(|f| f.ambient).fold(held, f64::max));
                if start <= 0.0 {
                    return Err(Error::Invalid(
                        "the radiation's surroundings are at 0 K and nothing supplies heat or holds a temperature: the steady temperature is 0 K everywhere, where the radiation fixes nothing; add heat, hold a temperature or raise the ambient".into(),
                    ));
                }
                vec![start; n]
            };
            let (t, nonlinear_loss) = p.settle(start, 1.0, |p: &Problem| Ok((Cow::Owned(p.k.clone()), p.f.clone())))?;
            (vec![0.0], vec![t], vec![0.0; n], nonlinear_loss)
        }
    };
    let ranges = p.mesh.ranges(&frames, transient.is_some());
    let Problem { mesh, eqs, k, c, f, entries: factor_entries, .. } = p;
    Ok(Solution { mesh, eqs, k, c, f, times, frames, rate, nonlinear_loss, start, factor_entries, warnings, ranges, history })
}

/// The increment an error of a transient step happened in, when it is a radiation solve that
/// did not converge.
fn at_increment(e: Error, i: usize) -> Error {
    match e {
        Error::NotConverged(what) => Error::NotConverged(format!("increment {i}: {what}")),
        e => e,
    }
}

/// Where a steady radiation solve starts: the uniform temperature at which the faces radiate
/// the heat supplied, (Σf / Σ ε σ A + mean T_amb⁴)^¼, or the highest prescribed temperature
/// when that is higher.
fn steady_start(faces: &[ExchangeFace<'_>], f: &[f64], held: f64) -> f64 {
    let es_area: f64 = faces.iter().map(|face| face.es * face.area).sum();
    let ambient4: f64 = faces.iter().map(|face| face.es * face.area * face.ambient.powi(4)).sum();
    let supplied = f.iter().sum::<f64>().max(0.0);
    let lumped = if es_area > 0.0 { libm::pow((supplied + ambient4) / es_area, 0.25) } else { 0.0 };
    if lumped.is_finite() { lumped.max(held) } else { held }
}

/// The heat problem of one step as it is iterated: the mesh with its properties as last taken,
/// the matrices assembled from them, and the radiating faces.
struct Problem<'a> {
    model: &'a Model,
    resolved: &'a Resolved,
    step: &'a Step,
    limits: &'a Limits,
    graph: NodeGraph,
    mesh: HeatMesh,
    eqs: Reduction,
    boundary: Vec<ExchangeFace<'a>>,
    time: f64,
    k: Csr,
    c: Option<Csr>,
    f: Vec<f64>,
    /// The temperatures the temperature-dependent properties were last taken at (`None`: the
    /// constants).
    taken: Option<Vec<f64>>,
    /// The factor of the last linear system, kept while its matrix stays the same.
    factored: Option<Factor>,
    /// The size of the last factor.
    entries: usize,
}

impl Problem<'_> {
    /// Most solves of one [`Problem::settle`]: Newton's with radiation, Picard's without.
    fn cap(&self) -> usize {
        if !self.boundary.is_empty() {
            MAX_RADIATION_ITERATIONS.min(self.limits.max_newton_iterations)
        } else if !self.mesh.enclosures.is_empty() || self.mesh.interfaces.iter().any(interface::Interface::nonlinear) {
            MAX_PICARD_ITERATIONS.min(self.limits.max_newton_iterations)
        } else {
            MAX_PICARD_ITERATIONS
        }
    }

    /// Reduce, factor and solve M T = rhs (the prescribed values applied), the temperatures
    /// checked finite.
    fn solve(&mut self, m: &Csr, rhs: &[f64], keep: bool) -> Result<Vec<f64>> {
        let chol = match self.factored.take() {
            Some(chol) => chol,
            None => {
                let [reduced] = self.eqs.reduce([m])?;
                factor(&reduced, self.limits, &self.mesh, &self.eqs)?
            }
        };
        let mut q = self.eqs.rhs(rhs, m);
        chol.solve(&mut q)?;
        self.entries = chol.entries();
        if keep {
            self.factored = Some(chol);
        }
        let t = self.eqs.expand(&q, true);
        if t.iter().any(|x| !x.is_finite()) {
            return Err(Error::Singular("the temperatures are not finite; the model is ill-conditioned".into()));
        }
        Ok(t)
    }

    /// Solve A(T) T + s r(T) = g(T) from `start`, `system` giving A and g of the properties last
    /// taken, r the radiation. Both nonlinearities share one loop: each iteration takes the
    /// temperature-dependent properties at the last temperatures (unless they settled there), and
    /// Newton's method linearizes the radiation there, (A + s J(Tᵏ)) Tᵏ⁺¹ = g − s (r(Tᵏ) − J(Tᵏ) Tᵏ),
    /// until every free equation's residual g − A T − s r(T) is at most [`RADIATION_TOLERANCE`] of
    /// the largest net heat flow at a node, |g| + |A T| + s |r|, plus its own round-off,
    /// [`ROUND_OFF`] (|g| + |A| |T| + s |r|), and the last solve moved no temperature by more
    /// than [`PICARD_TOLERANCE`] from those its properties were taken at. At most
    /// [`Problem::cap`] solves. Returns T and r(T) only after both criteria are met.
    fn settle<'f>(&mut self, start: Vec<f64>, s: f64, system: impl Fn(&Problem) -> Result<(Cow<'f, Csr>, Vec<f64>)>) -> Result<(Vec<f64>, Vec<f64>)> {
        let gaps = !self.mesh.enclosures.is_empty() || self.mesh.interfaces.iter().any(interface::Interface::nonlinear);
        let nonlinear_faces = !self.boundary.is_empty() || gaps;
        let variable = !self.mesh.variables.is_empty();
        let cap = self.cap();
        let mut t = start;
        let (mut a, mut g) = system(self)?;
        let mut lost = vec![0.0; t.len()];
        let (mut solved, mut steady, mut balanced) = (false, !variable, !nonlinear_faces);
        let (mut residual, mut flows) = (f64::INFINITY, 0.0);
        for k in 0..=cap {
            fieldcraft_model::progress::check()?;
            if variable && solved {
                steady = self.taken.as_ref().is_some_and(|p| settled(p, &t));
                // (Not at the last check: nothing would solve with them.)
                if !steady && k < cap {
                    self.mesh.update(&t);
                    let HeatSystem { k, c, f, .. } = assemble(self.model, self.resolved, &self.mesh, &self.graph, self.step, self.c.is_some())?;
                    (self.k, self.c, self.f, self.taken, self.factored) = (k, c, f, Some(t.clone()), None);
                    (a, g) = system(self)?;
                }
            }
            if !nonlinear_faces {
                if solved && steady {
                    return Ok((t, lost));
                }
                if k == cap {
                    break;
                }
                t = self.solve(&a, &g, true)?;
                solved = true;
                continue;
            }
            let mut m = a.as_ref().clone();
            let mut jt;
            (lost, jt) = exchange(&self.boundary, &self.mesh.layout, &t, self.time, Some((&mut m, s)))?;
            for enc in &self.mesh.enclosures {
                enc.exchange(&t, self.time, interface::Assembly { loss: &mut lost, tangent: Some((&mut m, &self.mesh.layout, s, &mut jt)) })?;
            }
            for gap in self.mesh.interfaces.iter().filter(|g| g.nonlinear()) {
                gap.exchange(&t, Some(interface::Assembly { loss: &mut lost, tangent: Some((&mut m, &self.mesh.layout, s, &mut jt)) }))?;
            }
            let at = mul(&a, &t);
            // |A|, entry by entry: the size of the conducted (and stored) heat.
            let mut size = a.as_ref().clone();
            size.val.iter_mut().for_each(|v| *v = v.abs());
            let sizes = mul(&size, &t.iter().map(|v| v.abs()).collect::<Vec<_>>());
            let out: Vec<f64> = g.iter().zip(&at).zip(&lost).map(|((g, a), r)| g - a - s * r).collect();
            flows = g.iter().zip(&at).zip(&lost).fold(0.0_f64, |m, ((g, a), r)| m.max(g.abs() + a.abs() + s * r.abs()));
            // A transient capacity term contains the full absolute temperature on
            // both sides. For enclosures, use their difference for convergence
            // so that a large stored energy cannot hide a small exchange.
            if !self.mesh.enclosures.is_empty() && self.c.is_some() {
                flows = g.iter().zip(&at).zip(&lost).fold(0.0_f64, |m, ((g, a), r)| m.max((g - a).abs() + s * r.abs()));
            }
            let terms: Vec<f64> = g.iter().zip(&sizes).zip(&lost).map(|((g, c), r)| g.abs() + c + s * r.abs()).collect();
            // (A tie's weights may be negative, so a restricted size can only come out smaller:
            // stricter, never looser.)
            let (out, terms) = (self.eqs.restrict(&out), self.eqs.restrict(&terms));
            residual = out.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            balanced = out.iter().zip(&terms).all(|(r, size)| r.abs() <= RADIATION_TOLERANCE * flows + ROUND_OFF * size.abs());
            // The initial field has not yet been expanded through the prescribed
            // values and ties. Zero residual on the free rows alone cannot accept it.
            if solved && balanced && steady {
                return Ok((t, lost));
            }
            if k == cap {
                break;
            }
            let rhs: Vec<f64> = g.iter().zip(lost.iter().zip(&jt)).map(|(g, (r, jt))| g - s * (r - jt)).collect();
            t = self.solve(&m, &rhs, false)?;
            solved = true;
        }
        if !balanced {
            let (what, method) = if self.boundary.iter().any(|f| f.film.is_some()) {
                ("variable convection", "iterations")
            } else if gaps {
                ("nonlinear interface heat transfer", "iterations")
            } else {
                ("radiation", "Newton iterations")
            };
            return Err(Error::NotConverged(format!(
                "the {what} did not settle in {cap} {method} (heat out of balance {residual:.3e} against flows of {flows:.3e})"
            )));
        }
        Err(Error::NotConverged(format!("temperature-dependent properties did not settle in {cap} solves")))
    }
}

/// The steady temperatures of a step's thermal conditions at the nodes `labels` (sorted), `None`
/// at the nodes conduction does not reach; the heat solution's own warnings (properties that did
/// not settle) go to `warnings`, the tables it read beyond their ranges to `ranges`.
pub(crate) fn temperatures_at(
    model: &Model,
    resolved: &Resolved,
    step: &Step,
    limits: &Limits,
    labels: &[u32],
    warnings: &mut Vec<String>,
    ranges: &mut Vec<TableRange>,
) -> Result<Vec<Option<f64>>> {
    let mut s = run(model, resolved, step, limits)?;
    warnings.extend(s.warnings.into_iter().map(|w| format!("the step's heat conduction: {w}")));
    ranges.append(&mut s.ranges);
    let t = s.frames.pop().unwrap_or_default();
    Ok(labels.iter().map(|l| s.mesh.labels.binary_search(l).ok().and_then(|i| t.get(i)).copied()).collect())
}

/// Solve a heat transfer step: the step named `step`, or the model's only one.
pub fn solve_heat(model: &Model, step: Option<&str>, limits: &Limits) -> Result<HeatResult> {
    // A job cancelled before it starts stops here, before any setup work.
    fieldcraft_model::progress::check()?;
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, Procedure::HeatTransfer { .. }), "heat transfer")?;
    let mut warnings: Vec<String> = resolved.warnings.iter().map(ToString::to_string).collect();
    warnings.extend(fieldcraft_model::initial::left_out(model, step));
    let mut s = run(model, &resolved, step, limits)?;
    warnings.append(&mut s.warnings);
    let t = s.temperature();
    // Reactions: the heat each prescribed node supplies, T_pᵀ (K T + r + C Ṫ − f) (a tied node
    // held through its main nodes passes its share to them).
    let kt = mul(&s.k, t);
    // K T plus the nonlinear losses, including internal transfers.
    let out: Vec<f64> = kt.iter().zip(&s.nonlinear_loss).map(|(a, b)| a + b).collect();
    let ct = s.c.as_ref().map(|c| mul(c, &s.rate));
    let mut residual: Vec<f64> = out.iter().zip(&s.f).map(|(o, f)| o - f).collect();
    // Count only external loads. Summing K T would rely on cancellation of
    // the (potentially much larger) conduction and internal interface terms.
    let loads = load_flows(model, &resolved, &s.mesh, step, t, s.times.last().copied().unwrap_or_default())?;
    let applied_total: f64 = loads.iter().map(|l| l.heat).sum();
    let last_increment = if let (Some(old), Some(storage)) = (&s.start, ct) {
        let theta = old.theta;
        for (x, y) in residual.iter_mut().zip(&old.residual) {
            *x = theta * *x + (1.0 - theta) * y;
        }
        let supplied = theta * applied_total + (1.0 - theta) * old.supplied + old.solar_correction;
        let stored = storage.iter().sum();
        for (x, c) in residual.iter_mut().zip(storage) {
            *x += c;
        }
        Some(IncrementBalance { duration: old.dt, theta, supplied, stored })
    } else {
        None
    };
    let reaction = s.eqs.reactions_of(&residual);
    let reaction_total: f64 = reaction.iter().sum();
    let (flux, elements) = fluxes(&s.mesh, t)?;
    let mut enclosure_flows = vec![];
    for enc in &s.mesh.enclosures {
        enclosure_flows.extend(enc.flows(t, s.times.last().copied().unwrap_or_default())?);
    }
    let transfers = s.mesh.interfaces.iter().map(|i| i.flow(t)).collect::<Result<_>>()?;
    // Measured against the gross heat flows, which cancel in the net sums.
    let scale = reaction.iter().chain(&s.f).chain(&s.nonlinear_loss).map(|v| v.abs()).sum::<f64>();
    let (net, scale) = match last_increment {
        Some(b) => (b.supplied + reaction_total - b.stored, scale + b.stored.abs() + b.supplied.abs()),
        None => (applied_total + reaction_total, scale),
    };
    if !net.is_finite() || !scale.is_finite() || !applied_total.is_finite() || last_increment.is_some_and(|b| !(b.stored * b.duration).is_finite()) {
        return Err(Error::Invalid("non-finite heat balance".into()));
    }
    if scale > 0.0 && net.abs() > crate::system::BALANCE_TOLERANCE * scale {
        warnings.push(format!("heat supplied and removed differ by {:.3e}", net.abs()));
    }
    let stats = Stats { dofs: s.mesh.layout.dofs(), equations: s.eqs.neq(), factor_entries: s.factor_entries, lanczos_vectors: 0 };
    Ok(HeatResult {
        step: step.name.clone(),
        nodes: s.mesh.labels,
        times: s.times,
        frames: s.frames,
        flux,
        elements,
        reaction,
        loads,
        transfers,
        enclosure_flows,
        applied_total,
        reaction_total,
        last_increment,
        stats,
        warnings,
        table_ranges: s.ranges,
        history: s.history,
    })
}

/// The heat flux at the integration points and averaged at the nodes (one extrapolation per
/// element kind).
fn fluxes(mesh: &HeatMesh, t: &[f64]) -> Result<(Vec<[f64; 3]>, Vec<ElementFlux>)> {
    let mut sum = vec![[0.0; 3]; mesh.labels.len()];
    let mut count = vec![0u32; mesh.labels.len()];
    let mut out = Vec::with_capacity(mesh.elements.len());
    let mut extrapolations: Vec<(ElementKind, Extrapolation)> = Vec::new();
    for e in &mesh.elements {
        let kernel = e.kernel()?;
        let at = |err| Error::element(e.label, err);
        let te: Vec<f64> = e.nodes.iter().map(|n| t.get(*n).copied().unwrap_or(0.0)).collect();
        let points = kernel.flux(e.conductivity, &te).map_err(at)?;
        let padded: Vec<[f64; 6]> = points.iter().map(|p| [p.flux[0], p.flux[1], p.flux[2], 0.0, 0.0, 0.0]).collect();
        let index = match extrapolations.iter().position(|(k, _)| *k == e.kind) {
            Some(i) => i,
            None => {
                extrapolations.push((e.kind, extrapolation(kernel.ty, kernel.ty.full).map_err(at)?));
                extrapolations.len() - 1
            }
        };
        let nodal = extrapolations.get(index).map(|(_, x)| x.apply(&padded)).unwrap_or_default();
        for (n, v) in e.nodes.iter().zip(&nodal) {
            if let (Some(s), Some(c)) = (sum.get_mut(*n), count.get_mut(*n)) {
                for k in 0..3 {
                    s[k] += v[k];
                }
                *c += 1;
            }
        }
        out.push(ElementFlux { label: e.label, kind: e.kind, points });
    }
    let flux = sum.iter().zip(&count).map(|(s, c)| s.map(|v| if *c > 0 { v / f64::from(*c) } else { 0.0 })).collect();
    Ok((flux, out))
}
